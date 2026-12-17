# =================================================================================================
# Fitting one voxel
#
#   FitCache (cache.jl) + one voxel's data y
#        │
#        ▼  _fit_voxel   copy y in, pick the voxel's map values, set its start (starts.jl and
#                        loglinear.jl), run LM
#   result               (levmar.jl). Allocates nothing.
#
# Three ways in:
#   fit!(cache, y)       for your own loops: reuses the cache, allocates nothing
#   fit(m, y)            one voxel in one call (y a vector): `init`, then `fit!`
#   the dataset loop     dataset.jl calls `_fit_voxel` for every voxel, and stores the results in
#                        maps
#
# `fit` and `fit!` are not our own functions: they belong to StatsAPI.jl (the interface package
# behind StatsBase, GLM, Distributions). We add methods for our types, so `using EQUIP,
# StatsBase` works without a name clash.
# =================================================================================================

# One voxel's fit, inside the package: `fit!` adds the model and settings to make a FitResult,
# and the dataset loop (dataset.jl) stores the fields in maps.
struct _VoxelFit{NT,T}
    params::NT
    sse::T
    iterations::Int32
    status::FitStatus
end

"""
    fit!(cache, y; voxel = 1) -> FitResult

Fit one voxel's data `y` (one value per observation). `voxel` is the voxel's linear index into
any per-voxel maps given as parameter keywords (fixed values or starts). Does not allocate.

```julia
using EQUIP: init, fit!   # public, not exported

cache = init(QMTSIR(; SIR_4POINT...); kmf = 15.0)
r = fit!(cache, data)                      # data: one voxel's four signals
r.params.PSR
```
"""
function fit!(c::FitCache, y::AbstractVector; voxel::Integer = 1)
    _checklength(c, y)
    _checkvoxel(c.spec, voxel)
    r = _fit_voxel(c, c.spec, y, voxel)
    fixed = _voxel_fixed(c.spec, voxel)
    return FitResult(r.params, fixed, r.sse, r.iterations, r.status, c.model, c.settings)
end

# One value per observation (the cache's data buffer has one); for both caches' `fit!`.
_checklength(c, y) = length(y) == length(c.y) || throw(DimensionMismatch("data have " *
    "$(length(y)) values, the model has $(length(c.y)) observations"))

# The voxel's index, checked against the per-voxel maps (fixed values, starts; a Rician fit's σ
# is a fixed value): `_pick` reads them without bounds checks. For both caches' `fit!`.
function _checkvoxel(spec::FitSpec, voxel)
    outside(x::AbstractArray) = !checkbounds(Bool, x, voxel)
    outside(x) = false
    bad = any(map(outside, values(spec.fixed))) || any(map(outside, values(spec.start)))
    bad && throw(ArgumentError("`voxel = $voxel` is not a voxel of the maps given (" *
                               "$(_mapvoxels(spec)) voxels)"))
    return nothing
end

# The number of voxels in the spec's maps, for `_checkvoxel`'s message.
function _mapvoxels(spec::FitSpec)
    maps = [x for x in (values(spec.fixed)..., values(spec.start)...) if x isa AbstractArray]
    return length(first(maps))
end

# The fixed values a voxel's fit used: numbers (a map's value at the voxel) and ties, as written.
_voxel_fixed(spec::FitSpec{F,P,T}, v) where {F,P,T} = map(x -> _untie(_pick(x, v, T)), spec.fixed)

"""
    fit(model, y::AbstractVector; precision, solver, params...) -> FitResult

Fit one voxel: `y` has one value per observation. Returns a [`FitResult`](@ref) with plain
numbers, e.g. `r.params.T1`, `r.status`.

Keywords named after the model's parameters change their roles: a value fixes one
(`kmf = 15.0`), `Free(...)` estimates one, with any start and bounds given
(`kmf = Free()`, `R1f = Free(start = 0.8)`, `Sf = Free(lower = -1.5)`). Options: `precision`
(`Float64` or `Float32`) and `solver` ([`LM`](@ref)`(maxiter = 50, ...)`).

For many single-voxel fits in a loop, make the cache once with `init` and call `fit!` instead.

```julia
m = QMTSIR(TI = [0.010, 0.050, 0.277, 0.843], TD = 2.5)
r = fit(m, data; kmf = 15.0)               # data: one voxel's four signals
r.params.PSR
```
"""
fit(model::MRIModel, y::AbstractVector; kwargs...) = fit!(init(model; kwargs...), y)

# Per-voxel values: a map is indexed by the voxel; numbers and ties pass through unchanged.
@inline _pick(x::AbstractArray, v, ::Type{T}) where {T} = @inbounds T(x[v])
@inline _pick(x, v, ::Type{T}) where {T} = x

# A named tuple's values at the first voxel: where `setup` looks at the signal, before any voxel.
_firstvoxel(nt::NamedTuple, ::Type{T}) where {T} = map(x -> _pick(x, 1, T), nt)

# NaN/Inf checks that skip ties (functions).
@inline _finite(x::Real) = isfinite(x)
@inline _finite(x) = true

# The result of a voxel that cannot be fitted (its data, a fixed value or its start not finite):
# NaN parameters and SSE, no iterations, status InvalidData.
function _invalid(::FitSpec{F,P,T}) where {F,P,T}
    nan = NamedTuple{F}(ntuple(_ -> T(NaN), Val(P)))
    return _VoxelFit(nan, T(NaN), Int32(0), InvalidData)
end

# Above this many free parameters, the voxel fit's larger pieces are called as functions, not
# inlined (decided when compiling: P is a type parameter): the log start here, and the voxel fit
# itself in the dataset loop (dataset.jl). Inlined at P = 22 (DKI), the compiler made slow code of
# the whole: a dataset fit much slower than a loop over `fit!` of the same voxels; called as
# functions, the small models' fits are slower, so they keep them inlined. The same threshold as
# crlb's kernel (`_CRLB_INLINE_MAXP`), for the same reason (docs/design.md, "crlb at many
# parameters", has the measurements).
const _FIT_INLINE_MAXP = 8

# Fit voxel `v`, whose data are `y`: the steps both `fit!` and the dataset loop (dataset.jl) run.
# Returns the lean per-voxel result (`_VoxelFit`); the callers check `y`'s length first.
# `spec` is passed separately (not read from `c` inside) so that its type parameters F, P, T
# can be named in the method signature and used below (a "function barrier").
function _fit_voxel(c::FitCache, spec::FitSpec{F,P,T}, y, v) where {F,P,T}
    copyto!(c.y, y)                    # 0. the data, into the cache: contiguous and in precision T

    # 1. This voxel's fixed values: (kmf = 12.5, R1m = Fixed(:R1f), Sm = sm_map[v]).
    fixed = map(x -> _pick(x, v, T), spec.fixed)

    # 2. This voxel's starting point, as an SVector in the order F.
    θ0 = SVector{P,T}(Tuple(map(x -> _pick(x, v, T), spec.start)))

    # 3. Bad inputs mark the voxel invalid instead of producing a meaningless fit.
    if !(all(isfinite, c.y) && all(_finite, values(fixed)) && all(isfinite, θ0))
        return _invalid(spec)
    end

    # 4. Starting point from the data (starts.jl, loglinear.jl), with the start's model (a
    #    RicianMean's wrapped model, `_startmodel`): parameters starting at `:data` from the
    #    model's estimates (`datastart`); those starting at `:loglinear` from the weighted fit of
    #    ln y with ln S; then a `BestOf` parameter at its best value, or else the `:scale`
    #    parameter at the value that best matches the data's scale.
    start = VoxelProblem{F}(_startmodel(c.model), c.y, fixed, spec.weights)
    θ0 = _data_start(start, θ0, spec)
    #    (the cache's fields read here, not in the call: a call-site `@noinline` applies to every
    #    call in its expression, field reads included, and a field read made a call copies the
    #    cache to the heap; decisions.md, 2026-12-17)
    buf, logpass = c.buf, c.logpass
    θ0 = P > _FIT_INLINE_MAXP ? (@noinline _loglinear_start(start, θ0, spec, buf, logpass)) :
                                _loglinear_start(start, θ0, spec, buf, logpass)
    if spec.candindex > 0
        θ0 = _best_start(start, θ0, spec, c.buf)
    elseif spec.scale > 0
        θ0 = _scale_start(start, θ0, spec.scale, spec.lower, spec.upper, c.buf)
    end

    # 5. Run LM and attach the names: (PSR = θ₁, R1f = θ₂, ...). A model whose labels can swap
    #    picks the ones to report (see `relabel`; the default changes nothing).
    prob = VoxelProblem{F}(c.model, c.y, fixed, spec.weights)
    r = levmar(prob, θ0, spec.lower, spec.upper, c.opts, c.buf)
    return _VoxelFit(relabel(c.model, NamedTuple{F}(Tuple(r.θ))), r.sse, r.iterations, r.status)
end
