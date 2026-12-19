# =================================================================================================
# Fit setup: from "what the user asked for" to resolved parameter roles
#
#   parameters(m)  +  keywords named after the parameters (kmf = 15.0, R1f = Free(start = 0.8))
#        │
#        ▼  setup        merge the user's choices into the model's default roles, then split the
#   FitSpec              parameters into Free (estimated) and Fixed. Done ONCE per fit call.
#
# What happens next, file by file:
#   cache.jl    `init` wraps the FitSpec in a FitCache (with the model in the working precision,
#               the solver settings and work buffers)
#   voxel.jl    fitting one voxel with it: `fit!(cache, y)`, and `fit(m, y)` for a vector
#   starts.jl   each voxel's starting point (:data, BestOf, :scale; :loglinear in loglinear.jl)
#   levmar.jl   the solver (Levenberg–Marquardt) for one voxel
#   dataset.jl  `fit(m, data)`: every voxel of a dataset, spread over threads; `refit`
#   result.jl   FitResult: what `fit` and `fit!` return
# =================================================================================================

"""
    FitSpec{F,P,T}

The resolved parameter roles of one fit (made by `setup`):

- `F`: names of the free parameters, e.g. `(:PSR, :R1f, :Sf, :M0f)`, in model order
- `P = length(F)`, `T`: the working float type
- `lower`, `upper`: bounds of the free parameters (`SVector{P,T}`)
- `start`: starting values of the free parameters (numbers or per-voxel maps), names `F`
- `scale`: position in `F` of the `Free(start = :scale)` parameter, or 0 if there is none
- `fixed`: the fixed parameters (numbers, per-voxel maps or ties), by name
- `candidates`, `candindex`: the [`BestOf`](@ref) values to try for free parameter number
  `candindex` (those within its bounds); `candindex = 0` means none
- `fromdata`: for each free parameter, whether it starts at `:data` (the model's
  [`datastart`](@ref))
- `fromlog`: for each free parameter, whether it starts at `:loglinear` (the weighted fit of
  ln y with ln S, loglinear.jl)
- `reciprocal`: for each `:loglinear` parameter, whether it is a time constant (no signal at 0, as
  T2), whose log fit runs on its reciprocal (1/T2)
- `weights`: `nothing` (unweighted), or one weight per observation in precision `T`: the fit
  minimizes ½Σᵢwᵢrᵢ²

`F` and `P` are type parameters rather than fields: the compiler then knows the names and the
number of free parameters and generates code specialized for them (fixed-size vectors and
compile-time named tuples instead of name lookups at run time).
"""
struct FitSpec{F,P,T,S,X,W}
    lower::SVector{P,T}
    upper::SVector{P,T}
    start::S        # NamedTuple with names F (a :scale parameter holds 1 here)
    scale::Int      # which free parameter starts at the least-squares scale (0 = none)
    fixed::X        # NamedTuple with the fixed parameters' names
    candidates::Vector{T}       # BestOf values to try for one free parameter (empty = none)
    candindex::Int              # which free parameter they are for (0 = none)
    fromdata::NTuple{P,Bool}    # true for free parameters that start at :data
    fromlog::NTuple{P,Bool}     # true for free parameters that start at :loglinear
    reciprocal::NTuple{P,Bool}  # true for :loglinear time constants: the log fit runs on 1/θ
    weights::W                  # nothing, or Vector{T}: one weight per observation
end

freenames(::FitSpec{F}) where {F} = F       # read the names back out of the type

# --- How the keywords become roles ---------------------------------------------------------------

# Keywords of `fit` and `init` that are options, not parameters. A model's parameter cannot have
# one of these names: the keyword would be ambiguous.
const _OPTIONS = (:mask, :precision, :solver, :likelihood, :method)
# `weights` cannot be a parameter's name either, but it is part of what a fit minimizes, not an
# option of how: a scenario holds it (errors/scenario.jl), where the options are refused.
const _RESERVED = (_OPTIONS..., :weights)

# The observations' weights, checked once: one per observation, finite, ≥ 0 (0 leaves an
# observation out), at least one positive; in the working precision. `nothing`: unweighted.
_checked_weights(::Nothing, N, ::Type{T}) where {T} = nothing
function _checked_weights(w, N, ::Type{T}) where {T}
    w isa AbstractVector{<:Real} || throw(ArgumentError("`weights` is one weight per " *
        "observation, a vector of $N numbers (e.g. the numbers of averages), got $(repr(w))"))
    length(w) == N ||
        throw(DimensionMismatch("`weights` has $(length(w)) values; the model has $N observations"))
    all(x -> isfinite(x) && x >= 0, w) ||
        throw(ArgumentError("`weights` must be finite and ≥ 0 (0 leaves an observation out)"))
    any(>(0), w) || throw(ArgumentError("`weights`: at least one must be positive"))
    return Vector{T}(w)
end

# A keyword `name = x` turns the parameter's default role into the fit's role:
#   Free(...)       estimated; whatever it leaves out (start, bounds) keeps the default
#   Fixed(...)      as given
#   anything else   fixed at that value: a number, a per-voxel map, or a tie (`R1m = :R1f`, or a
#                   function of the other parameters)
_role(default, x::Free, name) = _override(default, x, name)
_role(default, x::Fixed, name) = x
_role(default, x, name) = Fixed(x)

# The new value where given (not `nothing`), else the default
_keep(new, default) = new === nothing ? default : new

# Over a default Free: the new start and bounds where given, the default's elsewhere.
_override(d::Free, x::Free, name) = Free(start = _keep(x.start, d.start),
                                         lower = _keep(x.lower, d.lower),
                                         upper = _keep(x.upper, d.upper))

# A parameter fixed by default, now estimated: it starts at its fixed value unless given a start,
# with the bounds its `Fixed` declares for when it is freed (kmf ≥ 0) where the Free leaves them
# out; none if it declares none.
function _override(d::Fixed, x::Free, name)
    x.start === nothing && !(d.value isa Real) && throw(ArgumentError("`$name` is fixed by " *
        "default to $(repr(d.value)); give it a start: $name = Free(start = ...)"))
    return _freed(d, x, x.start === nothing ? d.value : x.start)
end

# The freed parameter's role: the start given, the Free's bounds where given, else the Fixed's
_freed(d::Fixed, x::Free, start) = Free(start = start, lower = _keep(x.lower, d.lower),
                                         upper = _keep(x.upper, d.upper))

# `:scale` assumes the signal is proportional to the parameter (true for M0, not for T1), so only
# the model can declare it. A fit can turn it off (M0 = Free(start = 1000.0)) but not move it.
# `M` is the model's name, `own` its own roles.
function _check_scale(M::Symbol, own::NamedTuple, n)
    s = _scalename(own)
    s === n && return nothing
    s === nothing &&
        throw(ArgumentError("`$n = Free(start = :scale)`: $M has no scale parameter"))
    throw(ArgumentError("`$n = Free(start = :scale)`: :scale is for the parameter the signal is " *
                        "proportional to ($s in $M)"))
end

# Numbers are converted to the working precision; a tie by name becomes a `_Tie` (see
# models/interface.jl); maps and function ties are kept as they are.
_value(x::Real, ::Type{T}) where {T} = T(x)
_value(x::Symbol, ::Type{T}) where {T} = _Tie(x)
_value(x, ::Type{T}) where {T} = x

# The roles with the keywords applied, one parameter each: what `setup` does first, and what
# `parameters(m; changes...)` returns. `merge(a, b)` replaces a's entry by b's with the same name
# and keeps a's order: (…, kmf = Fixed(12.5), …) becomes (…, kmf = Fixed(15.0), …). A start that
# depends on the acquisition, written as a function of the model (`ADC = Free(start = m -> 1 /
# mean(m.b))`), is then computed, once, for this model: the model's own or one given here.
# `unknown(name)` makes the error for a keyword that is not a parameter.
function _apply_roles(model::MRIModel, roles::NamedTuple, changes, unknown)
    for (n, x) in pairs(changes)
        haskey(roles, n) || throw(unknown(n))
        x isa Free && x.start === :scale &&
            _check_scale(nameof(typeof(model)), parameters(model), n)
        roles = merge(roles, NamedTuple{(n,)}((_role(roles[n], x, n),)))
    end
    return map(r -> _at_acquisition(r, model), roles)
end

"""
    setup(model, T = Float64; params...) -> FitSpec

Combine the model's default roles with the fit's keywords, and split the parameters into free
and fixed. Each keyword is named after a parameter of the model:

- a value fixes it: a number, a per-voxel map, or a tie to another parameter, by name
  (`R1m = :R1f`) or as a function (`R1m = p -> 0.8 * p.R1f`);
- `Free(...)` estimates it, with the start (a number, a map, `:data` or `BestOf(values)`) and
  bounds given, and the model's defaults for anything left out: `kmf = Free()`,
  `R1f = Free(start = 0.8)`, `Sf = Free(lower = -1.5)`.

`weights`: one weight per observation (the fit then minimizes ½Σwᵢrᵢ²), or `nothing`.
"""
function setup(model::MRIModel, ::Type{T} = Float64; weights = nothing, params...) where {T}
    # 1. The model's defaults, e.g. (PSR = Free(start = 0.1, ...), ..., kmf = Fixed(12.5), ...).
    roles = parameters(model)
    names = keys(roles)
    for n in names
        n in _RESERVED && throw(ArgumentError("$(nameof(typeof(model))) has a parameter named " *
            "`$n`, which is also an option of fit ($(join(_RESERVED, ", "))); rename the " *
            "parameter"))
    end

    # 2. Apply the keywords, one parameter each (`_apply_roles`, above), with the error for a
    #    keyword that is neither a parameter nor an option.
    function unknown(n)
        if n === :mask
            why = "`mask` is for datasets: fit(m, data; mask) with `data` holding many voxels"
        elseif n in fieldnames(LM)
            why = "`$n` is a solver setting: solver = LM($n = ...)"
        else
            why = "`$n` is neither a parameter of $(nameof(typeof(model))) " *
                  "($(join(names, ", "))) nor an option ($(join(_RESERVED, ", ")))"
        end
        return ArgumentError(why)
    end
    roles = _apply_roles(model, roles, params, unknown)
    return _spec(model, roles, T, weights)
end

# The checks a fit's roles and a scenario's share (errors/scenario.jl): something to estimate,
# ties that name a parameter that is not itself a tie, maps that can be read, each free
# parameter's bounds in order.
function _check_roles(roles::NamedTuple)
    any(r -> r isa Free, values(roles)) ||
        throw(ArgumentError("no free parameters: everything is fixed"))
    _check_ties(map(r -> r isa Fixed ? r.value : r, roles))
    checkmap(n, r) = _checkmap(n, r isa Fixed ? r.value : r.start)
    map(checkmap, keys(roles), values(roles))    # a map over the tuple, unrolled: no allocation
    inverted(r) = r isa Free && !(something(r.lower, -Inf) <= something(r.upper, Inf))
    bad = map(inverted, values(roles))
    if any(bad)
        n = keys(roles)[findfirst(bad)]
        throw(ArgumentError("`$n`: the lower bound $(roles[n].lower) exceeds the upper bound " *
                            "$(roles[n].upper)"))
    end
    return nothing
end

# A map (a fixed value's, a start's, a Rician fit's σ: one value per voxel) is read without bounds
# checks (`_pick`), its first voxel already by `setup`: it must have values, indexed from 1.
function _checkmap(name, x::AbstractArray)
    isempty(x) && throw(ArgumentError("`$name`: the map is empty; a map has one value per voxel"))
    Base.has_offset_axes(x) && throw(ArgumentError("`$name`: a map's indices must start at 1, " *
                                                   "got $(axes(x))"))
    return nothing
end
_checkmap(name, x) = nothing

# Steps 3–5 of `setup`, from a complete set of roles (every parameter, in the model's order, each
# start computed for the acquisition): what `setup` makes from the keywords, and what crlb makes
# from a scenario's roles (errors/scenario.jl) without merging them in one by one.
function _spec(model::MRIModel, roles::NamedTuple, ::Type{T}, weights = nothing) where {T}
    names = keys(roles)
    w = _checked_weights(weights, nobs(model), T)
    _check_roles(roles)

    # 3. Split by role, keeping the model's order.
    F = Tuple(n for n in names if roles[n] isa Free)     # e.g. (:PSR, :R1f, :Sf, :M0f)
    X = Tuple(n for n in names if roles[n] isa Fixed)    # e.g. (:kmf, :R1m, :Sm)
    P = length(F)

    # 4. Bounds as fixed-size vectors (none = ±Inf), and the fixed values.
    lower = SVector{P,T}(map(n -> T(something(roles[n].lower, -Inf)), F))
    upper = SVector{P,T}(map(n -> T(something(roles[n].upper, Inf)), F))
    fixedvals = NamedTuple{X}(map(n -> _value(roles[n].value, T), X))

    # 5. Starting values. Each Free role's start says where it comes from (see `Free`): a number
    #    or a map, `:scale`, `:data`, `:loglinear`, or `BestOf(values)`.
    start(n) = roles[n].start
    _check_starts(model, roles, F, fixedvals, T)
    scale = something(findfirst(n -> start(n) === :scale, F), 0)    # 0: none
    best = findfirst(n -> start(n) isa BestOf, F)                    # BestOf: its values in bounds
    candindex = something(best, 0)
    candidates = candindex == 0 ? T[] :
        _candidates(F[candindex], start(F[candindex]), lower[candindex], upper[candindex], T)
    fromdata = map(n -> start(n) === :data, F)
    fromlog = map(n -> start(n) === :loglinear, F)

    #    The values `_fit_voxel` starts from. `:scale` and `:data` hold the placeholder 1, replaced
    #    voxel by voxel; `:loglinear` 0, where its Gauss–Newton steps begin (and where the
    #    parameter stays if the data cannot determine it); a BestOf parameter its middle value,
    #    used if no value can be scored.
    function startvalue(n)
        s = start(n)
        if s === :scale || s === :data
            return one(T)
        elseif s === :loglinear
            return zero(T)
        elseif s isa BestOf
            return sort(candidates)[cld(length(candidates), 2)]
        end
        return _value(s, T)
    end
    starts = NamedTuple{F}(map(startvalue, F))
    starts, reciprocal = _loglinear_long(model, F, starts, fixedvals, fromlog, T)

    # The names F and their number P go into the type: FitSpec{(:PSR, :R1f, :Sf, :M0f), 4, ...}.
    return FitSpec{F,P,T,typeof(starts),typeof(fixedvals),typeof(w)}(lower, upper, starts, scale,
                                                    fixedvals, candidates, candindex, fromdata,
                                                    fromlog, reciprocal, w)
end

# The free parameters' starts, checked: each has one, at most one starts at `:scale` (the model's
# own: checked in `_apply_roles`) and at most one from `BestOf`, and the model's `datastart`
# estimates those at `:data`. It is asked once here, on placeholder data (ones), to see which
# parameters it covers.
function _check_starts(model, roles, F, fixedvals, ::Type{T}) where {T}
    M = nameof(typeof(model))
    start(n) = roles[n].start
    for n in F
        start(n) === nothing && throw(ArgumentError("`$n` has no starting value: give one in " *
            "the call, `$n = Free(start = ...)`, or in the model's parameters ($M)"))
    end

    count(n -> start(n) === :scale, F) <= 1 ||
        throw(ArgumentError("only one parameter can start as :scale"))
    best = filter(n -> start(n) isa BestOf, F)
    length(best) <= 1 || throw(ArgumentError("only one parameter can start from BestOf (trying " *
        "every combination of several: not yet): $(join(best, ", "))"))

    any(n -> start(n) === :data, F) || return nothing
    d = datastart(model, ones(T, nobs(model)), _firstvoxel(fixedvals, T))
    for n in F
        start(n) === :data || continue
        covered = d !== nothing && haskey(d, n)
        covered || throw(ArgumentError("`$n` starts at :data, but $M has no data start for it " *
                                       "(see `datastart`)"))
    end
    return nothing
end

# Where the `:loglinear` parameters start, and which are time constants (`reciprocal`). ln S needs
# the signal at the start (those parameters at 0, the rest at their starts, a map's first voxel)
# positive and finite everywhere. A time constant gives none at 0 (T2 = 0: every echo decayed),
# so it starts very long instead (`_LONG`) and the log fit runs on 1/θ, the rate. Found by trying
# each `:loglinear` parameter long in turn, kept when more observations become valid, and only
# where the signal is missing at 0 (0, or NaN at TE = 0), not negative: a signal that changes sign
# (a real-valued inversion recovery) would only look valid made long, and is refused.
function _loglinear_long(model, F, starts, fixedvals, fromlog, ::Type{T}) where {T}
    P = length(F)
    reciprocal = ntuple(_ -> false, Val(P))
    any(fromlog) || return starts, reciprocal

    function signalat(st)
        s0 = zeros(T, nobs(model))
        p = merge(_firstvoxel(st, T), _firstvoxel(fixedvals, T))
        signal!(s0, _startmodel(model), _resolve_ties(p))   # a RicianMean's: |S| of its model
        return s0
    end
    valid(x) = isfinite(x) && x > 0
    nvalid(s) = count(valid, s)
    missingonly(s) = all(x -> valid(x) || x == 0 || isnan(x), s)

    N = nobs(model)
    for j in 1:P
        s = signalat(starts)
        done = nvalid(s) == N || !missingonly(s)
        done && break
        fromlog[j] || continue
        long = merge(starts, NamedTuple{(F[j],)}((_LONG(T),)))
        if nvalid(signalat(long)) > nvalid(s)
            starts = long
            reciprocal = Base.setindex(reciprocal, true, j)
        end
    end

    if nvalid(signalat(starts)) < N
        M = nameof(typeof(model))
        lognames = join((n for (n, l) in zip(F, fromlog) if l), "`, `")
        throw(ArgumentError("`$lognames` start at :loglinear, but $M's signal there (each at 0, " *
            "or very long for a time constant, the other parameters at their starts) is not " *
            "positive and finite in every observation, so its logarithm is undefined. " *
            ":loglinear is for a signal that stays positive (magnitude data) whose logarithm is " *
            "linear, or nearly, in those parameters: diffusivities, rates and time constants " *
            "of decays. Give a number or :data instead."))
    end
    return starts, reciprocal
end

# Where a `:loglinear` time constant starts: very long, so that the signal has hardly decayed
# (1/√eps: 6.7e7 in Float64, 2896 in Float32, in the parameter's own unit). Not ∞, whose
# derivative is 0·∞; a log fit linear in 1/θ lands on the same answer from any start.
_LONG(::Type{T}) where {T} = inv(sqrt(eps(T)))

# The BestOf values of parameter `name` within its bounds, in precision T; an error if none is.
function _candidates(name, b::BestOf, lo, hi, ::Type{T}) where {T}
    c = T[T(x) for x in b.values if lo <= x <= hi]
    isempty(c) && throw(ArgumentError("`$name`: no BestOf value within its bounds [$lo, $hi]"))
    return c
end
