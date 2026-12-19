# =================================================================================================
# ProtocolDesign: the objective of a protocol search, made once, evaluated many times
#
#   d = ProtocolDesign(m, scenarios; snr, acquisition, constraints, scantime)
#   d(x)            the objective at the acquisition values x (one vector: the TIs, then the TDs)
#   d(m)            the same at a protocol, a model (e.g. a published scheme)
#
# The default objective is Eq. 5 of Dortch et al., MRM 2018;80:1824 (after Li et al., MRM
# 2010;64:491, and Cercignani & Alexander, MRM 2006;56:803): the worst scenario's sum of relative
# mean squared errors, times the scan time,
#
#   v(x) = maxₗ Σⱼ Wⱼ (bⱼₗ² + σⱼₗ²)/θⱼₗ² · T(x)
#
# with bⱼₗ and σⱼₗ the bias and SD of free parameter j in scenario l (crlb's kernel), θⱼₗ its true
# value, Wⱼ its weight and T the scan time. A wrong assumption in a scenario counts as the bias it
# causes.
#
# Why an object: a search evaluates the objective tens of thousands of times. What does not
# change between protocols is made once (a CRLBCache per fit, each scenario's truth and noise);
# each evaluation builds the protocol with static vectors and calls the allocation-free kernel
# once per scenario. The search's methods for it are here too (search.jl's header lists them).
# =================================================================================================

# The scenarios that share a fit: the cache, and each one's truth, noise and place in the list.
# One group per fit and kind of truth, so the vectors below have concrete element types.
struct _Group{C<:CRLBCache,TT,P,S}
    cache::C                       # the fit these scenarios share
    truths::Vector{TT}             # their truths, in the kernel's form (`_crlb_truth`)
    σ2::Vector{S}                  # their noise variances: a number each (one σ for every
                                   # observation), or a vector each (σ per observation, averages)
    weights::SVector{P,Float64}    # each free parameter's weight, in the cache's order
    index::Vector{Int}             # their places among the design's scenarios
end

"""
    ProtocolDesign(m, scenarios; snr or σ, averages, acquisition, scantime, constraints, shared,
                   weights, budget, aggregate, cov)

The objective of a protocol search, made once: called with the varied acquisition values
`d(x)`, or with a protocol `d(m)`, it gives Eq. 5 of Dortch et al., MRM 2018 (after Li et al.,
MRM 2010), the worst scenario's sum of relative mean squared errors times the scan time:

    v = maxₗ Σⱼ Wⱼ (bⱼₗ² + σⱼₗ²)/θⱼₗ² · T

(bias, SD and true value of free parameter j in scenario l, from [`crlb`](@ref)'s kernel).
[`design`](@ref) searches it.

- `m`: the protocol's template, a model with its acquisition: it sets the number of points and
  every field that is not varied (`magnitude`, ...); `design` starts from random values of the
  varied ones (`includeprotocol = true` adds `m`'s own to one start). `d(m)` evaluates it.
- `scenarios`: a [`Scenario`](@ref) or several (a vector, or a set from [`scenarios`](@ref)),
  each a truth and the fit judged against it (a tissue, and what the fit assumes):
  `scenarios(QMTSIR, tissues; kmf = 12.5)`. A wrong assumption counts as the bias it causes;
  uncertain conditions are more scenarios, the truth changed and the fit kept:
  `scenarios(QMTSIR, tissues; vary = (Sm = [0.78, 0.83, 0.88],), kmf = 12.5, Sm = 0.83)`. After an
  evaluation, `d.values` holds each scenario's value.
- The noise, independent: `snr` (relative to each scenario's scale parameter, as for `crlb`)
  or `σ` (a number, or one per point); with `averages` (the number of averages of each point,
  fixed in the search), one average's, σ/√NEX for each point. Count the averages in
  `scantime` too: `m -> sum(nex .* (m.TI .+ m.TD .+ 0.3))`.
- `acquisition`: the acquisition fields to optimize, with their bounds (s): `(TI = (0.01, 10.0),
  TD = (0.01, 10.0))`. `x` is their values one after the other (the TIs, then the TDs). With
  `shared = (:TD,)`, one TD for every point (one value in `x`). (Not `vary`, which elsewhere,
  in `crlb`, `montecarlo` and `scenarios`, changes true parameter values.)
- `scantime`: the scan time of a protocol (s), a function: for SIR-FSE Σ(TI + TD + t_FSE),
  `m -> sum(m.TI .+ m.TD .+ 0.3)` (t_FSE is the readout's, which the model does not hold).
- `constraints`: a function of the protocol whose values must all be ≥ 0, or `nothing`: e.g.
  `m -> m.TI .+ m.TD .- 0.5` (TR ≥ 0.8 s with t_FSE = 0.3 s, for SAR). `d(x)` is `Inf` where a
  constraint is broken (and where a scenario's noise-free fit leaves a free parameter on a
  bound: there crlb holds it, SD 0, which the noisy fits do not). A scenario whose truth is on
  a bound of its fit is refused, a cautious rule: with nothing fixed wrong every protocol would
  score `Inf`; with something wrong the search would choose by whether the bias moves it inside.
- `weights`: per free parameter, by name (default 1 each, as Eq. 5); `weights = (PSR = 1,
  R1f = 1, Sf = 0, M0f = 0)`.
- `budget`: `nothing` (default, × T: precision per unit time, Eq. 5), or a scan time B (s):
  Σⱼ Wⱼ(bⱼ² + σⱼ²·T/B)/θⱼ², averaging to fill the budget shrinks the variance, never the bias.
- `aggregate`: how the scenarios are combined, a function of the vector of their values:
  `maximum` (default, minimax), `mean`, `v -> quantile(v, 0.9)`, ...
- `cov`: `:sandwich` (default) or `:biased` (Eq. 3), as for `crlb`.

Not thread-safe (the caches' buffers): [`design`](@ref) gives each start a copy.

```julia
tissues = (:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion)
ss = scenarios(QMTSIR, tissues; kmf = 12.5)                 # the four tissues, kmf assumed 12.5
m = QMTSIR(; SIR_4POINT..., magnitude = false)
d = ProtocolDesign(m, ss; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                   scantime = m -> sum(m.TI .+ m.TD .+ 0.3), constraints = m -> m.TI .+ m.TD .- 0.5)
d(m)                                                        # Eq. 5 of the Table 2 scheme
d([0.01, 0.01, 0.278, 1.007, 4.171, 0.684, 2.73, 0.01])    # the same, as x
```
"""
struct ProtocolDesign{N,V,W,M,X,O,H,G<:Tuple,S,C,A}
    # N, the number of points; V, the names of the varied fields (e.g. (:TI, :TD)); W, the model's
    # type without its parameters (e.g. QMTSIR), to build each protocol. As type parameters, the
    # compiler knows them, so building a protocol from x is static code.
    model::M                       # the protocol given (the template)
    fields::X                      # its fields, per-point vectors as SVector{N,Float64}: the base
                                   # of every protocol
    lower::Vector{Float64}         # the bounds of x
    upper::Vector{Float64}
    offsets::O                     # where each varied field starts in x (a tuple of Ints)
    shared::H                      # whether it is one value for every point (a tuple of Bools)
    groups::G                      # the scenarios, by fit: `_Group`s
    scenarios::Vector{Scenario}
    values::Vector{Float64}        # each scenario's value at the last evaluation
    scantime::S
    constraints::C
    aggregate::A
    budget::Union{Nothing,Float64}
    cov::Symbol
end

# The keywords checked; the protocol space (the varied fields, their bounds, where each sits in
# x); the scenarios grouped by fit; then the objective, evaluated once at the protocol given.
function ProtocolDesign(m::MRIModel, scenarios; snr = nothing, σ = nothing,
                        averages = nothing, acquisition = nothing, scantime = nothing,
                        constraints = nothing, shared = (), weights = (;),
                        budget = nothing, aggregate = maximum, cov::Symbol = :sandwich)
    acquisition, weights, ss = _checkeddesign(m, scenarios; snr, σ, acquisition, scantime,
                                              weights, budget, cov)

    N = nobs(m)
    V, sh, offsets, lower, upper = _protocolspace(m, acquisition, shared)
    fields = NamedTuple{fieldnames(typeof(m))}(map(x -> _static(x, Val(N)), _fields(m)))
    groups = _scenariogroups(m, ss, snr, σ, averages, weights, cov)

    W = Base.typename(typeof(m)).wrapper
    d = ProtocolDesign{N,V,W,typeof(m),typeof(fields),typeof(offsets),typeof(sh),typeof(groups),
                       typeof(scantime),typeof(constraints),typeof(aggregate)}(
        m, fields, lower, upper, offsets, sh, groups, ss, zeros(length(ss)), scantime,
        constraints, aggregate, budget === nothing ? nothing : Float64(budget), cov)
    d(m)                   # once, so a mistake in scantime or constraints shows here
    return d
end

# The keywords checked, in the order a user meets them: `acquisition` and `weights` by name, the
# scenarios as a vector, each for the protocol's model.
function _checkeddesign(m, scenarios; snr, σ, acquisition, scantime, weights, budget, cov)
    noacq = ArgumentError("give `acquisition`, the fields to optimize with their bounds (s), " *
                          "e.g. `acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0))`")
    acquisition === nothing && throw(noacq)
    acquisition = _byname(acquisition, "acquisition", "(TI = (0.01, 10.0), TD = (0.01, 10.0))")
    isempty(acquisition) && throw(noacq)
    weights = _byname(weights, "weights", "(PSR = 1, R1f = 0)")      # (named tuples: `_byname`)

    ss = scenarios isa Scenario ? Scenario[scenarios] : Scenario[s for s in scenarios]
    isempty(ss) && throw(ArgumentError("give at least one scenario"))
    for s in ss
        _check_protocol(m, s)
    end

    scantime === nothing && throw(ArgumentError("give `scantime = m -> ...`, the scan time of " *
        "a protocol (s): for SIR-FSE Σ(TI + TD + t_FSE), e.g. `m -> sum(m.TI .+ m.TD .+ 0.3)`"))
    _check_cov(cov)
    onenoise = (snr === nothing) + (σ === nothing) == 1
    onenoise || throw(ArgumentError("give the noise as `snr` or `σ` (one of them)"))
    budget === nothing || budget > 0 || throw(ArgumentError("`budget` is a scan time (s), > 0"))
    return acquisition, weights, ss
end

# The protocol space: the varied fields V, whether each is shared by every point, where each
# starts in x and the bounds of x. Each field is checked: the model's, one value per point,
# bounds in order.
function _protocolspace(m, acquisition, shared)
    N = nobs(m)
    names = fieldnames(typeof(m))
    for (f, b) in pairs(acquisition)
        f in names || throw(ArgumentError("`acquisition`: $(nameof(typeof(m))) has no field " *
                                          "`$f`; its fields are $(join(names, ", "))"))
        _perpoint(getfield(m, f), N) || throw(ArgumentError("`acquisition`: `$f` is not a " *
                                       "per-observation field (a vector of $N numbers)"))
        inorder = b isa Tuple{Real,Real} && isfinite(b[1]) && isfinite(b[2]) && b[1] < b[2]
        inorder || throw(ArgumentError("`acquisition`: the bounds of `$f` as (lower, upper), " *
                                       "finite, e.g. `$f = (0.01, 10.0)`"))
    end

    for f in shared
        haskey(acquisition, f) || throw(ArgumentError("`shared`: `$f` is not in `acquisition`"))
    end

    V = keys(acquisition)
    sh = map(f -> f in shared, V)
    len = map(s -> s ? 1 : N, sh)                     # each field's number of values in x
    offsets = cumsum((0, Base.front(len)...))         # each starts after the ones before
    lower = reduce(vcat, (fill(Float64(acquisition[f][1]), len[j]) for (j, f) in enumerate(V)))
    upper = reduce(vcat, (fill(Float64(acquisition[f][2]), len[j]) for (j, f) in enumerate(V)))
    return V, sh, offsets, lower, upper
end

# A field with one value per point: a vector of N numbers (not of Bools, which are flags).
_perpoint(x, N) = x isa AbstractVector{<:Real} && !(x isa AbstractVector{Bool}) && length(x) == N

# A field of the model as every protocol holds it: one value per point as a static vector;
# anything else (a flag, a scalar) as it is.
_static(x, ::Val{N}) where {N} = _perpoint(x, N) ? SVector{N,Float64}(x) : x

# The scenarios, by fit: one cache for each, shared by the scenarios that differ only in the
# truth (and the kind of truth, so each group's truths have one type). The weights checked
# against the free parameters of all of them.
function _scenariogroups(m, ss, snr, σ, averages, weights, cov)
    # a scenario's fit: its roles (free, their bounds, the fixed values), kind of truth, weights
    fitof(s) = (map(_fitkey, s.roles), typeof(_crlb_truth(m, s.truth)), s.weights)
    fits = Any[]
    members = Vector{Int}[]
    for (i, s) in enumerate(ss)
        k = fitof(s)
        g = findfirst(isequal(k), fits)
        if g === nothing
            push!(fits, k)
            push!(members, [i])
        else
            push!(members[g], i)
        end
    end

    free = unique(n for s in ss for (n, r) in pairs(s.roles) if r isa Free)
    for n in keys(weights)
        n in free || throw(ArgumentError("`weights`: `$n` is not a free parameter of the " *
                                         "scenarios' fits ($(join(free, ", ")))"))
        weights[n] >= 0 || throw(ArgumentError("`weights`: `$n` must be ≥ 0"))
    end
    allzero = all(n -> get(weights, n, 1.0) == 0, free)
    allzero && throw(ArgumentError("`weights`: every free parameter's weight is 0, so every " *
                                   "protocol scores 0; nothing to optimize"))
    return Tuple(_group(m, ss, idx, snr, σ, averages, weights, cov) for idx in members)
end

# A scenario whose true value of a free parameter lies on one of the fit's bounds: refused, a
# cautious rule. With nothing fixed wrong its noise-free fit is the truth, held on the bound in
# every protocol (each scored Inf, `_scenariovalues!`); with something fixed wrong the fit can
# move inside under some protocols, and the search would then choose among protocols by that
# bias.
function _check_inside(c::CRLBCache{F}, t, s) where {F}
    θt = _freevalues(c, t)
    for (j, n) in enumerate(F)
        onbound = _near(θt[j], c.lower[j]) || _near(θt[j], c.upper[j])
        onbound && throw(ArgumentError("ProtocolDesign: scenario $s's true $n ($(θt[j])) is on " *
            "a bound of its fit, where its noise-free fit is held (scored Inf) unless something " *
            "fixed wrong moves it inside; refused, so that the search does not choose by that " *
            "bias. Give the fit a bound past the truth"))
    end
    return nothing
end

# What makes two scenarios' fits the same, for the cache: which parameters are free, their
# bounds, and the fixed values (starts aside: the kernel starts at the truth).
_fitkey(r::Free) = (:free, r.lower, r.upper)
_fitkey(r::Fixed) = (:fixed, r.value)

# One group: the cache of the first scenario's fit, and every member's truth, noise and weights.
function _group(m, ss, idx, snr, σ, averages, weights, cov)
    # The Rician fits' crlb sets its noise and weights from each truth's signal, which here would
    # change with every protocol tried: not yet in the design's allocation-free kernel.
    any(i -> ss[i].likelihood === :rician, idx) && throw(ArgumentError("a protocol design for " *
        "fits with likelihood = :rician: not yet (crlb and montecarlo of such fits are)"))
    return _groupof(_CRLBCache(m, ss[idx[1]], cov), m, ss, idx, snr, σ, averages, weights)
end

# A separate function so that F and P are known here (a function barrier).
function _groupof(c::CRLBCache{F,P}, m, ss, idx, snr, σ, averages, weights) where {F,P}
    truths = [_crlb_truth(m, ss[i].truth) for i in idx]

    # Each scenario's noise in the kernel's form: one variance (a number), or one per point (a
    # vector: σ per point, or averages that differ), so that the group's vector has one
    # concrete element type, a number each or a vector each.
    s2 = [_kernelnoise(noisecovariance(m, ss[i].truth; snr, σ, averages), P) for i in idx]
    if all(x -> x isa Real, s2)
        σ2 = Float64[x for x in s2]
    else
        σ2 = [x isa Real ? fill(Float64(x), length(c.y)) : Vector{Float64}(x) for x in s2]
    end

    w = SVector{P,Float64}(map(n -> Float64(get(weights, n, 1.0)), F))
    for t in truths, j in 1:P
        w[j] > 0 && _freevalues(c, t)[j] == 0 && throw(ArgumentError("`$(F[j])` is 0 in a " *
            "scenario's truth: its relative error is not defined; give it weight 0"))
    end
    for (i, t) in zip(idx, truths)
        _check_inside(c, t, i)
    end
    return _Group(c, truths, σ2, w, collect(idx))
end

# --- Evaluation ----------------------------------------------------------------------------------

# The protocol for the values x: the model's fields, the varied ones from x, as static vectors.
# `merge` replaces the varied fields and keeps the order, so the fields go back to the model's
# positional constructor (`W(...)`, e.g. QMTSIR(TI, TD, magnitude)) in order.
@inline function _protocol(d::ProtocolDesign{N,V,W}, x::AbstractVector) where {N,V,W}
    segment(j) = _segment(x, d.offsets[j], d.shared[j], Val(N))
    varied = NamedTuple{V}(ntuple(segment, Val(length(V))))
    return W(values(merge(d.fields, varied))...)
end

# A varied field's values in x: its N values from offset `off`, or a shared field's one value
# for every point.
@inline _segment(x, off, shared, ::Val{N}) where {N} =
    SVector{N,Float64}(ntuple(i -> @inbounds(x[shared ? off + 1 : off + i]), Val(N)))

"""
    (d::ProtocolDesign)(x) -> Float64
    (d::ProtocolDesign)(m::MRIModel) -> Float64

The objective at the acquisition values `x` (the varied fields one after the other, as
`acquisition` lists them) or at a protocol `m` (a model of the same kind, with as many points).
`Inf` where a constraint is broken, the data cannot determine the parameters, or a scenario's
noise-free fit leaves a free parameter on a bound. `x` is not checked against the bounds (the
search keeps it within them).
"""
function (d::ProtocolDesign)(x::AbstractVector{<:Real})
    # `_protocol` reads x without bounds checks (the search's x always has this length, from 1)
    length(x) == length(d.lower) || throw(DimensionMismatch("x has $(length(x)) values; the " *
        "design varies $(length(d.lower)) (the fields of `acquisition`, one after the other)"))
    Base.require_one_based_indexing(x)
    return _objective(d, _protocol(d, x))
end
(d::ProtocolDesign)(m::MRIModel) = _objective(d, _checked(d, m))

# A protocol given as a model: the design's kind, with as many points, in Float64.
function _checked(d::ProtocolDesign{N,V,W}, m) where {N,V,W}
    same = m isa W && nobs(m) == N
    same || throw(ArgumentError("give a $(nameof(W)) with $N points"))
    return _with_precision(m, Float64)
end

# The objective from the rank: `Inf` where a constraint is broken.
_objective(d::ProtocolDesign, p) = _objective(_rank(d, p))
_objective(r::Tuple) = r[1] > 0 ? Inf : r[2]

# (how much the constraints are broken, the objective): the order the search compares points
# in, feasibility first (Deb, Comput Methods Appl Mech Eng 2000;186:311). Tuples compare
# element by element, so `isless` on them is exactly that rule.
_rank(d::ProtocolDesign, x::AbstractVector{<:Real}) = _rank(d, _protocol(d, x))
function _rank(d::ProtocolDesign, p::MRIModel)
    v = _violation(d.constraints, p) + _acquisitionviolation(p)
    v > 0 && return (v, Inf)
    T = Float64(d.scantime(p))
    τ = d.budget === nothing ? 1.0 : T / d.budget        # the variance's share of the budget
    _scenariovalues!(d.values, d.groups, p, τ)

    # one scenario that cannot be scored disqualifies the protocol, whatever the aggregate (a
    # median would pass over it)
    any(isinf, d.values) && return (0.0, Inf)
    a = Float64(d.aggregate(d.values))
    return (0.0, d.budget === nothing ? a * T : a)
end

# How much the constraints are broken: the sum of the negative parts of their values.
_violation(::Nothing, p) = 0.0
_violation(g, p) = _negpart(g(p))
_negpart(g::Real) = max(0.0, -Float64(g))
_negpart(g) = sum(_negpart, g; init = 0.0)

# ... and how far the protocol is from one its model can play, by a rule between its fields that
# the bounds cannot express: 0 for most models; the interleaved pulsed-MT models' TR ≥ tm + ts
# (pulsedmt.jl). `_protocol` builds each candidate with the model's positional constructor, which
# skips its keyword constructor's checks, so a model whose keyword constructor checks such a rule
# adds a method; without one the search can return a protocol the model refuses.
_acquisitionviolation(::MRIModel) = 0.0

# Each scenario's Σⱼ Wⱼ(bⱼ² + τσⱼ²)/θⱼ², group by group. The groups are a tuple of different
# types (different fits), so they are taken one at a time by recursion (`first`, `Base.tail`),
# which the compiler unrolls: each group's loop is compiled for its own types.
@inline _scenariovalues!(v, ::Tuple{}, p, τ) = nothing
@inline function _scenariovalues!(v, groups::Tuple, p, τ)
    g = first(groups)
    # a parameter of weight 0 adds nothing, even where its truth is 0 (0/0 otherwise)
    term(w, b, s, θ) = iszero(w) ? 0.0 : w * (b^2 + τ * s) / θ^2
    @inbounds for i in eachindex(g.truths)
        k = _crlb!(g.cache, p, g.truths[i], g.σ2[i])
        e = sum(map(term, g.weights, k.bias, diag(k.cov), k.truth))

        # Inf where the data cannot determine the parameters, and where the noise-free fit leaves
        # one on a bound: held there with SD 0, it would score better than the noisy fits do
        # (they leave the bound, and the others' SDs grow)
        v[g.index[i]] = isfinite(e) && !any(k.pinned) ? e : Inf
    end
    _scenariovalues!(v, Base.tail(groups), p, τ)
end

# --- For the search (search.jl), with `_rank` above ----------------------------------------------

# A copy with buffers of its own (the caches and the values), for another task.
function Base.copy(d::ProtocolDesign{N,V,W,M,X,O,H,G,S,C,A}) where {N,V,W,M,X,O,H,G,S,C,A}
    groups = map(g -> _Group(_copy(g.cache), g.truths, g.σ2, g.weights, g.index), d.groups)
    return ProtocolDesign{N,V,W,M,X,O,H,G,S,C,A}(d.model, d.fields, d.lower, d.upper, d.offsets,
        d.shared, groups, d.scenarios, zeros(length(d.values)), d.scantime, d.constraints,
        d.aggregate, d.budget, d.cov)
end

# A cache with buffers of its own; what is only read (the weights too) the copies share.
_copy(c::CRLBCache{F,P,T,M,MT,X,B1,B2,W}) where {F,P,T,M,MT,X,B1,B2,W} =
    CRLBCache{F,P,T,M,MT,X,B1,B2,W}(c.model, c.mT, c.lower, c.upper, c.fixed, c.opts, c.biased,
                                    similar(c.y), similar(c.fitbuf), similar(c.jbuf),
                                    similar(c.hbuf), c.w, c.rician)

# The protocol given, as the search's values x (a shared field: its first value), within the
# bounds: start 1's population includes it when asked (`includeprotocol`).
function _start(d::ProtocolDesign{N,V}) where {N,V}
    function fieldvalues(j, f)
        v = getfield(d.model, f)
        return d.shared[j] ? [Float64(v[1])] : Float64.(collect(v))
    end
    x = reduce(vcat, (fieldvalues(j, f) for (j, f) in enumerate(V)))
    return clamp.(x, d.lower, d.upper)
end

# The points, for the rearrangement step: their number N and the offsets of the fields with one
# value per point (point i of a field at x[off + i]); a shared field is no point's own.
function _points(d::ProtocolDesign{N}) where {N}
    return N, [d.offsets[k] for k in eachindex(d.offsets) if !d.shared[k]]
end

# The result's protocol at x, with plain vectors and its points in order of the first varied
# field (the CRLB does not depend on their order).
function _sortedprotocol(d::ProtocolDesign{N,V,W}, x) where {N,V,W}
    p = _protocol(d, x)
    o = sortperm(collect(getfield(p, V[1])))
    sorted(v) = _perpoint(v, N) ? Vector{Float64}(v[o]) : v
    return W(map(sorted, _fields(p))...)
end

# The result rounded to the ms by default.
_defaultround(::ProtocolDesign) = 0.001

# --- Display -------------------------------------------------------------------------------------

# At the REPL: the model, its points, each varied field's bounds, and the number of scenarios.
function Base.show(io::IO, d::ProtocolDesign{N,V}) where {N,V}
    function bounds(j, f)
        lo, hi = d.lower[d.offsets[j] + 1], d.upper[d.offsets[j] + 1]
        return "$f ∈ [$lo, $hi]" * (d.shared[j] ? " (shared)" : "")
    end
    n = length(d.scenarios)
    print(io, "ProtocolDesign(", nameof(typeof(d.model)), ", ", N, " points: ",
          join((bounds(j, f) for (j, f) in enumerate(V)), ", "), "; ", n,
          " scenario", n == 1 ? "" : "s", ")")
end
