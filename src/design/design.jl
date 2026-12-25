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
# One group per fit, kind of truth and kind of data, so the vectors below have concrete element
# types.
struct _Group{C<:CRLBCache,TT,P,S,D,Q,R}
    cache::C                       # the fit these scenarios share
    truths::Vector{TT}             # their truths, in the kernel's form (`_crlb_truth`)
    σ2::Vector{S}                  # their noise variances: a number each (one σ for every
                                   # observation), or a vector each (σ per observation, averages)
    weights::SVector{P,Float64}    # each free parameter's weight, in the cache's order
    index::Vector{Int}             # their places among the design's scenarios
    data::D                        # nothing (the fitted model's own data), or each one's
                                   # `_DataSource` (`simulate_with`)
    derived::Q                     # nothing, or the derived quantities weighted (`_Derived`)
    profile::R                     # nothing, or the profile condition (`_Profile`, profile.jl)
end

# Where a scenario's data come from when not from the fitted model (`simulate_with = m2 => θ2`):
# m2's fields as every protocol holds them, its truth as given (for the noise) and in the
# kernel's form. W, m2's type without its parameters; S, the fields it shares by name with the
# fitted model, each protocol's (`_datamodel`).
struct _DataSource{W,S,X,T,G}
    fields::X
    truth::T
    given::G
end

# The derived quantities weighted (`weights = (AK = 1,)`), G their names, and the number of
# draws they are scored by.
struct _Derived{G,N}
    weights::NamedTuple{G,NTuple{N,Float64}}
    draws::Int
end

"""
    ProtocolDesign(m, scenarios; snr or σ, averages, acquisition, scantime, constraints, shared,
                   weights, draws, simulate_with, budget, aggregate, cov, profile, noise)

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
- `weights`: by name, per free parameter (default 1 each, as Eq. 5), `weights = (PSR = 1, R1f = 1,
  Sf = 0, M0f = 0)`, or per derived quantity of the model ([`derived`](@ref): DTI's FA, DKI's AK),
  `weights = (AK = 1,)`. A weight of 0 leaves a parameter in the fit (estimated, its uncertainty
  still widening the others' through their correlation) and out of the score: weight what you will
  map. In a lesion with kmf free (5 points, `profile = 0.5`, the protocol chosen by
  `montecarlo(r)`), PSR alone gave PSR a relative RMSE of 44% and kmf 108%; every parameter at 1
  gave 50% and 68%, and R1f, Sf and M0f 1.7–2.8× smaller, at the same scan time. A derived
  quantity's bias and SD come from `draws` draws of the parameters centred on the noise-free fit
  plus its second-order noise bias, at each protocol, as `crlb(...; secondorder = true, draws)`:
  the delta method can rank protocols wrongly (it picked a DKI protocol with 14% more error in AK
  than the draws' choice, which Monte Carlo confirmed best; docs/decisions.md). With a derived
  quantity named, the free parameters not named weigh 0. Slower: per scenario and protocol about
  0.1 ms for QMTSIR's MPF, 2 ms for DTI's FA and 6 ms for DKI's AK with a tissue's data (two thirds
  of it the draws), against microseconds for the parameters alone.
- `draws`: with derived quantities in `weights`, how many draws (default 2000, as validated:
  500 ranked the DKI protocols less as Monte Carlo did, docs/decisions.md).
- `simulate_with`: data from another model, as for `crlb`: `m2 => θ2`, for every scenario, or
  a vector with one for each (`nothing` for a scenario whose data are the fitted model's own).
  `m2`'s fields named as the protocol's (DKI's `b` and `g`) are each protocol's; the others
  stay. A tissue's own signal rather than DKI's expansion, whose signal past its minimum rises
  with b, so a design sees DKI's bias at high b: `simulate_with = Tissue(b = m.b, g = m.g) =>
  (S0 = 1000.0,)` (a model of your own, `@mrimodel`). The sandwich only (`cov`). A name the
  two models share means the same in both, in the same units (a flag too); `m2` is rebuilt for
  each protocol by its positional constructor, its fields in order (the per-point ones as
  static vectors), so what it computes from the protocol is computed in its signal or in that
  constructor.
- `budget`: `nothing` (default, × T: precision per unit time, Eq. 5), or a scan time B (s):
  for parameters alone, Σⱼ Wⱼ(bⱼ² + σⱼ²·T/B)/θⱼ²; with derived quantities weighted, the noise
  variance times T/B before the second-order bias and the draws, so that averaging shrinks the
  noise's bias too (the noise-free fit's stays).
- `aggregate`: how the scenarios are combined, a function of the vector of their values:
  `maximum` (default, minimax), `mean`, `v -> quantile(v, 0.9)`, ...
- `cov`: `:sandwich` (default) or `:biased` (Eq. 3), as for `crlb`; with a derived quantity in
  `weights`, the sandwich only (its score has the second-order bias).
- `profile`: `nothing` (default), or a fraction, 0.5 as measured: a protocol also breaks a
  constraint where, in a scenario, the fit's cost 3 of crlb's SDs from its minimum, along a
  weighted free parameter (the noise-free data, the other parameters refitted), rises less
  than that fraction of crlb's quadratic. There another tissue fits nearly as well, the noisy
  fits fall into its valley and spread many times wider than crlb says, and a search on crlb
  alone finds just such protocols: for SIR's PSR in a lesion with kmf free, crlb's optima
  scored 117–435 by Monte Carlo (relative MSE × T) against 0.7 by crlb. With `profile = 0.5`
  the starts' protocols scored 3.1–26: the check at 3 SDs does not see a valley that stays
  flat farther out, so choose among `r.startprotocols` by fits with `montecarlo(r; noise)`
  ([`montecarlo`](@ref); 3.1–4.9 there, below the published schemes' 7.2–7.3). The profile's
  fits start at the noise-free fit and from each value of a free parameter the scenario starts
  from `BestOf`: give one for the parameter the valley runs along (`kmf = Free(start =
  BestOf([2, 5, 12, 30, 80]))`), or the check can miss the valley. A side past a bound is
  checked at the bound. One parameter per scenario can use `BestOf`. A grid given as a function
  follows each trial protocol, which fails if every value lies outside the bounds. The check
  applies only to weighted free parameters. Slower: for SIR in a lesion with PSR weighted,
  183 µs an evaluation against 1 µs.
- `noise`: the images' noise where protocols are scored by fits (`design`'s default `by =
  :auto`, and [`montecarlo`](@ref) of a design): `:gaussian` (default, the noise crlb assumes)
  or `:rician` (magnitude images: the noise floor's bias is then part of each fit's error). crlb
  itself always assumes Gaussian noise.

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
    profile::Union{Nothing,Float64}  # the fraction of crlb's quadratic to keep, or nothing
    shortfalls::Vector{Float64}    # each scenario's shortfall from it at the last evaluation
    noise::Symbol                  # the images' noise where protocols are scored by fits
    given::NamedTuple              # the keywords as given, to make the same design with the
                                   # profile condition (`_withprofile`); not read in the search
end

# The keywords checked; the protocol space (the varied fields, their bounds, where each sits in
# x); the scenarios grouped by fit; then the objective, evaluated once at the protocol given.
function ProtocolDesign(m::MRIModel, scenarios; snr = nothing, σ = nothing,
                        averages = nothing, acquisition = nothing, scantime = nothing,
                        constraints = nothing, shared = (), weights = (;), draws = nothing,
                        simulate_with = nothing, budget = nothing, aggregate = maximum,
                        cov::Symbol = :sandwich, profile = nothing, noise = :gaussian)
    given = (; snr, σ, averages, acquisition, scantime, constraints, shared, weights, draws,
             simulate_with, budget, aggregate, cov, noise)
    acquisition, weights, ss = _checkeddesign(m, scenarios; snr, σ, acquisition, scantime,
                                              weights, budget, cov, profile)
    noise = _checked_kind(noise)
    data = _designdata(m, ss, simulate_with, cov)

    N = nobs(m)
    V, sh, offsets, lower, upper = _protocolspace(m, acquisition, shared)
    fields = NamedTuple{fieldnames(typeof(m))}(map(x -> _static(x, Val(N)), _fields(m)))
    groups = _scenariogroups(m, ss, snr, σ, averages, weights, cov, data, draws, profile)

    W = Base.typename(typeof(m)).wrapper
    d = ProtocolDesign{N,V,W,typeof(m),typeof(fields),typeof(offsets),typeof(sh),typeof(groups),
                       typeof(scantime),typeof(constraints),typeof(aggregate)}(
        m, fields, lower, upper, offsets, sh, groups, ss, zeros(length(ss)), scantime,
        constraints, aggregate, budget === nothing ? nothing : Float64(budget), cov,
        profile === nothing ? nothing : Float64(profile), zeros(length(ss)), noise, given)
    d(m)                   # once, so a mistake in scantime or constraints shows here
    return d
end

# The same design with the profile condition at `fraction`: made again from the keywords given,
# since the condition changes how the scenarios are grouped.
_withprofile(d::ProtocolDesign, fraction) =
    ProtocolDesign(d.model, d.scenarios; d.given..., profile = fraction)

# Whether the profile condition can be added: none yet, and no derived quantity weighted (its
# profile would need a fit that holds the quantity, `_scenariogroups`).
_canprofile(d::ProtocolDesign) = d.profile === nothing && all(g -> g.derived === nothing, d.groups)

# The keywords checked, in the order a user meets them: `acquisition` and `weights` by name, the
# scenarios as a vector, each for the protocol's model.
function _checkeddesign(m, scenarios; snr, σ, acquisition, scantime, weights, budget, cov,
                        profile)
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
    fraction = profile === nothing || (profile isa Real && 0 < profile <= 1)
    fraction || throw(ArgumentError("`profile`: the fraction of crlb's quadratic the fit's " *
        "cost must reach 3 SDs from its minimum, in (0, 1] (e.g. `profile = 0.5`), or " *
        "nothing; got $(repr(profile))"))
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
# anything else (a flag, a scalar, the directions) as it is, its numbers in Float64.
_static(x, ::Val{N}) where {N} = _perpoint(x, N) ? SVector{N,Float64}(x) : _to_precision(x, Float64)

# Each scenario's data: `nothing` (the fitted model's own), or where they come from
# (`_DataSource`), from `simulate_with`: one `m2 => θ2` for every scenario, or a vector with one
# for each.
function _designdata(m, ss, simulate_with, cov)
    simulate_with === nothing && return Any[nothing for _ in ss]
    each = simulate_with isa AbstractVector ? simulate_with : fill(simulate_with, length(ss))
    length(each) == length(ss) || throw(ArgumentError("`simulate_with`: one `model => truth` " *
        "for every scenario, or a vector with one for each of the $(length(ss)) (`nothing` for " *
        "a scenario whose data are the fitted model's own); got $(length(each))"))
    fromanother = any(x -> x !== nothing, each)
    fromanother && cov === :biased && throw(ArgumentError("`simulate_with`: the sandwich only " *
        "(cov = :sandwich): Eq. 3 needs the true model's derivatives with respect to the " *
        "fitted model's parameters"))
    return Any[x === nothing ? nothing : _DataSource(m, _datasource(m, s.truth, x)...)
               for (s, x) in zip(ss, each)]
end

# A data source from the data's model dm and its values dθ (checked by `_datasource`: a model
# with as many observations, its values as numbers).
function _DataSource(m::MRIModel, dm::MRIModel, dθ::NamedTuple)
    N = nobs(m)
    W = Base.typename(typeof(dm)).wrapper
    S = Tuple(f for f in fieldnames(typeof(dm)) if f in fieldnames(typeof(m)))
    dmT = _with_precision(dm, Float64)
    fields = NamedTuple{fieldnames(typeof(dmT))}(map(x -> _static(x, Val(N)), _fields(dmT)))
    t = _crlb_truth(dm, dθ)
    return _DataSource{W,S,typeof(fields),typeof(t),typeof(dθ)}(fields, t, dθ)
end

# The data's model under protocol p: its fields, those it shares with the fitted model by name
# (DKI's b and g) p's, rebuilt with its positional constructor as `_protocol` rebuilds p.
@inline function _datamodel(ds::_DataSource{W,S}, p) where {W,S}
    own = NamedTuple{S}(ntuple(i -> getfield(p, S[i]), Val(length(S))))
    dm = W(values(merge(ds.fields, own))...)
    nobs(dm) == nobs(p) || throw(DimensionMismatch("`simulate_with` under this protocol " *
        "has $(nobs(dm)) observations, the fit $(nobs(p))"))
    return dm
end

# The scenarios, by fit: one cache for each, shared by the scenarios that differ only in the
# truth (and the kind of truth and of data, so each group's vectors have one type). The weights
# checked against the free parameters of all of them and the model's derived quantities.
function _scenariogroups(m, ss, snr, σ, averages, weights, cov, data, draws, profile)
    # a scenario's fit: its roles (free, their bounds, the fixed values), kind of truth, weights,
    # kind of data and, with the profile condition, the type of each start computed from the
    # acquisition: the profile calls those at every protocol, and a group mixing them with
    # lists of starts would hold its grids as an abstract type and allocate at each evaluation
    gridtype(r) = r isa Free && r.start isa Function ? typeof(r.start) : nothing
    fitof(i) = (map(_fitkey, ss[i].roles), typeof(_crlb_truth(m, ss[i].truth)), ss[i].weights,
                typeof(data[i]), profile === nothing ? nothing : map(gridtype, ss[i].roles))
    fits = Any[]
    members = Vector{Int}[]
    for i in eachindex(ss)
        k = fitof(i)
        g = findfirst(isequal(k), fits)
        if g === nothing
            push!(fits, k)
            push!(members, [i])
        else
            push!(members[g], i)
        end
    end

    # The names: free parameters, then the model's derived quantities (parameters first)
    free = unique(n for s in ss for (n, r) in pairs(s.roles) if r isa Free)
    quantities = _derivednames(m, first(ss))
    orderived = isempty(quantities) ? "" :
                " or a derived quantity of $(nameof(typeof(m))) ($(join(quantities, ", ")))"
    for n in keys(weights)
        known = n in free || n in quantities
        known || throw(ArgumentError("`weights`: `$n` is not a free parameter of the " *
            "scenarios' fits ($(join(free, ", ")))" * orderived))
        weights[n] >= 0 || throw(ArgumentError("`weights`: `$n` must be ≥ 0"))
    end

    # With a derived quantity named, the free parameters not named weigh 0 (1 otherwise: Eq. 5)
    G = Tuple(n for n in keys(weights) if !(n in free))
    isempty(G) && draws !== nothing && throw(ArgumentError("`draws`: how many draws the " *
        "derived quantities in `weights` are scored by; `weights` names none"))
    isempty(G) || profile === nothing || throw(ArgumentError("`profile`: for the free " *
        "parameters weighted; `weights` names a derived quantity ($(join(G, ", "))), whose " *
        "profile needs a fit that holds it"))
    if isempty(G)
        derived, unnamed = nothing, 1.0
    else
        derived = (NamedTuple{G}(map(n -> Float64(weights[n]), G)), _designdraws(draws))
        unnamed = 0.0
    end
    allzero = all(n -> get(weights, n, unnamed) == 0, free) && all(n -> weights[n] == 0, G)
    allzero && throw(ArgumentError("`weights`: every weight is 0, so every protocol scores 0; " *
                                   "nothing to optimize"))
    return Tuple(_group(m, ss, idx, snr, σ, averages, weights, unnamed, cov, data, derived,
                        profile) for idx in members)
end

# The model's derived quantities' names, at a scenario's truth (none: an empty tuple).
function _derivednames(m, s)
    q = derived(_with_precision(m, Float64), map(float, resolve(m, s.truth)))
    return q === nothing ? () : keys(q)
end

# The number of draws for the derived quantities: 2000 by default (their SDs to about 1.6%; the
# same draws at every protocol, so a design compares protocols more finely than that).
_designdraws(::Nothing) = 2000
_designdraws(n) = _checkdraws(n, false)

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

# One group: the cache of the first scenario's fit, and every member's truth, noise, weights and
# data, and the profile condition. `unnamed`: the weight of a free parameter `weights` does not
# name.
function _group(m, ss, idx, snr, σ, averages, weights, unnamed, cov, data, derived, profile)
    # The Rician fits' crlb sets its noise and weights from each truth's signal, which here would
    # change with every protocol tried: not yet in the design's allocation-free kernel.
    any(i -> ss[i].likelihood === :rician, idx) && throw(ArgumentError("a protocol design for " *
        "fits with likelihood = :rician: not yet (crlb and montecarlo of such fits are)"))
    return _groupof(_CRLBCache(m, ss[idx[1]], cov), m, ss, idx, snr, σ, averages, weights,
                    unnamed, data, derived, profile)
end

# A separate function so that F and P are known here (a function barrier).
function _groupof(c::CRLBCache{F,P}, m, ss, idx, snr, σ, averages, weights, unnamed, data,
                  derived, profile) where {F,P}
    # A derived quantity's score has the second-order bias, which needs the sandwich (as crlb's)
    derived !== nothing && c.biased && throw(ArgumentError("`weights` names a derived " *
        "quantity, scored with the second-order bias: it needs cov = :sandwich (the default)"))
    truths = [_crlb_truth(m, ss[i].truth) for i in idx]

    # Each scenario's noise in the kernel's form: one variance (a number), or one per point (a
    # vector: σ per point, or averages that differ), so that the group's vector has one
    # concrete element type, a number each or a vector each. With data from another model, `snr`
    # is relative to its scale parameter, as for crlb.
    s2 = [_kernelnoise(_designnoise(m, ss[i], data[i]; snr, σ, averages), P) for i in idx]
    if all(x -> x isa Real, s2)
        σ2 = Float64[x for x in s2]
    else
        σ2 = [x isa Real ? fill(Float64(x), length(c.y)) : Vector{Float64}(x) for x in s2]
    end

    w = SVector{P,Float64}(map(n -> Float64(get(weights, n, unnamed)), F))
    for t in truths, j in 1:P
        w[j] > 0 && _freevalues(c, t)[j] == 0 && throw(ArgumentError("`$(F[j])` is 0 in a " *
            "scenario's truth: its relative error is not defined; give it weight 0"))
    end
    for (i, t) in zip(idx, truths)
        _check_inside(c, t, i)
    end

    # The data: the fitted model's own for every member (nothing), or each one's source (one type
    # in a group) and the derived quantities weighted
    ds = all(i -> data[i] === nothing, idx) ? nothing : [data[i] for i in idx]
    dq = derived === nothing ? nothing : _derivedweights(c.mT, truths, derived...)
    pr = profile === nothing ? nothing : _Profile(c, ss, idx, w, profile)
    return _Group(c, truths, σ2, w, collect(idx), ds, dq, pr)
end

# A scenario's noise covariance: at its truth, or at its data's (another model's, at the
# template's acquisition: `snr` relative to that model's scale parameter).
_designnoise(m, s, ::Nothing; snr, σ, averages) = noisecovariance(m, s.truth; snr, σ, averages)
_designnoise(m, s, ds::_DataSource; snr, σ, averages) =
    noisecovariance(_datamodel(ds, m), ds.given; snr, σ, averages)

# The derived quantities' weights, each checked at every truth: one weighted must not be 0 there
# (its relative error undefined). At the template's protocol: a quantity's true value can depend
# on the protocol (Sm, on the inversion pulse), so each protocol's score takes its own.
function _derivedweights(m, truths, w, draws)
    for t in truths
        q = derived(m, map(float, _resolve_ties(t)))
        for n in keys(w)
            w[n] > 0 && q[n] == 0 && throw(ArgumentError("`$n` is 0 in a scenario's truth: " *
                "its relative error is not defined; give it weight 0"))
        end
    end
    return _Derived(w, draws)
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
noise-free fit leaves a free parameter on a bound (and with a derived quantity weighted, where it
is not finite at more than 1% of the draws). `x` is not checked against the bounds (the search
keeps it within them).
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
#
# With the profile condition (`profile`), its shortfall is a constraint broken too, after the
# others: a protocol that breaks theirs falls short of it by all of it, so the search keeps to
# their side first. Without it, every shortfall is 0.
function _rank(d::ProtocolDesign, p::MRIModel)
    v = _constraintviolation(d, p)
    v > 0 && return (v + sum(g -> _worst(g.profile) * length(g.truths), d.groups), Inf)
    T = Float64(d.scantime(p))
    τ = d.budget === nothing ? 1.0 : T / d.budget        # the variance's share of the budget
    _scenariovalues!(d.values, d.shortfalls, d.groups, p, τ)
    u = sum(d.shortfalls)
    u > 0 && return (u, Inf)

    # one scenario that cannot be scored disqualifies the protocol, whatever the aggregate (a
    # median would pass over it)
    any(isinf, d.values) && return (0.0, Inf)
    a = Float64(d.aggregate(d.values))
    return (0.0, d.budget === nothing ? a * T : a)
end

# How much protocol p breaks the design's constraints: the user's, the acquisition's own (a
# sequence the model can play) and those of the data's models (`simulate_with`).
function _constraintviolation(d::ProtocolDesign, p)
    v = _violation(d.constraints, p) + _acquisitionviolation(p)
    return v + sum(map(g -> _dataviolation(g.data, p), d.groups))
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

# The data's model's own timing rules under protocol p (its MT pulse, which the fitted model may
# not have): 0 where it keeps them, as `_acquisitionviolation`.
_dataviolation(::Nothing, p) = 0.0
_dataviolation(data, p) = maximum(ds -> _acquisitionviolation(_datamodel(ds, p)), data)

# Each scenario's Σⱼ Wⱼ(bⱼ² + τσⱼ²)/θⱼ², group by group. The groups are a tuple of different
# types (different fits), so they are taken one at a time by recursion (`first`, `Base.tail`),
# which the compiler unrolls: each group's loop is compiled for its own types.
@inline _scenariovalues!(v, u, ::Tuple{}, p, τ) = nothing
@inline function _scenariovalues!(v, u, groups::Tuple, p, τ)
    _groupvalues!(v, u, first(groups), p, τ)
    _scenariovalues!(v, u, Base.tail(groups), p, τ)
end

# The free parameters' terms, from the kernel alone (no derived quantity weighted): allocation-free.
# (C's bound, the struct's own, is needed: without it this method and the next are ambiguous.)
@inline function _groupvalues!(v, u, g::_Group{C,TT,P,S,D,Nothing}, p,
                               τ) where {C<:CRLBCache,TT,P,S,D}
    # a parameter of weight 0 adds nothing, even where its truth is 0 (0/0 otherwise)
    term(w, b, s, θ) = iszero(w) ? 0.0 : w * (b^2 + τ * s) / θ^2
    @inbounds for i in eachindex(g.truths)
        k = _kernelat(g, i, p, g.σ2[i])
        e = sum(map(term, g.weights, k.bias, diag(k.cov), k.truth))

        # Inf where the data cannot determine the parameters, and where the noise-free fit leaves
        # one on a bound: held there with SD 0, it would score better than the noisy fits do
        # (they leave the bound, and the others' SDs grow). Then the profile condition, if any.
        ok = isfinite(e) && !any(k.pinned)
        v[g.index[i]] = ok ? e : Inf
        u[g.index[i]] = _shortfall(g.profile, g, i, p, k, τ, ok)
    end
    return nothing
end

# With derived quantities weighted: each scenario's value by `_derivedvalue` (milliseconds); no
# profile condition (refused by `_scenariogroups`).
function _groupvalues!(v, u, g::_Group, p, τ)
    for i in eachindex(g.truths)
        v[g.index[i]] = _derivedvalue(g, i, p, τ)
    end
    return nothing
end

# The kernel for scenario i of a group under protocol p, with noise variance σ2: the data the
# fitted model's own, or another model's under p.
@inline _kernelat(g::_Group{C,TT,P,S,Nothing}, i, p, σ2) where {C<:CRLBCache,TT,P,S} =
    _crlb!(g.cache, p, g.truths[i], σ2)
@inline function _kernelat(g::_Group, i, p, σ2)
    ds = @inbounds g.data[i]
    return _crlb!(g.cache, p, g.truths[i], σ2, _datamodel(ds, p), ds.truth)
end

# Scenario i's value with derived quantities weighted: Σ W(b² + σ²)/q² over them and over the free
# parameters, with the noise's variance τσ² (`budget`: averaging to fill it). The kernel under p,
# then the parameters' second-order noise bias b2 (under p: the kernel left p's data in the
# cache), then the derived quantities at draws of the parameters from N(θ̂ + b2, C), as crlb's
# `draws` with `secondorder`: each one's bias the draws' mean less its true value, its SD the
# draws'. Inf as for the parameters alone (not determined, or on a bound), and where a quantity
# is not finite at more than 1% of the draws (NaN, `_drawn`).
function _derivedvalue(g::_Group{<:CRLBCache{F,P}}, i, p, τ) where {F,P}
    c, dq = g.cache, g.derived
    σ2 = τ * g.σ2[i]
    k = _kernelat(g, i, p, σ2)
    (all(isfinite, k.cov) && !any(k.pinned)) || return Inf
    Σk = Diagonal(σ2 isa Real ? fill(σ2, length(c.y)) : σ2)      # the image noise's covariance
    b2 = _noisebias(c, k, Σk, p)

    μ, Cq = _drawnquantities(dq, p, c, SVector{P,Float64}(k.fit + b2), k.cov)
    q = derived(p, map(float, _resolve_ties(g.truths[i])))
    wq = values(dq.weights)
    qt = map(Float64, values(NamedTuple{keys(dq.weights)}(q)))
    e = 0.0
    for j in eachindex(wq)
        iszero(wq[j]) || (e += wq[j] * ((μ[j] - qt[j])^2 + Cq[j, j]) / qt[j]^2)
    end

    # the free parameters named too, with the same noise bias
    bias = k.bias + b2
    for j in 1:P
        wθ = g.weights[j]
        iszero(wθ) || (e += wθ * (bias[j]^2 + k.cov[j, j]) / k.truth[j]^2)
    end
    return isfinite(e) ? e : Inf
end

# The derived quantities weighted, at draws of the parameters from N(θc, C) under protocol p
# (`_drawn`): their means and covariance. A separate function so that their names G are known
# here, and with them each draw's type.
function _drawnquantities(dq::_Derived{G}, p, c::CRLBCache{F}, θc, C) where {G,F}
    q(θ) = NamedTuple{G}(derived(p, _params(Val(F), θ, c.fixed)))
    return _drawn(q, θc, C, dq.draws)
end

# --- For the search (search.jl), with `_rank` above ----------------------------------------------

# A copy with buffers of its own (the caches and the values), for another task.
function Base.copy(d::ProtocolDesign{N,V,W,M,X,O,H,G,S,C,A}) where {N,V,W,M,X,O,H,G,S,C,A}
    copied(g) = _Group(_copy(g.cache), g.truths, g.σ2, g.weights, g.index, g.data, g.derived,
                       g.profile)
    groups = map(copied, d.groups)
    return ProtocolDesign{N,V,W,M,X,O,H,G,S,C,A}(d.model, d.fields, d.lower, d.upper, d.offsets,
        d.shared, groups, d.scenarios, zeros(length(d.values)), d.scantime, d.constraints,
        d.aggregate, d.budget, d.cov, d.profile, zeros(length(d.shortfalls)), d.noise, d.given)
end

# A cache with buffers of its own; what is only read (the weights too) the copies share.
_copy(c::CRLBCache{F,P,T,M,MT,X,B1,B2,W}) where {F,P,T,M,MT,X,B1,B2,W} =
    CRLBCache{F,P,T,M,MT,X,B1,B2,W}(c.model, c.mT, c.lower, c.upper, c.fixed, c.opts, c.biased,
                                    similar(c.y), similar(c.fitbuf), similar(c.jbuf),
                                    similar(c.hbuf), c.w, c.rician)

# The protocol given, as the search's values x: start 1's population includes it when asked
# (`includeprotocol`).
_start(d::ProtocolDesign) = _valuesof(d, d.model)

# A protocol p as the search's values x (a shared field: its first value), within the bounds.
function _valuesof(d::ProtocolDesign{N,V}, p) where {N,V}
    function fieldvalues(j, f)
        v = getfield(p, f)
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

# The result's protocol at x, with plain vectors: its points in order of the first varied field
# where they are interchangeable (the CRLB does not depend on their order), else in the search's
# order, where a point has something of its own: a gradient direction or a flag, a fit weight or
# a noise level, a data source's own fields, or a derived quantity that can depend on the order.
function _sortedprotocol(d::ProtocolDesign{N,V,W}, x) where {N,V,W}
    p = _protocol(d, x)
    ownpoints(g) = g.cache.w !== nothing || first(g.σ2) isa AbstractVector ||
                   g.data !== nothing || g.derived !== nothing
    pointwise(v) = v isa AbstractVector && length(v) == N && !_perpoint(v, N)   # not numbers
    inorder = any(ownpoints, d.groups) || any(pointwise, _fields(p))
    o = inorder ? (1:N) : sortperm(collect(getfield(p, V[1])))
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
          " scenario", n == 1 ? "" : "s", d.profile === nothing ? "" : "; profile $(d.profile)",
          d.noise === :gaussian ? "" : "; noise $(d.noise)", ")")
end
