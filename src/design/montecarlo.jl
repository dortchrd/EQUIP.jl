# =================================================================================================
# montecarlo of a design: its objective at a protocol measured by fits, and the choice among the
# search's protocols by it
#
#   montecarlo(d, p)   for each scenario of d: n noisy copies at its noise (σ; with a budget,
#                      σ·√(T/B)), fitted with its fit (`montecarlo`, errors/montecarlo.jl)
#                      Σⱼ Wⱼ RMSEⱼ²/θⱼ² over the names weighted, then d's aggregate (× T)
#   montecarlo(r)      each start's protocol scored so, on the same noise; the best scored again
#                      on new noise
#
# Why: d scores a protocol by crlb, fast enough to search with, but wrong where the noisy fits
# leave crlb's quadratic (a valley along a free parameter, a bound, low SNR); `montecarlo`'s
# verdict says where. Here the design's own objective is measured: the same scenarios, noise,
# weights, aggregate and scan time as crlb's, so the two compare number for number, and the
# protocols the search found can be chosen by what the fits do. `design` scores protocols by it
# where crlb fails (byfits.jl); here it is for any protocol, and for the starts of a search.
# =================================================================================================

"""
    montecarlo(d::ProtocolDesign, p; noise = d.noise, n = 10_000, rng, solver)
        -> (value, values, results)

The objective of design `d` at protocol `p` (a model, as for `d(p)`), measured by fits rather
than predicted by crlb. In each scenario, `n` noisy copies at the design's noise are fitted
with the scenario's fit, its starts included (`starts = :model` in the scenario: as `fit`
starts a real fit). Their relative MSE, (bias² + SD²)/truth², is weighted as `d` weights it
(free parameters, or derived quantities), combined by `d`'s aggregate and multiplied by the scan
time (with a budget, the noise scaled to it instead), as `d(p)` does with crlb's. Where crlb
holds, the two agree within the copies' noise.

- `noise`: `:gaussian` (what the design's crlb assumes) or `:rician` (magnitude images: the
  noise floor's bias is then part of the value); by default the design's (`ProtocolDesign`'s
  `noise`). With `averages`, each point's noise is σ/√NEX, as complex averaging gives.
- `n`, `rng`, `solver`: as for [`montecarlo`](@ref). One number is drawn from `rng`, from which
  each scenario's noise comes, so the same `rng` gives every protocol the same noise (a paired
  comparison).

Returns a named tuple: `value`, the objective; `values`, each scenario's value; `results`, each
scenario's [`MonteCarloResult`](@ref), crlb's verdict included (`results[2].verdict`). Where `p`
breaks a constraint, `value` is `Inf` and nothing is fitted (`results` is `nothing`).

    montecarlo(r::DesignResult; noise = r.design.noise, n = 10_000, rng, solver)
        -> (protocol, value, index, values, rescored)

The protocols a search found ([`design`](@ref): each start's, `r.startprotocols`), chosen by
Monte Carlo: each scored by `montecarlo(r.design, p)` on the same noise, and the best scored
again on new noise, so that its value is not the luck of the noise that chose it. `design`
does this by itself where crlb fails at its pick (its default `by = :auto`); this is for a
search run with `by = :crlb`.

Returns `protocol`, the one chosen; `value`, its value on the new noise; `index`, its place in
`r.startprotocols`; `values`, each one's value on the shared noise; `rescored`, the
`montecarlo(r.design, protocol)` of the new noise. The protocols are as the search left them,
not rounded: score a rounded one with `montecarlo(r.design, p)`. The cost is `n` fits per
scenario and protocol: for SIR, 10 000 fits took 4 s on 4 threads.

```julia
using Random                                                # Xoshiro
θ = nominal(QMTSIR, :SIR_lesion)
s = Scenario(QMTSIR, θ; kmf = Free(start = EQUIP.BestOf([2, 5, 12, 30, 80])), starts = :model)
m5 = QMTSIR(TI = collect(range(0.02, 2.0, 5)), TD = fill(1.0, 5), magnitude = false)
d = ProtocolDesign(m5, s; snr = 100, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                   scantime = m -> sum(m.TI .+ m.TD .+ 0.3), constraints = m -> m.TI .+ m.TD .- 0.5,
                   weights = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0), profile = 0.5)
r = design(d; by = :crlb, starts = 4, rng = Xoshiro(5))
c = montecarlo(r; rng = Xoshiro(1))
c.protocol, c.value           # the starts' protocol with the least error by fits, on new noise
c.values                      # each start's protocol, on the same noise
montecarlo(d, r.protocol).value                             # the search's own pick, by fits
c.rescored.results[1].verdict                               # does crlb hold for the one chosen?
```
"""
function montecarlo(d::ProtocolDesign, p::MRIModel; noise = d.noise, n::Integer = 10_000,
                    rng::AbstractRNG = Random.default_rng(), solver::LM = LM())
    return _montecarlo(d, p, d.scenarios; noise = _checked_kind(noise), n, rng, solver)
end

# The same with the scenarios' fits given (as d's, their starts moved: `_startsmoved`), each
# scored with its own in d's place.
function _montecarlo(d::ProtocolDesign, p::MRIModel, scenarios; noise, n, rng, solver = LM())
    K = length(d.scenarios)

    # A broken constraint scores Inf, as in the search, and nothing is fitted: such a protocol
    # may not even be playable.
    broken = _constraintviolation(d, p) > 0
    broken && return (; value = Inf, values = fill(Inf, K), results = nothing)
    T = Float64(d.scantime(p))
    τ = d.budget === nothing ? 1.0 : T / d.budget        # the variance's share of the budget
    seeds = rand(Xoshiro(rand(rng, UInt64)), UInt64, K)  # each scenario's noise, from one draw

    values = zeros(K)
    results = Vector{MonteCarloResult}(undef, K)
    for g in d.groups, (i, k) in enumerate(g.index)
        mc = montecarlo(p, scenarios[k]; σ = sqrt.(τ .* g.σ2[i]), noise, n, solver,
                        simulate_with = _simulatedwith(g.data, i, p), rng = Xoshiro(seeds[k]))
        values[k] = _weightedmse(_namedweights(g), mc)
        results[k] = mc
    end
    a = Float64(d.aggregate(values))
    return (; value = d.budget === nothing ? a * T : a, values, results)
end

# The protocols of a search's starts chosen by their objective by fits, the best rescored on new
# noise (the docstring above).
function montecarlo(r::DesignResult{<:Any,<:ProtocolDesign}; noise = r.design.noise,
                    n::Integer = 10_000, rng::AbstractRNG = Random.default_rng(),
                    solver::LM = LM())
    noise = _checked_kind(noise)
    shared, new = rand(rng, UInt64), rand(rng, UInt64)   # the candidates' noise, the rescoring's
    score(p) = montecarlo(r.design, p; noise, n, solver, rng = Xoshiro(shared)).value
    values = map(score, r.startprotocols)
    any(isfinite, values) || throw(ErrorException("montecarlo: none of the starts' protocols " *
        "meets the design's constraints, so there is none to choose"))
    index = argmin(values)
    protocol = r.startprotocols[index]
    rescored = montecarlo(r.design, protocol; noise, n, solver, rng = Xoshiro(new))
    return (; protocol, value = rescored.value, index, values, rescored)
end

# Scenario i's data under protocol p, as `montecarlo` takes them: nothing (the fitted model's
# own), or the data's model under p and its values (`simulate_with`).
_simulatedwith(::Nothing, i, p) = nothing
_simulatedwith(data, i, p) = _datamodel(data[i], p) => data[i].given

# A group's weights by name: its free parameters', in its fit's order, then those of the derived
# quantities it weights.
_namedweights(g::_Group{<:CRLBCache{F}}) where {F} =
    merge(NamedTuple{F}(Tuple(g.weights)), _derivedweightsof(g.derived))
_derivedweightsof(::Nothing) = (;)
_derivedweightsof(dq::_Derived) = dq.weights

# Σ W·RMSE²/truth² over the names weighted, the fits' relative MSE (crlb's (bias² + SD²)/θ²
# measured); a weight of 0 adds nothing, even where the truth is 0 (0/0 otherwise).
_weightedmse(w, mc) = sum(q -> iszero(w[q]) ? 0.0 : w[q] * mc.relrmse[q]^2, keys(w); init = 0.0)
