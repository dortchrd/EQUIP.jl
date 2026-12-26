# =================================================================================================
# montecarlo of a design: its objective at a protocol measured by fits
#
#   montecarlo(d, p)   for each scenario of d: n noisy copies at its noise (σ; with a budget,
#                      σ·√(T/B)), fitted with its fit (`montecarlo`, errors/montecarlo.jl)
#                      Σⱼ Wⱼ RMSEⱼ²/θⱼ² over the names weighted, then d's aggregate (× T)
#
# Why: d scores a protocol by crlb, fast enough to search with, but wrong where the noisy fits
# leave crlb's quadratic (a valley along a free parameter, a bound, low SNR); `montecarlo`'s
# verdict says where. Here the design's own objective is measured: the same scenarios, noise,
# weights, aggregate and scan time as crlb's, so the two compare number for number.
# =================================================================================================

"""
    montecarlo(d::ProtocolDesign, p; noise = d.noise, n = 10_000, rng, solver)
        -> (value, values, results)

The objective of design `d` at protocol `p` (a model, as for `d(p)`), measured by fits rather
than predicted by crlb. In each scenario, `n` noisy copies at the design's noise are fitted
with the scenario's fit, started as `fit` starts a real one. Their relative MSE,
(bias² + SD²)/truth², is weighted as `d` weights it (free parameters, or derived quantities),
combined by `d`'s aggregate and multiplied by the scan time (with a budget, the noise scaled to
it instead), as `d(p)` does with crlb's. Where crlb holds, the two agree within the copies'
noise.

- `noise`: `:gaussian` (what the design's crlb assumes) or `:rician` (magnitude images: the
  noise floor's bias is then part of the value); by default the design's (`ProtocolDesign`'s
  `noise`). With `averages`, each point's noise is σ/√NEX, as complex averaging gives.
- `n`, `rng`, `solver`: as for [`montecarlo`](@ref). One number is drawn from `rng`, from which
  each scenario's noise comes, so the same `rng` gives every protocol the same noise (a paired
  comparison).

Returns a named tuple: `value`, the objective; `values`, each scenario's value; `results`, each
scenario's [`MonteCarloResult`](@ref), crlb's verdict included (`results[2].verdict`). Where `p`
breaks a constraint, `value` is `Inf` and nothing is fitted (`results` is `nothing`).

```julia
using Random                  # Xoshiro
ss = scenarios(QMTSIR, (:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion); kmf = 12.5)
m = QMTSIR(; SIR_4POINT..., magnitude = false)
d = ProtocolDesign(m, ss; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                   scantime = m -> sum(m.TI .+ m.TD .+ 0.3))
mc = montecarlo(d, m; rng = Xoshiro(1))
mc.value, d(m)                # the objective by fits, and by crlb
mc.results[4].relrmse         # the lesion's errors by fits
mc.results[4].verdict         # does crlb hold there?
```
"""
function montecarlo(d::ProtocolDesign, p::MRIModel; noise = d.noise, n::Integer = 10_000,
                    rng::AbstractRNG = Random.default_rng(), solver::LM = LM())
    noise = _checked_kind(noise)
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
        mc = montecarlo(p, d.scenarios[k]; σ = sqrt.(τ .* g.σ2[i]), noise, n, solver,
                        simulate_with = _simulatedwith(g.data, i, p), rng = Xoshiro(seeds[k]))
        values[k] = _weightedmse(_namedweights(g), mc)
        results[k] = mc
    end
    # An aggregate such as quantile! can reorder its input. Keep each score with its tissue.
    a = Float64(d.aggregate(copy(values)))
    return (; value = d.budget === nothing ? a * T : a, values, results)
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
