# =================================================================================================
# montecarlo: the bias, SD and RMSE of a fit, measured by simulating and fitting noisy copies
#
#   truth θ ──simulate──▶ n noisy copies of one voxel ──fit (threads)──▶ n estimates
#                                                                           │
#   statistics over the n estimates (mean, bias, SD, RMSE, ± standard errors) ◀┘
#   next to crlb's prediction for the same scenario (truth and fit) and noise
#
# Why both this and `crlb` (crlb.jl): crlb predicts from derivatives, first order in the noise,
# for Gaussian noise; Monte Carlo shows the actual estimator, with what the derivatives leave out
# (Rician noise, bounds, local minima, the fit's own starts, nonlinearity at low SNR). Where both
# apply they agree within the Monte Carlo's standard errors (Dortch et al., MRM 2018;80:1824,
# Fig. 1; Lankford & Does, MRM 2013;69:127). One scenario, or a sweep (sweep.jl), scenarios side
# by side, or data from another model (`simulate_with`); docs/design.md, "montecarlo".
# =================================================================================================

"""
    MonteCarloResult

What [`montecarlo`](@ref) returns. Fields, each a named tuple over the fit's free parameters
(`mc.sd.PSR`), then the quantities the model derives from them ([`derived`](@ref): `mc.sd.FA`),
with the names and meanings of [`CRLBResult`](@ref)'s so the two line up:

- `mean` (of the estimates), `bias` (mean − truth), `sd`, `rmse`, in the parameters' units
- `relbias`, `relsd`, `relrmse`: the same divided by |truth|
- `se_mean`: standard error of the mean (and of the bias), SD/√n
- `se_sd`: standard error of the SD, SD/√(2(n − 1)) (the Gaussian approximation)

and `converged` (the fraction of the `n` fits that converged), `n`, `noise` (`:rician` or
`:gaussian`), `σ` (the noise SD of each observation, σ/√NEX with averages), `averages` and
`averaging` (`nothing`, or as given), `crlb` (the [`crlb`](@ref) prediction at the same truth,
noise and fit), `result` (the [`FitResult`](@ref) of the noisy copies: the estimates themselves,
e.g. `mc.result.params.PSR` for a histogram), `truth`, `fixed` (the fit's fixed values), `model`
and `data` (`nothing`, or the `model => truth` the data came from, with `simulate_with`).
[`vcov`](@ref)`(mc)` is the covariance matrix of the estimates, [`stderror`](@ref)`(mc)` their
SDs (StatsAPI's names; `informationmatrix(mc.crlb)` for the predicted information), and
[`cor`](@ref)`(mc)` their correlations (`cor(mc.crlb)` predicted).

```julia
m = QMTSIR(; SIR_4POINT...)
mc = montecarlo(m, nominal(m, :SIR_WM_I); noise = :rician, snr = 200, n = 1000)
mc.bias.PSR, mc.sd.PSR         # measured over the 1000 fits
mc.crlb.sd.PSR                 # predicted
mc.result.params.PSR           # every fit's PSR, for a histogram
```
"""
struct MonteCarloResult{M<:MRIModel,N<:NamedTuple,Tr<:NamedTuple,X<:NamedTuple,R<:FitResult,
                        C<:CRLBResult,D}
    mean::N
    bias::N
    sd::N
    rmse::N
    relbias::N
    relsd::N
    relrmse::N
    se_mean::N
    se_sd::N
    converged::Float64
    n::Int
    noise::Symbol
    σ::Vector{Float64}
    crlb::C
    result::R
    truth::Tr
    fixed::X
    model::M
    data::D                    # nothing, or `model => truth` the data came from (simulate_with)
    averages::Union{Nothing,Vector{Int}}   # nothing, or the averages of each observation
    averaging::Union{Nothing,Symbol}       # nothing, :complex or :magnitude (Rician, averages)
end

"""
    montecarlo(m, s::Scenario; snr or σ or Σ, n = 10_000, noise, averages, averaging, rng,
               vary, simulate_with, solver, precision, uncertain, secondorder)
        -> MonteCarloResult or Sweep
    montecarlo(m, θ; ..., starts = :truth, changes...)
    montecarlo(m, (name1 = s1, name2 = s2, ...); ...) -> Sweep
    montecarlo(m, set; snr or σ or Σ, n, noise, averages, averaging, rng, solver, precision)
        -> Sweep                                       (a set from `scenarios`)

Simulate `n` noisy copies of one voxel with a [`Scenario`](@ref)'s true values, fit them with
its fit, and measure each fitted parameter's bias, SD and RMSE, with standard errors, next to
[`crlb`](@ref)'s prediction for the same scenario and noise.

- `m`: the protocol, a model with its acquisition.
- `s`: the scenario, the truth and the fit judged against it; or the truth θ (every parameter,
  numbers, as for [`simulate`](@ref)) with the changes as keywords, as for [`fit`](@ref), which
  make `Scenario(m, θ; starts, changes...)` inside: the fixed parameters at their true values
  unless changed (`kmf = 12.5`: the fit assumes 12.5), `kmf = Free()` estimates kmf.
- The starts: the scenario's. `starts = :truth` (the default): every estimated parameter
  starts at its true value, as crlb's noise-free fit does. `starts = :model`: the model's own
  rules (`:scale`, `BestOf`, `:data`), as `fit` starts a real fit, so local minima and the
  starting rules are part of what is measured. A start given wins: `R1f = Free(start = 0.8)`.
- The noise, as for `simulate` and `crlb`: `snr` (relative to the scale parameter), `σ` (a
  number, or one SD per observation) or `Σ` (the noise covariance matrix).
- `n`: the number of noisy copies, fitted as one dataset on Julia's threads (start Julia with
  `-t auto`).
- `noise`: `:rician` (magnitude images) or `:gaussian` (real-valued data), always given: the
  distribution follows from how the images were reconstructed, which the model does not know.
  crlb assumes Gaussian noise.
- `averages`, `averaging`: as for `simulate`, the number of averages of each observation (with
  `snr` or `σ` for one average: σ/√NEX), and, with Rician noise, how they were combined
  (`:complex` or `:magnitude`). crlb alongside takes the averages (σ/√NEX); the floor that
  `:magnitude` keeps is what the simulation adds.
- `rng`: the random number generator; `MersenneTwister(seed)` (from Random) for repeatable data.
  One number is drawn from it, the seed of the noise.
- `solver`, `precision`: the fits' options, as for `fit`.
- `secondorder = true`: crlb alongside adds the noise's own bias to second order, as
  [`crlb`](@ref)'s keyword; the measured bias includes it whatever this says.
- `uncertain`: fixed parameters whose values were measured, with the SD of that measurement, as
  for [`crlb`](@ref) (`uncertain = (B1 = 0.03,)`): each copy is fitted with its own value, the
  fit's plus a Gaussian error with that SD (independent of the noise; the same draws for every
  setting of a sweep), and crlb alongside adds the same to its covariance. An input that moves
  with others (`R1obs = (sd = 0.02, B1 = 2.2)`) adds each one's drawn error times its slope.
- Sweeps, as for `crlb`: `snr = [50, 100, 200]`, `vary = (kmf = 5:2.5:20,)` (true values; the
  fit stays the scenario's, and starts taken from the truth follow it; a derived quantity, `vary
  = :FA => ...`, with the truth given by derived quantities), every combination; the
  result is a [`Sweep`](@ref) of `MonteCarloResult`s, with a table in `s.rows`. Every setting's
  noise comes from the same seed ("common random numbers"): the settings see the same noise, so
  differences between them are not noise, and adding a setting does not change the others'
  results.
- Fits side by side, as for `crlb`: scenarios by name, `(fixed = s1, free = s2)`. The same
  noisy copies are fitted each way: a paired comparison.
- A set of scenarios from [`scenarios`](@ref), as for `crlb`: one run per scenario (and noise
  level), each from the same seed.
- Data from another model, as for `crlb`: `simulate_with = m2 => θ2`; the estimates are judged
  against the scenario's truth, your reference values for `m`'s parameters; `snr` is relative to
  `m2`'s scale parameter, and `vary` changes `θ2`.

Statistics use every fitted copy, converged or not, as [`compare`](@ref) does; `mc.converged`
says how many converged, and `mc.result` holds every estimate and status. The model's derived
quantities ([`derived`](@ref), e.g. DTI's FA) are computed from each copy's fit
(`derived(mc.result)`) and judged against their values at the truth, after the parameters, so
that the noise's own bias of a nonlinear quantity (FA's at low SNR), which crlb's first order
leaves out, is measured. A principal direction (DTI's V1) is folded into one hemisphere in each
fit, so for fibers near the fold (z = 0, in the x–y plane) its components' statistics are those
of the folded vectors, not crlb's.

`vcov(mc)`, `stderror(mc)` and `cor(mc)` are the free parameters' (StatsAPI's coefficients).

```julia
using Random                                                # MersenneTwister
m = QMTSIR(; SIR_4POINT...)
θ = nominal(m, :SIR_WM_I)                                   # kmf = 5 in this tissue
mc = montecarlo(m, θ; noise = :rician, snr = 200, kmf = 12.5)   # the fit assumes kmf = 12.5
mc.bias.PSR, mc.sd.PSR, mc.sd.PSR / mc.crlb.sd.PSR          # measured, and against the CRLB
# the fit's own starts, as `fit` starts a real fit
montecarlo(m, θ; noise = :rician, snr = 200, starts = :model, rng = MersenneTwister(1))
# Fig. 2B: the true kmf varied, the fit assuming 12.5
montecarlo(m, nominal(m, :SIR_WM_II); noise = :rician, snr = 200, kmf = 12.5,
           vary = (kmf = 5:2.5:20,))
m5 = QMTSIR(; SIR_5POINT...)
montecarlo(m5, (fixed = Scenario(m5, θ), free = Scenario(m5, θ; kmf = Free()));
           noise = :rician, snr = 200)
```
"""
function montecarlo(m::MRIModel, θ::NamedTuple; snr = nothing, σ = nothing, Σ = nothing,
                    n::Integer = 10_000, noise = nothing, averages = nothing,
                    averaging = nothing, rng::AbstractRNG = Random.default_rng(),
                    vary = (;), simulate_with = nothing, solver::LM = LM(),
                    precision::Type{<:AbstractFloat} = Float64, starts::Symbol = :truth,
                    uncertain = (;), secondorder::Bool = false, changes...)
    # The scenario from the truth and the changes: every keyword that is not one of
    # montecarlo's own, as for `fit` (whose options, `solver` and `precision`, are among them).
    haskey(changes, :mask) && throw(ArgumentError("`mask`: montecarlo fits every copy"))

    ch = _fitsettings("montecarlo", m, changes, (:snr, :σ, :Σ, :n, :noise, :averages,
                                                 :averaging, :rng, :vary, :simulate_with,
                                                 :solver, :precision, :starts, :uncertain,
                                                 :secondorder))
    return montecarlo(m, Scenario(m, θ; starts, ch...); snr, σ, Σ, n, noise, averages,
                      averaging, rng, vary, simulate_with, solver, precision, uncertain,
                      secondorder)
end

# One scenario or several side by side: one setting, or a sweep of them.
function montecarlo(m::MRIModel, s::Union{Scenario,_Scenarios}; snr = nothing, σ = nothing,
                    Σ = nothing, n::Integer = 10_000, noise = nothing, averages = nothing,
                    averaging = nothing, rng::AbstractRNG = Random.default_rng(), vary = (;),
                    simulate_with = nothing, solver::LM = LM(),
                    precision::Type{<:AbstractFloat} = Float64, uncertain = (;),
                    secondorder::Bool = false)
    foreach(x -> _check_protocol(m, x), _scenarios(s))
    vary = _varyaxes(vary)
    n >= 2 || throw(ArgumentError("montecarlo needs at least 2 noisy copies (n = $n)"))
    _check_simulate_with(simulate_with)
    noise = _checked_kind(noise)             # :rician or :gaussian, given (no default)
    averaging = _checked_averaging(averaging, noise, averages)    # Rician with averages

    seed = rand(rng, UInt64)                 # the noise's seed: one draw, for every setting
    options = (; solver, precision)          # the fits' options, as for `fit`
    fits = s isa Scenario ? (;) : s          # side by side: one more axis, by name

    if _issweep(snr, vary, fits)             # a sweep: one run per setting (sweep.jl)
        settings = _sweep_settings(_datamodel(m, simulate_with), snr, vary, fits)
        results = [_montecarlo(m, _scenario_of(st, s),
                               _truth_of(st, _scenario_of(st, s), simulate_with),
                               _snr_of(st, snr), σ, Σ, n, options, noise, averages,
                               averaging, seed, _data_of(st, simulate_with), uncertain,
                               secondorder)
                   for st in settings]
        return Sweep(settings, results, _rows(settings, results))
    end
    return _montecarlo(m, s, s.truth, snr, σ, Σ, n, options, noise, averages, averaging, seed,
                       simulate_with, uncertain, secondorder)
end

# One setting: one scenario, judged at one truth (the scenario's, or a setting's in a sweep over
# true values), one noise level.
function _montecarlo(m, s, truth, snr, σ, Σ, n, options, noise, averages, averaging, seed,
                     simulate_with, uncertain = (;), secondorder = false)
    θ = resolve(m, truth)                    # checks the truth: every parameter, no roles

    # The prediction first: it also checks the noise level (and averages) and the data's model.
    # (A least-squares fit's prediction assumes Gaussian noise whatever the data's, so that the
    # floor of Rician data shows as the difference; `crlb(...; noise = :rician)` predicts it. A
    # Rician fit's assumes the Rician data it fits.)
    rf = s.likelihood === :rician
    cnoise = rf ? :rician : :gaussian
    c = crlb!(_CRLBCache(m, s, :sandwich), truth; snr, σ, Σ, averages, simulate_with,
              noise = cnoise, averaging = rf ? averaging : nothing,
              uncertain = _uncertain(m, s, uncertain; noise = cnoise, simulate_with), secondorder)

    # n noisy copies (an n × observations matrix: one voxel per row), from the fitted model at
    # the truth or from the data's model (`simulate_with`), fitted as one dataset with the
    # scenario's fit (its starts taken from the truth follow this truth).
    dm, dt = simulate_with === nothing ? (m, truth) : (simulate_with.first, simulate_with.second)
    Y = simulate(dm, dt; snr, σ, Σ, noise, averages, averaging, n, rng = Xoshiro(seed))
    # Uncertain inputs: each copy fitted with its own value of each (a fixed map over the copies)
    draws = c.uncertain === nothing ? (;) : _inputdraws(s, c.uncertain, n, seed)
    roles = merge(_roles_at(s, m, θ), draws)
    res = fit(m, Y; options..., weights = s.weights, _rician_fit(s, c, noise, averages)...,
              roles...)                                      # the scenario's fit

    # Statistics over every fitted copy (as `compare`), each against the parameter's true value;
    # then the same for the model's derived quantities (`derived`, e.g. DTI's FA), computed from
    # each copy's fit and judged against their values at the truth.
    est, truths = _withderived(m, res, θ)
    F = keys(est)
    used = (res.status .!= NotFitted) .& (res.status .!= InvalidData)
    k = count(used)
    k >= 2 || throw(ErrorException("montecarlo: fewer than 2 copies could be fitted"))

    stat(f) = NamedTuple{F}(map(p -> f(Float64.(est[p][used]), truths[p]), F))
    meanv = stat((x, t) -> mean(x))
    bias = stat((x, t) -> mean(x) - t)
    sd = stat((x, t) -> std(x))
    rmse = stat((x, t) -> sqrt(mean(abs2, x .- t)))
    rel(q) = NamedTuple{F}(map(p -> q[p] / abs(truths[p]), F))

    se_mean = map(x -> x / sqrt(k), sd)
    se_sd = map(x -> x / sqrt(2 * (k - 1)), sd)
    return MonteCarloResult(meanv, bias, sd, rmse, rel(bias), rel(sd), rel(rmse), se_mean, se_sd,
                            count(isconverged, res.status) / n, Int(n), noise, c.σ, c, res,
                            truth, c.fixed, m, simulate_with, c.averages, averaging)
end

# A fit with likelihood = :rician (the scenario's): its keywords, σ the data's (one for every
# observation: the fit takes no σ per observation yet). Of magnitude data only.
_rician_fit(s::Scenario, c, noise, averages) = s.likelihood === :rician ?
    _rician_fitkeywords(s, c, noise, averages) : (;)

# Its keywords, checked: magnitude data, one σ.
function _rician_fitkeywords(s, c, noise, averages)
    noise === :rician || throw(ArgumentError("a fit with likelihood = :rician fits magnitude " *
        "data: simulate them with noise = :rician"))
    onesigma = averages === nothing && allequal(c.σ)
    onesigma || throw(ArgumentError("a fit with likelihood = :rician takes one σ for every " *
        "observation: not yet with averages or σ per observation"))
    return (likelihood = :rician, method = s.method, σ = c.σ[1])
end

# The estimates of every copy (the free parameters' maps, here vectors) and the parameters'
# true values, then the model's derived quantities, computed from each copy's fit
# (`derived(res)`), and their values at the truth; the parameters alone for a model that derives
# none.
function _withderived(m::MRIModel, res::FitResult, θ)
    F = keys(res.params)
    truths = NamedTuple{F}(map(p -> Float64(θ[p]), F))
    d = derived(res)
    d === nothing && return res.params, truths
    _check_derivednames(m, d)
    return merge(res.params, d), merge(truths, map(Float64, derived(m, map(float, θ))))
end

# StatsAPI's names: the covariance matrix of the estimates (every fitted copy, as the other
# statistics), and their SDs, the free parameters in model order (not the derived quantities).
vcov(mc::MonteCarloResult) = cov(_estimates(mc))
stderror(mc::MonteCarloResult) = [mc.sd[p] for p in _freenames(mc)]

# The fit's free parameters, in model order: the first names of the result's named tuples, before
# the model's derived quantities.
_freenames(mc::MonteCarloResult) = keys(mc.result.params)

# The estimates as a matrix, one row per fitted copy (as the statistics: every copy that could
# be fitted, converged or not) and one column per free parameter, in model order.
function _estimates(mc::MonteCarloResult)
    r = mc.result
    used = (r.status .!= NotFitted) .& (r.status .!= InvalidData)
    return reduce(hcat, (Float64.(r.params[p][used]) for p in keys(r.params)))
end

# --- Display -------------------------------------------------------------------------------------

# At the REPL: measured and predicted side by side, one row per free parameter, then the derived
# quantities.
function Base.show(io::IO, ::MIME"text/plain", mc::MonteCarloResult)
    f(x) = isfinite(x) ? string(round(x; sigdigits = 4)) : string(x)
    f2(x) = isfinite(x) ? string(round(x; sigdigits = 2)) : string(x)      # standard errors
    pct(x) = isfinite(x) ? string(round(100 * x; sigdigits = 3), "%") : string(x)

    c = mc.crlb
    print(io, "montecarlo for ", nameof(typeof(mc.model)), ", ", length(c.σ), " observations, ",
          _noisetext(mc.σ, c.Σ, mc.averages), ", ", mc.noise, " noise",
          mc.averaging === nothing ? "" : ", $(mc.averaging) averaging", ": ", mc.n,
          " noisy copies, ",
          string(round(100 * mc.converged; sigdigits = 4)), "% converged")

    _print_data(io, mc.data)
    _print_fixed(io, mc.fixed, resolve(mc.model, mc.truth))
    _print_uncertain(io, c.uncertain)
    c.weights === nothing || print(io, "\nweighted fit: ", _weightstext(c.weights))
    print(io, "\nmeasured (± standard error) and predicted by crlb (",
          c.rician === :none ? "sandwich, Gaussian noise" :
          "the fit with likelihood = :rician, method = :$(c.rician), first order",
          c.noisebias === nothing ? "" : "; its bias with the noise's own, to second order", ")")

    header = ("parameter", "true", "mean", "rel bias", "crlb", "SD", "crlb", "SD/crlb",
              "rel RMSE", "crlb")
    function row(p)                          # one per quantity, in the header's columns
        t = mc.mean[p] - mc.bias[p]
        ratio, se_ratio = mc.sd[p] / c.sd[p], mc.se_sd[p] / c.sd[p]
        return (string(p), f(t), f(mc.mean[p]) * " ± " * f2(mc.se_mean[p]), pct(mc.relbias[p]),
                pct(c.relbias[p]), f(mc.sd[p]) * " ± " * f2(mc.se_sd[p]), f(c.sd[p]),
                f(ratio) * " ± " * f2(se_ratio), pct(mc.relrmse[p]), pct(c.relrmse[p]))
    end

    rows = row.(collect(keys(mc.sd)))

    P = length(_freenames(mc))               # then the model's derived quantities, if any
    _print_table(io, header, rows; at = P + 1,
                 note = "derived from each copy's fit (crlb's by the delta method):")
end

# On one line: the model, the quantities and the number of copies.
Base.show(io::IO, mc::MonteCarloResult) =
    print(io, "MonteCarloResult(", nameof(typeof(mc.model)), ": ", join(keys(mc.sd), ", "),
          "; n = ", mc.n, ")")
