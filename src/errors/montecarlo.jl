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
# by side, or data from another model (`simulate_with`); docs/design.md, "montecarlo". Each
# result judges crlb against its fits, quantity by quantity (below): whether crlb holds for this
# protocol and noise, and if not, why.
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
- `robustsd`: the robust SD, 1.4826 × the median absolute deviation from the median: the SD of
  the bulk of the fits, which a few far-out fits barely move (equal to the SD for Gaussian
  estimates)
- `far`: the fraction of the fits far out, more than 4 robust SDs from their median: about 6 in
  100 000 for Gaussian estimates, whatever their SD
- `onbound`: the fraction of the fits that ended on one of the parameter's bounds (NaN for a
  derived quantity, which has none)
- `verdict`: whether crlb's prediction holds, judged against these fits ([`montecarlo`](@ref),
  "Does crlb hold?"): `:holds`, `:options` (holds with crlb's options, those in `remedy`),
  `:bias`, `:tails`, `:spread`, `:inconclusive` (too few copies fitted, or converged), or `:none`
  (no finite SD to judge)

and `converged` (the fraction of the `n` fits that converged), `n`, `noise` (`:rician` or
`:gaussian`), `σ` (the noise SD of each observation, σ/√NEX with averages), `averages` and
`averaging` (`nothing`, or as given), `crlb` (the [`crlb`](@ref) prediction at the same truth,
noise and fit), `remedy` (`nothing`, or where crlb fails, crlb again with the options that can
mend it: `draws`, `noise = :rician`), `result` (the [`FitResult`](@ref) of the
noisy copies: the estimates themselves, e.g. `mc.result.params.PSR` for a histogram), `truth`,
`fixed` (the fit's fixed values), `model` and `data` (`nothing`, or the `model => truth` the data
came from, with `simulate_with`).
[`vcov`](@ref)`(mc)` is the covariance matrix of the estimates, [`stderror`](@ref)`(mc)` their
SDs (StatsAPI's names; `informationmatrix(mc.crlb)` for the predicted information), and
[`cor`](@ref)`(mc)` their correlations (`cor(mc.crlb)` predicted).

```julia
m = QMTSIR(; SIR_4POINT...)
mc = montecarlo(m, nominal(m, :SIR_WM_I); noise = :rician, snr = 200, n = 1000)
mc.bias.PSR, mc.sd.PSR         # measured over the 1000 fits
mc.crlb.sd.PSR                 # predicted
mc.verdict.PSR                 # :holds: crlb's SD and bias agree with the fits'
mc.result.params.PSR           # every fit's PSR, for a histogram
```
"""
struct MonteCarloResult{M<:MRIModel,N<:NamedTuple,Tr<:NamedTuple,X<:NamedTuple,R<:FitResult,
                        C<:CRLBResult,D,V<:NamedTuple,Rm}
    mean::N
    bias::N
    sd::N
    rmse::N
    relbias::N
    relsd::N
    relrmse::N
    se_mean::N
    se_sd::N
    robustsd::N
    far::N
    onbound::N
    converged::Float64
    n::Int
    noise::Symbol
    σ::Vector{Float64}
    crlb::C
    verdict::V                 # crlb's verdict on each quantity: :holds, or why not
    remedy::Rm                 # nothing, or crlb with the options that can mend it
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

Does crlb hold? Each result judges crlb's prediction against its fits, quantity by quantity, as
docs/validation.md judges it: crlb's SD within 10% of the fits' SD, its bias within 0.2 of their
SD. It judges only from 500 fitted copies or more, enough to show a difference of 10% in an SD (3
standard errors of an SD from 500 copies: 9.5%), and only where 99% or more of them converged.
`mc.verdict` holds the verdicts, and the printout says what each means:

- `:holds`: crlb can stand in for the fits, for this protocol, truth and noise.
- `:options`: crlb holds with options it has, which the printout names: `draws = 2000` (a
  derived quantity's SD and bias), `noise = :rician` (a least-squares fit of magnitude data: the
  noise floor). `mc.remedy` is that crlb, computed only where crlb as given fails, with only the
  options that apply and are needed.
- `:bias`: crlb's SD holds, but not its bias. Where crlb is first order, the printout points to
  second order, the noise's own bias: run `montecarlo` again with `secondorder = true` to check
  it. It is not tried here, because compiling it can take a minute or more (85 s for QMTMAMT,
  through its matrix exponentials; 12 s for DKI). A bias it does not mend comes from fits crlb
  cannot see (far out, or on a bound, in this or a correlated quantity): trust the fits' bias.
- `:tails`: crlb's SD is off, but the bulk of the fits spreads about as crlb predicts (their
  robust SD within 15% of crlb's: fits far out pull the robust SD up a little too, by up to 10%
  in the lesion at SNR 100): the excess comes from fits far from it (`far`: the fraction beyond
  4 robust SDs). crlb sees only the misfit's curvature at the truth, and where the misfit has a
  long, shallow valley the noise sometimes carries a fit along it. Trust the fits' SD, or raise
  the SNR.
- `:spread`: crlb's SD is off, and so is the bulk's (the robust SD more than 15% from crlb's),
  with tails or without: the model is too nonlinear in its parameters for crlb at this SNR, fits
  stop on a bound, or the noise is not what crlb assumes. Trust the fits.
- `:inconclusive`: fewer than 500 copies were fitted, or fewer than 99% converged: a fit that
  stopped short of the misfit's minimum is not the estimate crlb describes. Run more copies, or
  raise the solver's iterations (`solver = LM(maxiter = 500)`) or check the starts.

`onbound` stands beside the verdicts: crlb knows nothing of bounds, and fits that stop on one
spread less (or, far from the truth, more) than crlb predicts; so may the quantities correlated
with them. To judge crlb for real data, let the fits start as `fit` starts them (`starts =
:model`): starting at the truth can hide local minima.

`vcov(mc)`, `stderror(mc)` and `cor(mc)` are the free parameters' (StatsAPI's coefficients).

```julia
using Random                                                # MersenneTwister
m = QMTSIR(; SIR_4POINT...)
θ = nominal(m, :SIR_WM_I)                                   # kmf = 5 in this tissue
mc = montecarlo(m, θ; noise = :rician, snr = 200, kmf = 12.5)   # the fit assumes kmf = 12.5
mc.bias.PSR, mc.sd.PSR, mc.sd.PSR / mc.crlb.sd.PSR          # measured, and against the CRLB
# Does crlb hold for the 16-point scheme with kmf fitted, in a lesion? Tails at SNR 100 (PSR's
# SD twice crlb's; the bulk of the fits as crlb predicts); at SNR 200 the SDs hold, and PSR's
# bias with second order
m16 = QMTSIR(; SIR_16POINT...)
montecarlo(m16, nominal(m16, :SIR_lesion); noise = :gaussian, snr = [100, 200], n = 2000,
           kmf = Free(), starts = :model, secondorder = true)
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
    cache = _CRLBCache(m, s, :sandwich)
    unc = _uncertain(m, s, uncertain; noise = cnoise, simulate_with)
    c = crlb!(cache, truth; snr, σ, Σ, averages, simulate_with, noise = cnoise,
              averaging = rf ? averaging : nothing, uncertain = unc, secondorder)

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

    # What crlb's verdict (below) weighs besides, and shows: the spread of the bulk of the fits
    # (tails or spread), the fits far out, and those on a bound (a free parameter's; a derived
    # quantity has none)
    rob = stat((x, t) -> _robust(x))
    robustsd, far = map(first, rob), map(last, rob)
    ob = onbound(res)
    bounded = NamedTuple{F}(map(p -> haskey(ob, p) ? count(ob[p][used]) / k : NaN, F))

    # crlb's verdict on each quantity, from enough fitted and converged copies; where it fails,
    # crlb again with the cheap options that can mend it (each only where it applies and is
    # needed: `_remedy`)
    converged = count(isconverged, res.status) / n
    judged = k >= _MINFITS && converged >= _MINCONVERGED
    agree = NamedTuple{F}(map(p -> _agrees(c, p, sd, bias), F))
    rerun(; secondorder, draws, rician) =
        crlb!(cache, truth; snr, σ, Σ, averages, simulate_with, uncertain = unc,
              noise = rician ? :rician : cnoise, averaging = rf || rician ? averaging : nothing,
              secondorder, draws)
    remedy = judged ? _remedy(rerun, c, agree, length(res.params), noise, Σ) : nothing
    verdict = NamedTuple{F}(map(p -> _verdict(c, remedy, agree[p], sd, bias, robustsd, judged, p),
                                F))

    return MonteCarloResult(meanv, bias, sd, rmse, rel(bias), rel(sd), rel(rmse), se_mean, se_sd,
                            robustsd, far, bounded, converged, Int(n),
                            noise, c.σ, c, verdict, remedy, res, truth, c.fixed, m, simulate_with,
                            c.averages, averaging)
end

# The robust SD of estimates x, 1.4826 × their median absolute deviation from the median (the SD,
# for Gaussian estimates), and the fraction of x far out, more than 4 of it from the median.
function _robust(x)
    d = abs.(x .- median(x))
    rsd = 1.4826 * median(d)
    return (rsd, count(>(4 * rsd), d) / length(x))
end

# --- crlb's verdict against the fits -------------------------------------------------------------
#
# Whether crlb's prediction holds, quantity by quantity, judged as the validation judges it
# (docs/validation.md): crlb's SD within 10% of the fits', its bias within 0.2 of their SD. Only
# from 500 fitted copies or more, so that the fits' own error cannot hide a difference of 10% (3
# standard errors of an SD from 500 copies: 9.5%; of a mean: 0.13 SD), and only where 99% or more
# of them converged (crlb describes the misfit's minimum; a fit stopped short of it does not).
# Where crlb fails, the options it has may mend it (`_remedy`); where they do not, the bulk of
# the fits says whether the SD is off through tails (their robust SD within 15% of crlb's: the
# misfit's valley, shaped as crlb assumes near the truth, stays shallow farther out) or
# throughout. The bulk's tolerance is wider than the SD's because the fits far out pull the
# robust SD up a little too (by up to 10% where the SD is twice crlb's). (The fits far out,
# beyond 4 robust SDs of the median, are shown but do not decide: a few of them can move the SD
# by 25%, and the bulk can be off as well as the tails.)

const _SDTOL, _BIASTOL, _BULKTOL = 0.10, 0.2, 0.15
const _MINFITS, _MINCONVERGED = 500, 0.99

# Whether a crlb result's SD and bias for quantity p agree with the fits' (their SD and bias):
# each within its tolerance. False where any is not finite.
_agrees(cr, p, sd, bias) = (abs(cr.sd[p] / sd[p] - 1) <= _SDTOL,
                            abs(cr.bias[p] - bias[p]) / sd[p] <= _BIASTOL)

# Where crlb fails, crlb again (`rerun`) with the options that can mend it and cost little,
# each where it applies and something it mends is off: draws for the derived quantities (one of
# them off, which follow the P free parameters; not with uncertain inputs) and, for a
# least-squares fit of magnitude data, their Rician mean (anything off; independent noise, no
# uncertain inputs). Second order is kept as given, not added: compiling it can take over a
# minute (QMTMAMT's, through its matrix exponentials: 85 s), so a bias it might mend is pointed
# out instead (`_verdicttext`). `nothing` when crlb holds or no option applies.
function _remedy(rerun, c, agree, P, datanoise, Σ)
    off = [p for p in keys(agree) if !all(agree[p])]
    isempty(off) && return nothing
    derivedoff = any(in(off), keys(agree)[P+1:end])
    draws = derivedoff && c.uncertain === nothing ? 2000 : nothing
    rician = datanoise === :rician && c.noise === :gaussian && c.uncertain === nothing &&
             Σ === nothing
    (draws !== nothing || rician) || return nothing
    return rerun(; secondorder = c.noisebias !== nothing, draws, rician)
end

# The verdict on quantity p: :none where crlb or the fits give no finite SD to judge;
# :inconclusive where too few copies were fitted or converged (`judged` false); else :holds (crlb
# as given agrees), :options (crlb with the remedy's options agrees), :bias (the SD agrees, the
# bias not), :tails (the SD does not, but the bulk's robust SD is within 15%) or :spread. After
# crlb as given fails, its SD is the remedy's, where there is one.
function _verdict(c, remedy, agree, sd, bias, robustsd, judged, p)
    (isfinite(c.sd[p]) && isfinite(sd[p]) && sd[p] > 0) || return :none
    judged || return :inconclusive
    all(agree) && return :holds
    r = remedy === nothing ? c : remedy
    sdok, biasok = _agrees(r, p, sd, bias)
    sdok && biasok && return :options
    sdok && return :bias
    return abs(robustsd[p] / r.sd[p] - 1) <= _BULKTOL ? :tails : :spread
end

# The crlb a quantity's verdict rests on: the remedy, where one was computed and crlb as given
# failed; else crlb as given.
_judgedcrlb(mc, p) = mc.remedy !== nothing && mc.verdict[p] in (:options, :bias, :tails, :spread) ?
                     mc.remedy : mc.crlb

# The copies fitted (those not left out: outside a mask, or invalid data).
_fitted(mc) = count(s -> s != NotFitted && s != InvalidData, mc.result.status)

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
    _print_verdicts(io, mc)
end

# crlb's verdict on each quantity, with what it weighs (the robust SD against the crlb judged,
# the fits far out, those on a bound), then what each verdict given means, once.
function _print_verdicts(io::IO, mc::MonteCarloResult)
    f(x) = isfinite(x) ? string(round(x; sigdigits = 3)) : ""
    pct(x) = isfinite(x) ? string(round(100 * x; sigdigits = 2), "%") : ""
    P = length(_freenames(mc))
    print(io, "\ndoes crlb hold? (its SD within 10% of the fits', its bias within 0.2 of ",
          "their SD;\n  judged from 500 fitted copies or more, 99% of them converged)")
    header = ("parameter", "crlb", "robust SD/crlb", "far out", "on bound")
    rows = [(string(p), _verdicttext(mc, p, i > P), f(mc.robustsd[p] / _judgedcrlb(mc, p).sd[p]),
             pct(mc.far[p]), pct(mc.onbound[p])) for (i, p) in enumerate(keys(mc.sd))]
    _print_table(io, header, rows; at = P + 1, note = "derived:")
    _print_meanings(io, [mc])
end

# What each verdict given means, once, for one result or a sweep's; why a verdict could not be
# given; and the quantities with fits on a bound, which crlb knows nothing of.
function _print_meanings(io::IO, results)
    given = Set(v for r in results for v in values(r.verdict))
    several = length(results) > 1
    :options in given && print(io, "\nholds with: crlb given these options agrees with the fits")
    :bias in given && print(io, "\nbias off: crlb's SD holds, but not its bias. Second order ",
        "(secondorder = true) predicts the noise's\n  own bias: where it is not on, try it. A ",
        "bias it does not mend comes from fits crlb cannot see (far\n  out, or on a bound, in ",
        "this or a correlated quantity): trust the fits' bias")
    :tails in given && print(io, "\ntails: the bulk of the fits spreads about as crlb predicts ",
        "(their robust SD within 15% of crlb's),\n  but some land far from it, along a shallow ",
        "valley of the misfit that crlb, which sees only its\n  curvature at the truth, cannot ",
        "see: trust the fits' SD, or raise the SNR")
    :spread in given && print(io, "\nspread: the bulk of the fits spreads differently too ",
        "(their robust SD more than 15% from crlb's):\n  the model is too nonlinear for crlb at ",
        "this SNR, fits stop on a bound, or the noise is not what\n  crlb assumes: trust the fits")
    if :inconclusive in given
        k, conv = minimum(_fitted, results), minimum(r -> r.converged, results)
        k < _MINFITS && print(io, "\ninconclusive: ", k, " copies fitted",
            several ? " (the fewest of the settings)" : "", "; crlb is judged from ", _MINFITS,
            " or more,\n  enough to show a difference of 10% in an SD")
        conv < _MINCONVERGED && print(io, "\ninconclusive: ", round(100 * conv; sigdigits = 3),
            "% of the fits converged", several ? " (the fewest of the settings)" : "",
            "; crlb is judged where ", round(Int, 100 * _MINCONVERGED), "% or more did:\n  the ",
            "others stopped short of the misfit's minimum, which crlb describes. Raise the ",
            "solver's\n  iterations, or check the starts")
    end
    worst = Dict{Symbol,Float64}()             # each quantity's largest fraction on a bound
    for r in results, (p, x) in pairs(r.onbound)
        x > 0.01 && (worst[p] = max(get(worst, p, 0.0), x))
    end
    isempty(worst) || print(io, "\non bound: ", join((string(p, " ", round(100 * x;
        sigdigits = 2), "%") for (p, x) in worst), ", "), " of the fits",
        several ? " (the most of the settings)" : "", "\n  crlb knows nothing of bounds: fits ",
        "stopped on one spread less (or, far from the truth, more) than\n  crlb predicts, and so ",
        "may the quantities correlated with them")
end

# A quantity's verdict in words; `holds with` names the remedy's options that bear on it (draws
# only on a derived quantity); a bias off points to second order where it is not on already.
function _verdicttext(mc::MonteCarloResult, p, isderived::Bool)
    v, c, r = mc.verdict[p], mc.crlb, mc.remedy
    v === :none && return "-"
    v === :inconclusive && return "inconclusive"
    v === :holds && return "holds"
    v === :tails && return "off: tails"
    v === :spread && return "off: spread"
    v === :bias && return c.noisebias === nothing && c.rician !== :wmean ?
                          "bias off: try secondorder = true" : "bias off"
    options = String[]
    isderived && r.draws !== nothing && push!(options, "draws = $(r.draws)")
    r.noise === :rician && c.noise === :gaussian && push!(options, "noise = :rician")
    return "holds with " * join(options, ", ")
end

# On one line: the model, the quantities and the number of copies.
Base.show(io::IO, mc::MonteCarloResult) =
    print(io, "MonteCarloResult(", nameof(typeof(mc.model)), ": ", join(keys(mc.sd), ", "),
          "; n = ", mc.n, ")")
