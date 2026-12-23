# =================================================================================================
# crlb: the bias, SD and RMSE of a fit, predicted from derivatives (no noisy fits)
#
#   truth θ ──────▶ g_true = signal(m, θ)                 the noise-free data
#   the fit ──────▶ free and fixed parameters, bounds     a Scenario's (CRLBCache, once)
#   ① noise-free fit  θ̂ = fit of g_true, started at the truth;  b = θ̂ − θ;  r₀ = g(θ̂) − g_true
#   ② derivatives     J₀ = ∂g/∂θ at θ̂ (dual numbers, ties followed);  H = J₀ᵀJ₀ + Σᵢ r₀ᵢ∇²gᵢ
#   ③ covariance      :sandwich  H⁻¹ J₀ᵀΣJ₀ H⁻¹                       (default)
#                     :biased    (I+∇b) F⁻¹ (I+∇b)ᵀ,  I+∇b = H⁻¹J₀ᵀJ_t,  F = J_tᵀΣ⁻¹J_t
#   ④ report          SD = √diag, RMSE = √(b² + SD²), absolute and relative to the truth
#
# Each step is a function in derivatives.jl, and the kernel `_crlb!` below composes them on static
# P×P matrices without allocating, so protocol design can call it millions of times.
# `crlb!(cache, θ; noise)` adds the checks and the result; `crlb(m, s; ...)` makes the cache first,
# and `crlb(m, θ; changes...)` the scenario before that (scenario.jl).
#
# Why a bias: a fit that fixes a parameter at a wrong value (kmf = 12.5 for a tissue with kmf = 5)
# cannot reproduce the data even without noise, so its noise-free answer θ̂ differs from the truth,
# and noise spreads the fit around θ̂. The sandwich is what the least-squares fit itself achieves
# (Huber–White; `sandwich`); Eq. 3 of Dortch et al., MRM 2018;80:1824 bounds any estimator with
# the same bias gradient, and is never larger. When nothing fixed is wrong, both are the classical
# σ²(JᵀJ)⁻¹ (docs/design.md, "crlb").
# =================================================================================================

"""
    CRLBResult

What [`crlb`](@ref) returns. Fields, each a named tuple over the fit's free parameters (`c.sd.PSR`,
like `res.params.PSR` of a [`FitResult`](@ref)), then the quantities the model derives from them
([`derived`](@ref): DTI's `c.sd.FA`, DKI's `c.sd.MK`):

- `fit`: the noise-free fit's values θ̂ (the "pseudo-true" values, where the noisy fits center)
- `bias` (θ̂ − truth), `sd`, `rmse` (√(bias² + SD²)), in the parameters' units
- `relbias`, `relsd`, `relrmse`: the same divided by |truth|

and `cov` (the covariance matrix of the free parameters in model order, the derived quantities
not in it), `onbound` (free parameters on a bound in the noise-free fit: held there, SD 0),
`status` (the noise-free fit's [`FitStatus`](@ref)), `method` (`:sandwich` or `:biased`), `σ`
(the noise SD per observation, σ/√NEX with averages), `truth`, `fixed` (the fit's fixed
values), `model`, `data` (`nothing`, or the `model => truth` the data came from, with
`simulate_with`), `Σ` (`nothing`, or the noise covariance matrix given), `averages` (`nothing`,
or the number of averages of each observation), `weights` (`nothing`, or the fit's weights),
`uncertain` (`nothing`, or the SD of each uncertain fixed value given), `noisebias`
(`nothing`, or with `secondorder = true` the noise's own bias to second order, by parameter
then derived quantity: already in `bias`) and `draws` (`nothing`, or the number of draws the
derived quantities were computed from). [`informationmatrix`](@ref)`(c)`, [`vcov`](@ref)`(c)`
and [`stderror`](@ref)`(c)` give the information and covariance matrices and the SDs, under
StatsAPI's names.

Diagnostics, computed when called (as `fitted(res)` is for a fit): [`cond`](@ref)`(c)`, how hard
the data make the parameters to tell apart, and [`cor`](@ref)`(c)`, the predicted correlations
of the estimates. For a sweep, `cond.(s.results)`.

```julia
m = QMTSIR(; SIR_4POINT...)
c = crlb(m, nominal(m, :SIR_WM_I); snr = 200, kmf = 12.5)   # the fit assumes kmf = 12.5
c.fit.PSR, c.bias.PSR, c.sd.PSR   # where the noisy fits center, their bias and SD
c.relrmse                         # every parameter's relative RMSE, by name
```
"""
struct CRLBResult{M<:MRIModel,N<:NamedTuple,Tr<:NamedTuple,X<:NamedTuple,D,S,G}
    fit::N
    bias::N
    sd::N
    rmse::N
    relbias::N
    relsd::N
    relrmse::N
    cov::Matrix{Float64}
    gram::G                    # J₀ᵀJ₀ at θ̂, a static P×P matrix: what `cond(c)` is computed from
    onbound::Vector{Symbol}
    status::FitStatus
    method::Symbol
    σ::Vector{Float64}
    truth::Tr
    fixed::X
    model::M
    data::D                    # nothing, or `model => truth` the data came from (simulate_with)
    Σ::S                       # nothing, or the noise covariance matrix given (`Σ = ...`)
    information::Matrix{Float64}   # Fisher information at θ̂, J₀ᵀΣ⁻¹J₀
    observed::Matrix{Float64}      # observed information at θ̂: the likelihood's Hessian
    averages::Union{Nothing,Vector{Int}}   # nothing, or the averages of each observation
    weights::Union{Nothing,Vector{Float64}}   # nothing, or the fit's weights (a weighted fit)
    rician::Symbol             # :none (least squares), or the Rician fit's method predicted
    noise::Symbol              # the data's noise: :gaussian, or :rician (magnitude data)
    averaging::Union{Nothing,Symbol}   # with Rician noise and averages: :complex or :magnitude
    uncertain::Union{Nothing,NamedTuple}   # nothing, or the SD of each uncertain input given
    noisebias::Union{Nothing,NamedTuple}   # nothing, or the noise's own bias to second order
    draws::Union{Nothing,Int}  # nothing (the delta method), or the derived quantities' draws
end

"""
    crlb(m, s::Scenario; snr or σ or Σ, averages, noise, averaging, cov = :sandwich, vary,
         simulate_with, uncertain, secondorder, draws) -> CRLBResult or Sweep
    crlb(m, θ; snr or σ or Σ, averages, noise, averaging, cov, vary, simulate_with, uncertain,
         secondorder, draws, changes...)
    crlb(m, (name1 = s1, name2 = s2, ...); ...) -> Sweep
    crlb(m, set; snr or σ or Σ, averages, cov) -> Sweep          (a set from `scenarios`)

The bias, SD and RMSE of each fitted parameter predicted for one voxel, from derivatives: the
Cramér–Rao lower bound (CRLB, also CRB), biased when the fit fixes a parameter at a value other
than the truth's. No noisy fits: the bias comes from one fit of the noise-free data, and the
SD from the derivatives at that fit's answer, first order in the noise.

- `m`: the protocol, a model with its acquisition, e.g. `QMTSIR(; SIR_4POINT...)`.
- `s`: a [`Scenario`](@ref), the truth and the fit judged against it, e.g.
  `Scenario(QMTSIR, nominal(QMTSIR, :SIR_WM_I); kmf = 12.5)`. Or the truth θ (every parameter,
  numbers or ties, as for [`simulate`](@ref)) with the changes as keywords, as for
  [`fit`](@ref), which make `Scenario(m, θ; changes...)` inside: the fit holds the fixed
  parameters at their TRUE values (unbiased); `kmf = 12.5` fixes kmf at 12.5 (wrong for a tissue
  with kmf = 5: biased); `kmf = Free()` estimates it. Bounds are the fit's. The noise-free fit
  starts at the truth, whatever the scenario's `starts`.
- The noise (Gaussian), one of: `snr` (relative to the model's scale parameter, as for
  `simulate`: σ = M0/snr); `σ`, a number or one SD per observation (independent noise, e.g.
  different bandwidths or numbers of averages); `Σ`, the full covariance matrix of the noise
  between observations (correlated noise, e.g. after denoising or a joint reconstruction).
  Chosen by type, so the common case, one σ for every observation ("pulled out" of
  JᵀΣ⁻¹J = JᵀJ/σ²), costs nothing extra.
- `averages`: the number of averages (NEX) of each observation, or one for all, with `snr` or
  `σ` given for one average: σⱼ = σ/√NEXⱼ, as [`simulate`](@ref) makes the data. With Gaussian
  noise that holds however the averages were combined; with Rician noise it matters how
  (`averaging`, below).
- `noise = :rician`: magnitude data, with Rician noise (Gaussian by default); independent noise
  (`snr`, `σ` or a diagonal `Σ`). The noise floor biases a least-squares fit. crlb fits the
  data's mean, the Rician mean of the signal ([`RicianMean`](@ref)), and the SD is the sandwich
  with the Rician variance. With `averages`, `averaging` as for [`simulate`](@ref): `:complex`
  (the scanner's; Rician with σ/√NEX, the floor falls) or `:magnitude` (the mean of NEX
  magnitude images, a spherical mean's too; the floor stays).
- A fit with `likelihood = :rician` (a change, as for [`fit`](@ref); `method = :ml`, the
  default, `:mean` or `:wmean`): its bias and SD on such data, Rician noise implied. `:ml`: its
  noise-free answer is the likelihood's pseudo-truth, where the expected score is zero (found by
  Newton's steps when something fixed is wrong: about 20 ms for 32 images, against microseconds
  otherwise; a bound holds a parameter only where that optimum is past it); its SD the inverse
  Rician information ([`ricianbound`](@ref)) when nothing is wrong, the misspecified sandwich
  when something is. `:mean`: least squares on the Rician mean, as with `noise = :rician`.
  `:wmean`: the same, weighted by the Rician variance; with something fixed wrong not predicted
  (NaN: its weights, from its own previous values, then move its answer and add to its SD),
  [`montecarlo`](@ref) measures it. The sandwich only.
- `uncertain`: fixed parameters whose values were measured, with the SD of that measurement,
  in the parameter's units: `uncertain = (B1 = 0.03,)` for a B1 map with a 3% SD on B1 ≈ 1.
  Each adds D·s²·Dᵀ to the covariance, D = dθ̂/dc the fit's sensitivity to that value
  ([`leakage`](@ref)'s slope, where the fit runs: at the value it assumes), so the SD, RMSE
  and the derived quantities include it: first order in both errors, which are independent
  (another scan). A systematic error is the fixed value itself (`B1 = 1.05` for a map 5% high,
  against the truth's 1.0): crlb's bias, as without `uncertain`. Each must be a parameter the
  fit holds at a number. Inputs whose errors are correlated: one may move with others, its own
  SD and a slope on each, `uncertain = (B1 = 0.03, R1obs = (sd = 0.02, B1 = 2.2))` (an R1 map made
  with the B1 map: δR1obs = ε + 2.2·δB1, the slope the R1 map's own `leakage` on B1); the
  covariance added is then D·V·Dᵀ, V = L·diag(sd²)·Lᵀ (L: the identity and the slopes). Not yet
  with `likelihood = :rician`, `noise = :rician` or `simulate_with`. [`montecarlo`](@ref) takes
  the same keyword.
- `secondorder = true`: add the noise's own bias, to second order. A fit is biased by the noise
  even when nothing fixed is wrong (the signal is curved in its parameters: T1 from VFA at SNR
  100 comes out 2.6% long), which the first order (the default) leaves out. For least squares:
  Box's bias (J R Stat Soc B 1971) when the fit is exact; with a residual (a fixed value wrong,
  data from another model, Rician magnitude data's floor), the general expansion of which Box's
  is the special case, with the residual's third derivatives too. For a fit with
  `likelihood = :rician`, `method = :ml` (the default): the expansion of the likelihood's
  equation about its pseudo-truth (Rilstone, Srivastava and Ullah, J Econometrics 1996), which is
  Cox and Snell's (J R Stat Soc B 1968) when nothing is wrong: the signal's curvature as in
  Box's, weighted by the Rician information, and the likelihood's own asymmetry where the
  signal nears the floor (T2 decay in WM at SNR 10: +0.78%, montecarlo +0.83 ± 0.10%; with an
  offset of 0.1 fixed at 0, at SNR 20, +55.75%, montecarlo +55.8 ± 0.07%). With Gaussian noise
  and σ known, least squares is the maximum-likelihood fit, and the two are the same. For
  `:mean`, Box's on the Rician mean; not yet for `:wmean`. Added to `bias` (and so to the RMSE),
  and kept apart in `c.noisebias`; for the derived quantities, ∇q·b + ½ tr(∇²q C). Computed with
  nested dual numbers, allocating: under 1 ms a call for DTI, about 3 ms for DKI (4 ms with
  data from another model; a Rician fit's about 10 ms more for each 100 images, its moments by
  quadrature), and the first call compiles (9 s for DTI, 94 s for DKI). With the sandwich only.
  Near a bound or at very low SNR the expansion fails: [`montecarlo`](@ref) is the reference
  there.
- `cov`: the covariance, `:sandwich` (default) or `:biased`. The sandwich is the covariance of
  the least-squares fit itself (what EQUIP's fit achieves; the misspecified CRB); `:biased` is
  Eq. 3 of Dortch et al., MRM 2018, a bound for any estimator with the same bias gradient. Both
  are the classical CRLB σ²(JᵀJ)⁻¹ when nothing fixed is wrong, and equal each other when the
  fit is exact (as many observations as free parameters); otherwise `:biased` ≤ `:sandwich`.
- Sweeps: `snr = [50, 100, 200]` (several noise levels), `vary = (kmf = 5:2.5:20,)` (several
  true values of a parameter; several parameters in one named tuple, `(kmf = 5:5:20, Sm =
  [0.78, 0.88])`, every combination). The fit stays the scenario's, so with `kmf = 12.5` this is
  the bias of that assumption against the true kmf (Dortch 2018 Fig. 2B). Every combination is
  computed, the first keyword varying slowest; the result is a [`Sweep`](@ref), with a table in
  `s.rows`. A derived quantity too,
  when the truth is given by derived quantities ([`fromderived`](@ref)): `crlb(m, (S0 = 1000.0,
  MD = 0.8e-3, FA = 0.7, direction = (1, 0, 0)); snr = 50, vary = (FA = 0.2:0.1:0.9,))`, the
  others held as given (here MD and the direction).
- Fits side by side: scenarios by name, `crlb(m, (fixed = Scenario(m, θ), free = Scenario(m, θ;
  kmf = Free())); snr = 200)`: one more axis of the sweep (the last, so a table has the fits of
  one case next to each other).
- A set of scenarios from [`scenarios`](@ref) (tissues, a box of true values, or both): one
  result per scenario, the set's settings as the sweep's (`tissue`, the varied values), after
  the noise levels when `snr` is a vector: `crlb(m, scenarios(QMTSIR, tissues; kmf = 12.5);
  snr = 200)`. Its truths are the set's (`vary` and `simulate_with` are not taken).
- The model's derived quantities ([`derived`](@ref): DTI's MD, FA, AD, RD and V1, DKI's MK,
  AK, RK and MKT), after the parameters in each named tuple: g(θ̂) the noise-free fit's value,
  g(θ̂) − g(truth) the bias, the SD by the delta method, √(∇g·C·∇gᵀ) with C the parameters'
  covariance and ∇g from dual numbers through `derived`. First order in the noise, as the
  parameters'; with `secondorder = true`, the noise's own bias of a nonlinear g too (FA's at
  low SNR, above). That SD can be far off where the parameters' holds: for a quantity that
  follows D's principal eigenvector (DKI's AK, 22% short in a crossing at SNR 100) or one near
  isotropy (FA, up to 15% long in grey matter at SNR 50); `draws` (below) and
  [`montecarlo`](@ref) measure them (docs/validation.md, DTI and DKI against DIPY). Where
  `derived` has no derivative, NaN: DTI's
  AD, RD and V1, and DKI's AK and RK, where λ1 = λ2 (the principal direction is not defined);
  DKI's MK and RK where two of D's eigenvalues are equal and W is not symmetric about the third
  axis (the truths `nominal` makes from derived quantities are symmetric: finite there).
- `draws = 2000`: the derived quantities (and [`propagate`](@ref)'s, from this result) at 2000
  draws of the parameters from crlb's Gaussian, in place of the delta method: centred on the
  noise-free fit (plus the noise's bias with `secondorder`), with crlb's covariance; each
  quantity's bias the draws' mean less its true value, its SD theirs. Not first order in the
  quantity: its curvature is in its bias (FA's rise near isotropy, which the first order leaves
  out: the example below) and its spread is its own (DKI's AK in a crossing, 22% short by the
  delta method at SNR 100). Against the fits of the validation's DTI and DKI cases, within 4
  standard errors but for one SD of 72 at SNR 20, where the delta method is up to 58% off
  (docs/guide.md, "Derived quantities by draws"). At low SNR, with `secondorder = true` (the
  parameters' own noise bias moves the centre). The parameters' numbers are unchanged. The same
  draws every call (one seed): about 1.6% sampling error in an SD at 2000. A quantity not finite
  at more than 1% of the draws: NaN. V1's components near the fold (z = 0) are the folded
  vectors', as [`montecarlo`](@ref)'s. About 3.5 ms a call for DTI, 9 ms for DKI. Not yet with
  `uncertain`.
- Data from another model: `simulate_with = m2 => θ2` (a model with as many observations, and
  every value of its parameters). The noise-free fit of `m` to `m2`'s signal gives the bias,
  against the scenario's truth, your reference values for `m`'s parameters (e.g. the long T2 of
  a bi-exponential tissue fitted mono-exponentially); `snr` is relative to `m2`'s scale
  parameter; `vary` changes `θ2`. The sandwich only: Eq. 3 needs the true model's derivatives
  with respect to `m`'s parameters.

A free parameter that ends on a bound in the noise-free fit is held there (SD 0; `c.onbound`). The
noisy fits are not held (they fall on one side of the bound), so its SD and the others' are too
small there: [`montecarlo`](@ref) measures them, and a protocol design scores such a protocol `Inf`.
Parameters the data cannot determine (a singular Jacobian) get SD `Inf`. The fit is the scenario's,
weighted or not (`weights = nex`, as for `fit`): with σ per observation or a full Σ, the sandwich is
the SD of the unweighted fit, H⁻¹J₀ᵀΣJ₀H⁻¹, or of the weighted one, H⁻¹J₀ᵀWΣWJ₀H⁻¹ (H with the
weights); with W = Σ⁻¹ and nothing fixed wrong, that is the bound (JᵀΣ⁻¹J)⁻¹, which `:biased` gives
for any fit (the weights change its ∇b, not F). Bounds hit by noisy fits and the noise beyond second
order (very low SNR) are not modelled: simulate and fit for those ([`montecarlo`](@ref)).

For many noise levels or truths with the same fit, make the setup once:
`c = CRLBCache(m, s; cov)`, then [`crlb!`](@ref)`(c, θ; snr)` (sweeps do this themselves).
Each step is a function of its own, for use alone or to check this one: [`noisecovariance`](@ref),
[`noisefree`](@ref), [`bias`](@ref), [`jacobian`](@ref), [`hessian`](@ref),
[`informationmatrix`](@ref), [`biasgradient`](@ref), [`sandwich`](@ref), [`biasedcrlb`](@ref).

```julia
m = QMTSIR(; SIR_4POINT...)
θ = nominal(m, :SIR_WM_I)                          # kmf = 5 in this tissue
crlb(m, θ; snr = 200)                              # kmf held at its true value: unbiased
c = crlb(m, θ; snr = 200, kmf = 12.5)             # the fit assumes kmf = 12.5: biased
c.bias.PSR, c.sd.PSR, c.relrmse.PSR
s = Scenario(QMTSIR, θ; kmf = 12.5)                # the same, made once,
crlb(m, s; snr = 200)                              # and judged under any protocol
crlb(QMTSIR(; SIR_5POINT...), θ; snr = 200, kmf = Free())   # kmf fitted: unbiased, larger SD
crlb.(Ref(m), [nominal(m, t) for t in (:SIR_WM_I, :SIR_GM)]; snr = 200)   # several tissues
crlb(m, θ; snr = 200, kmf = 12.5, vary = (kmf = 5:2.5:20,))  # the bias against the true kmf
crlb(T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015), (M0 = 1000.0, T1 = 1.0, B1 = 1.0);
     snr = 1000, B1 = 1.05, uncertain = (B1 = 0.03,))   # a B1 map 5% high, with a 3% SD
crlb(T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015), (M0 = 1000.0, T1 = 1.0, B1 = 1.0);
     snr = 100, secondorder = true)          # T1's noise bias, +0.026 s (montecarlo: +0.026)
md = DTI(b = [zeros(6); fill(1000.0, 30)], g = uniformdirections(36))   # 6 at b = 0
θd = (S0 = 1000.0, Dxx = 0.9e-3, Dyy = 0.82e-3, Dzz = 0.74e-3, Dxy = 0.0, Dxz = 0.0, Dyz = 0.0)
crlb(md, θd; snr = 20, draws = 2000)   # grey matter, FA: bias +0.045, SD 0.048 (montecarlo
                                       # +0.047, 0.048; the delta method 0, 0.063)
crlb(m, (assumed = s, exact = Scenario(m, θ)); snr = 200)   # side by side
te = 0.01:0.01:0.32
θb = (S0 = 1.0, fshort = 0.2, T2short = 0.02, T2long = 0.08)       # bi-exponential data,
crlb(T2Decay(TE = te), (S0 = 1.0, T2 = 0.08); snr = 100,           # fitted mono-exponentially
     simulate_with = T2BiexpDecay(TE = te) => θb)
```
"""
function crlb(m::MRIModel, θ::NamedTuple; snr = nothing, σ = nothing, Σ = nothing,
              averages = nothing, noise = nothing, averaging = nothing, cov::Symbol = :sandwich,
              vary = (;), simulate_with = nothing, uncertain = (;), secondorder::Bool = false,
              draws = nothing, changes...)
    # The scenario from the truth and the changes: every keyword that is not one of crlb's own,
    # as for `fit`.
    ch = _fitsettings("crlb", m, changes, (:snr, :σ, :Σ, :averages, :noise, :averaging, :cov,
                                           :vary, :simulate_with, :uncertain, :secondorder,
                                           :draws))
    return crlb(m, Scenario(m, θ; ch...); snr, σ, Σ, averages, noise, averaging, cov, vary,
                simulate_with, uncertain, secondorder, draws)
end

# From a scenario, fits side by side by name, or a set from `scenarios`.
function crlb(m::MRIModel, s::Union{Scenario,_Scenarios}; snr = nothing, σ = nothing,
              Σ = nothing, averages = nothing, cov::Symbol = :sandwich, vary = (;),
              simulate_with = nothing, noise = nothing, averaging = nothing,
              uncertain = (;), secondorder::Bool = false, draws = nothing)
    noise, averaging = _crlb_noise(_scenarios(s), noise, averaging, averages)
    foreach(x -> _check_protocol(m, x), _scenarios(s))
    vary = _varyaxes(vary)
    _check_simulate_with(simulate_with)
    ndraws = _checkdraws(draws, _hasuncertain(uncertain))   # (a new name: `resultof` captures it)

    # Uncertain inputs (diagnostics.jl): each scenario's leakage cache, made once
    unc(x) = _uncertain(m, x, uncertain; noise, simulate_with)
    fits = s isa Scenario ? (;) : s                # side by side: one more axis, by name
    if _issweep(snr, vary, fits)
        # A sweep (sweep.jl): one cache per scenario, reused for every noise level and truth
        settings = _sweep_settings(_datamodel(m, simulate_with), snr, vary, fits)
        byfit = s isa Scenario ? (one = s,) : s
        caches = map(x -> _CRLBCache(m, x, cov), byfit)
        uncs = map(unc, byfit)
        cacheof(st) = haskey(st, :fit) ? caches[st.fit] : caches.one
        uncof(st) = haskey(st, :fit) ? uncs[st.fit] : uncs.one

        # Numbers varied in the fitted model's truth: each setting's truth needs no second check
        # (`_crlb_varied!`); otherwise (a tie or a derived quantity varied, data from another
        # model) `crlb!` checks it
        numbers = simulate_with === nothing && _allnumbers(vary) &&
                  all(k -> haskey(parameters(m), k), keys(vary))
        function resultof(st)
            if numbers
                return _crlb_varied!(cacheof(st), _truth_of(st, _scenario_of(st, s), nothing);
                                     snr = _snr_of(st, snr), σ, Σ, averages, noise, averaging,
                                     uncertain = uncof(st), secondorder, draws = ndraws)
            end
            return crlb!(cacheof(st), _truth_of(st, _scenario_of(st, s), simulate_with);
                         snr = _snr_of(st, snr), σ, Σ, averages, noise, averaging,
                         simulate_with = _data_of(st, simulate_with), uncertain = uncof(st),
                         secondorder, draws = ndraws)
        end

        results = [resultof(st) for st in settings]
        return Sweep(settings, results, _rows(settings, results))
    end

    return crlb!(_CRLBCache(m, s, cov), s.truth; snr, σ, Σ, averages, noise, averaging,
                 simulate_with, uncertain = unc(s), secondorder, draws = ndraws)
end

# The `draws` keyword checked: `nothing` (the delta method) or a count of at least 2. Not yet with
# uncertain inputs: a derived quantity moves with an input directly too (Sm with B1), which draws
# of the parameters alone leave out.
function _checkdraws(draws, withinputs::Bool)
    draws === nothing && return nothing
    (draws isa Integer && draws >= 2) || throw(ArgumentError("`draws`: how many draws of the " *
        "parameters from crlb's Gaussian the derived quantities are computed from, an integer " *
        "of at least 2 (2000 gives their SDs to about 1.6%), got $(repr(draws))"))
    withinputs && throw(ArgumentError("`draws` with `uncertain`: not yet"))
    return Int(draws)
end

# Whether `uncertain` names any input (`(;)`, the default, names none).
_hasuncertain(u) = !(u === nothing || isempty(u))

# The data's noise, `noise`: `:gaussian` (real-valued data; the default for a least-squares fit)
# or `:rician` (magnitude images: the default, and the only choice, for a fit with likelihood =
# :rician). Fits side by side are judged on the same data: Rician for all if one of them is a
# Rician fit. `averaging` as `simulate` takes it: with Rician noise and `averages`, how they
# were combined.
function _crlb_noise(ss, noise, averaging, averages)
    rician = any(_isricianfit, ss)
    noise === nothing && (noise = rician ? :rician : :gaussian)
    noise in (:gaussian, :rician) || throw(ArgumentError("`noise` is the data's: :gaussian " *
        "(real-valued data; the default) or :rician (magnitude images), got $(repr(noise))"))
    rician && noise === :gaussian && throw(ArgumentError("a fit with likelihood = :rician fits " *
        "magnitude data, whose noise is :rician"))
    averaging = _checked_averaging(averaging, noise, averages)
    rician && averaging === :magnitude && throw(ArgumentError("a fit with likelihood = :rician " *
        "of magnitude-averaged data (the mean of NEX Rician values is not Rician): not yet"))
    return noise, averaging
end

# Whether a scenario or a cache is a fit with likelihood = :rician.
_isricianfit(s::Scenario) = s.likelihood === :rician
_isricianfit(c::CRLBCache) = c.rician !== :none

"""
    crlb!(c::CRLBCache, truth; snr or σ or Σ, averages, noise, averaging,
          simulate_with, secondorder, draws) -> CRLBResult

[`crlb`](@ref) with the fit and the covariance already in a [`CRLBCache`](@ref): for many noise
levels or truths with the same fit, the setup is made once. The fit stays the cache's: with a
truth other than its scenario's, that same fit is judged against it.

```julia
using EQUIP: CRLBCache, crlb!   # public, not exported

m = QMTSIR(; SIR_4POINT...)
c = CRLBCache(m, nominal(m, :SIR_WM_I); kmf = 12.5)
cs = [crlb!(c, nominal(m, :SIR_WM_I); snr) for snr in (50, 100, 200)]
```
"""
function crlb!(c::CRLBCache, truth::NamedTuple; snr = nothing, σ = nothing, Σ = nothing,
               averages = nothing, noise = nothing, averaging = nothing, simulate_with = nothing,
               uncertain = nothing, secondorder::Bool = false, draws = nothing)
    _check_simulate_with(simulate_with)
    # (`uncertain` here is what `crlb` makes from its keyword, with the scenario's leakage cache;
    # a cache alone has no scenario to make one from.)
    uncertain isa NamedTuple && throw(ArgumentError("`uncertain`: give it to `crlb(m, θ; ...)` " *
        "or `crlb(m, s; ...)`, which make the leakage cache it needs from the scenario"))
    draws = _checkdraws(draws, uncertain !== nothing)

    # The data's noise; Eq. 3 needs the data to be the fitted model's own
    noise, averaging = _crlb_noise((c,), noise, averaging, averages)
    ownmodel = simulate_with === nothing && noise === :gaussian   # the data the fitted model's
    ownmodel || !c.biased || throw(ArgumentError("with data from another model " *
        "(`simulate_with`, or the Rician mean of magnitude data, `noise = :rician`), the " *
        "sandwich only: Eq. 3 needs the true model's derivatives with respect to the fitted " *
        "model's parameters"))

    # The data: from the model at `truth`, or from another model (`simulate_with = m2 => θ2`),
    # with `truth` then the reference values the fit is judged against; `snr` is relative to
    # the data's scale parameter. Either may be given by derived quantities (`fromderived`).
    truth = _fromderived(c.model, truth, _parameternames(c))
    dm, dt = _datasource(c.model, truth, simulate_with)
    t = _crlb_truth(c.model, truth)                  # checked; in the kernel's form
    Σn = noisecovariance(dm, dt; snr, σ, Σ, averages)

    # Two calls rather than one with `_secondorder(c, secondorder)` (`nothing` or the type): each
    # then has a concrete type, so the default compiles the noise bias away with no dispatch on it
    # (docs/design.md, "Step 8, built and measured")
    if _secondorder(c, secondorder) === nothing
        return _crlbresult(c, truth, t, dm, dt, Σn, Σ, simulate_with, averages, noise, averaging,
                           uncertain, nothing, draws)
    end
    return _crlbresult(c, truth, t, dm, dt, Σn, Σ, simulate_with, averages, noise, averaging,
                       uncertain, _SecondOrder(), draws)
end

# Every parameter's name, from the cache's types (its free ones and its fixed ones): known when
# compiling, where `keys(parameters(m))` would build the model's roles on every call.
_parameternames(c::CRLBCache{F}) where {F} = (F..., keys(c.fixed)...)

# One setting of a sweep: `truth` is a scenario's truth (checked when the scenario was made: in
# model order, every parameter, no roles, no maps) with numbers in place of the varied values,
# so it goes to the kernel's form without being checked again. The sweep takes this path only
# when every varied value is a number and the data are the fitted model's own.
function _crlb_varied!(c::CRLBCache, truth::NamedTuple; snr, σ, Σ, averages = nothing,
                       noise = :gaussian, averaging = nothing, uncertain = nothing,
                       secondorder::Bool = false, draws = nothing)
    Σn = noisecovariance(c.model, truth; snr, σ, Σ, averages)
    if _secondorder(c, secondorder) === nothing   # (two calls: concrete types, as in crlb!)
        return _crlbresult(c, truth, map(_tie, truth), c.model, truth, Σn, Σ, nothing, averages,
                           noise, averaging, uncertain, nothing, draws)
    end
    return _crlbresult(c, truth, map(_tie, truth), c.model, truth, Σn, Σ, nothing, averages,
                       noise, averaging, uncertain, _SecondOrder(), draws)
end

# Whether every value varied is a number (not a tie).
_allnumbers(vary) = all(x -> x isa Real, Iterators.flatten(values(vary)))

# The kernel. Its pieces (derivatives.jl) are inlined into it at every P, so it compiles to one
# function; docs/decisions.md has the compile times, DKI's 22 parameters included.
"""
    _crlb!(c, m, t, σ²[, dm, dt]) -> (; fit, truth, bias, cov, status, sse, pinned, exact, H, G, ∇b)

The kernel of [`crlb`](@ref), without allocation: the noise-free fit's values θ̂, the true free
values, the bias, the covariance (an `SMatrix`; `Inf` for parameters the data cannot determine,
0 for those on a bound), the noise-free fit's status and weighted sum of squares, which
parameters are on a bound (held there), whether the fit was exact, H and J₀ᵀJ₀ at θ̂, and ∇b
(Eq. 3 only; `NaN` otherwise). `m`
may be another protocol than the cache's, with as many observations and Float64 acquisition
values (static vectors work), as a protocol optimizer needs. `t` from `_crlb_truth`, `σ²` a
number, a vector (one variance per observation) or a `_FullNoise` (`_kernelnoise`). With `dm`
and `dt` the data come from another model (the sandwich only).
"""
_crlb!(c::CRLBCache, m::MRIModel, t::NamedTuple, σ2) = _crlb!(c, m, t, σ2, m, t)

# With the data's model and truth: the fitted model's own (above), or another's.
function _crlb!(c::CRLBCache{F,P,T}, m::MRIModel, t::NamedTuple, σ2, dm::MRIModel,
                dt::NamedTuple) where {F,P,T}
    # ① The noise-free fit θ̂, from the truth's free values θt. A parameter it leaves on a bound
    #    is held there: masked by u below (u = 0 for it, 1 for the others).
    θ̂, θt, r = noisefree!(c, m, t, dm, dt)
    pinned = map(_near, θ̂, c.lower) .| map(_near, θ̂, c.upper)
    u = map(p -> ifelse(p, zero(T), one(T)), pinned)

    # ② The Hessian of the fit's cost at θ̂ (and J₀ᵀJ₀). When the fit is exact the residual's
    #    curvature is 0 and first-order duals suffice. Held parameters: rows and columns masked,
    #    1 on the diagonal, so H⁻¹ leaves them be. When the fit stopped at its start with a
    #    residual of exactly 0 (nothing fixed is wrong, the usual unbiased case), the solver's one
    #    evaluation there already holds the rows of J₀ (the same model, point, fixed values and
    #    duals): copied, not evaluated again.
    exact = r.sse <= _EXACT^2 * _sumsq(c.y, c.w)      # (weighted: Σwr² against Σwy²)
    atstart = r.iterations == 0 && iszero(r.sse) && θ̂ == r.θ
    H, G = atstart ? _startrows!(c) : hessian!(c, m, θ̂, exact)
    rows = exact ? c.jbuf : c.hbuf                   # J₀'s rows: first-order or nested duals
    Hm = (u * u') .* H + Diagonal(one(T) .- u)
    nan = fill(T(NaN), SMatrix{P,P,T})
    out(C, ∇b) = (fit = θ̂, truth = θt, bias = θ̂ - θt, cov = C, status = r.status,
                  sse = r.sse, pinned, exact, H, G, ∇b)

    # ③ Can the data determine the parameters? Fewer observations than parameters to estimate,
    #    nearly dependent columns of J₀ (`_determined`), or H not positive definite: Inf (no
    #    negative variance hidden by abs(), as in the MATLAB code).
    N = _ncounted(c)                                 # (weighted: the positive weights)
    _, okH = _cholesky(Hm)
    determined0 = N >= count(!, pinned) && _determined(G, u) && okH
    determined0 || return out(_infcov(u), nan)

    # ④ The covariance. The sandwich, H⁻¹(J₀ᵀΣJ₀)H⁻¹ ... A negative variance in it means H was
    #    singular but for rounding, its inverse meaningless: Inf, as for an exactly singular one.
    #    The pivots `_determined` tests carry that rounding too, and can sit just above its
    #    threshold (biexponential T2 at three distinct echo times, four parameters), where a
    #    protocol search would take the negative values as its best.
    if !c.biased
        M = meat(rows, σ2, u, c.w)                   # J₀ᵀWΣWJ₀
        C = sandwich(Hm, M)
        all(j -> C[j, j] >= 0, 1:P) || return out(_infcov(u), nan)
        return out(C, nan)
    end

    #    ... or Eq. 3: J_t (the true signal's Jacobian at the truth, in `c.fitbuf`), the bias
    #    gradient ∇b = H⁻¹J₀ᵀJ_t − I, and F = J_tᵀΣ⁻¹J_t.
    attruth!(c.fitbuf, c, m, t, θt)

    K = crossgram(rows, c.fitbuf, u, c.w)
    ∇b = biasgradient(Hm, K)
    Fm = information(c.fitbuf, σ2)
    _, okF = _cholesky(Fm)
    determinedt = N >= P && _determined(Fm, ones(SVector{P,T})) && okF
    determinedt || return out(_infcov(u), ∇b)
    return out(biasedcrlb(∇b, Fm), ∇b)
end

# The kernel, then its numbers as a CRLBResult: named tuples by quantity, then parameter. A
# separate function (a "function barrier") so that F and P are known types here.
function _crlbresult(c::CRLBCache{F,P,T}, truth, t, dm, dt, Σn, Σ, simulate_with,
                     averages = nothing, noise = :gaussian, averaging = nothing,
                     unc = nothing, so = nothing, draws = nothing) where {F,P,T}
    ricianmagnitudes = c.rician !== :none || noise === :rician
    ricianmagnitudes && _refuse_ricianmean(dm)       # Rician noise on the data's model
    if simulate_with === nothing                     # the data's model and truth
        dmT, dtt = c.mT, t
    else
        dmT, dtt = _with_precision(dm, Float64), _crlb_truth(dm, dt)
    end

    if c.rician !== :none                            # a fit with likelihood = :rician (below)
        σ2r, dmr = _rician!(c, simulate_with === nothing ? c.mT.model : dmT, dtt, Σn)
        return _crlbresult(c, truth, t, dmr, dtt, Σn, Diagonal(σ2r), σ2r, Σ, simulate_with,
                           averages, noise, averaging, unc, so, draws)
    elseif noise === :rician                         # least squares on magnitude data (below)
        σ2r, dmr = _riciandata(dmT, dtt, Σn, averages, averaging)
        return _crlbresult(c, truth, t, dmr, dtt, Σn, Diagonal(σ2r), σ2r, Σ, simulate_with,
                           averages, noise, averaging, unc, so, draws)
    end

    # Least squares on data with Gaussian noise
    return _crlbresult(c, truth, t, dmT, dtt, Σn, Σn, _kernelnoise(Σn, P), Σ, simulate_with,
                       averages, noise, averaging, unc, so, draws)
end

# The rest, given the kernel's noise σ2 (and Σk, the same as a matrix) and the data's model: a
# function of its own, so that each branch above calls it with concrete types (a function
# barrier: the Rician branch's σ2 is a vector, least squares' often a number).
function _crlbresult(c::CRLBCache{F,P,T}, truth, t, dmT, dtt, Σn, Σk, σ2, Σ, simulate_with,
                     averages, noise, averaging, unc, so, draws) where {F,P,T}
    # The kernel; a maximum-likelihood fit with something wrong then moved on to the likelihood's
    # pseudo-truth (`_mlpseudotruth`). Uncertain inputs: their covariance added to the image
    # noise's (diagnostics.jl), before anything is computed from it (SD, RMSE, the derived
    # quantities' delta method). `k` is assigned once: `rel` below captures it, and a captured
    # variable that is reassigned is boxed, which slows every call.
    k0, mlinfo = _mlpseudotruth(c, _crlb!(c, c.mT, t, σ2, dmT, dtt), Σn)
    D = unc === nothing ? nothing : _inputleakage(unc, t, k0.cov)   # dθ̂/dc, P × K (or nothing)
    k = D === nothing ? k0 : merge(k0, (cov = k0.cov + D * unc.V * D',))

    # The noise's own bias to second order (`secondorder = true`, below), from the image noise's
    # covariance alone (k0's), added to the noise-free fit's: Box's for a least-squares fit
    # (`:mean`'s too, on the Rician mean with the Rician variance), Cox and Snell's for the
    # maximum-likelihood one
    if so === nothing
        b2 = nothing
    elseif c.rician === :ml
        b2 = _mlnoisebias(c, k0, sqrt.(diag(Σn)))
    else
        b2 = _noisebias(c, k0, Σk)
    end

    # The parameters' bias, SD and RMSE
    bias = b2 === nothing ? k.bias : k.bias + b2
    sd = sqrt.(diag(k.cov))
    rmse = sqrt.(bias .^ 2 .+ sd .^ 2)
    nt(x) = NamedTuple{F}(Tuple(x))
    rel(x) = x ./ abs.(k.truth)

    info, observed = mlinfo === nothing ? _informations(c, k, σ2, Σk) : mlinfo
    onbound = Symbol[F[j] for j in 1:P if k.pinned[j]]

    # The model's derived quantities after the parameters (`_derivedcrlb`, below); the
    # parameters alone for a model that derives none.
    q = (fit = nt(k.fit), bias = nt(bias), sd = nt(sd), rmse = nt(rmse),
         relbias = nt(rel(bias)), relsd = nt(rel(sd)), relrmse = nt(rel(rmse)))
    g = _derivedcrlb(c, k, truth, b2, k0.cov, D === nothing ? nothing : (unc, D), draws)
    q = g === nothing ? q : map(merge, q, Base.structdiff(g, NamedTuple{(:noisebias,)}))

    # The noise's own bias, kept apart too: the parameters', then the derived quantities'
    if b2 === nothing
        nb = nothing
    elseif g === nothing
        nb = nt(b2)
    else
        nb = merge(nt(b2), g.noisebias)
    end

    # :wmean with a residual is not predicted (above `_rician_crlbcache`): NaN, from the noise-free
    # fit on, the derived quantities' too (montecarlo measures it)
    cov = Matrix(k.cov)
    if c.rician === :wmean && !k.exact
        q = map(_nans, q)
        fill!(cov, NaN)
        fill!(info, NaN)
        fill!(observed, NaN)
    end

    return CRLBResult(q.fit, q.bias, q.sd, q.rmse, q.relbias, q.relsd, q.relrmse,
                      cov, k.G, onbound, k.status,
                      c.biased ? :biased : :sandwich, sqrt.(diag(Σn)), truth,
                      map(_untie, c.fixed), c.model, simulate_with,
                      Σ === nothing ? nothing : Matrix{Float64}(Σ), info, observed,
                      averages === nothing ? nothing : _averages(averages, length(c.y)),
                      c.w === nothing || c.rician !== :none ? nothing : copy(c.w), c.rician,
                      noise, averaging, unc === nothing ? nothing : unc.sd, nb, draws)
end

# A least-squares fit of magnitude data (`noise = :rician`): the data's mean is the Rician mean of
# the data model's signal, RicianMean(dm; σ), whose noise-free fit gives the floor's bias, and
# their noise the Rician variance, the sandwich's SD. With `averages`: averaged as complex images
# (the scanner's), Rician with σ/√NEX (the floor falls); as magnitudes (a spherical mean over
# directions is one), the mean of NEX Rician values with one average's σ (the floor stays), its
# variance Var|y|/NEX. Σn holds σ²/NEX.
function _riciandata(dm, dt, Σn, averages, averaging)
    isdiag(Σn) || throw(ArgumentError("`noise = :rician`: independent noise only (`snr` or " *
        "`σ`, not a full `Σ`)"))
    s = sqrt.(diag(Σn))
    a = similar(s)
    signal!(a, dm, _resolve_ties(dt))
    a .= abs.(a)

    if averaging === :magnitude
        σ1 = s .* sqrt.(_averages(averages, length(s)))     # one average's σ
        return ricianvar.(a, σ1) ./ _averages(averages, length(s)), RicianMean(dm, σ1)
    end
    return ricianvar.(a, s), RicianMean(dm, s)
end

# --- crlb of a fit with likelihood = :rician -----------------------------------------------------

# On magnitude data with Rician noise (src/fit/rician.jl), by the same kernel. First order in the
# noise, as crlb is, each method is a least-squares fit the kernel already knows:
#
#   :mean    least squares on the Rician mean: the model RicianMean(m; σ), the data's mean
#            RicianMean(dm; σ) (with a wrong fixed value, the noise-free fit to it gives the
#            bias: least squares' expected cost is least there), the noise Var|y| =
#            ricianvar(A*, σ) at the true magnitudes A*: the sandwich H⁻¹J₀ᵀVJ₀H⁻¹
#   :wmean   the same, weighted by 1/Var: (J₀ᵀV⁻¹J₀)⁻¹ when nothing is wrong. The fit takes its
#            weights from its own previous values, the truth's when nothing is wrong; with a
#            residual they are not, which moves its answer, and they move with the noise, which
#            adds to its SD: not predicted, NaN (`_crlbresult`; montecarlo measures it)
#   :ml      maximum likelihood: the model's magnitude |S| fitted to the true |S*|, weighted by
#            the Rician information R(A*/σ)/σ², with the noise σ²/R: the sandwich is then
#            (Σ R/σ² JJᵀ)⁻¹, the inverse Rician information, `ricianbound`'s, when nothing is
#            wrong. With something wrong that fit is the likelihood's pseudo-truth to first order
#            in the misfit only (the expected score is R·(A − A*)/σ² near the truth, the
#            information-weighted gradient): moved on to it by `_mlpseudotruth`, below.
#
# The cache (`_rician_crlbcache`) holds the method's model; each call sets its σ (the data's,
# from `snr` or `σ`) and weights from the truth's magnitudes (`_rician!`).
function _rician_crlbcache(m, mT, roles, method, cov)
    _refuse_ricianmean(m)
    cov === :sandwich || throw(ArgumentError("crlb of a fit with likelihood = :rician: the " *
        "sandwich only (`cov = :sandwich`); Eq. 3 is a bound for least-squares fits"))
    n = nobs(mT)
    fm = method === :ml ? _Magnitude(mT) : RicianMean(mT, ones(n))
    spec = _spec(mT, roles, Float64, method === :mean ? nothing : ones(n))
    return _crlbcache(m, fm, spec, false, method)
end

# One call's noise for the kernel (one variance per observation) and the data's model: σ the
# data's (independent noise only), A* the true magnitudes of `dbase` at `dt`.
function _rician!(c::CRLBCache, dbase, dt, Σn)
    isdiag(Σn) || throw(ArgumentError("crlb of a fit with likelihood = :rician: independent " *
        "noise only (`snr` or `σ`, not a full `Σ`)"))
    σ = sqrt.(diag(Σn))
    all(>(0), σ) || throw(ArgumentError("crlb of a fit with likelihood = :rician: the noise SD " *
        "must be > 0 at every observation (the magnitude's floor is set by it)"))
    a = similar(σ)
    signal!(a, dbase, _resolve_ties(dt))
    a .= abs.(a)

    if c.rician === :ml
        R = _ricianRtable.(a ./ σ)
        c.w .= R ./ σ .^ 2                           # the information; 0 where A* = 0
        σ2 = [r > 0 ? s^2 / r : s^2 for (r, s) in zip(R, σ)]
        return σ2, _Magnitude(dbase)
    end

    # :mean and :wmean
    c.mT.σ .= σ                                      # the fitted RicianMean's σ
    v = ricianvar.(a, σ)
    c.rician === :wmean && (c.w .= 1 ./ v)
    return v, dbase === c.mT.model ? c.mT : RicianMean(dbase, copy(σ))
end

# The pseudo-truth's Newton steps: at most so many, and settled when the next step would be below
# 1e-8 SD (its squared length in the information's metric, the Newton decrement, below 1e-16).
const _ML_STEPS = 20
const _ML_DONE = 1e-16

# A maximum-likelihood fit with something wrong (a fixed value, or data from another model): the
# kernel's noise-free fit θ0 is the likelihood's pseudo-truth to first order in the misfit only.
# Near the floor, where the Rician score is curved in the amplitude, it can be half an SD away
# (docs/decisions.md). The pseudo-truth θ* is where the expected score is zero; Newton's steps
# from θ0 reach it. With uᵢ, vᵢ the Rician log-likelihood's first two derivatives in Aᵢ (their
# moments over the data from `_ricianmoments`, as `_mlnoisebias` below) and Jᵢ = ∇Aᵢ:
#
#   θ ← θ − H⁻¹ Σᵢ E[uᵢ]Jᵢ,   H = Σᵢ (E[vᵢ]JᵢJᵢᵀ + E[uᵢ]∇²Aᵢ), the expected log-likelihood's Hessian
#
# and at θ* the SD is the misspecified sandwich H⁻¹KH⁻¹, K = Σᵢ Var(uᵢ)JᵢJᵢᵀ. A bound holds a
# parameter only while the likelihood's slope there points out of the range (`_heldbybound`),
# rechecked at every step: θ0, a least-squares fit, can reach a bound the likelihood's optimum
# does not. The steps stop where the next one would be below the tolerance, so the sandwich uses
# the derivatives at the point accepted. Returns the kernel's result with fit, bias, cov, pinned,
# H (−H above) and G (Σᵢ R(A*ᵢ/σᵢ)/σᵢ² JᵢJᵢᵀ, the kernel's) at θ*, and the information matrices
# (the expected one G: the Rician information at the true magnitudes, with J at θ*, which is
# neither K nor the fitted distribution's information; the observed one −H), marked not exact
# (`_mlnoisebias` then uses the expected score); for any other fit, an exact one (nothing wrong:
# θ0 is θ*, `_mlexact`) or one the data cannot determine, the kernel's and `nothing`. When the
# steps fail (H not negative definite, or no convergence), the kernel's with status Failed, which
# the display flags. Allocating: the moments by quadrature.
function _mlpseudotruth(c::CRLBCache{F,P,T}, k, Σn) where {F,P,T}
    misspecifiedml = c.rician === :ml && !_mlexact(c, k) && all(isfinite, k.cov)
    misspecifiedml || return k, nothing
    σ = sqrt.(diag(Σn))
    gsig, hess = _signalfunctions(c)
    N = length(c.y)

    # At θ, over every free parameter: the expected score (the expected log-likelihood's
    # gradient), its Hessian (negative definite at a maximum), the score's covariance K, and J
    function expected(θ)
        A = gsig(θ)
        J = ForwardDiff.jacobian(gsig, θ)
        H2 = hess(θ)
        mo = [_ricianmoments(A[i] / σ[i], c.y[i] / σ[i]) for i in 1:N]
        score = sum(mo[i].u / σ[i] * J[i, :] for i in 1:N)
        hessian = sum(mo[i].v / σ[i]^2 * J[i, :] * J[i, :]' + mo[i].u / σ[i] * H2[i, :, :]
                      for i in 1:N)
        K = sum(mo[i].uu / σ[i]^2 * J[i, :] * J[i, :]' for i in 1:N)
        return score, hessian, K, J
    end

    # Newton's steps over the parameters no bound holds, each step's derivatives at its own θ:
    # settled where the next step would be below the tolerance (the Newton decrement), θ kept
    θ = Vector{Float64}(k.fit)
    score, hessian, K, J = expected(θ)
    held = _heldbybound(θ, score, c.lower, c.upper)
    settled = false
    for _ in 1:_ML_STEPS
        U = findall(!, held)
        HU = Symmetric(hessian[U, U])
        isposdef(-HU) || break
        δ = -(HU \ score[U])
        settled = -inner(δ, HU * δ) <= _ML_DONE
        settled && break
        θ[U] = clamp.(θ[U] .+ δ, c.lower[U], c.upper[U])
        score, hessian, K, J = expected(θ)
        held = _heldbybound(θ, score, c.lower, c.upper)
    end
    settled || return merge(k, (status = Failed,)), nothing

    # The sandwich over the parameters no bound holds (0 for those held, as the kernel's)
    U = findall(!, held)
    C = zeros(P, P)
    HUi = inv(hessian[U, U])
    C[U, U] = _sym(HUi * K[U, U] * HUi)
    G = _sym(sum(c.w[i] * J[i, :] * J[i, :]' for i in 1:N))
    observed = _sym(-hessian)
    k = merge(k, (fit = SVector{P,T}(θ), bias = SVector{P,T}(θ) - k.truth,
                  cov = SMatrix{P,P,T}(C), pinned = SVector{P,Bool}(held),
                  H = SMatrix{P,P,T}(observed), G = SMatrix{P,P,T}(G), exact = false))
    return k, (Matrix(G), Matrix(observed))
end

# Whether the kernel's fit is exact for the likelihood too. The kernel's test is weighted, and an
# observation near a null weighs almost nothing (R → 0 as the true magnitude → 0, and rounding
# can leave it a little above 0), so a fit can pass that test while missing the magnitude there.
# A fit that matches every magnitude makes the likelihood's expected score 0, so it is then the
# likelihood's optimum; near a null the weighted test cannot show that match. So exact when the
# weighted fit is and the unweighted residual, over every observation, is 0 too (to `_EXACT`).
# In the exact case `c.jbuf` holds the fit's values.
function _mlexact(c::CRLBCache, k)
    k.exact || return false
    r = zero(eltype(c.y))
    for i in eachindex(c.y)
        r += abs2(_val(c.jbuf[i]) - c.y[i])
    end
    return r <= _EXACT^2 * _sumsq(c.y, nothing)
end

# The parameters a bound holds at θ, for `_mlpseudotruth`: on a bound, with the expected score
# (the likelihood's slope) pointing out of the range or flat. A slope pointing back in releases
# the parameter, whichever bound θ reached first.
function _heldbybound(θ, score, lower, upper)
    atlower = _near.(θ, lower) .& (score .<= 0)
    atupper = _near.(θ, upper) .& (score .>= 0)
    return atlower .| atupper
end

# The information matrices at θ̂, over every free parameter: the Fisher (expected) J₀ᵀΣ⁻¹J₀, and
# the observed, the Hessian of the negative log-likelihood of the noise-free data, which adds
# Σᵢ wᵢ∇²gᵢ, w = Σ⁻¹r₀; they agree when the fit is exact (r₀ = 0). With one σ, the observed one is
# H/σ². For :ml, the kernel's own G and H, weighted by the Rician information R/σ²: rebuilt here
# from σ2 = σ²/R they would count an observation whose true magnitude is 0 (R = 0, no
# information), where σ2 holds σ² as a stand-in.
function _informations(c::CRLBCache, k, σ2, Σk)
    c.rician === :ml && return Matrix(k.G), Matrix(k.H)
    rows = k.exact ? c.jbuf : c.hbuf
    info = Matrix(information(rows, σ2))
    k.exact && return info, copy(info)
    w = Σk \ ([_val(d) for d in c.hbuf] .- c.y)          # Σ⁻¹r₀
    return info, Matrix(_sym(info + curvature(c.hbuf, w)))
end

# A named tuple of NaN in place of its numbers (a quantity crlb does not predict).
_nans(x::NamedTuple) = map(_ -> NaN, x)

# The model's derived quantities (its `derived` hook, e.g. DTI's MD and FA), each g a function
# of the parameters, as crlb reports the parameters themselves:
#
#   the noise-free fit's value   g(θ̂)            (θ̂ with the fit's fixed values, ties followed)
#   the bias                     g(θ̂) − g(θ)     (θ the truth: exact for what the fit assumes)
#   the SD (the delta method)    √diag(∇g·C·∇gᵀ), ∇g = ∂g/∂θ at θ̂ over the free parameters
#
# C is the parameters' covariance (sandwich or Eq. 3), so the SD is first order in the noise, as
# theirs; so is the bias, unless `secondorder` adds the noise's own, ∇g·b2 + ½tr(∇²g·C0) (FA's
# noise bias at low SNR; `_derivednoisebias`), as it adds the parameters'. ∇g by dual
# numbers through `derived` (no allocation: P partials, static matrices); NaN where `derived`
# is not differentiable (a repeated eigenvalue: AD and V1 where λ1 = λ2). The parameters on a
# bound have C's rows 0, so they add nothing; when the data cannot determine the parameters
# (C is Inf), neither the derived quantities (SD Inf). `nothing` for a model that derives none:
# known from the model's type, so the branch costs nothing when compiling for it. With `draws`,
# the bias and SD at draws of the parameters instead (`_drawn`, below).
function _derivedcrlb(c::CRLBCache{F,P,T}, k, truth, b2 = nothing, C0 = nothing,
                      inputs = nothing, draws = nothing) where {F,P,T}
    g(θ) = derived(c.mT, _params(Val(F), θ, c.fixed))
    ĝ = g(k.fit)
    ĝ === nothing && return nothing
    _check_derivednames(c.model, ĝ)
    G = keys(ĝ)
    gt = map(Float64, derived(c.mT, map(float, resolve(c.model, truth))))   # at the truth

    # By draws (below); where C is Inf, as without them
    if draws !== nothing && all(isfinite, k.cov)
        return _derivedbydraws(g, map(Float64, ĝ), gt, k.fit, b2, k.cov, draws)
    end

    # The delta method
    ∇g = ForwardDiff.jacobian(θ -> SVector(values(g(θ))), k.fit)          # length(G) × P

    # The SD: the delta method, with the uncertain inputs' part when given
    sd = if !all(isfinite, k.cov)
        fill(Inf, SVector{length(G),Float64})
    elseif inputs === nothing
        sqrt.(max.(diag(∇g * k.cov * ∇g'), 0))
    else
        # Uncertain inputs (`uncertain`): an input's error c moves a derived quantity q(θ̂, c)
        # through the fit, ∇g·D (D = dθ̂/dc, the leakage), and directly, ∇c q, as Sm moves with
        # B1 with nothing fitted between: Cov q = ∇g C0 ∇gᵀ + A V Aᵀ, A = ∇g·D + ∇c q. Without
        # a direct part (MPF, from PSR alone) the same as ∇g·cov·∇gᵀ, cov = C0 + D V Dᵀ.
        unc, D = inputs
        C = _fixednames(unc.lc)
        fixedat(cv) = merge(c.fixed, NamedTuple{C}(Tuple(cv)))          # the inputs at cv
        q(cv) = SVector(values(derived(c.mT, _params(Val(F), k.fit, fixedat(cv)))))
        ∇c = ForwardDiff.jacobian(q, SVector(map(n -> Float64(c.fixed[n]), C)))   # length(G) × K
        A = ∇g * D + ∇c
        sqrt.(max.(diag(∇g * C0 * ∇g' + A * unc.V * A'), 0))
    end
    ĝ = map(Float64, ĝ)

    # With `secondorder = true` (b2: the parameters' second-order noise bias; C0: the image
    # noise's covariance), each derived quantity's own: ∇q·b2 + ½ tr(∇²q C0) (below)
    nb = nothing
    if b2 !== nothing
        nb = NamedTuple{G}(Tuple(_derivednoisebias(g, k.fit, ∇g, b2, C0)))
    end
    s = NamedTuple{G}(Tuple(sd))
    e = _quantityerrors(ĝ, gt, s, nb)
    return (fit = ĝ, bias = e.bias, sd = s, rmse = e.rmse, relbias = e.relbias,
            relsd = e.relsd, relrmse = e.relrmse, noisebias = nb)
end

# The derived quantities by draws (`draws = n`, `_drawn` below), centred on the noise-free fit θ̂
# (with `secondorder`, plus the noise's bias b2): the draws' mean less ĝ is the noise's own bias,
# in `bias` always, kept apart in `noisebias` with `secondorder` (as the parameters' is).
function _derivedbydraws(g, ĝ, gt, θ̂::SVector{P}, b2, C, n) where {P}
    θc = SVector{P,Float64}(b2 === nothing ? θ̂ : θ̂ + b2)
    s, μ, _ = _bydraws(g, ĝ, θc, C, n)
    e = _quantityerrors(μ, gt, s, nothing)
    nd = b2 === nothing ? nothing : map(-, μ, ĝ)
    return (fit = ĝ, bias = e.bias, sd = s, rmse = e.rmse, relbias = e.relbias, relsd = e.relsd,
            relrmse = e.relrmse, noisebias = nd)
end

# The errors of quantities computed from the fit (named tuples by name), from their noise-free
# fit's values ĝ, true values gt, SDs s and the noise's own bias nb (or nothing): the bias,
# g(θ̂) − g(truth) with nb added, the RMSE √(bias² + SD²), and each relative to |truth|. Shared
# by the derived quantities above and `propagate`.
function _quantityerrors(ĝ, gt, s, nb)
    b = nb === nothing ? map(-, ĝ, gt) : map(+, map(-, ĝ, gt), nb)
    r = map((b, s) -> sqrt(b^2 + s^2), b, s)
    rel(x) = map((x, t) -> x / abs(t), x, gt)
    return (bias = b, rmse = r, relbias = rel(b), relsd = rel(s), relrmse = rel(r))
end

# --- The derived quantities by draws (`draws = n`) -----------------------------------------------

# The seed of the draws: any fixed number.
const _DRAWSEED = 1

# n draws of the free parameters from crlb's Gaussian, N(θc, C), each through g (a function of
# the free values that returns a named tuple of numbers): the quantities' mean and covariance over
# the draws, each draw θc + Lz with z standard normal and LLᵀ = C (`_drawfactor`, below). Not
# first order in g, as the delta method is: each quantity's own curvature is in its mean (FA's
# rise near isotropy) and its spread is g's at the draws (DKI's AK in a crossing). A quantity not
# finite at a draw (MK where a draw's tensor is not positive) is left out there; not finite at
# more than 1% of the draws, NaN (the Gaussian is a poor guide there: montecarlo). The same z
# every call (one seed), so the same answer twice, the same for `propagate` as for crlb, and
# nearby answers at nearby protocols, which a design compares.
function _drawn(g, θc::SVector{P,Float64}, C, n::Int) where {P}
    L = _drawfactor(C, Val(P))
    rng = Xoshiro(_DRAWSEED)
    Q = Matrix{Float64}(undef, length(g(θc)), n)            # a column per draw
    for j in 1:n
        Q[:, j] = SVector(values(g(θc + L * randn(rng, SVector{P,Float64}))))
    end
    G = size(Q, 1)
    μ = [_keptmean(Q, a) for a in 1:G]
    Cq = [_keptcov(Q, a, b) for a in 1:G, b in 1:G]
    return μ, Cq
end

# L with LLᵀ = C, for the draws: L = S·Lr, Lr the Cholesky factor of the correlation matrix
# S⁻¹CS⁻¹ (S the SDs) over the parameters with SD > 0. The correlations, not C itself: C's
# variances span some 17 orders in DKI (S0's against the kurtosis terms'), and a factor of C is
# accurate only to its largest; the correlations' to 1. Cholesky, not the eigenvectors: it is
# continuous in C, so the same z give nearby draws at nearby protocols, where the eigenvectors
# can swap or change sign between them. Where the correlations are not positive definite but
# for rounding (|ρ| near 1), the eigenvalues, the negative ones as 0. A parameter held on a bound
# (SD 0) has L's row 0: it stays at its value.
function _drawfactor(C, ::Val{P}) where {P}
    sd = sqrt.(max.(diag(C), 0))
    kept = [j for j in 1:P if sd[j] > 0]
    R = Symmetric([C[i, j] / (sd[i] * sd[j]) for i in kept, j in kept])
    F = cholesky(R; check = false)
    if issuccess(F)
        Lr = Matrix(F.L)
    else
        E = eigen(R)
        Lr = E.vectors * Diagonal(sqrt.(max.(E.values, 0)))
    end
    L = zeros(P, P)
    L[kept, kept] = Diagonal(sd[kept]) * Lr
    return SMatrix{P,P,Float64}(L)
end

# Whether quantity a (Q's row a) is not finite at more than 1% of the draws.
_toofew(Q, a) = 100 * count(!isfinite, view(Q, a, :)) > size(Q, 2)

# Quantity a's mean over the draws where it is finite (NaN: `_toofew`).
_keptmean(Q, a) = _toofew(Q, a) ? NaN : mean(filter(isfinite, view(Q, a, :)))

# The covariance of quantities a and b over the draws where both are finite (NaN: `_toofew`).
function _keptcov(Q, a, b)
    (_toofew(Q, a) || _toofew(Q, b)) && return NaN
    both = [j for j in axes(Q, 2) if isfinite(Q[a, j]) && isfinite(Q[b, j])]
    return cov(Q[a, both], Q[b, both])
end

# The draws' numbers as the delta method's are given (crlb's derived quantities and `propagate`):
# their SDs and means by name, and their covariance. The bias is then the mean less the truth,
# not taken from ĝ: a quantity can be undefined at the noise-free fit and finite at every draw.
function _bydraws(g, ĝ::NamedTuple{G}, θc, C, n) where {G}
    μ, Cq = _drawn(g, θc, C, n)
    sd = NamedTuple{G}(Tuple(sqrt.(max.(diag(Cq), 0))))
    return sd, NamedTuple{G}(Tuple(μ)), Cq
end

# --- The noise's own bias, to second order (`secondorder = true`) --------------------------------

# A least-squares fit is biased at second order in the noise even when nothing fixed is wrong:
# the signal is curved in the parameters, so noise that moves the estimate one way does not move
# it back as far the other (Box, J R Stat Soc B 1971;33:171). With the fit's equation
# ψ(θ, y) = J(θ)ᵀW(g(θ) − y) = 0, data y = μ + ε (Cov ε = Σ), θ0 the noise-free fit and
# H = ∂ψ/∂θ = JᵀWJ + Σᵢ wᵢr₀ᵢ∇²gᵢ (crlb's Hessian), θ̂ = θ0 + a + b + ... with
#   a = H⁻¹JᵀWε                                   (first order: Cov a = C, the sandwich)
#   E[b] = H⁻¹ [ Σᵢ ∇²gᵢ·C1[:, i] − ½ Σⱼₖ Cⱼₖ ∂²ψ/∂θⱼ∂θₖ ],   C1 = H⁻¹JᵀWΣW
# where, per row l, Σⱼₖ Cⱼₖ ∂²ψ_l/∂θⱼ∂θₖ = τ_l + 2 Σᵢ wᵢ (∇²gᵢ C J)ᵢₗ + Σᵢ J_il wᵢ tr(C∇²gᵢ),
# and τ_l = ∂/∂θ_l Σᵢ wᵢr₀ᵢ tr(C∇²gᵢ(θ)), the residual's third-derivative term. With an exact
# fit (r₀ = 0: nothing fixed is wrong) and W = I, Σ = σ²I, τ = 0 and E[b] is Box's
# −½(JᵀJ)⁻¹Jᵀ·d, dᵢ = tr(C∇²gᵢ) (tested equal); the residual's term matters when a fixed value
# is wrong (montecarlo agrees: docs/decisions.md).
#
# It needs the noise's second moments only (Σ), so it holds for least squares on Rician magnitude
# data too. Nested ForwardDiff duals, allocating (opt-in, outside the kernel). Parameters held on
# a bound are left out: near a bound the expansion does not hold (montecarlo is the reference).
# For a derived quantity q: ∇q·E[b] + ½ tr(∇²q C).

# What `secondorder = true` passes down: a type with one value, so that `nothing` (the default)
# compiles the noise bias away and crlb! costs what it did.
struct _SecondOrder end

# The keyword checked: `nothing`, or the type.
function _secondorder(c::CRLBCache, on::Bool)
    on || return nothing
    c.rician === :wmean && throw(ArgumentError("`secondorder` with likelihood = :rician and " *
        "method = :wmean: not yet (its weights are re-estimated from the data, which adds a " *
        "second-order term of their own); :ml, the default, and :mean are covered"))
    c.biased && throw(ArgumentError("`secondorder` is the least-squares fit's own bias: with " *
        "cov = :sandwich (Eq. 3's bound is for any estimator with the first-order bias gradient)"))
    return _SecondOrder()
end

# E[b] above, at the kernel's noise-free fit k and for the image noise's covariance Σk; zero for
# the parameters on a bound, and when the data cannot determine the parameters (k.cov is Inf).
#
# `m`, the protocol: the cache's own, or another with as many observations (a design's
# candidate, after the kernel was called with it, so that c.y is its data).
function _noisebias(c::CRLBCache{F,P,T}, k, Σk, m = c.mT) where {F,P,T}
    all(isfinite, k.cov) || return zero(SVector{P,Float64})
    U = [j for j in 1:P if !k.pinned[j]]
    isempty(U) && return zero(SVector{P,Float64})

    # The derivatives at θ0, over the parameters not on a bound: J and each observation's
    # Hessian ∇²gᵢ, Hs[i] (Q × Q)
    N, Q = length(c.y), length(U)
    gsig, hess = _signalfunctions(c, m)
    θ0 = Vector{Float64}(k.fit)
    J = ForwardDiff.jacobian(gsig, θ0)[:, U]
    h = hess(θ0)
    Hs = [h[i, U, U] for i in 1:N]
    w = c.w === nothing ? ones(N) : Vector{Float64}(c.w)
    v = w .* (gsig(θ0) .- c.y)                               # wᵢ r₀ᵢ

    # H, then C and C1 from the one solve D = H⁻¹JᵀW: not k.cov, an explicit inverse's, whose
    # rounding C Jᵀ below brings out when two columns of J nearly align
    H = J' * (w .* J) + sum(v[i] * Hs[i] for i in 1:N)
    D = H \ (J' * Diagonal(w))                               # a = Dε
    DΣ = D * Σk
    C = _sym(DΣ * D')                                        # Cov a = DΣDᵀ
    C1 = DΣ * Diagonal(w)                                    # H⁻¹JᵀWΣW, Q × N

    # E[b]'s terms, each a sum over the observations (tr(C∇²gᵢ) as inner(C, ∇²gᵢ): both symmetric)
    CJ = C * J'                                              # column i: C Jᵢ
    term1 = sum(Hs[i] * C1[:, i] for i in 1:N)               # Σᵢ ∇²gᵢ C1[:, i]
    A2 = 2 * sum(w[i] * (Hs[i] * CJ[:, i]) for i in 1:N)     # 2 Σᵢ wᵢ ∇²gᵢ C Jᵢ
    A3 = sum(w[i] * inner(C, Hs[i]) * J[i, :] for i in 1:N)  # Σᵢ wᵢ tr(C∇²gᵢ) Jᵢ

    # τ: the residual's third-derivative term (0 for an exact fit)
    τ = k.exact ? zeros(Q) : _thirdterm(gsig, v, C, U, θ0, Val(P))

    b = zeros(P)
    b[U] = H \ (term1 .- (τ .+ A2 .+ A3) ./ 2)
    return SVector{P,Float64}(b)
end

# The fitted model's signal as a function of the free values (a vector, of dual numbers for the
# derivatives) and its Hessians, one P×P per observation: for the second-order biases (allocating).
# Under protocol m: the cache's own, or another with as many observations.
function _signalfunctions(c::CRLBCache{F,P}, m = c.mT) where {F,P}
    N = length(c.y)
    function gsig(θ)
        out = Vector{eltype(θ)}(undef, N)
        signal!(out, m, _params(Val(F), SVector{P}(θ), c.fixed))
        return out
    end
    hess(θ) = reshape(ForwardDiff.jacobian(t -> vec(ForwardDiff.jacobian(gsig, t)), θ), N, P, P)
    return gsig, hess
end

# τ_l = ∂/∂θ_l Σᵢ aᵢ tr(C∇²gᵢ(θ)) at θ0 (aᵢ = wᵢr₀ᵢ, or the Rician E[uᵢ]), over the parameters U.
# Σᵢ aᵢ tr(C∇²gᵢ) = tr(C∇²φ) with φ = Σᵢ aᵢgᵢ, and with C = LLᵀ, tr(C∇²φ) = Σₘ Lₘᵀ∇²φ Lₘ, each
# φ's second derivative along L's column m: τ is the gradient of those Q second derivatives,
# rather than of all N × P² second derivatives. L is the draws' factor, which keeps the
# smallest scales (DKI's kurtosis terms, some 17 orders below S0's variance); C's eigenvectors
# lose them.
function _thirdterm(gsig, a, C, U, θ0, ::Val{P}) where {P}
    Cf = zeros(P, P)
    Cf[U, U] = C
    L = _drawfactor(Cf, Val(P))
    φ(θ) = inner(a, gsig(θ))

    # φ's second derivative along u at θ: d²/dt² φ(θ + tu) at t = 0
    function along(θ, u)
        online(t) = φ(θ + t * u)
        slope(t) = ForwardDiff.derivative(online, t)
        return ForwardDiff.derivative(slope, 0.0)
    end
    trCφ(θ) = sum(along(θ, L[:, m]) for m in 1:P if !iszero(L[:, m]); init = zero(eltype(θ)))
    return Vector(ForwardDiff.gradient(trCφ, SVector{P,Float64}(θ0)))[U]
end

# The maximum-likelihood fit's second-order bias (likelihood = :rician, method = :ml): Cox and
# Snell's (J R Stat Soc B 1968;30:248), written for an estimator that solves an estimating
# equation (Rilstone, Srivastava and Ullah, J Econometrics 1996;75:369) so that a fixed value
# assumed wrong is covered as for least squares above. The fit solves ψ(θ) = ∂ℓ/∂θ = 0, ℓ the
# Rician log-likelihood, ℓ = Σᵢ ℓᵢ(Aᵢ(θ)) with Aᵢ the model's magnitude (c.mT is `_Magnitude`).
# With uᵢ, vᵢ, wᵢ the first three derivatives of ℓᵢ in Aᵢ (their moments over the data from
# `_ricianmoments`, src/models/rician.jl), Jᵢ = ∇Aᵢ and ∇²Aᵢ at θ0:
#
#   ψ = Σᵢ uᵢJᵢ,  ∇ψ = Σᵢ (vᵢJᵢJᵢᵀ + uᵢ∇²Aᵢ),  H = E[∇ψ],  V = ∇ψ − H
#   θ̂ = θ0 + a + b + ...:  a = −H⁻¹ψ, Cov a = C = H⁻¹KH⁻¹ with K = E[ψψᵀ] = Σᵢ Var(uᵢ)JᵢJᵢᵀ
#   E[b] = −H⁻¹ ( E[V a] + ½ Σⱼₖ Cⱼₖ E[∂²ψ/∂θⱼ∂θₖ] ),  per row l
#   E[V a]_l = −Σᵢ [ Cov(vᵢ,uᵢ)·J_il·(JᵢᵀH⁻¹Jᵢ) + Var(uᵢ)·(∇²AᵢH⁻¹Jᵢ)_l ]
#   Σⱼₖ Cⱼₖ E[∂²ψ_l/∂θⱼ∂θₖ] = Σᵢ [ E[wᵢ]·J_il·(JᵢᵀCJᵢ)
#                                     + E[vᵢ]·(2(∇²AᵢCJᵢ)_l + J_il·tr(C∇²Aᵢ)) ] + τ_l
#
# τ_l = ∂/∂θ_l Σᵢ E[uᵢ]·tr(C∇²Aᵢ(θ)), the third derivatives' term, 0 when the model is right. Then
# E[uᵢ] = 0 and Var(uᵢ) = −E[vᵢ] = Rᵢ/σᵢ² (Bartlett), H = −I (I the Rician information), C = I⁻¹,
# and it is Cox and Snell's,
#
#   E[b] = I⁻¹ Σᵢ Jᵢ [ (Cov(vᵢ,uᵢ) + ½E[wᵢ])·(JᵢᵀI⁻¹Jᵢ) − ½(Rᵢ/σᵢ²)·tr(I⁻¹∇²Aᵢ) ]
#
# its second term Box's, weighted by the information (R → 1 at high SNR: least squares'), its
# first the Rician likelihood's own asymmetry, about −1/2sᵢ³σᵢ³ at high SNR sᵢ = Aᵢ/σᵢ, so it
# matters where the signal nears the floor. For Gaussian noise the moments are 0, −1/σ², 0, 1/σ²
# and 0, and this is `_noisebias` above, term for term (checked).
#
# θ0 is the likelihood's pseudo-truth, where E[ψ] = 0 as the expansion needs: the truth when the
# model is right; with something wrong, `_mlpseudotruth`'s, where the moments are taken at the
# model's magnitudes against the data's (each E[uᵢ] ≠ 0, their sum along Jᵢ zero). With the
# kernel's first-order fit in its place, E[ψ] ≠ 0 there and the expansion misses by up to half
# an SD near the floor (docs/decisions.md). σ the data's noise, one per observation;
# `moments` the noise model's (a, as) -> (u, v, w, uu, vu) in units of σ: the Rician one, or for
# the tests, the Gaussian one, with which this is least squares' (`_noisebias`).
function _mlnoisebias(c::CRLBCache{F,P,T}, k, σ, moments = _ricianmoments) where {F,P,T}
    all(isfinite, k.cov) || return zero(SVector{P,Float64})
    U = [j for j in 1:P if !k.pinned[j]]
    isempty(U) && return zero(SVector{P,Float64})

    # The derivatives at θ0, over the parameters not on a bound, and the moments
    N, Q = length(c.y), length(U)
    gsig, hess = _signalfunctions(c)
    θ0 = Vector{Float64}(k.fit)
    A = gsig(θ0)
    J = ForwardDiff.jacobian(gsig, θ0)[:, U]
    h = hess(θ0)
    Hs = [h[i, U, U] for i in 1:N]                           # ∇²Aᵢ, Q × Q
    mo = [moments(A[i] / σ[i], c.y[i] / σ[i]) for i in 1:N]   # c.y: the data's (true |S★|)
    Eu = k.exact ? zeros(N) : [mo[i].u / σ[i] for i in 1:N]
    Ev = [mo[i].v / σ[i]^2 for i in 1:N]
    Ew = [mo[i].w / σ[i]^3 for i in 1:N]
    Vu = [mo[i].uu / σ[i]^2 for i in 1:N]
    Cvu = [mo[i].vu / σ[i]^3 for i in 1:N]

    # H, then H⁻¹Jᵀ and C from a solve, not an inverse (as in `_noisebias`)
    H = sum(Ev[i] * J[i, :] * J[i, :]' + Eu[i] * Hs[i] for i in 1:N)
    HJ = H \ J'                                              # column i: H⁻¹Jᵢ
    C = _sym(HJ * Diagonal(Vu) * HJ')                        # H⁻¹KH⁻¹, K = Jᵀ diag(Var u) J

    # E[b]'s terms, each a sum over the observations (tr(C∇²Aᵢ) as inner(C, ∇²Aᵢ): both symmetric)
    CJ = C * J'                                              # column i: CJᵢ
    EVa = -sum(Cvu[i] * inner(J[i, :], HJ[:, i]) * J[i, :] + Vu[i] * (Hs[i] * HJ[:, i])
               for i in 1:N)
    S = sum(Ew[i] * inner(J[i, :], CJ[:, i]) * J[i, :] +
            Ev[i] * (2 * (Hs[i] * CJ[:, i]) + inner(C, Hs[i]) * J[i, :]) for i in 1:N)

    # τ: the third derivatives' term (0 when the model is right)
    τ = k.exact ? zeros(Q) : _thirdterm(gsig, Eu, C, U, θ0, Val(P))

    b = zeros(P)
    b[U] = -(H \ (EVa .+ (S .+ τ) ./ 2))
    return SVector{P,Float64}(b)
end

# A derived quantity's second-order bias: ∇q·b2 + ½ tr(∇²q C0), q the model's `derived` at the
# free values (`g`, from `_derivedcrlb`), ∇q its Jacobian there (length(G) × P).
function _derivednoisebias(g, θ, ∇q, b2, C0)
    P = length(θ)
    qv(x) = collect(values(g(SVector{P}(x))))
    x0 = Vector{Float64}(θ)
    G = length(qv(x0))
    all(isfinite, C0) || return fill(NaN, G)
    H2 = reshape(ForwardDiff.jacobian(x -> vec(ForwardDiff.jacobian(qv, x)), x0), G, P, P)
    C = Matrix(C0)
    return [inner(∇q[q, :], b2) + tr(C * H2[q, :, :]) / 2 for q in 1:G]
end

# A derived quantity named as one of the model's parameters would take its place in the
# results' named tuples (and its map's file name): refused, naming the model and the names.
function _check_derivednames(m::MRIModel, g::NamedTuple)
    clash = filter(n -> haskey(parameters(m), n), keys(g))
    isempty(clash) || throw(ArgumentError("$(nameof(typeof(m)))'s `derived` gives " *
        "$(join(clash, ", ")), the name of a parameter: give the derived quantity another name"))
    return nothing
end

# The fit's free parameters, in model order: the first P names of a result's named tuples (the
# model's derived quantities come after them), and the rows of `c.cov`. Read from the result's
# type, the names K of its named tuples and P from its static P×P `gram`, so that the compiler
# knows them (`keys(c.fit)[1:P]` with P read at run time would not, and every table would be
# slower).
_freenames(::CRLBResult{M,<:NamedTuple{K},Tr,X,D,S,<:StaticMatrix{P}}) where {M,K,Tr,X,D,S,P} =
    ntuple(i -> K[i], Val(P))

# --- StatsAPI's names: the information matrix, the covariance, the SDs ---------------------------

"""
    informationmatrix(c::CRLBResult; expected = true) -> Matrix

The information matrix of the fit's free parameters (in model order, as `vcov(c)`) at the
noise-free fit's values θ̂ (the truth when nothing fixed is wrong), for the noise given to
[`crlb`](@ref). `expected = true`: the Fisher information J₀ᵀΣ⁻¹J₀ (J₀ the Jacobian at θ̂, Σ
the noise covariance; JᵀJ/σ² for one σ). `expected = false`: the observed information, the
Hessian of the negative log-likelihood of the noise-free data at θ̂, which adds the residual's
curvature when an assumption is wrong (with one σ: H/σ²). When nothing fixed is wrong, the
inverse of either is the classical CRLB. At other values, `informationmatrix(m, θ; ...)`.

The sandwich is built from them, `vcov(c) ≈ inv(I_obs) * I * inv(I_obs)` (`I =
informationmatrix(c)`, `I_obs = informationmatrix(c; expected = false)`), when the fit weights
each observation by the inverse of its noise variance: least squares with Gaussian noise and one
σ (or `weights = 1 ./ σ.^2`), and `likelihood = :rician` with `:wmean` or `:ml` when nothing
fixed is wrong. Not otherwise:
- an unweighted fit of noise whose variance varies by observation, Rician noise's included
  (`noise = :rician`, `:mean`): the sandwich is H⁻¹J₀ᵀΣJ₀H⁻¹ (24% from the identity for 32
  echoes with σ from 0.03 to 0.08; 0.01–5% with Rician noise);
- `:ml` with something fixed wrong: the covariance is H⁻¹KH⁻¹ at the pseudo-truth θ*, K the
  variance of the likelihood's score there, while `I` is the Rician information at the true
  magnitudes A*, ΣR(A*/σ)/σ²·JJᵀ with J at θ*, and `I_obs` the expected likelihood's curvature
  −H at θ* (1–5% from the identity, more as σ grows).

Even then the identity is for the image noise alone, with every free parameter inside its
bounds: `vcov(c)` holds a parameter on a bound at variance 0 and adds what `uncertain` inputs
contribute, which the information matrices count neither of.
"""
informationmatrix(c::CRLBResult; expected::Bool = true) = expected ? c.information : c.observed

"""
    vcov(c::CRLBResult) -> Matrix
    stderror(c::CRLBResult) -> Vector

The predicted covariance matrix of the fit's free parameters (`c.cov`: the sandwich, or Eq. 3
with `cov = :biased`) and their SDs (the parameters' part of `c.sd`, as a vector), in model
order. StatsAPI's functions: the parameters only, not the model's derived quantities.
"""
vcov(c::CRLBResult) = c.cov
stderror(c::CRLBResult) = [c.sd[p] for p in _freenames(c)]

# --- Display: at the REPL a table, one row per free parameter ------------------------------------

# The settings, then a table: the parameters, then the model's derived quantities, if any.
function Base.show(io::IO, ::MIME"text/plain", c::CRLBResult)
    f(x) = isfinite(x) ? string(round(x; sigdigits = 4)) : string(x)
    pct(x) = isfinite(x) ? string(round(100 * x; sigdigits = 3), "%") : string(x)
    σ = c.σ
    noise = _noisetext(σ, c.Σ, c.averages)
    how = c.method === :sandwich ? "sandwich (the least-squares fit)" :
                                   "biased CRLB (Dortch 2018 Eq. 3)"
    if c.noise !== :rician
        rician = ""
    elseif c.averaging === nothing
        rician = ", Rician noise (magnitude data)"
    else
        rician = ", Rician noise (magnitude data, $(c.averaging) averaging)"
    end
    print(io, "crlb for ", nameof(typeof(c.model)), ", ", length(σ), " observations, ", noise,
          rician, ", covariance: ", how)

    # The settings that shape the result
    _print_data(io, c.data)
    # The fit's fixed values, with the truth where it differs: the source of any bias.
    _print_fixed(io, c.fixed, resolve(c.model, c.truth))
    _print_uncertain(io, c.uncertain)
    c.weights === nothing || print(io, "\nweighted fit: ", _weightstext(c.weights))
    c.rician === :none ||
        print(io, "\nthe fit: likelihood = :rician, method = :", c.rician, " (magnitude data, ",
              "Rician noise; first order in the noise)")
    c.rician === :wmean && any(isnan, c.fit) &&
        print(io, "\nnot predicted (NaN): with something fixed wrong, :wmean's weights (from its ",
              "own previous values) move its answer and add to its SD; montecarlo measures it")
    isconverged(c.status) ||
        print(io, "\nthe noise-free fit did not converge ($(c.status)): the bias may be inaccurate")
    isempty(c.onbound) ||
        print(io, "\non a bound in the noise-free fit (held there, SD 0): ", join(c.onbound, ", "))
    nb = c.noisebias
    nb === nothing ||
        print(io, "\nbias: the noise-free fit's, plus the noise's own to second order (`noise ",
              "bias`; Box 1971)")

    # The table
    noisecol = nb === nothing ? () : ("noise bias",)
    header = ("parameter", "true", "noise-free fit", "bias", noisecol..., "rel bias", "SD",
              "rel SD", "RMSE", "rel RMSE")
    rows = [(string(n), f(_truevalue(c, n)), f(c.fit[n]), f(c.bias[n]),
             (nb === nothing ? () : (f(nb[n]),))..., pct(c.relbias[n]),
             f(c.sd[n]), pct(c.relsd[n]), f(c.rmse[n]), pct(c.relrmse[n])) for n in keys(c.fit)]
    P = length(_freenames(c))                # then the model's derived quantities, if any
    how = c.draws === nothing ? "SD by the delta method" :
          "bias and SD at $(c.draws) draws of the parameters from crlb's Gaussian"
    _print_table(io, header, rows; at = P + 1, note = "derived from the parameters ($how):")
end

# The true value of a result's parameter or derived quantity: the noise-free fit less its bias
# (and the noise's own, when `secondorder` added it to the bias); from the truth itself where the
# fit is not predicted (NaN: :wmean with something fixed wrong) or the bias holds the draws' mean
# (`draws`: the noise's own, kept apart only with `secondorder`).
function _truevalue(c::CRLBResult, n)
    if isnan(c.fit[n]) || c.draws !== nothing
        θt = resolve(c.model, c.truth)
        return haskey(θt, n) ? Float64(θt[n]) : Float64(derived(c.model, θt)[n])
    end
    return c.fit[n] - c.bias[n] + (c.noisebias === nothing ? 0.0 : c.noisebias[n])
end

# The fit's fixed values, with the truth where it differs (`_wrong`, scenario.jl: a tie
# followed at the truth too, e.g. R1m = :R1f against a true R1m of 1.0): the source of any bias.
# `θt` is the truth with its ties followed, or `nothing` when the truth varies (a sweep). Shared
# with `montecarlo`'s display and the sweeps' (one line per fit, `label`).
function _print_fixed(io::IO, fixed::NamedTuple, θt, label = "fixed in the fit")
    isempty(fixed) && return
    w = θt === nothing ? (;) : _wrong(θt, merge(θt, fixed))
    function item(n, x)
        s = "$n = $(_showvalue(x))"
        haskey(w, n) || return s
        tied = x isa Real ? "" : " = $(round(w[n].fit; sigdigits = 4))"
        return s * tied * " (true $(_showvalue(w[n].truth)))"
    end
    print(io, "\n", label, ": ", join((item(n, x) for (n, x) in pairs(fixed)), ", "))
end

# The uncertain inputs, when given: each fixed value's SD, independent of the image noise. Shared
# with `montecarlo`'s display.
_print_uncertain(io::IO, ::Nothing) = nothing
_print_uncertain(io::IO, u::NamedTuple) =
    print(io, "\nuncertain fixed values (SD, independent of the noise; first order): ",
          join((_inputtext(n, x) for (n, x) in pairs(u)), ", "))

# An input as given: `B1 ± 0.03`, or with the inputs it moves with, `R1obs ± 0.02 + 2.0·δB1`.
_inputtext(n, x::Real) = "$n ± $(_showvalue(x))"
function _inputtext(n, x::NamedTuple)
    slopes = pairs(Base.structdiff(x, NamedTuple{(:sd,)}))
    term(j, sl) = " $(sl < 0 ? "−" : "+") $(_showvalue(abs(sl)))·δ$j"
    return "$n ± $(_showvalue(x.sd))" * join(term(j, sl) for (j, sl) in slopes)
end

# The noise, in words: one σ, σ per observation (its range), or a covariance matrix; with
# averages, one average's σ (σ·√NEX, the level given) and the averages' range.
function _noisetext(σ, Σ, averages = nothing)
    f(x) = string(round(x; sigdigits = 4))

    # One value, or the range (as printed: σ·√NEX is one average's σ to rounding)
    function span(x, g)
        v = g.(x)
        return all(==(v[1]), v) ? v[1] : "$(g(minimum(x))) to $(g(maximum(x)))"
    end
    averages === nothing ||
        return "σ = $(span(σ .* sqrt.(averages), f)) per average, " * _averagestext(averages)
    range = all(==(σ[1]), σ) ? "σ = $(f(σ[1]))" : "σ = $(f(minimum(σ))) to $(f(maximum(σ)))"
    return Σ === nothing || isdiag(Σ) ? range : "$range, correlated (Σ given)"
end

# The averages, in words: "4 averages", "1 to 8 averages".
function _averagestext(a)
    x = all(==(a[1]), a) ? string(a[1]) : "$(minimum(a)) to $(maximum(a))"
    return x == "1" ? "1 average" : "$x averages"
end

# Where the data came from, when not from the fitted model (`simulate_with`).
_print_data(io::IO, ::Nothing) = nothing
_print_data(io::IO, d::Pair) =
    print(io, "\ndata from ", nameof(typeof(d.first)), ": ",
          join(("$n = $(_showvalue(x))" for (n, x) in pairs(d.second)), ", "))

# One line: the model and the quantities reported.
Base.show(io::IO, c::CRLBResult) =
    print(io, "CRLBResult(", nameof(typeof(c.model)), ": ", join(keys(c.fit), ", "), ")")
