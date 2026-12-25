# EQUIP.jl: the guide

Everything EQUIP does, part by part, with the code to run. The [README](../README.md) is the
short version; [design.md](design.md) has the reasons behind each choice and the measurements;
[status.md](status.md) where the work stands. The examples in [examples/](../examples/) run as
they are.

- [Two inputs](#two-inputs) · [Quick start](#quick-start) · [Free and fixed parameters](#free-and-fixed-parameters) · [Outputs](#outputs)
- [Built-in models](#built-in-models) · [Writing a model](#writing-a-model) · [Simulation](#simulation)
- [Accuracy before scanning: crlb and montecarlo](#accuracy-before-scanning-crlb-and-montecarlo) · [Protocol design](#protocol-design)
- [Data files](#data-files) · [Command line](#command-line) · [How it works](#how-it-works)

## Two inputs

| input | what it is | Julia form | example |
|---|---|---|---|
| **model** | the physics: acquisition + options, the same for every voxel | a struct | `QMTSIR(TI = [...], TD = 2.5)` |
| **parameters** | tissue/model values | a named tuple | `(PSR = 0.1, R1f = 1.0, ...)` |

Two words keep these apart throughout EQUIP:

- **parameters** are the quantities in the signal equation (T1, PSR, M0, B1, ...), whether a
  fit estimates them or holds them fixed;
- the **acquisition** is the protocol (TI, TE, flip angles, ...), never called "parameters".

A model is the signal equation (its type, e.g. `QMTSIR`) plus its acquisition and options (its
fields).

Acquisition fields have one value per observation. Where it makes sense, a single number
stands for all of them, e.g. `T1MFA(FA = [2, 5, 10, 15], TR = 0.015)`. **All times are in seconds.**

Values given by name are named tuples everywhere, as the parameters are and as the results come
back (`res.params.T2`, `c.sd.PSR`): the true values swept, `vary = (kmf = 5:2.5:20,)`; an
uncertain input, `uncertain = (B1 = 0.03,)`; a protocol design's `acquisition = (TI = (0.01,
10.0), TD = (0.01, 10.0))` and `weights = (PSR = 1, R1f = 0)`. With one entry Julia needs the
trailing comma, `(B1 = 0.03,)`, or the form `(; B1 = 0.03)`: `(B1 = 0.03)` is just the number,
and EQUIP says so. (The fit's own settings are plain keywords, one per parameter: `kmf = 12.5`.)

## Quick start

```julia
using EQUIP

m = QMTSIR(TI = [0.010, 0.050, 0.056, 0.277, 0.843], TD = [3.270, 4.489, 1.652, 2.922, 0.010])

# Simulate. Every parameter needs a value: `nominal(m)` takes them all from the model (its
# starting and fixed values: kmf = 12.5, R1m = R1f, ...), and keywords change any of them.
y = signal(m, nominal(m; PSR = 0.12, R1f = 1.0, M0f = 1000.0))

# Fit one voxel: y is a vector.
r = fit(m, y)
r.params            # (PSR = 0.12, R1f = 1.0, Sf = -0.95, M0f = 1000.0)
r.status            # ConvergedX
fitted(r)           # the fitted curve, e.g. to plot against y

# Fit a whole dataset: observations along the LAST dimension (voxels × M, X×Y×M, X×Y×Z×M, ...).
res = fit(m, data; mask)
res.params.PSR      # the PSR map, with the spatial size of data
res.status          # a FitStatus map (ConvergedX, MaxIterations, ...)
res                 # a summary: voxels fitted, % converged, medians of each parameter
```

`fit` chooses by the shape of the data: a vector is one voxel and gives plain numbers; a
matrix or N-d array is many voxels and gives maps. A matrix is voxels × observations, one row
per voxel.

For your own loops (simulations, Monte Carlo), make a reusable cache once:

```julia
using EQUIP: init, fit!
cache = init(m; kmf = 15.0)
for y in curves
    r = fit!(cache, y)          # no memory allocation per fit
end
```

`fit`, `fit!` and `nobs` are the same functions as in StatsBase/GLM (from StatsAPI.jl), and
`init` is SciML's (from CommonSolve.jl), so loading those packages alongside causes no clash.

`using EQUIP` brings the names for ordinary work: the models, `fit`, `simulate`, `crlb`,
`design`, the readers and writers. The tools needed now and then, such as `init` and `fit!`
above, are *public*: documented and supported, called as `EQUIP.init` or brought in by name,
`using EQUIP: init, fit!`, as the examples in this guide do. Any other name is internal and may
change; asking for its help (`?EQUIP.name`) says so.

## Free and fixed parameters

Every model declares each parameter's default **role** with `parameters`, for its type: the
roles are the same for every acquisition, so `parameters(QMTSIR)` needs no protocol, and
`parameters(m)` for a model asks its type. For QMTSIR:

```julia
parameters(::Type{<:QMTSIR}) = (
    PSR = Free(start = 0.1, lower = 0, upper = 1),
    R1f = Free(start = 1.0, lower = 0.05, upper = 10),
    Sf  = Free(start = -0.95, lower = -1.2, upper = 0),
    M0f = Free(start = :scale, lower = 0),
    kmf = Fixed(12.5; lower = 1),      # if freed (kmf = Free()): ≥ 1
    R1m = Fixed(:R1f),           # a tie: always equal to R1f
    Sm  = Fixed(0.83),
    Mzf_td0 = Fixed(0.0),        # Mz at the start of TD, as a fraction of equilibrium
    Mzm_td0 = Fixed(0.0),
)
```

- `Free(; start, lower, upper)`: estimated, kept within the bounds. Each part is a keyword,
  named in the call (`Free(start = 0.1, lower = 0)`). The start says where each voxel's
  starting value comes from:
  - a number (or, in a fit, a map with one value per voxel);
  - `:scale`, for the parameter that scales the whole signal (S0, M0): the least-squares value
    given the other starts, so raw data need no normalization. Only the model declares it (the
    rule assumes the signal is proportional to the parameter): a fit can turn it off,
    `M0 = Free(start = 1000.0)`, but not move it to another parameter;
  - `:data`: the model's own estimate from the voxel's data (`datastart`), e.g. a closed-form
    estimate, `T2 = Free(start = :data, lower = ...)`;
  - `:loglinear`: the weighted linear fit of ln y with ln S, computed by EQUIP from the
    model's own signal in two passes, OLS then WLS weighted by OLS's predicted signal² (DIPY's
    WLS; the `:scale` parameter as the intercept), for models whose ln S is linear in the
    parameters: diffusivities and rates, and time constants through their reciprocal (T2 = 0
    is no signal, so T2 starts very long and the fit runs on 1/T2). DTI's tensor,
    `Dxx = Free(start = :loglinear)`, DKI written in V = MD²·W, T2Decay's T2. No code in the
    model; when nothing in the start varies by voxel, the first pass is made once per fit. For
    a model whose ln S is not linear in them (ADCKurtosis with ADC and K both at `:loglinear`)
    the passes are two Gauss–Newton steps on ln S, a start the fit refines, and the fit warns
    once (it compares ∂ln S/∂θ at two points);
  - `BestOf(values)`: try each value (with the `:scale` parameter solved for each) and start
    from the one that fits best, e.g. the inversion-recovery models'
    `T1 = Free(start = m -> BestOf(_t1grid(m.TI)), lower = ...)`, 30 values spanning the TIs.
    One parameter per fit for now. `BestOf` wraps the values because a plain vector start is a
    map;
  - a function of the model, `m -> ...`, for a start that depends on the acquisition, called
    once per fit with the model: ADCDecay's `ADC = Free(start = m -> 1 / mean(m.b))`, the
    `BestOf` above. Asked of a model, `parameters` shows the start it gives (`parameters(T1IR(TI
    = ti))` shows the 30 values); asked of the type, the function.
- `Fixed(value)`: held fixed at a number, a per-voxel map (e.g. B1), or a tie to other
  parameters: `Fixed(:R1f)` (always equal to R1f) or a function such as
  `Fixed(p -> 0.8 * p.R1f)`. A tie can't refer to another tie. `defaults(m)` gives the fixed
  values as a named tuple, e.g. `(kmf = 12.5, R1m = :R1f, Sm = 0.83, Mzf_td0 = 0.0, Mzm_td0 = 0.0)`.
  Optional `lower` and `upper`: the bounds it gets if a fit estimates it and gives none.
  `kmf = Fixed(12.5; lower = 1)` makes `kmf = Free()` start at 12.5 and stay ≥ 1 s⁻¹, an order
  of magnitude below tissue values (with no bound, 10 to 80 voxels in 10,000 ended at a negative
  exchange rate; with the bound at 0, about 1% of a lesion's voxels at SNR 100 stalled near 0, where
  PSR stops mattering; both reported converged); `Free(lower = -Inf)` removes it. QMTSIR's and
  QMTSIREqualR1's kmf, T1MFA's B1 (≥ 0) and SMTFreeWater's Diso (0 to 4e-3 mm²/s) declare them.

Any fit can change a role with a keyword named after the parameter, in `fit` and `init`. A
value fixes the parameter; `Free(...)` estimates it, and whatever it leaves out (start, bounds)
keeps the model's default. To remove a bound the model sets, give it as infinite:
`Free(lower = -Inf)` or `Free(upper = Inf)`. (In `refit`, what a `Free(...)` leaves out keeps
the earlier fit's setting, and the start is the earlier estimate unless a new one is given.)

```julia
using EQUIP: BestOf
# m the SIR protocol above, data its images; vfadata and t2data the other protocols' images
fit(m, data; kmf = 15.0)                         # change a fixed value
fit(m, data; Sm = sm_map)                        # a per-voxel map
fit(m, data; PSR = 0.1)                          # fix a parameter that is free by default
fit(m, data; kmf = Free())                       # estimate kmf (starts at 12.5, kmf ≥ 1)
fit(m, data; kmf = Free(lower = 1, upper = 50))  # ... within bounds
fit(m, data; R1f = Free(start = r1_map))         # another start: a number or a map
fit(m, data; R1f = Free(start = BestOf([0.5, 1.0, 2.0])))   # try three, start from the best
fit(m, data; Sf = Free(lower = -1.5))            # another bound; start and upper bound as before
fit(m, data; PSR = Free(lower = -Inf))           # remove the model's lower bound (PSR ≥ 0)
fit(m, data; kmf = 15.0, Sm = sm_map, mask)      # several at once (`mask` means `mask = mask`)

roles = parameters(m; kmf = 15.0, Sm = 0.9)      # every role, two changed: a set to keep
fit(m, data, roles)                              # the same as fit(m, data; kmf = 15.0, Sm = 0.9)

mfa = T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015)
fit(mfa, vfadata; B1 = b1map)                    # B1-corrected T1 mapping

t2 = R2DecayOffset(TE = 0.01:0.01:0.32)
fit(t2, t2data; C = 40.0)                        # a known offset instead of estimating it
```

Four keywords are options rather than parameters, so no model has a parameter with these
names:

- `mask`: which voxels of a dataset to fit (true = fit);
- `precision`: `Float64` (the default) or `Float32`: half the memory, and on datasets faster,
  1.0–1.5× by model (measured, 4 threads; e.g. 4-point SIR 1.5×, VFA 1.45×, T2 1.4×,
  biexponential 1.1–1.25×). Float32 dataset fits flush subnormal numbers (below 1.2e-38) to zero,
  which the CPU handles slowly and which long SIR delays produce; without that some SIR fits were
  slower in Float32. The data can be any number type: each voxel is converted to the fit's
  precision as it is fitted;
- `solver`: the solver's settings, e.g. `solver = LM(maxiter = 50)`. `LM` takes `maxiter`
  (100), the tolerances `xtol`, `ftol`, `gtol` (defaults set by the precision) and the starting
  `damping` (1e-3). Most fits need none of them. The default tolerances are far tighter than
  the noise needs (a typical voxel moves by 1e-8 of its SD between them and a fit run to
  convergence); looser ones save 10–20%, most iterations going to reaching the minimum, not
  polishing it. For SIR, `LM(xtol = 1e-5, ftol = 1e-8, gtol = 1e-6)` is safe (4-point: 20%
  faster, the worst voxel in 1000 moved by 0.001 SD), but not in general: in flat valleys a
  loose step test stops far from the minimum (kurtosis: 17–68 SD in 1 voxel in 1000), so the
  defaults stay tight (docs/design.md, "Stopping tolerances against the noise");
- `weights`: one weight per observation, the same in every voxel: the fit minimizes
  ½Σwᵢ(gᵢ − yᵢ)² (a weight 0 leaves an observation out; only the ratios matter for the
  estimates). With noise that differs between observations, wᵢ = 1/σᵢ² is the efficient choice:
  `weights = nex` for different numbers of averages (σ/√NEX), `weights = 1 ./ σ.^2` for σ per
  observation. On T2 decay with σ rising from 5 to 40 over 32 echoes, the weighted fit's SD of
  T2 is 1.5 times smaller than the unweighted fit's, at the bound (JᵀΣ⁻¹J)⁻¹.
- `likelihood`: the noise model the fit assumes. `:gaussian` (the default) is least squares, as
  everything above. `:rician` is for magnitude images at low SNR, where the noise floor (about
  1.25σ where the signal has decayed away) biases least squares. What decides it is each image's
  own SNR, A/σ (its signal over the noise SD), not the unweighted SNR S0/σ: the floor raises one
  image's mean by +1% at A/σ = 7, +2% at 5, +6% at 3, +14% at 2 and +55% at 1. So the Rician fit
  matters when the images that carry a parameter (the late echoes for T2, the high b-values for
  MD, the TIs near the inversion's null for T1) fall below A/σ of about 3; where they stay above
  5–7, least squares does as well. Measured (docs/design.md, the tier 2 plan, steps 0, 2 and 4),
  at S0/σ = 10: a T2 in white matter +41% by least squares (32 echoes to 320 ms, 4.6 T2s: the
  median echo's A/σ 0.9, three quarters below 3) and +0.8% fitted as Rician; DTI's MD −9% and
  +0.4% (b 1000 and 2500: median A/σ 3.6); DKI's MD in white matter hardly biased by the floor
  either way (b ≤ 2000: 2% of images below 3). It needs `σ`, the
  noise SD of each channel (as `simulate`'s): a number, or a map with one value per voxel (a σ map
  from another tool, MRtrix's `dwidenoise -noise`, read with `readmap`). `method` chooses how the
  noise model is used:
  - `:ml` (the default): the full Rician model, maximum likelihood (Sijbers et al. 1998);
  - `:mean`: least squares on the Rician mean E|y| = `ricianmean(S, σ)`, the data's average at
    signal S, a cheaper approximation;
  - `:wmean`: the same, each observation weighted by 1/`ricianvar(S, σ)`.

  ```julia
  res = fit(T2Decay(TE = te), data; mask, likelihood = :rician, σ = 12.0)             # :ml
  res = fit(DTI(; acq...), dwi; mask, likelihood = :rician, σ = σmap, method = :mean)
  ```

  Each voxel is first fitted by least squares, from the model's own starts, with the model's
  magnitude |S| (the data are magnitudes: a signed model, such as `T1IR(...; magnitude = false)`,
  fits as its magnitude form), then with the Rician model from that result: the result's maps,
  derived quantities and `refit` are as usual, its `iterations` both fits', its `sse`
  Σ(y − E|y|)², and `fitted(res)` the data's mean under the fit, E|y|. Its standard errors use the
  known σ (the inverse Rician information for `:ml`, the sandwich with the Rician variance for
  `:mean`). Voxels with negative data (not magnitudes) or no σ (NaN or 0 in the map) are not
  fitted (`InvalidData`). `crlb` and `montecarlo` take the same keywords and predict or measure
  these fits (under "Accuracy before scanning"). Not yet with it: `weights`, numbers of averages,
  the log-likelihood and information criteria of the fit, a protocol design for it. Where the data
  have no information left (CSF at high b in DKI), no noise model recovers it: mask such voxels.
  Phase-corrected real-valued data have Gaussian noise and no floor: fit them as they are.

Mistakes raise an error before any fitting starts: a name that is neither a parameter nor an
option, freeing a parameter tied by default without giving it a start, a missing acquisition
field, acquisition vectors of different lengths, or maps whose size doesn't match the data. A NaN or Inf in a voxel's data, maps or starts
marks that voxel invalid (status `InvalidData`) instead of producing a meaningless fit.

## Outputs

`fit` (and `fit!`) return a `FitResult`, the same type for one voxel and for a dataset. For one
voxel the fields are numbers; for a dataset, maps with the spatial size of the data:

- `params`: the free parameters by name (`res.params.T1`).
- `sse`: sum of squared residuals.
- `iterations`: solver iterations.
- `status`: a `FitStatus`: `NotFitted` (outside the mask), `ConvergedX` / `ConvergedF` /
  `ConvergedG` (step / cost / gradient), `MaxIterations`, `Failed`, `InvalidData`. A dataset's
  status map takes 1 byte per voxel; `UInt8.(res.status)` gives the codes 0–6, e.g. for
  writing a file. `isconverged(res)` is true/false, or a map of them. Converged says the solver
  stopped by its rule, not that the data determine the parameters: with T2Decay, a voxel of
  eight zeros converges at T2 = 1.97 s (its SE 32 s), and one echo at 2.5 s, its upper bound (SE
  NaN). Read the status map with the standard errors (`stderror(res)`, below), and mask voxels
  the data cannot inform.
- `model` and `settings`: the model as fitted and the keywords of the call, so
  `fit(res.model, data; res.settings...)` refits with the same choices.

`refit(res, data; changes...)` fits again, starting each free parameter from the previous
estimates, with the same settings except the changes. For example, fit with kmf fixed, then
refine with kmf free, or fix kmf at the median of a first fit:

```julia
using EQUIP: refit
res  = fit(m, data; mask)
res2 = refit(res, data; kmf = Free())              # PSR, R1f, ... start from res's maps
res3 = refit(res, data; kmf = 14.0)
```

`fitted(res)` rebuilds the fitted curve of a one-voxel result, `fitted(res, i...)` that of
voxel `i` of a dataset (linear index or position, e.g. `fitted(res, 40, 52, 10)`), and
`residuals(res, y)` / `residuals(res, data, i...)` the data minus the fit. Showing a result
prints a summary: for a dataset, the voxels fitted, % converged, counts per status, the median
and interquartile range of each parameter, and the fixed parameters.

Voxels that are not fitted hold NaN parameters and SSE and 0 iterations.

### Fit statistics

How uncertain the fitted values are, and how good the fit, from the fit itself, under
StatsAPI's names (GLM's and StatsBase's). Numbers for one voxel; for a dataset, maps shaped
like `res.params`, each voxel its own fit:

```julia
using EQUIP: residualsd, vcov, cor, onbound, bic
res = fit(T2Decay(TE = te), data; mask)
stderror(res).T2            # a map of T2's standard error: σ̂²(JᵀJ)⁻¹ at each voxel's answer
residualsd(res)             # σ̂ = √(rss/(N − P)), the noise estimated from the residuals
stderror(res; σ = 12.0)     # with the noise known (a number or a map) instead
vcov(res), cor(res)         # the covariance and correlation matrices, one per voxel
onbound(res).T2             # where T2 ended on a bound (its SE then NaN, the others with it held)
bic(fit(T2BiexpDecay(TE = te), y)) < bic(fit(T2Decay(TE = te), y))   # the second pool earns its keep
```

- `nobs`, `dof` (the free parameters and σ, as GLM counts), `dof_residual` (N − P), `rss`,
  `loglikelihood`, `aic`, `aicc`, `bic` (Gaussian, σ estimated).
- A weighted fit (`weights`) assumes variances σ²/wᵢ: `rss` is Σwr², `residualsd` the SD of an
  observation of weight 1 (one average's with `weights = nex`; about 1 with `weights = 1 ./ σ.^2`),
  the covariance σ̂²(JᵀWJ)⁻¹, `stderror(res; σ)` with that unit-weight σ, the log-likelihood with
  its ½Σ log wᵢ, and N the observations with a positive weight.
- With as many observations as free parameters (the 4-point SIR scheme) the residuals say
  nothing about the noise: `residualsd` and the information criteria are NaN; for standard
  errors, give `σ`. AICc, the one for few observations per parameter, is NaN also when
  N ≤ P + 2 (its small-sample correction is undefined there). With σ given, the standard errors
  are `crlb`'s at the fit's values (tested), so the two can be compared.
- Checked on 2000 noisy copies (T2 decay): the median standard error matches the spread of
  the estimates within 1%, and σ̂ the true σ. All of it assumes Gaussian noise: for magnitude
  data at low SNR (Rician) σ̂ and the standard errors are biased; fit such data with
  `likelihood = :rician`, whose standard errors use its σ (`residualsd`, `loglikelihood`, `aic`,
  `aicc` and `bic` are not yet defined for it).

## Built-in models

Names put the quantity first, then the method, so typing `T1` + Tab lists every T1 model.
Rate (R1, R2) and time-constant (T1, T2) versions fit the same data; fit the one you will
report. Magnitude inversion recovery (`T1IR`, `T1IRTD` and their R1 versions) has local minima,
so these models first try 30 values of T1 per voxel and start from the best one (`BestOf`):
in tests, at most 2 of 200 voxels failed for T1 from 0.05 to 4 s, against all 200 from a single
start. It costs about 1 µs per voxel; giving T1 (or R1) a start, `T1 = Free(start = ...)`, skips it.

| area | model | signal | free | fixed |
|---|---|---|---|---|
| relaxometry | `T1IR(TI = ..., magnitude = true)` | inversion recovery, long TR: \|M0·[Sf·e^(−TI/T1) + 1 − e^(−TI/T1)]\|; Sf = inversion efficiency (−1 = perfect), as in T1IRTD; T1 at most 5 s (above CSF's 4.1 s), as in every T1 model, so a recovery too slow for the TIs ends on the bound, flagged by `onbound` | M0, Sf, T1 | |
| | `R1IR(TI = ..., magnitude = true)` | the same with R1 = 1/T1; R1 at least 0.2 s⁻¹, as in every R1 model (T1 at most 5 s) | M0, Sf, R1 | |
| | `T1IRTD(TI = ..., TD = ..., magnitude = true)` | inversion recovery with the delay TD modelled (Li et al., MRM 2010, Eq. 1): M0·[Sf·Mz(TD)·e^(−TI/T1) + 1 − e^(−TI/T1)], Mz(TD) = 1 − (1 − Mz_td0)·e^(−TD/T1); TD one number or one per TI | M0, Sf, T1 | Mz_td0 = 0 |
| | `R1IRTD(TI = ..., TD = ..., magnitude = true)` | the same with R1 = 1/T1 | M0, Sf, R1 | Mz_td0 = 0 |
| | `T1SR(TD = ...)` | saturation recovery: M0·(1 − exp(−TD/T1)) | M0, T1 | |
| | `R1SR(TD = ...)` | the same with R1 = 1/T1 | M0, R1 | |
| | `T1MFA(FA = ..., TR = ...)` | multiple flip angles (spoiled gradient echo), flip angle B1·FA (degrees); TR one number or one per FA | M0, T1 | B1 = 1 (≥ 0 when estimated) |
| | `R1MFA(FA = ..., TR = ...)` | the same with R1 = 1/T1 | M0, R1 | B1 = 1 (≥ 0 when estimated) |
| | `T2Decay(TE = ...)` | S0·exp(−TE/T2); also T2* (simple mono-exponential case); T2 at most 2.5 s (CSF's is about 2 s), so data that do not decay end on the bound, flagged by `onbound` | S0, T2 | |
| | `R2Decay(TE = ...)` | S0·exp(−R2·TE); also R2*; the more robust form; R2 at least 0.4 s⁻¹ (T2 at most 2.5 s, as T2Decay) | S0, R2 | |
| | `T2DecayOffset(TE = ...)` | S0·exp(−TE/T2) + C (C: a common approximation for the noise floor); T2 at most 2.5 s | S0, T2, C | |
| | `R2DecayOffset(TE = ...)` | S0·exp(−R2·TE) + C; R2 at least 0.4 s⁻¹ | S0, R2, C | |
| | `T2BiexpDecay(TE = ...)` | two T2 components (e.g. myelin water): S0·[fshort·exp(−TE/T2short) + (1 − fshort)·exp(−TE/T2long)]; the shorter T2 reported as T2short ; each T2 at most 2.5 s | S0, fshort, T2short, T2long | |
| | `R2BiexpDecay(TE = ...)` | the same with R2short = 1/T2short, R2long = 1/T2long; each at least 0.4 s⁻¹ | S0, fshort, R2short, R2long | |
| diffusion | `ADCDecay(b = ...)` | S0·exp(−b·ADC); b in s/mm², ADC in mm²/s, at most 4e-3 (above free water's 3e-3, so data whose decay is lost in the noise end on the bound, flagged by `onbound`; `ADC = Free(upper = Inf)` removes it, as for b in other units) | S0, ADC | |
| | `ADCKurtosis(b = ...)` | kurtosis, one direction or direction-averaged (Jensen et al., MRM 2005): S0·exp(−b·ADC + b²·ADC²·K/6); K in [0, 3]; ADC at most 4e-3 mm²/s, as ADCDecay; check b_max·ADC·K < 3 | S0, ADC, K | |
| | `DTI(b = ..., g = ...)` | the diffusion tensor (Basser et al., Biophys J 1994): one image per gradient direction, S0·exp(−b·gᵀDg), the six elements fitted, the diagonal ones from 0 (a diffusivity is not negative) to 4e-3 mm²/s (as ADCDecay); each voxel starts from the weighted log-linear fit (`:loglinear`); the acquisition from a .bval and a .bvec by `diffusionencoding` (`DTI(; acq...)`) | S0, Dxx, Dyy, Dzz, Dxy, Dxz, Dyz (mm²/s) | |
| | `DKI(b = ..., g = ...)` | diffusion kurtosis (Jensen et al., MRM 2005) in DIPY's parameterization, V = MD²·W: S0·exp(−b·gᵀDg + b²·ΣgᵢgⱼgₖgₗVᵢⱼₖₗ/6), every element from the two-pass WLS (`:loglinear`); D's diagonal from 0 to 4e-3 mm²/s, as DTI; derived: DTI's quantities and MK, AK, RK as DIPY's fit methods give them by default (Tabesh et al., MRM 2011, analytic), MKT (Hansen et al., MRM 2013), clipped to [−3/7, 10] | S0, D's six, V's fifteen | |
| | `StickZeppelin(b = ..., g = ...)` | one fiber bundle, every image (the standard model's kernel without dispersion; Kaden et al., NeuroImage 2016, not averaged): S0·[vax·exp(−b·Dax·ξ²) + (1 − vax)·exp(−b·D⊥ − b·(Dax − D⊥)·ξ²)], D⊥ = (1 − vax)·Dax, ξ = g·n(θ, φ); the direction starts from the voxel's own tensor (its log-linear fit's principal eigenvector, `:data`) and is reported with z ≥ 0 (θ in [0, π/2]; θ, φ unbounded in the fit, as n and −n are one fiber); or fix it to a DTI fit's maps (`theta = θmap, phi = φmap`); derived: Dperp | S0, vax, Dax (to 3.05e-3 mm²/s, free water's), theta, phi (radians) | |
| | `StickZeppelinBall(b = ..., g = ...)` | StickZeppelin with a ball, free water (CSF) in the voxel: S0·[(1 − viso)·(vax·exp(−b·Dax·ξ²) + (1 − vax)·exp(−b·D⊥ − b·(Dax − D⊥)·ξ²)) + viso·exp(−b·Diso)], D⊥ = (1 − vax)·Dax; `vax` a fraction of the tissue (NODDI's `vic`), `viso` the ball's of the voxel; NODDI without dispersion (ODI → 0), with Dax fitted; two shells or more; the direction as StickZeppelin's; derived: Dperp | S0, vax, viso, Dax (to 3.05e-3 mm²/s, free water's), theta, phi | Diso = 3.0e-3 mm²/s |
| | `BallStick(b = ..., g = ...)` | ball and stick (Behrens et al., MRM 2003; bedpostx with one fiber): S0·[(1 − f)·exp(−b·d) + f·exp(−b·d·ξ²)], one diffusivity for both; the direction as StickZeppelin's | S0, f, d (to 4e-3 mm²/s), theta, phi | |
| | `WatsonNODDI(b = ..., g = ..., extraneurite = tensoraverage)` | NODDI, neurite orientation dispersion and density (Zhang et al., NeuroImage 2012): S0·[(1 − viso)·(vic·A_ic + (1 − vic)·A_ec) + viso·exp(−b·Diso)], sticks (A_ic) and a zeppelin with the tortuosity limit (A_ec) spread by a Watson distribution about the orientation (theta, phi); `vic` the neurite density index (the toolbox's ficvf), `viso` the CSF fraction (fiso), `ODI` = (2/π)·arctan(1/κ) from 0.01 (κ = 64) to 1 (isotropic); D∥ and Diso fixed at the paper's 1.7e-3 and 3.0e-3 mm²/s; the orientation starts from the voxel's tensor, as StickZeppelin's; derived: kappa; needs two shells or more. `extraneurite`, how the zeppelin is averaged over the distribution: `tensoraverage`, its tensor (Zhang's; the default), or `zeppelin`, its *signal*, as the sticks' is (as SMT, the Standard Model and dmipy average). The two differ by 2–4% at b = 2500, which the residuals cannot show, and give white matter's vic and ODI about 1.5–2 SDs apart at SNR 100: choose, and report which. The dispersed sticks by their Legendre series up to b·D∥ = 12.75 (b = 7500 at D∥ = 1.7e-3), by quadrature above: a whole brain (about 300,000 voxels) in 12–15 s on 4 threads (`zeppelin`: about 7 µs a signal at 63 images) | S0, vic, viso, ODI, theta, phi | Dpar = 1.7e-3, Diso = 3.0e-3 mm²/s (when estimated, Dpar 0 to 3.05e-3, Diso 0 to 4e-3) |
| | `BinghamNODDI(b = ..., g = ..., extraneurite = tensoraverage)` | NODDI with anisotropic dispersion (Tariq et al., NeuroImage 2016): the Bingham distribution exp(κ(μ·n)² + β(μβ·n)²), the neurites fanning toward μβ, at the angle `psi` about the mean orientation; `betafraction` = β/κ from 0 (Watson: WatsonNODDI) to 1; ODI as WatsonNODDI's (the dispersion across the fan); derived, Tariq's indices (Eqs. 17–22): kappa, beta, ODIP = (2/π)·arctan(1/(κ − β)) (along the primary dispersion orientation, the fan's plane), ODItot = (2/π)·arctan(1/√((κ − β)κ)) (overall), DAB = (2/π)·arctan(β/(κ − β)) (0 for Watson, 1 at β = κ), DAT = (τ2 − τ3)/τ1 (the orientation tensor's planarity), all equal to Tariq's Table 1; the fitted ODI is their ODI_S; the orientations from the voxel's tensor (μ its first eigenvector, the fan its second); `extraneurite` as WatsonNODDI's: `tensoraverage`, the averaged tensor (`binghamtensor`; the default), or `zeppelin`, its signal (two quadratures an image, about twice the time); the sticks by quadrature (no series: a whole brain in about 85 s on 4 threads); written with the dispersed views (Compartments, below) | S0, vic, viso, ODI, betafraction, theta, phi, psi | Dpar = 1.7e-3, Diso = 3.0e-3 mm²/s |
| | `IVIM(b = ..., bsplit = 200)` | intravoxel incoherent motion (Le Bihan et al., Radiology 1988): S0·[f·exp(−b·D*) + (1 − f)·exp(−b·D)], D and D* numbers, not tensors: one image per b-value, the directions combined (the scanner's trace-weighted images); each voxel starts from the segmented fit (D from b ≥ bsplit, f from its intercept, D* from what is left below: faster, and more often at the best minimum, than constant or BestOf starts); the faster component reported as D*; poorly determined at usual SNR (f 0.75% biased even at SNR 200, as crlb's second-order term predicts): check a protocol with crlb; the simplified IVIM: `Dstar = 0.02` fixed | S0, f, Dstar (to 0.2 mm²/s), D (to 4e-3) | |
| | `SMT(b = ...)` | the spherical mean technique, two compartments (Kaden et al., NeuroImage 2016; as in Devan et al., Magn Reson Imaging 2020): one value per shell, the mean over its directions (`sphericalmean(data, b)`); sticks and a zeppelin with the tortuosity limit, D⊥,ex = (1 − v_ax)·D_ax; protocols `SMT_PROTOCOLS` (Devan Table 2), tissues `SMT_NWM`, `SMT_NAWM`, `SMT_T2lesion`, `SMT_cBH` (Table 1) | S0, vax, Dax (mm²/s) | |
| | `SMTFreeWater(b = ...)` | `SMT` with free water, isotropic (Devan 2020's main confound): S0·[(1 − viso)·SMT + viso·exp(−b·Diso)] | S0, vax, Dax, viso | Diso = 3e-3 mm²/s (0 to 4e-3 when estimated) |
| | `SMTT2(b = ..., TE = ...)` | `SMT` with a T2 per compartment, shells at several echo times (Veraart et al., NeuroImage 2018; McKinnon & Jensen, MRM 2019): vax the volume fraction, not SMT's T2-weighted one | S0, vax, Dax, T2ax, T2ex | |
| qMT | `QMTSIR(TI = ..., TD = ..., magnitude = true)` | selective inversion recovery, two-pool qMT (Li et al., MRM 2010; Dortch et al., MRM 2018); TD one number or one per TI | PSR, R1f, Sf, M0f | kmf = 12.5 (≥ 1 when estimated), R1m = R1f, Sm = 0.83, Mzf_td0 = Mzm_td0 = 0 (both pools saturated at the start of TD) |
| | `QMTSIREqualR1(TI = ..., TD = ..., magnitude = true)` | `QMTSIR` with its two assumptions built in (R1m = R1f, both pools saturated at the start of TD), so the signal is one line: M0f·{1 + E_i·[(1 − E_d)·(a + b·E_k) − 1]}, with E_i = e^(−R1f·TI), E_d = e^(−R1f·TD), E_k = e^(−k·TI), k = kmf·(1 + PSR), a = (Sf + PSR·Sm)/(1 + PSR), b = PSR·(Sf − Sm)/(1 + PSR). Inversion recovery whose inversion efficiency, a + b·E_k, relaxes during TI from Sf toward the pools' weighted mean a at the exchange rate k; TD carries no exchange. The same fits as `QMTSIR`'s defaults in 0.6–0.75 of the time; defined at kmf = 0; the SIR protocols apply | PSR, R1f, Sf, M0f | kmf = 12.5 (≥ 1 when estimated), Sm = 0.83 |
| | `QMTCW(offset = ..., B1cw = ...)` | two-pool qMT under continuous-wave off-resonance irradiation at its steady state (Henkelman et al., MRM 1993): S = M0f·Mzf, Henkelman's closed form (the free pool's Lorentzian in full); `B1cw` the irradiation's amplitude (µT), 0 for the reference image. The two-pool model under saturation, which the pulsed models below approximate: its parameters are theirs | PSR, kmf, T2f, T2m, M0f | R1m = 1, R1f tied to R1obs = 1.0, B1 = 1, B0 = 0 |
| | `QMTYarnykh(offset = ..., B1e = ..., tm = ..., ts = ..., TR = ..., FA = ...)`, or the MT pulse as `mtpulse = RFPulse(...)`, `mtflip = ...` | pulsed MT with a spoiled gradient echo, Yarnykh's two-pool model (MRM 2002; Yarnykh & Yuan, NeuroImage 2004): each TR an excitation (FA, degrees; the free pool only), free recovery, then an off-resonance MT pulse (`offset`, Hz) of power-equivalent amplitude `B1e` (µT) over `tm`, saturating each pool at π·ω1²·g (the free pool's Lorentzian; the macromolecular pool's `lineshape`, `superlorentzian` by default), `ts` before the next excitation; the steady state in closed form; S = M0f·sin α·Mzf. Include an image without the MT pulse (`B1e = 0`): it is fitted with the others, not divided into them. R1f by default from an observed R1 map, `R1obs = r1map`, so the pools' slower recovery rate is R1obs (or `R1f = Free(start = 1.0)` with images at several flip angles); `B1` scales the excitation and the MT pulse, `B0` (Hz) moves every offset | as `QMTCW` | as `QMTCW` |
| | `QMTRamani(...)`, the same keywords as `QMTYarnykh` | pulsed MT with SPGR, Ramani et al.'s approximation (MRI 2002): the MT pulse replaced by continuous-wave saturation of its power averaged over TR (ω1² = (tm/TR)·(γ·B1·B1e)²), the excitations neglected, so Henkelman's CW steady state, S = M0f·Mzf: a 2×2 solve an image, 3× faster than `QMTYarnykh`; `ts` and `FA` taken and unused, the images at one flip angle and TR (no VFA images in the same fit). Biased on data the pulsed model describes: PSR −29% at 10°, −8% at 5° (white matter; bench/magnetizationtransfer/ramani.jl). For now also the model for a train of MT pulses before the readout ("Pulsed MT with SPGR", below) | as `QMTCW` | as `QMTCW` |
| | `QMTMAMT(...)`, the keywords of `QMTYarnykh`: the MT pulse as a block (`B1e`, `tm`) or as its shape and flip angle (`mtpulse = RFPulse(...)`, `mtflip`); the excitation's shape, `excitation = RFPulse(...)` (by default a 1-ms Hann sinc), `instant = true` to take it as instantaneous, or `excitation = nothing` for an instant one on the free pool alone | pulsed MT with SPGR by the two-pool Bloch–McConnell equations, Portnoy & Stanisz's minimal approximation (MAMT; MRM 2007): the free pool's Mx, My and Mz through the MT pulse, so its direct saturation is its own rotation and relaxation, not a rate; the macromolecular pool's transverse magnetization not followed, its Mz saturated at the rate π·ω1²·g (right for MT pulses of 10 ms or more beyond about 250 Hz from resonance after B0, and excitations up to 30°: within 0.1 σ of the generalized Bloch model; not for strong pulses within about 100 Hz of resonance or short intense ones); the pulse segment by segment, each an exact 5×5 matrix exponential (a shape's segments of equal duration and real amplitude, phases 0 or 180°); ideal spoiling. The reference for the other two's treatment of the MT pulse (compared with the excitation instant in both, `excitation = nothing`): Yarnykh's signal is above it near resonance (white matter, 12-ms block, TR 30 ms, 10°: at 4 and 8 µT, +20% and +79% at 1 kHz, +9% and +5% at 2 kHz, +2% and +4% at 5 kHz; under 0.1% from 50 kHz; bench/magnetizationtransfer/mamt_rk4.jl). Checked against an RK4 integration of its equations, Henkelman's steady state in the continuous-wave limit, and Yarnykh's model far from resonance. The excitation is played too (by default `sincpulse(1, 1e-3; tbw = 4, hann = true)`, scaled to `FA`; your scanner's as its samples), the free pool following it (relaxation and exchange as it goes), the macromolecular pool saturated by it at Graham's spectral rate (its power spectrum against the lineshape; Graham & Henkelman, JMRI 1997); the signal the transverse magnetization at the excitation's end. The RF two ways, one model (the same assumptions either way): `rf = :piecewise` (the default), each pulse as its segments' exact 5×5 exponentials; `rf = :continuous` (`using OrdinaryDiffEqTsit5` first: EQUIP does not depend on it), each pulse as a continuous function, by an ODE solver (Tsit5) at `tol = 1e-10` (the signals within about 2e-9), the independent check of the segments (they agree to 1e-7, held samples against interpolated; about 1 ms an image, Float64). Against the excitation taken as instant on the free pool alone (`excitation = nothing`, Yarnykh's SPGR; Portnoy & Stanisz's own sequence had no excitation inside the TR): at 10° the signals 1.1–2.5% lower, MTR up to 0.006, and PSR fitted with the instant one 2.5% low (bench/magnetizationtransfer/mamt_excitation.jl). `instant = true`: the excitation instantaneous, the free pool rotated and the macromolecular pool saturated by its integrated rate (relaxation and exchange during it neglected): PSR within 0.4% of the played model's up to 10°, 1.3% at 30° (bench/magnetizationtransfer/pulsed_fits.jl), where the free pool's instant excitation alone gives −0.1 to −27%. Fit times (a brain of 262,000 voxels, 11 images, 4 threads): with a block MT pulse, minutes; with a shaped one (the stock 25-ms Gaussian) the pulse's samples are played in every fit: from the default start at 25 µs, 87 minutes; with the pulse's segments from `mamtsegments`, started from `QMTSledPike`'s maps and stopped at a tolerance set by the noise, 4.3 minutes (32 s on 32 threads): "Fitting `QMTMAMT`", below | as `QMTCW` | as `QMTCW` |
| | `QMTSledPike(...)`, the keywords of `QMTYarnykh`, the MT pulse as a block or as its shape; `excitation` (its shape, by default a 1-ms Hann sinc) or `excitation = nothing` | pulsed MT with SPGR, Sled & Pike's approximation (J Magn Reson 2000; MRM 2001; as Portnoy & Stanisz, MRM 2007, describe it): the longitudinal magnetizations alone; the MT pulse saturates the free pool instantaneously at its centre by Sf, the fraction of its Mz the pulse's rotation and T2f leave (from the pulse's samples, R1 and exchange neglected), and the macromolecular pool as a rectangular pulse of the same energy lasting the FWHM of ω1(t)²; the excitation instantaneous, saturating the macromolecular pool by its integrated rate (or the free pool alone, `excitation = nothing`). For a shaped MT pulse Sf comes from per-image tables in T2f, B1 and B0 (built with the model, seconds on Julia's threads; checked then, a table that fails said by a warning; `tables = false` builds none, for scripts that make many models), so a fit never plays the pulse's samples: a brain of 262,000 voxels (the stock 25-ms Gaussian, 11 images) in 24 s on 4 threads, where `QMTMAMT` takes 7.5–9.3 hours with the pulse at 25 µs (bench/magnetizationtransfer/brain_pulsed.jl). PSR within 0.3% of `QMTMAMT` played for the Gaussian, within 0.9% for a block (bench/magnetizationtransfer/pulsed_fits.jl); the signals −0.75% at 1 kHz, under 0.05% from 5 kHz (block). The fast model for shaped MT pulses | as `QMTCW` | as `QMTCW` |

### SIR's Sf and Sm from the inversion pulse

(The rate a lineshape gives a pool under RF of amplitude ω1, rad/s, W = π·ω1²·g(Δ), is
`saturationrate(ω1, lineshape, T2, Δ)`: zero without RF, even where the lineshape is infinite,
and what every pulsed-MT model and Yarnykh's MTR correction use.)

`QMTSIR` fits Sf, the free pool's inversion efficiency, and fixes Sm = 0.83, the macromolecular
pool's saturation by a 1-ms block at T2m = 15 µs (Dortch et al., MRM 2018). Both follow from the
inversion pulse and the conditions it plays out in (B1, B0, T2m):

```julia
using EQUIP: RFPulse, saturationefficiency, inversionefficiency
blk = blockpulse(180, 1e-3)                                          # the 1-ms block
cmp = RFPulse([90, 180, 90], [0, 90, 0], [0.5e-3, 1e-3, 0.5e-3])     # composite 90x-180y-90x
saturationefficiency(blk, 15e-6)              # Sm = 0.831 (Gaussian lineshape, on resonance)
saturationefficiency(cmp, 15e-6)              # 0.690: twice the RF energy, Sm squared
inversionefficiency(cmp; B1 = 0.9)       # Sf = −0.999, where the block gives −0.951
inversionefficiency(blk; Δ = 100)        # −0.921, 100 Hz off resonance
c7 = composite7tpulse()                  # the 7 T composite (Dortch et al. 2013), 5.5 ms
inversionefficiency(c7; B1 = 0.5)        # −0.999 at half the nominal B1; the block 0.000
saturationefficiency(c7, 10e-6; B1 = 0.5)     # Sm = 0.760 (the paper's T2m, 10 µs)
Sm = [saturationefficiency(blk, 15e-6; B1 = b) for b in b1map]            # a map, from a B1 map
r = fit(QMTSIR(; SIR_5POINT...), data; Sm = Sm)
```

An `RFPulse` is segments of constant amplitude: per segment a flip angle (degrees), a phase
(degrees: 0 along x, 90 along y) and a duration (s), or one duration for the whole pulse, split
evenly among its segments (a shaped pulse's samples). `inversionefficiency(pulse; B1, Δ)`
rotates the free pool clockwise about each segment's effective field, as the Bloch equation turns
protons; `saturationefficiency(pulse, T2m; B1, Δ,
lineshape)` saturates the macromolecular pool at the rate π·ω1²·g(Δ), so Sm = exp(−π·g(Δ)·∫ω1²dt).
Both neglect relaxation and exchange during the pulse (the pulse short against T1 and 1/kmf), and
Sm assumes T2m far shorter than the pulse. `B1` is a B1 map's relative value, `Δ` how far the
pool resonates above the pulse's frequency, in Hz (a B0 map's value). For a pulse whose phases
are not all 0 or 180°, such as `composite7tpulse`, Sf off resonance depends on the sign of `Δ`.

Or give the models the pulse, and Sm is made from it in every voxel: `QMTSIR(; SIR_5POINT...,
pulse = blockpulse(180, 1e-3))` (also `QMTSIREqualR1`). Sm is then not a parameter: `T2m`
(15 µs), `B1` (1) and `B0` (0 Hz) take its place, fixed, so maps go in by name (`fit(m, data;
B1 = b1map)`) and their errors reach crlb, montecarlo and `leakage` by name too (`crlb(m, θ;
snr, uncertain = (B1 = 0.03,))`). Sf stays fitted, and takes the free pool's part of a B1 or B0
error: PSR moves about 0.18% per 1% of B1 (white matter, the 5-point scheme), through Sm alone.
Sm is reported with the fit, beside MPF: with a B1 map, an Sm map, the one the lines above make
by hand (`derived(r).Sm`; `writemaps` writes it), and crlb and montecarlo give its error from
the inputs' (`crlb(m, θ; snr, uncertain = (B1 = 0.03,)).sd.Sm`: 0.0093 for white matter,
|dSm/dB1|·0.03). At 7 T, as Dortch et al. (NeuroImage 2013) made their Sm map:
`QMTSIR(; TI, TD, pulse = composite7tpulse())` fitted with `T2m = 10e-6` (the paper's; the
default 15 µs is the 3 T paper's), `B1 = b1map` and `B0 = b0map`.

The lineshapes, g(Δ) in s for an offset Δ in Hz, normalized (∫ g d(2πΔ) = 1): `gaussian(T2, Δ)`
(Sm's default: finite on resonance), `lorentzian(T2, Δ)` (a liquid), `superlorentzian(T2, Δ)`
(the macromolecular pool of tissue, for MT pulses off resonance; infinite on resonance) and
`superlorentzianextrapolated(T2, Δ)`, qMRLab's default, finite on resonance: inside 1.5 kHz the
super-Lorentzian's value at 0.00016·Δ² + 1140 Hz (for pulses that reach the macromolecular pool
near resonance, as `QMTMAMT`'s excitation does).

### qMT's names

The field writes the same quantities under many names. Every EQUIP qMT model uses one set: the
free pool f and the macromolecular pool m, `PSR` = M0m/M0f (the pool size ratio, per free-water
proton, as a molality), `kmf` (the exchange rate from m to f, 1/s; k_xy is always from x to y),
`R1f`, `R1m`, `T2f`, `T2m`, `M0f`. One quantity comes derived, a map beside the parameters' with
its errors in `crlb` and `montecarlo`:

- `MPF` = M0m/(M0f + M0m) = PSR/(1 + PSR), the macromolecular proton fraction, of all protons
  (as a mole fraction; PSR is the ratio, MPF the fraction): linear in the macromolecular
  concentration with no offset (a gel series is plotted against it). Yarnykh's name; others'
  BPF, or f. `derived(r).MPF` for a fit, `c.sd.MPF` from crlb, and `nominal(m; MPF = 0.12)` makes
  a truth from it.

Other papers' names, and EQUIP's for them (a fit or `nominal` given one refuses it, naming it):

| other names | in EQUIP |
|---|---|
| F, M0B, M0b, M0r, M0m (the macromolecular pool's size, with M0f = 1) | `PSR` |
| BPF, f, fm, PSF (the macromolecular fraction) | `MPF`, derived: fit `PSR` |
| kb, kr, kba (the exchange rate from m to f) | `kmf` |
| kf, kfm, kab, k (the exchange rate from f to m) | kfm = kmf·PSR, not a parameter: fit `kmf` |
| R, RM0B (Henkelman et al., MRM 1993: not directional, kmf = R·M0f and kfm = R·M0m) | with M0f = 1, R is `kmf` |
| T2r, T2B, T2b / T2A, T2a, T2F | `T2m` / `T2f` |
| R1r, R1B, R1b / R1A, R1a, R1F | `R1m` / `R1f` |
| M0A, M0a | `M0f` |

### Pulsed MT with SPGR

```julia
offsets = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3]
m = QMTYarnykh(offset = [offsets; offsets; 0], B1e = [fill(4.0, 6); fill(8.0, 6); 0],   # µT; 0: MT off
               tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
r = fit(m, data; R1obs = r1map, B1 = b1map, B0 = b0map)       # maps from other scans (Hz for B0)
```

Each acquisition field is one number for every image or one per image (several flip angles or
TRs are allowed). The MT pulse is given either by its power-equivalent amplitude, `B1e` =
√(∫B1²dt/tm) in µT, and `tm`, or by its shape and nominal flip angle per image: `mtpulse =
RFPulse(...)` (its segments; its duration is tm) and `mtflip` (degrees), from which EQUIP
works out B1e. The macromolecular pool's `lineshape` is any function `(T2, Δ) -> g`.

**Interleaved or a train.** These models are of the interleaved sequence: an MT pulse before
every excitation of the spoiled gradient echo, the signal its steady state over TRs. For an MT
preparation, a train of MT pulses and then the readout, use `QMTRamani` with `TR` the pulses'
period (a pulse and its gap) and `ts = 0`: the train's steady state, right for a train long
enough to reach it (`FA` unused). Models of a train with the other approximations are planned.

**Stock pulse shapes**, as qMRLab defines them (Bernstein et al., Handbook of MRI Pulse Sequences,
2004), so a protocol's pulse can be written without its samples: `gaussianpulse(flip, duration;
bw, hann)` (truncated at 60 dB, or set by its spectrum's FWHM `bw` in Hz; the usual MT pulse) and
`sincpulse(flip, duration; tbw = 4, hann)` (`tbw` its time-bandwidth product; the usual
excitation), either Hann-windowed with `hann = true`. Each is an `RFPulse` on a raster, 25 µs for
the Gaussian and 20 µs for the sinc by default (a scanner's own is about 5 µs: `raster = 5e-6`),
its net flip angle `flip`:

```julia
m = QMTMAMT(offset = [offsets; 0], mtpulse = gaussianpulse(500, 12e-3), mtflip = [fill(500, 6); 0],
            ts = 0.002, TR = 0.030, FA = 10)
```

`QMTMAMT` plays the shape segment by segment, one matrix exponential each (480 for 12 ms at
25 µs), and `QMTSledPike` does for its Sf, so the raster sets their cost and their accuracy:
segments of constant amplitude put copies of the pulse's spectrum at multiples of 1/raster. With
1/raster at least twice the largest MT offset, within 1e-6 of the continuous pulse
(bench/magnetizationtransfer/mamt_ode.jl, against SciML's ODE solvers; 25 µs: offsets to 20 kHz);
near a multiple of it, an offset sees the copies (1e-3 at 5 kHz with 64 segments of a 12-ms
pulse). A narrow-band pulse also does with a coarser raster, as long as no offset lies within its
bandwidth of a multiple of 1/raster. The excitation, on resonance, is not limited by it; its
20-µs default puts `QMTMAMT` within 1.1e-5 of the excitation played at 5 µs (10 µs: 2.2e-6).
`QMTYarnykh` and `QMTRamani` take only the shape's power (its B1e), so for them the raster does
not matter.

**Fitting `QMTMAMT`.** Fitted from its default start, `QMTMAMT` spends its time getting near
the answer and then taking each parameter to 1e-8 of itself, far below the noise, and with a
shaped MT pulse each evaluation plays every segment of it (one 5×5 exponential each: nearly all
the time; a symmetric pulse's mirror segments share theirs). Three steps take the lab's protocol
(11 images, offsets 1-16 kHz, the stock 25-ms Gaussian) from 80 to 3.7 ms a voxel, a brain of
262,000 voxels from 87 minutes to 4.3 on 4 threads (32 s on 32), the maps within 0.011 SD of
the default fit's in 99% of voxels, 0.07 at most:

- **The MT pulse on the fewest segments that keep it accurate**, `mamtsegments(m)`. Give the
  pulse as precisely as you have it (your scanner's samples, or a stock pulse on a fine raster);
  it averages the samples over fewer, longer segments and keeps the coarsest count whose signals
  stay within `tol` of the pulse as given (1e-4 of M0f by default: a tenth of the noise's SD at a
  reference image SNR of about 100), for B0 within ±`B0` Hz (200 by default: the largest |B0| in
  your map) and a wide range of tissues, in seconds. How few depends on the pulse, the offsets
  and B0 (copies of the pulse's spectrum at multiples of 1/segment must stay off water), so it is
  measured, not guessed: for this protocol 71 of 5000 segments (352 µs); for nine protocols from
  the lab and the literature, 99 to 414 µs (bench/magnetizationtransfer/mamt_calibrate.jl). The
  excitation stays at its default (20 µs: within 0.004 SD).
- **Start from `QMTSledPike`'s maps**, fitted first (seconds for a brain): close to `QMTMAMT`'s
  answer (PSR 0.07%, kmf 2%, median), which then takes three iterations instead of ten. Give it
  the coarse pulse too: where its Sf tables fail their check (an offset near resonance), it
  computes Sf from the samples, 70× cheaper with 71 of them than with 5000.
- **Stop at a tolerance set by the noise**, `solver = LM(ftol = 1e-5)`. A fit stopped at `ftol`
  is left about √(ftol·(m − p)) of its SDs from its minimum (m images, p free parameters; here
  0.008). The defaults are tight because a loose test can stop early in a flat valley (`solver`,
  above); for `QMTMAMT` none did, measured in the data's own metric, the sum of squares left
  (bench/magnetizationtransfer/mamt_tolerance.jl).

```julia
using EQUIP: mamtsegments, LM
offsets = [1e3, 2e3, 4e3, 8e3, 16e3]
acq = (offset = [offsets; offsets; 0], mtflip = [fill(500, 5); fill(1000, 5); 0], ts = 0.003, TR = 0.050, FA = 10)
m = mamtsegments(QMTMAMT(; acq..., mtpulse = gaussianpulse(500, 25e-3; raster = 5e-6)))   # seconds
fixed = (mask = mask, R1obs = r1map, B1 = b1map, B0 = b0map)
sp = fit(QMTSledPike(; acq..., mtpulse = m.mtpulse), data; fixed...)                    # the start
start = (; (n => Free(start = sp.params[n]) for n in keys(sp.params))...)
res = fit(m, data; fixed..., start..., solver = LM(ftol = 1e-5))
```

**`QMTMAMT`'s errors at low SNR.** Checked end to end (the recipe on 2000 noisy copies of white
matter), the fits reach `crlb` where its first order holds, but at the lab's SNR (a reference
image SNR of 110) T2f's SD is 2.8 times crlb's and kmf's 1.1 times (PSR, T2m and M0f within 2%):
judge a protocol by T2f or kmf there with `montecarlo`. `crlb(...; secondorder = true)` on
`QMTMAMT` compiles for about 3 minutes on its first call (0.02 s after).

An MT pulse exactly on resonance (a voxel whose B0 equals an offset) makes the super-Lorentzian,
and so the macromolecular pool's rate in `QMTMAMT`, infinite: that voxel's fit fails (status
`Failed`) and the others go on.

**Where `QMTMAMT`'s rates hold.** Checked against the generalized Bloch model (Assländer et al.,
MRM 2022, through its authors' MRIgeneralizedBloch.jl; bench/magnetizationtransfer/
mamt_gbloch.jl): the MT pulse's instantaneous rate π·ω1(t)²·g(Δ) matches it for MT pulses of
10 ms and more beyond about 250 Hz from resonance after B0 (whole protocols down to 234 Hz within
0.1 σ, PSR within 0.22%), and the excitation's constant Graham rate for excitations up to 30°
across the B0 band (within 0.01 σ, PSR 0.05%). Within about 100 Hz of resonance a strong pulse,
and a short intense one (2 ms or less at 8 µT or more), is outside every rate model: keep MT
offsets clear of resonance by more than the B0 range.

**Ramani's approximation.** `QMTRamani` takes the same acquisition and replaces the pulsed
sequence by continuous-wave saturation of the MT pulse's power averaged over TR, leaving out the
excitations (Ramani et al., MRI 2002): three times faster (a whole brain in 0.8 s against 2.4 s,
4 threads), and as precise on its own data, but biased where the excitations matter. Fitted to
signals `QMTYarnykh` describes (white matter, the protocol above), PSR comes out 28–30% low at
10° and 8% low at 5°, T2f 40% and 9% high (bench/magnetizationtransfer/ramani.jl): the excitation acts on the free
pool as an extra loss of about −ln(cos α)/TR, 0.5 s⁻¹ at 10° and TR 30 ms, against R1f ≈ 1 s⁻¹.
Use it for small flip angles, or to compare with work done with it. `QMTCW` is the
continuous-wave experiment itself (irradiation until the steady state, then the readout), and the
family's model: the two pools under saturation, whose parameters, defaults and R1f tie
`QMTYarnykh` and `QMTRamani` take.

**T1 and qMT together.** Variable-flip-angle images are SPGR images without the MT pulse, so they
go in the same acquisition (`B1e = 0` at their flip angles and TR) and the fit takes R1f from
them, `R1f = Free(start = 1.0)`, in place of an R1 map:

```julia
m = QMTYarnykh(offset = [offsets; offsets; 0; 0; 0; 0], B1e = [fill(4.0, 6); fill(8.0, 6); 0; 0; 0; 0],
               TR = [fill(0.030, 13); fill(0.015, 3)], FA = [fill(10, 13); 3; 10; 20], tm = 0.012, ts = 0.002)
r = fit(m, data; R1f = Free(start = 1.0), B1 = b1map)
```

Better than an R1 map, measured (white matter, MT-off SNR 100, a B1 map with a 3% SD;
bench/magnetizationtransfer/joint_r1.jl): PSR's RMSE 6.4% against 14.6% with R1obs from a single-pool VFA fit
(its noise, its B1 error and its bias: on two-pool data it reports 1.258 s⁻¹ for the two pools'
slower rate 1.100, +14%), and PSR moves −0.11% per 1% of B1 against −1.74% (R1f and kmf take
B1's error instead). Data from different sequences fitted together (SIR with VFA, say) need a
joint model: on the roadmap. Mind the
noise level when simulating: `snr` is relative to M0f, and an SPGR image is M0f·sin α·Mzf, about
an eighth of M0f at 10°, so `snr = 800` gives the image without the MT pulse an SNR of about 100.

### MTR

The magnetization transfer ratio is calculated from images, not fitted: MTR = 1 − S/S_ref, an
image with the MT pulse against a reference acquired the same way without the MT effect (the MT
pulse off, or far off resonance: 100 kHz saturates white matter by less than 0.01% at 8 µT), one
MTR for every MT image, so for every offset and power. A fraction, as every fraction in EQUIP
(MPF, the diffusion models' volume fractions): ×100 for percent units.

```julia
M = mtr(mt, ref)                          # two images of the same size: one map
M = mtr(mtstack, ref; mask = brain)       # x × y × z × n MT images, one reference: n maps
```

`NaN` where there is no answer: a reference that is 0 (outside the field of view, a resampled
image's edge), negative or not finite, and outside `mask`. Nothing is clamped: in a voxel with
no MT effect (CSF), noise makes MTR negative about half the time, and keeping those values keeps
a region's mean unbiased.

With an acquisition's images, every image against the reference, named by its index (which
image is the reference is the protocol's; you know it): one voxel's images as a vector, or maps
with the images along the last dimension, as for `fit`. The result keeps the images' order
(image j's MTR at index j; the reference's own is 0).

```julia
mtr(signal(m, θ); reference = 13)                 # each image's MTR, predicted for a tissue
M = mtr(data; reference = 13, mask = brain)       # maps: M[:, :, :, j] is image j's MTR
M = mtr(data; reference = [13, 26])               # against the mean of two (±100 kHz, say)
```

With a reference per MT power, one call per reference. Write the maps as any array, with
`writeimage` (MRImages).

**MTR's errors, from the images.** MTR is not fitted, so its errors come from the images' own
noise, not from a fit's covariance: `propagate` takes a model, a tissue and any function `g` of
one voxel's images (a number or a vector), and gives that function's errors by the delta method
(as `propagate(c, g)` does for a function of a fit's parameters).

```julia
g(y) = mtr(y; reference = 3)[1:2]                 # images 1 and 2 against image 3
e = propagate(m, θ, g; snr = 800)                 # e.truth, e.sd, e.cov (between the MT images)
e.sensitivity.PSR, e.sensitivity.B1               # ∂MTR/∂PSR, ∂MTR/∂B1: the physics
```

- SD and covariance ∇g·Σ·∇gᵀ, Σ the noise model's (`snr` relative to M0f, `σ`, `Σ`,
  `averages`). For one MT image against one reference, SD = (σ/S_ref)·√(1 + (S/S_ref)²). MTRs
  sharing a reference are correlated, which `cov` gives (an MTR asymmetry's error, a CNR across
  offsets). Checked against 100,000 simulated copies at a reference SNR of 25: the SDs within
  2%. The ratio's own bias, −S·σ²/S_ref³, is about 1% of its SD there, and not given; at low SNR
  (a reference SNR near 5), or with Rician noise, simulate: `simulate(m, θ; snr, noise, n)`
  and the same `g` on each copy.
- `sensitivity`: ∂g/∂p for every parameter of the tissue given as a number, through the model:
  how MTR moves with PSR, or with B1. A B1 known only to within σ_B1 gives MTR an error of
  |∂MTR/∂B1|·σ_B1, which an objective adds to the SD in quadrature.

**MTR's B1 correction.** MTR moves with B1 through the MT pulse's power (the bound pool's
saturation rate goes as B1²) and the readout's flip angle: about −11% to +6% over B1 0.8–1.2 in
white matter (a 19-ms pulse at 2 kHz). `b1correctedmtr` corrects a map with a B1 map (the actual flip
angle over the nominal), by one of two published methods:

```julia
M = mtr(mt, ref)
Mc = b1correctedmtr(M, b1map; method = :yarnykh, offset = 2e3, B1e = 3.92, tm = 0.019, TR = 0.043, FA = 10)
Mc = b1correctedmtr(M, b1map; method = :ropele, mask = whitematter)      # or a `slope` you give
```

- `:yarnykh` (Yarnykh, Proc ISMRM 2009; the default): analytical, from the pulsed-MT SPGR equations and the
  MT image's acquisition (the MT pulse's offset, power-equivalent amplitude B1e and duration tm;
  TR; the readout's flip angle), with constants for brain at 3T (the bound pool's exchange rate
  kmf = 30 s⁻¹ and T2m = 11 µs, R1 = 1 s⁻¹; the super-Lorentzian lineshape unless `lineshape` says
  otherwise, as for the qMT models). Against MTR from `QMTYarnykh` and `QMTMAMT` over B1
  0.8–1.2: within 0.1% (white matter, QMTYarnykh) to 2.4% (grey matter), where the uncorrected
  MTR moves 10–12%; up to 8% at B1 0.6 or 1.4. No mask needed. NaN where the actual flip angle,
  B1 times the readout's, is 90° or more.
- `:ropele` (Ropele et al., Magn Reson Med 2005): empirical, MTR − slope·(B1 − 1), MTR taken as
  linear in B1 over ±20%; the slope by linear regression of MTR on B1 within a mask of the same
  images (theirs, white matter eroded by a voxel, so that grey matter and CSF do not enter), or
  one you give (it depends on the scanner's coil and the sequence: one per protocol). It
  assumes B1 and the tissue's own MTR are not correlated within the mask.

### MTsat

The MT saturation (Helms et al., Magn Reson Med 2008) is calculated, not fitted: the additional
saturation of the free pool by one MT pulse per TR, from three spoiled gradient echo (FLASH)
images, MT-, PD- and T1-weighted (the last two without the MT pulse), by closed forms in the
small-flip-angle approximation. Less dependent than MTR on T1 and on B1, which the dual-flip-angle
R1 and amplitude A remove. A fraction (×100 for percent units, as the hMRI toolbox reports it);
R1 and A come with it.

```julia
FA = (MT = 6, PD = 6, T1 = 21)                   # degrees, by image
TR = (MT = 0.025, PD = 0.025, T1 = 0.011)        # s
r = mtsat(mt, pd, t1; FA, TR, mask = brain)       # r.MTsat, r.R1 (1/s), r.A, at the nominal flip angles
M = b1correctedmtsat(r.MTsat, b1map, 0.4)        # MTsat corrected for B1, C = 0.4 (below)
```

As `mtr`: numbers give numbers, arrays give maps (a stack of MT images against one PD- and
T1-weighted pair gives one map per MT image), NaN where there is no answer and outside `mask`.
The results follow Julia's type promotion: MTR keeps Float32 data's precision, while MTsat and the
B1 corrections, whose flip angles and constants are Float64, give Float64 (`Float32.(r.MTsat)` if
you want Float32 maps). The PD- and T1-weighted images need different FA²/TR, or R1 and A are
undetermined (an error). The MTsat a tissue shows under a protocol is the qMT model's
images' MTsat, `y = signal(m, θ)` then `mtsat(y[3], y[1], y[2]; FA, TR)`, and its errors come from
`propagate` (below).

**B1.** MTsat is computed at the nominal flip angles, from the apparent R1 and A, whose B1
dependence cancels the B1² of the MT pulse's saturation to first order (Helms' inherent
correction); the residual, the bound pool's saturation growing more slowly than B1², is
corrected by `b1correctedmtsat(MTsat, B1, C)`, MTsat·(1 − C)/(1 − C·B1) (Helms, Weiskopf & Lutti
2021), a step of its own as `b1correctedmtr` is for MTR. `C` is required:

- **0.4** for the MPM protocol's MT pulse (220°, 4 ms Gaussian, 2 kHz, 3T; Weiskopf et al. 2013,
  and measured in vivo by Helms 2021: 0.402 in white matter, 0.385 in grey);
- **for another MT pulse**, its own C, from EQUIP's qMT models: `mtsatcalibration(m, θ)`, your
  protocol as a model and a tissue, the C that makes the corrected MTsat of the model's images
  least dependent on B1. For the MPM protocol it gives 0.383 (white matter) and 0.378 (grey),
  against Helms' 0.40 in vivo.

```julia
m = QMTYarnykh(; offset = [0.0, 0.0, 2e3], mtpulse = gaussianpulse(1, 4e-3), mtflip = [0, 0, 220],
               ts = 0.5e-3, TR = [0.0237, 0.0187, 0.0237], FA = [6, 20, 6])   # PDw, T1w, MTw
θ = merge(nominal(m), (PSR = 0.15, kmf = 20.0, T2f = 0.04, R1obs = 1.1))       # white matter
C = mtsatcalibration(m, θ)                                                              # 0.383
M = b1correctedmtsat(r.MTsat, b1map, C)
```

With C = 0.4, MTsat from the models' images moves −0.6% to +1.5% over B1 0.8–1.2 (white matter;
grey −0.8% to +1.8%), where uncorrected it moves ±12%. R1 and A are the apparent ones, at the
nominal flip angles; corrected for B1, `r.R1 .* b1map.^2` and `r.A ./ b1map`. Not as qMRLab and
the Spinal Cord Toolbox compute it: they correct R1 and A for B1 but keep the MT image's nominal
angle before the same correction, which leaves 5–6% at B1 = 1.2 (the hMRI toolbox's Helms
pipeline is this one).

**A protocol of your own**: `design(f, lower, upper)` searches any objective, as for MTR.
examples/mtsat_design.jl searches the MT pulse's offset and flip angle, the TRs and the flip
angles for MTsat's CNR per √(scan time) between two tissues, at the MPM protocol's MT power, each
candidate with its own C from `mtsatcalibration` and the corrected MTsat's leftover B1 dependence
counted with the noise: +16% over the MPM protocol with offsets from 2 kHz (+14% by QMTMAMT, the
two-pool Bloch equations), +25% with offsets from 1 kHz (illustrative tissues).

**Its errors, from the images**, as MTR's: a pulsed-MT model whose acquisition holds the three
images (the MT pulse off in the first two) and `propagate`:

```julia
g(y) = mtsat(y[3], y[1], y[2]; FA = (MT = 6, PD = 6, T1 = 20), TR = (MT = 0.0237, PD = 0.0237, T1 = 0.0187)).MTsat
e = propagate(m, θ, g; snr = 800)                 # e.truth, e.sd; e.sensitivity.B1, .PSR
```

## Writing a model

### In one step: `@mrimodel`

Put `@mrimodel` in front of an ordinary Julia function of one observation:

```julia
using EQUIP

"""Stretched-exponential T2 decay."""
@mrimodel StretchedDecay(TE; S0   = Free(start = :scale, lower = 0),
                             T2   = Free(start = 0.05, lower = 1e-6),
                             beta = Free(start = 0.9, lower = 0.1, upper = 1)) =
    S0 * exp(-(TE / T2)^beta)

m = StretchedDecay(TE = 0.01:0.01:0.32)
res = fit(m, data; mask)                 # crlb, montecarlo, simulate, design: as any model
```

- **The name** becomes the model type; **the positional arguments** its acquisition, given by
  name when the model is made, one value per observation or one number for every observation
  (repeated once per observation when the model is made, so a design can still vary it; in the
  body, the observation's value); positional arguments **with a default** are options
  (`magnitude = true`; or a function the body calls, WatsonNODDI's
  `extraneurite = tensoraverage`).
- **The keywords** are the parameters, in order, their defaults the default roles: `Free(...)`
  (its start may use the acquisition: `T2 = Free(start = mean(TE))`, `TE` the whole vector); a
  number or `Fixed(...)` for fixed; another parameter's name for a tie (`R1m = R1f`), or a
  formula of others (`R1m = 0.8 * R1f`); no default for a free parameter whose start is given
  in the call (`fit(m, data; T2 = Free(start = 0.05))`).
- **The body**, any number of lines (`@mrimodel function Name(...) ... end`), is the signal of
  one observation. The macro writes the struct, its keyword constructor, `parameters` and a
  `signal!` that calls the body for each observation; `@macroexpand` shows the code. A fit
  allocates nothing and runs as fast as the hand-written models: `QMTSIR` written this way, per
  observation, gives the same fits bit for bit, at the same speed (the compiler moves the
  arithmetic that does not depend on the observation out of the loop).
- **`@hoist` lines**, at the start of the body, are computed once for all observations instead
  of once per each: for work that does not depend on the observation and is not plain
  arithmetic, a function's call (`sin`, `cos`, `exp`, a distribution), which the compiler does
  not move out of the loop by itself. One line, `@hoist n = fiberdirection(theta, phi)`, or a
  block, `@hoist begin ... end`; they may use the parameters, the options and earlier `@hoist`
  names, not the acquisition, and `@mrimodel` checks them when the model is defined. A fiber's
  direction is the usual case (below, with the directions).
- **Another model's signal**: the body can call a model made with `@mrimodel`, defined before
  it, by name: the call is that model's signal of the observation, its acquisition and options
  before the `;`, in its order, and each of its parameters after it, by name. A time form on its
  rate form, the equation written once, is what the built-in time forms do:

  ```julia
  @mrimodel MyT2(TE; S0 = Free(start = :scale, lower = 0),
                     T2 = Free(start = 0.05, lower = 1e-6)) =
      R2Decay(TE; S0, R2 = 1 / T2)            # R2Decay's signal at R2 = 1/T2
  ```

  The called model's `@hoist` lines run at each call (once per observation); `newmodel` writes
  the called models into the file, so it stands alone.
- A docstring before `@mrimodel` documents the model; hooks are added afterwards as ordinary
  methods (`EQUIP.datastart(m::StretchedDecay, y, p) = ...`).
- When the model outgrows the one-line form, `newmodel(StretchedDecay)` writes it out as a file
  of plain code (the hand-written form below, the body as the signal of one observation, the
  roles as written, the docstring kept), to edit and `include`: the same fits. The relaxometry
  models are made so too, and ADCDecay, ADCKurtosis, IVIM and the SMT models: `newmodel(T1IR)`
  writes T1IR out, a start for a model of your own.
  `newmodel(:Name; acquisition = [:TE], parameters = [:S0, :T2])` writes a blank one, with
  TODOs.

### Compartments

The diffusion compartments EQUIP's own models are made of, public in EQUIP for writing yours
(bring them in by name, `using EQUIP: iso, stick, zeppelin, powder`; b in s/mm², D in mm²/s). The names are Microstructure.jl's (Gong &
Yendiki, Imaging Neuroscience 2026), for the compartments of Panagiotaki et al.'s taxonomy
(NeuroImage 2012), where `iso` is the "ball":

| compartment | signal |
|---|---|
| `iso(b, D)` | exp(−b·D): isotropic Gaussian diffusion (free water, an extra-cellular space, an ADC), the same in every view; with D = 0, immobile water (a "dot") |
| `stick(b, D, powder)`, `stick(b, D, ξ)` | a stick's spherical mean (powder average), √π·erf(√(bD))/(2√(bD)); along one direction at cosine ξ to the fiber, exp(−b·D·ξ²) |
| `zeppelin(b, D∥, D⊥, powder)`, `zeppelin(b, D∥, D⊥, ξ)` | an axially symmetric tensor: its spherical mean, exp(−b·D⊥)·√π·erf(√(b(D∥ − D⊥)))/(2√(b(D∥ − D⊥))); along one direction at cosine ξ to the fiber, exp(−b·D⊥)·exp(−b·(D∥ − D⊥)·ξ²) |

A stick or a zeppelin takes its view explicitly, `powder` (its spherical mean) or a cosine ξ
(along one gradient direction); without one it is an error that says which to write. A zeppelin
with D⊥ > D∥ (oblate) is allowed in both views (its spherical mean then takes erfi); to keep
D⊥ ≤ D∥ in a model that fits D⊥, give it a fraction, D⊥ = fperp·D∥ with bounds 0 and 1. The
cosine comes from two helpers, not compartments themselves:

| helper | gives |
|---|---|
| `fiberdirection(θ, φ)` | a fiber's unit direction n = (sinθ·cosφ, sinθ·sinφ, cosθ), an `SVector{3}` like `g[j]`; once per voxel: a `@hoist` line, or before the loop over images in a `signal!` by hand |
| `uniformdirections(N)` | N gradient directions spread evenly over the sphere (electrostatic repulsion), to simulate a scheme |
| `inner(g[j], n)` | ξ, the cosine between image j's gradient direction g[j] (a unit `SVector{3}`) and the fiber n: EQUIP's dot product, summed in order, inlined, nothing allocated, on static vectors and tuples; LinearAlgebra's `g[j] ⋅ n` (`using LinearAlgebra`; EQUIP does not export it) gives the same, but is slower on the dual numbers of a fit with many parameters and of crlb |

**Dispersed views.** A third kind of view, between one direction and `powder`: the compartment's
signal averaged over a distribution of fiber directions about an axis. One direction is a Watson
distribution with κ → ∞, and `powder` is κ = 0, so the three are one family:

| view | the signal averaged over |
|---|---|
| a cosine `ξ` | one fiber direction |
| `w(g)`, with `w = watson(κ, μ)` | the Watson distribution W(n) ∝ exp(κ·(μ·n)²) about the axis μ (NODDI's; ODI = (2/π)·arctan(1/κ)); `g` the gradient direction, `g[j]` in a model; `w(ξ)` the same from the cosine ξ = g·μ itself |
| `B(g)`, with `B = bingham(κ, β, μ, μβ)` | the Bingham distribution exp(κ(μ·n)² + β(μβ·n)²), fanning toward μβ (Bingham–NODDI's); `g` the gradient direction, three components |
| `powder` | every direction equally (the spherical mean) |

`stick(b, D, w(g[j]))` and `zeppelin(b, D∥, D⊥, w(g[j]))` take it as they take `powder`, the two
distributions alike: each holds its axes and takes the image's gradient direction. Make the
distribution once per voxel (a `@hoist` line), not once per image. Each image then costs a short
sum, whatever its b-value (the stick's part of the series is tabulated in b·D once, with its first
two derivatives, and interpolated by quintic Hermite): about 3 µs for a 63-image NODDI signal,
the same when the b-values vary by direction as scanners write them. A view averages the
*signal*. NODDI's extra-neurite space instead averages the zeppelin's *tensor* (Zhang 2012,
Eq. 5), an approximation: `tensoraverage(b, D∥, D⊥, w(g))` gives that tensor's signal, with the
same arguments as `zeppelin` (over W the averaged tensor is again a zeppelin along μ,
`watsontensor(D∥, D⊥, w)`; over B a 3×3 tensor, `binghamtensor(D∥, D⊥, B)`). The built-in
`WatsonNODDI` and `BinghamNODDI` are written this way, with `@mrimodel` and `@hoist`
(src/models/diffusion/noddi.jl), their option `extraneurite` either function. Watson is
accurate (2e-8) for κ up to 64 at any b; Bingham by quadrature, about 0.6 µs an image.

```julia
using EQUIP: watson, stick, powder
w = watson(5.0)                                      # once per voxel
stick(2500.0, 1.7e-3, w(0.8))                        # the gradient at cosine 0.8 to the axis
stick(2500.0, 1.7e-3, watson(0.0)(0.8)) ≈ stick(2500.0, 1.7e-3, powder)   # κ = 0: powder
```

The compartments are diffusion only. Relaxation is written in the model as its equation, as the
paper writes it: `exp(-TE / T2)`, `1 - 2exp(-TI / T1)`, and a compartment's T2 as a factor of it,
`vax * exp(-TE / T2ax) * stick(...)`, in a model whose acquisition has several echo times.
(Microstructure.jl's compartments carry a T2 each instead, used only with multi-TE data.)

```julia
using EQUIP
using EQUIP: stick, zeppelin, powder

@mrimodel ThreePool(TE; S0 = Free(start = :scale, lower = 0), fmw = Free(start = 0.1, lower = 0, upper = 0.5),
                    fcsf = Free(start = 0.05, lower = 0, upper = 0.5), T2mw = Free(start = 0.015),
                    T2ie = Free(start = 0.08), T2csf = 2.0) =                # CSF's T2 known
    S0 * (fmw * exp(-TE / T2mw) + (1 - fmw - fcsf) * exp(-TE / T2ie) + fcsf * exp(-TE / T2csf))

@mrimodel MyIVIM(b; S0 = Free(start = :scale, lower = 0), f = Free(start = 0.1, lower = 0, upper = 0.5),
                 Dstar = Free(start = 0.02), D = Free(start = 1e-3, lower = 0)) =
    S0 * (f * exp(-b * Dstar) + (1 - f) * exp(-b * D))    # two exponentials: no compartments needed

@mrimodel SMTwithT2(b, TE; S0 = Free(start = :scale, lower = 0), vax = Free(start = 0.5, lower = 0, upper = 1),
                    Dax = Free(start = 2e-3, lower = 0), T2ax = Free(start = 0.08), T2ex = Free(start = 0.05)) =
    S0 * (vax * exp(-TE / T2ax) * stick(b, Dax, powder) +
          (1 - vax) * exp(-TE / T2ex) * zeppelin(b, Dax, (1 - vax) * Dax, powder))

@mrimodel NerveZ(b, ξ; S0 = Free(start = :scale, lower = 0), vax = Free(start = 0.5, lower = 0, upper = 1),
                 Dax = Free(start = 2e-3, lower = 0)) =                        # ξ = g·z, fibers along z
    S0 * (vax * stick(b, Dax, ξ) + (1 - vax) * zeppelin(b, Dax, (1 - vax) * Dax, ξ))
```

The compartments are inlined: a model written with them is as fast as the equation written out.
More, each fitted to simulated data (inversion recovery, a T2 decay against the built-in T2Decay):
examples/compartments.jl.

A model with one image per gradient direction (DTI, a stick and a zeppelin along a fiber) takes
two acquisition fields, `b` and `g`, each one value per image: the b-value, and the gradient
direction as a unit vector (an `SVector{3}`; a model reads image j's as `g[j]`, or its
components as `gx, gy, gz = g[j]`). `diffusionencoding` makes them from a .bval and a .bvec,
checked: a direction per b-value, unit vectors where b > 50 s/mm². For protocols that set
several b-values under one nominal b by the vector's length (the .bval's b for every image,
shorter vectors where b is lower), `diffusionencoding(bval, bvec; scaleb = true)` uses b·|g|² and
the unit vector, as MRtrix does by default (also `readdata(...; scaleb = true)` and `--scaleb yes`
on the command line); not the default, so a wrong file is still refused. The built-in models check
the same when made from `b` and `g` by hand, and refuse a `g` that is not SVector{3}s:

```julia
acq = diffusionencoding("dwi.bval", "dwi.bvec")       # (b = ..., g = ...)
m = DTI(; acq...)                                     # built in; any model with these fields
```

With `@mrimodel`, name the acquisition `b` and `g` and the model is directional: in the body `g`
is the image's direction (`ξ = inner(g, fiberdirection(theta, phi))`), and the macro writes the struct
as the built-in models': `g` of type `DiffusionDirections` (SVector{3}s), checked by `checkencoding` when
the model is made (a direction per b-value, unit vectors where b > 50). `newmodel` writes that
struct out too. A struct written by hand gets the same with two lines:

```julia
using EQUIP: MRIModel, DiffusionDirections, checkencoding
@kwdef struct MyModel{A<:AbstractVector,G<:DiffusionDirections} <: MRIModel
    b::A                                # b-values (s/mm²)
    g::G                                # gradient direction of each image (a unit SVector{3})
    MyModel(b::A, g::G) where {A,G} = new{A,G}(b, checkencoding(b, g))   # checked when made
end
```

**The frame of the directions.** EQUIP keeps the gradient directions as they came, so every
direction it reports (a fiber's `theta` and `phi`, Bingham's `psi`, DTI's and DKI's `V1x`, `V1y`,
`V1z`) is in the .bvec's frame. For a .bvec from dcm2niix or FSL that is the image's voxel axes,
with x negated where the image is stored in neurological order: FSL's convention, the same as
dtifit's V1, so the maps overlay correctly in FSLeyes. It is not scanner (world) coordinates,
MRtrix's convention: compare directions with MRtrix's output, or fix `theta` and `phi` to maps
another program made, only in the same frame. Scalar maps (FA, MD, NDI, ODI, ...) do not depend
on it. Each direction map's sidecar says so (`"DirectionFrame": "bvec"`). A conversion to
scanner coordinates is on the roadmap.

With fiber angles, compute the direction once per voxel with a `@hoist` line, and the cosine
`ξ = inner(g, n)` for each image. Without `@hoist` the body's sines and cosines are computed for
every image, and the fit takes about twice as long (examples/directional_models.jl times both).
The built-in `StickZeppelin`, `StickZeppelinBall` and `BallStick` are written this way
(src/models/diffusion/multicompartment.jl):

```julia
using EQUIP: fiberdirection, inner, stick, zeppelin
@mrimodel function MyStickZeppelin(b, g; S0 = Free(start = :scale, lower = 0),
                                   vax = Free(start = 0.5, lower = 0, upper = 1),
                                   Dax = Free(start = 2e-3, lower = 0, upper = 3e-3),
                                   theta = Free(start = 1.0), phi = Free(start = 0.0))
    @hoist begin                                # once for all images
        n = fiberdirection(theta, phi)          # the fiber's direction
        Dperp = (1 - vax) * Dax                 # the tortuosity limit
    end
    ξ = inner(g, n)                             # this image's cosine, gradient to fiber
    return S0 * (vax * stick(b, Dax, ξ) + (1 - vax) * zeppelin(b, Dax, Dperp, ξ))
end
```

### By hand

For a model that will grow, or one whose signal is more than a function of one observation, a
model is a struct, a `parameters` method and a `signal!` method:

```julia
using EQUIP
using EQUIP: MRIModel
import EQUIP: parameters, signal!     # we add methods to these functions

@kwdef struct StretchedDecay{A<:AbstractVector} <: MRIModel
    TE::A                                # echo times (s), one per observation
end

parameters(::Type{<:StretchedDecay}) = (
    S0   = Free(start = :scale, lower = 0),
    T2   = Free(start = 0.05, lower = 1e-6),
    beta = Free(start = 0.9, lower = 0.1, upper = 1),  # stretching exponent (1 = mono-exponential)
)

function signal!(out, m::StretchedDecay, p)
    (; TE) = m                           # unpack the acquisition by name ...
    (; S0, T2, beta) = p                 # ... and the parameters
    @inbounds for j in eachindex(out, TE)   # one length check, then no per-element checks
        out[j] = S0 * exp(-(TE[j] / T2)^beta)
    end
    return out
end

m = StretchedDecay(TE = 0.01:0.01:0.32)  # @kwdef gives the keyword constructor
```

- **Fields.** Each vector field gets its own type parameter (`A`, `B`, ...), so any kind of
  vector works, and `init` converts it to plain floats in the working precision. Options with
  defaults (`magnitude::Bool = true`) become optional keywords.
- **Optional single values.** To let one number stand for every observation (one TD for all
  the TIs, say), give the struct an inner constructor that repeats it, as `newmodel` writes one
  and the built-in `QMTSIR` and `QMTCW` have (a model made with `@mrimodel` has it already, for
  every acquisition field). Inside the struct, after the fields:

  ```julia
  function MySIR(TI, TD)
      # a field given as one number: the same for every observation
      nobservations = length(first(x for x in (TI, TD) if x isa AbstractVector))
      (TI, TD) = map(x -> x isa Real ? fill(x, nobservations) : x, (TI, TD))
      return new{typeof(TI), typeof(TD)}(TI, TD)
  end
  ```

  An inner constructor is the struct's only one, so it runs however the model is made (`@kwdef`'s
  keyword constructor calls it too). List only the acquisition fields in it: an option such as
  `magnitude::Bool` is a number too.
- **Rules for `signal!`.** It must not allocate, and must work for any number type, because the
  fitter passes dual numbers to get derivatives. Unpack `p` by name, never by position: its
  order depends on which parameters are free in a given fit. It never needs to know which
  parameters are free or fixed.
- **The loop.** Write `for j in eachindex(out, TE)`, listing every per-observation field
  (`eachindex(out, TI, TD)` for QMTSIR, `eachindex(out, FA, TR)` for T1MFA). It checks once,
  before the loop, that they all have the same length as `out`, and stops with a clear
  `DimensionMismatch` error if not. That makes `@inbounds` safe: it skips the per-element bounds
  checks inside the loop. `@inbounds` is optional (it gains about 5% in `signal!`); the
  `eachindex` check costs nothing measurable, so always use it. Without both, a wrong-length
  `out` would read past the end of `TE` and return garbage instead of an error.
- **Parametrization.** Fit the quantity you will report (T2 or R2), so standard errors, CRLB and
  Monte Carlo come out directly for it. When both forms of a model exist, they are separate
  models (`T2Decay`, `R2Decay`), each with its own `parameters` and docstring: EQUIP's are
  written with `@mrimodel`, the equation in the rate form (`S0 * exp(-R2 * TE)`) and the time
  form calling it (`R2Decay(TE; S0, R2 = 1 / T2)`). Variations such as an added offset are
  separate models too.
- **`nobs`** (the number of observations) works for every model automatically: it is the common
  length of the model's vector fields. A model with other kinds of vector fields can define its
  own method.
- **`parameters`** is declared for the model's type, `parameters(::Type{<:StretchedDecay})`:
  `Type{<:StretchedDecay}` ("StretchedDecay or a subtype") because the models are parametric
  types (a model's type is `StretchedDecay{Vector{Float64}}`, which `Type{StretchedDecay}` would
  not match). Then `parameters(StretchedDecay)` and `nominal(StretchedDecay, ...)` need no
  acquisition. (A model may define `parameters(m::StretchedDecay)` on the instance instead;
  its type then cannot be asked.)
- **Starting values** are declared with each `Free` role (see Free and fixed parameters): a
  number, `:scale`, `:data`, `:loglinear`, `BestOf(values)`, or a function of the model for a start that
  depends on the acquisition. If fits can end in a wrong local minimum from one start, give the
  parameter several values to try: T1IR's is
  `T1 = Free(start = m -> BestOf(_t1grid(m.TI)), lower = _TMIN)`, 30 values log-spaced from 1/5
  of the shortest TI to 5× the longest.
- **`datastart`** (optional): starting values computed from each voxel's data `y`, such as a
  closed-form estimate, for the parameters declared `:data`. `p` holds the voxel's fixed values
  (e.g. `p.B1`). For example T2 from the first two echoes, with mean(TE) as the fallback when they
  do not decay: `datastart(m::MyT2Model, y, p) = (T2 = isfinite(t) && t > 0 ? t : mean(m.TE),)`
  with `t = (m.TE[2] - m.TE[1]) / log(y[1] / y[2])`. (For a log-linear fit, `:loglinear` needs no
  code.) Return a finite value for each `:data` parameter: a NaN makes that voxel's fit fail.
  Another start given in the call replaces it.
- **`relabel`** (optional): if the parameters can describe the same signal in more than one way
  by swapping labels, choose the one to report. `T2BiexpDecay`'s two components can swap, so
  its `relabel` puts the shorter T2 first. Called once per voxel after the fit; it must not
  change the signal. The default changes nothing.
- **`derived`** (optional): quantities computed from one voxel's parameters, reported beside
  them. DTI's: `derived(m::DTI, p) = (MD = ..., FA = ..., AD = ..., RD = ..., V1x = ..., V1y =
  ..., V1z = ...)`, from the six tensor elements (V1: the principal eigenvector, z ≥ 0). `p` holds every parameter, fitted and fixed; the rules are `signal!`'s (no
  allocation, generic in the number type, so their errors can come from the fit's). For a fit,
  `derived(res)` gives them, maps for a dataset (NaN where a voxel was not fitted), computed when
  asked; `writemaps` writes them beside the parameters' maps (`FA.nii.gz`, ...). The default,
  `nothing`, means none. DKI's are its tensor's and MK, AK, RK, MKT. crlb and montecarlo report
  them after the parameters (`c.sd.FA`, below); their standard-error maps are on the roadmap
  (docs/design.md, item 19).
- **`fromderived`** (optional): the reverse, for `nominal`: `fromderived(::Type{<:MyModel}, q)`
  returns the parameters that give the derived quantities in `q` (the call's keywords that are
  not parameters), so that a truth can be prescribed by them (Simulation, below). Derived
  quantities seldom fix the parameters alone, so a model says which sets it takes and what it
  assumes for the rest, and refuses any other set; `fromderived(::Type{<:MyModel})` lists the
  names it takes (what a tissue preset may give it, and a sweep may vary). A name that is
  neither a parameter nor on that list is refused before `fromderived` is called, so the
  method needs no check of its own for names. The default, `nothing` and `()`, means none.

## Simulation

Simulated data and published tissue values, for Monte Carlo studies, testing a
protocol, or checking a model before scanning:

```julia
m = QMTSIR(; SIR_4POINT...)                   # the 4-point scheme of Dortch et al., MRM 2018
t = nominal(m, :SIR_lesion)                   # Table 1 values (PSR, R1f, Sf, M0f = 1, kmf = 20,
                                              # Sm), and the model's defaults for the rest
Y = simulate(m, t; noise = :rician, snr = 200, n = 10_000)     # Rician noise, SNR at thermal equilibrium
res = fit(m, Y)                               # kmf fixed at 12.5: PSR biased below 5%
compare(res, t)                               # bias, SD, RMSE, % converged

m = T2Decay(TE = 0.01:0.01:0.32)
maps = (S0 = fill(1000.0, 64, 64), T2 = 0.04 .+ 0.08 .* rand(64, 64))   # any maps
res = fit(m, simulate(m, maps; noise = :rician, snr = 100))
compare(res, maps)                            # labels = an integer map, for each tissue

m = ADCDecay(b = [0, 500, 1000, 1500, 2000, 2500, 3000])
Y = simulate(m, (S0 = 1.0, ADC = 8e-4); snr = 20, averages = [1, 1, 2, 2, 4, 4, 8],
             noise = :rician, averaging = :magnitude, n = 10_000)   # magnitude images averaged
```

Four functions give a model's parameters in different forms:

| Function | Gives | Example (QMTSIR) |
|---|---|---|
| `parameters(m)`, `parameters(M)`, `parameters(m; changes...)` | each parameter's role: free (start, bounds) or fixed; for a model or its type; with keywords, changed as a fit's keywords change them (pass the result whole: `fit(m, data, roles)`) | `PSR = Free(start = 0.1, lower = 0.0, upper = 1.0), …, kmf = Fixed(12.5, lower = 0.0)` |
| `defaults(m)` | the values of the fixed parameters alone | `(kmf = 12.5, R1m = :R1f, Sm = 0.83, Mzf_td0 = 0.0, Mzm_td0 = 0.0)` |
| `nominal(m; changes...)`, `nominal(m, tissue; changes...)` (a model or its type) | every value, for simulation: from the model (starts, 1 for the scale, fixed values) or from a tissue (a preset or your own named tuple) | `nominal(m)`: `(PSR = 0.1, R1f = 1.0, …, kmf = 12.5, …)`; `nominal(m, :SIR_WM_II)`: `(PSR = 0.12, …, kmf = 10.0, …)` |
| `resolve(m, p)`, `resolve(res)` | a complete set checked, ties turned into numbers; for a result, fitted and fixed values | `(…, R1f = 1.0, …, R1m = 1.0, …)` |

Each value of `nominal` comes from a keyword, else the tissue (by name, or converted between T1
and R1, T2 and R2), else the model: a fixed value, 1 for the scale parameter and, without a
tissue, a free parameter's start (a guess for fitting, not a tissue value). With a tissue, a
free parameter must come from the tissue or a keyword: `nominal(QMTSIR(...), :WM)` is an error
(WM has T1 and T2, no PSR), not the model's starts in disguise, and `nominal(T1IR(...), :GM; Sf =
-0.95)` needs Sf, an inversion efficiency, not a tissue property. Without a tissue, one that
starts from the data (`:data`, `:loglinear`, e.g. T2Decay's T2) or from `BestOf` values (the
inversion-recovery models' T1) must be given: `nominal(T2Decay(TE = te); T2 = 0.08)`. The error
names each and lists what `nominal` takes for every parameter.

A model with derived quantities can take them in place of its parameters (its `fromderived`).
DTI and DKI: an axially symmetric tensor, from MD and FA, or AD and RD, and the direction of its
axis; DKI's kurtosis from MKT alone (W isotropic) or from MK, AK and RK (W axially symmetric
about the same axis, which D then needs: AD ≠ RD), or V's elements as parameters. `derived` gives
them back:

```julia
using EQUIP: fiberdirection
θ = nominal(DTI; S0 = 1000, MD = 0.8e-3, FA = 0.7, direction = fiberdirection(0.3, 1.2))
θ = nominal(DKI; S0 = 1000, AD = 1.7e-3, RD = 0.35e-3, direction = (1, 0, 0), MK = 1.0, AK = 0.8, RK = 1.3)
derived(DKI(; acq...), θ)                     # (MD = 0.0008, FA = 0.762, ..., MK = 1.0, AK = 0.8, RK = 1.3, MKT = ...)
θ = nominal(DTI, :DKI_CC_splenium; S0 = 1000, direction = (1, 0, 0))   # a preset's MD and FA
```

The `DKI_` presets in `TISSUES` are regional values in healthy adults at 3 T (Lätt et al., J Magn
Reson Imaging 2013;37:610, Table 1: corpus callosum splenium, genu and body, internal capsule,
centrum semiovale, corona radiata, frontal white matter, thalamus, putamen, caudate): MD, FA,
MK and RK. DTI takes their MD and FA; DKI their MK and RK too, with AK given in the call (the
paper did not report it). With every index, AK included: `DKI_GM` and `DKI_WM`, whole gray and
white matter (Maiter et al., Sci Rep 2021;11:8857: MD, FA, MK, AK, RK from one analysis), and
`DKI_CSF`, free water as a truth (MD 3.0e-3 mm²/s, FA and every kurtosis 0; measured CSF differs,
through partial volume, the noise floor and flow). The direction is always yours. Wherever a truth goes, `simulate`,
`Scenario`, `crlb` and `montecarlo` (and `simulate_with`'s), it can be given by derived
quantities in the same way, and a sweep can then vary one (below).

Typing a model at the REPL shows the same table, with its acquisition:

```
julia> m = QMTSIR(TI = [0.01, 0.05, 0.277, 1.0], TD = 2.5)
QMTSIR with 4 observations
  TI = [0.01, 0.05, 0.277, 1.0]
  TD = 2.5, every observation
  magnitude = true
Parameters:
  name     role   start/value  bounds        nominal(m)
  PSR      free   0.1          [0.0, 1.0]    0.1
  R1f      free   1.0          [0.05, 10.0]  1.0
  Sf       free   -0.95        [-1.2, 0.0]   -0.95
  M0f      free   :scale       [0.0, Inf]    1.0
  kmf      fixed  12.5                       12.5
  R1m      fixed  :R1f (tie)                 :R1f
  Sm       fixed  0.83                       0.83
  Mzf_td0  fixed  0.0                        0.0
  Mzm_td0  fixed  0.0                        0.0
```

- `simulate(m, truth; snr or σ or Σ, noise, averages, averaging, n, rng, precision)` and `signal(m, truth)` (one voxel, no noise):
  `truth` gives a value for every parameter, a number, a map or a tie (`R1m = :R1f`). Nothing
  is filled in silently, so the script shows everything the data were made with: `nominal(m,
  tissue)` gives every value for a tissue, `nominal(m; changes...)` every value from the model
  (its starts, 1 for the scale, its fixed values), and `resolve(m, θ)` checks a set and turns its
  ties into numbers (for calling `signal!` yourself). `snr` is
  relative to the model's scale parameter (M0, S0, M0f: σ = scale/snr, "SNR at thermal
  equilibrium"), so it does not depend on the protocol; `σ` sets the noise directly, in signal
  units. Each image's own SNR is then its signal over σ, lower where the signal has decayed
  (the noise floor's bias depends on that one: `likelihood`, under "Free and fixed parameters"). `noise` is always given, as it follows from how the images were made, which the model
  does not know: `:rician` for magnitude images, `:gaussian` for real-valued data
  (phase-corrected, a real channel; the noise crlb assumes). A model's `magnitude` option says how
  the signal is computed, not how the data were reconstructed, so it does not choose the noise.
  Pass `rng = MersenneTwister(seed)` for repeatable data, and `precision = Float32` for data in
  half the memory (computed in Float64, then rounded: the same draws).
- **Averages:** `averages = nex` (the number of averages of each observation, or one number
  for all) makes `snr` or `σ` one average's noise, and observation j's σ/√NEXⱼ. With Rician
  noise, `averaging` says how they were combined, always given: `:complex` (complex images
  averaged, then the magnitude: Rician with σ/√NEX, so the noise floor falls with the averages)
  or `:magnitude` (magnitude images averaged, as in most diffusion, where shot-to-shot motion
  phase rules out complex averaging: the SD falls with √NEX, the floor stays at one average's).
  At 1.8σ (one average) and 8 averages, the floor is 0.106 averaged as magnitudes and 0.093 in
  complex, against a signal of 0.091, and the ADC of the example above is biased −1.96% instead of
  −0.33% (± 0.04%; SNR 20 per average at b = 0, 20 000 copies). `Σ` is the covariance of the data as fitted, after
  averaging, so it takes no `averages`.
- `TISSUES`, `tissue(name)`: T1 and T2 at 3 T from Stanisz et al., MRM 2005 (in vitro, 37 °C:
  `:WM`, `:GM`, `:blood`, `:liver`, `:muscle`, ...); `:CSF` (T1 = 4.124 s, the mean of three
  in vivo inversion recovery studies reviewed by Bojorquez et al., MRI 2017; T2 = 1.75 s, a
  placeholder); and the SIR tissue classes of Dortch et al., MRM 2018, Table 1 (`:SIR_WM_I`,
  `:SIR_WM_II`, `:SIR_GM`, `:SIR_lesion`). Your own values: `nominal(m, (T1 = 4.3, T2 = 2.0))`,
  or one value changed: `nominal(m, merge(tissue(:CSF), (T2 = 2.0,)))`.
- `nominal(m, tissue; values...)`: one model's parameters for a tissue, converting T1/T2 to rates
  where needed; the scale parameter is 1 unless given, and a parameter the model fixes takes
  its default (`defaults(m)`), shown in the result. Free values that are not tissue properties
  (an inversion efficiency `Sf`) must be given.
- `compare(res, truth; labels, mask)`: per parameter, overall and per label: bias, relative
  bias, SD, RMSE, relative RMSE, median relative error and % converged. `c.rows` is a table.
- `SIR_5POINT`, `SIR_4POINT`: the optimized schemes of Dortch et al., MRM 2018, Table 2;
  optimal only for its four tissue classes at 3 T, SNR 200 and TR ≥ 0.8 s: other tissues, field
  strengths, noise or constraints need their own design (`design`);
  `SIR_16POINT`: the earlier 16-point scheme they were compared with (15 TIs log-spaced from
  10 ms to 2 s, rounded to the ms, then 10 s; TD = 2.5 s).

## Accuracy before scanning: crlb and montecarlo

Two ways to find a fit's bias, SD and RMSE for a protocol and a tissue: `crlb` predicts them
from derivatives (no noisy fits; microseconds), `montecarlo` measures them (simulate n noisy
copies, fit them; seconds), and shows `crlb`'s prediction alongside. Both judge a fit against
a truth, a `Scenario`, under a protocol.

```julia
θ = nominal(QMTSIR, :SIR_WM_I)                # the truth: kmf = 5 in this tissue
s = Scenario(QMTSIR, θ; kmf = 12.5)           # the fit assumes kmf = 12.5: wrong
m = QMTSIR(; SIR_4POINT...)                   # the protocol
c = crlb(m, s; snr = 200)                     # biased
c.bias.PSR, c.sd.PSR, c.relrmse.PSR           # by quantity, then parameter
crlb(m, θ; snr = 200, kmf = 12.5)            # the same, the scenario made inside
crlb(m, θ; snr = 200)                         # kmf held at its true value: unbiased
mc = montecarlo(m, s; noise = :rician, snr = 200)              # 10 000 noisy copies, Rician noise
mc.sd.PSR / mc.crlb.sd.PSR, mc.se_sd.PSR / mc.crlb.sd.PSR   # measured over predicted, ± its SE
```
```
julia> s
Scenario for QMTSIR: a truth and the fit judged against it
starts: the truth
  name     true  role   start/value  bounds
  PSR      0.2   free   0.2          [0.0, 1.0]
  R1f      1.5   free   1.5          [0.05, 10.0]
  Sf       -1.0  free   -1.0         [-1.2, 0.0]
  M0f      1.0   free   1.0          [0.0, Inf]
  kmf      5.0   fixed  12.5                       ← wrong
  R1m      :R1f  fixed  :R1f (tie)
  Sm       0.83  fixed  0.83
  Mzf_td0  0.0   fixed  0.0
  Mzm_td0  0.0   fixed  0.0
wrong: kmf = 12.5 (true 5.0): the fit is biased

julia> crlb(m, s; snr = 200)
crlb for QMTSIR, 4 observations, σ = 0.005, covariance: sandwich (the least-squares fit)
fixed in the fit: kmf = 12.5 (true 5.0), R1m = :R1f, Sm = 0.83, Mzf_td0 = 0.0, Mzm_td0 = 0.0
  parameter  true  noise-free fit  bias       rel bias  SD        rel SD  RMSE     rel RMSE
  PSR        0.2   0.1718          -0.02818   -14.1%    0.01156   5.78%   0.03046  15.2%
  R1f        1.5   1.5             5.096e-6   0.00034%  0.02581   1.72%   0.02581  1.72%
  Sf         -1.0  -1.019          -0.01897   -1.9%     0.009311  0.931%  0.02113  2.11%
  M0f        1.0   1.0             0.0002192  0.0219%   0.009748  0.975%  0.00975  0.975%
```

- **The scenario: a truth and the fit judged against it.** Made from the model's type (no
  protocol) and the truth θ (every parameter, the fixed ones included: what the tissue is). The
  fit is built from the truth: it estimates the model's free parameters (with the model's
  bounds) and holds the others at their TRUE values, so it is unbiased; changes, keywords as for
  `fit`, make it otherwise: `kmf = 12.5` (held at a wrong value, listed in `s.wrong`),
  `kmf = Free()` (estimated), `R1f = Free(start = 0.8)`, `PSR = Free(lower = 0.05)`. Fields:
  `truth`, `roles` (every parameter's role in the fit), `starts`, `wrong`, `weights`. The fit
  can be weighted, as `fit` is: `Scenario(m, θ; weights = nex)`, or `crlb(m, θ; weights = nex)`;
  crlb then gives the weighted fit's sandwich H⁻¹J₀ᵀWΣWJ₀H⁻¹ (the bound (JᵀΣ⁻¹J)⁻¹ when W = Σ⁻¹
  and nothing fixed is wrong), montecarlo fits with the weights, and side by side
  (`(plain = Scenario(m, θ), weighted = Scenario(m, θ; weights = nex))`) the two compare on the
  same data. The same scenario is
  judged under any protocol (`crlb(QMTSIR(; SIR_5POINT...), s; snr = 200)`), and `s.roles` fits
  real data the same way: `fit(m, data, s.roles)`. `crlb(m, θ; changes...)` and
  `montecarlo(m, θ; noise, changes...)` make one inside.
- **Starts:** `starts = :truth` (the default): every estimated parameter starts at its true
  value; `starts = :model`: the model's own rules (`:scale`, `BestOf`, `:data`), as `fit` starts
  a real fit, so montecarlo measures the starting rules too; a start given wins. crlb's
  noise-free fit always starts at the truth.
- **How crlb works:** the noise-free data are fitted once, starting at the truth; their answer
  θ̂ gives the bias. The SD comes from derivatives at θ̂ (ForwardDiff), first order in the
  noise. Two covariances: `cov = :sandwich` (default), the covariance of the least-squares fit
  itself (the "misspecified CRB"), and `cov = :biased`, Eq. 3 of Dortch et al., MRM 2018, a
  bound for any estimator with the same bias gradient. Both are the classical CRLB σ²(JᵀJ)⁻¹
  when nothing fixed is wrong, and equal when the fit is exact (as many observations as free
  parameters, e.g. the 4-point scheme); otherwise Eq. 3 is lower, and least squares follows
  the sandwich (16-point scheme, WM I, kmf fixed at 12.5: Monte Carlo PSR SD 0.00580 ±
  0.00003, sandwich 0.00576, Eq. 3 0.00544). Checked against the paper: Eq. 5 of the Table 2
  schemes is 0.243395 (4-point, kmf = 12.5) and 1.602062 (5-point, kmf fitted).
- **montecarlo** fits the copies with the scenario's fit (its starts and bounds; `solver` and
  `precision` as for `fit`), so local minima and Rician noise are part of what is measured; the
  statistics come with standard errors (`se_mean`, `se_sd`). The parameters are fitted to the
  same noise, so their errors move together: several ratios low in one sample are one
  fluctuation, not several.
- **Sweeps:** `snr = [100, 200, 400]` and `vary = (kmf = 5:2.5:20,)` (true values; several as
  `vary = (kmf = 5:5:20, PSR = [0.1, 0.2])`; the fit stays the scenario's, so with
  `kmf = 12.5` this is the bias of that assumption against the truth, the paper's Fig. 2B; starts
  taken from the truth follow it; a derived quantity, with the truth given by derived
  quantities: `crlb(m, (S0 = 1000, MD = 0.8e-3, FA = 0.7, direction = (1, 0, 0)); snr = 50,
  vary = (FA = 0.2:0.1:0.9,))` holds MD and the direction as given), and scenarios side by side, by name,
  `crlb(m, (assumed = s, fitted = Scenario(QMTSIR, θ; kmf = Free())); snr = 200)`, run every
  combination and return a `Sweep`: `s[i]`, `s.settings`, and `s.rows`, a table
  (`DataFrame(s.rows)`). In a Monte Carlo sweep every setting sees the same noise (one seed
  drawn from `rng`), so differences between settings are not noise: scenarios side by side are
  a paired comparison.
- **Noise:** `snr` (relative to M0), `σ` (a number, or one SD per observation, e.g. different
  bandwidths) or `Σ` (the full covariance matrix between observations, for correlated noise),
  for `crlb`, `montecarlo` and `simulate`; `averages = nex` with `snr` or `σ` (one average's:
  σ/√NEX per observation), also for `ProtocolDesign`. With Gaussian noise that holds however
  the averages were combined; with Rician noise (`noise = :rician`) it matters how:
  `averaging = :complex` (the scanner's; the floor falls) or `:magnitude` (the floor stays), for
  crlb, montecarlo and simulate alike (below). One σ, the usual case for separately acquired
  images with the same readout, costs nothing extra.
- **Derived quantities** (a model's `derived`, above, e.g. DTI's MD, FA, AD, RD and V1,
  DKI's MK, AK, RK, MKT) come after the parameters in every named tuple, `c.sd.FA`,
  `mc.bias.MK`, in the tables and in a sweep's rows. crlb's: the noise-free fit's value g(θ̂),
  the bias g(θ̂) − g(θ), and the SD by the delta method, √(∇g·C·∇gᵀ) (C the parameters'
  covariance, ∇g by dual numbers through `derived`), first order in the noise as the
  parameters'; montecarlo's: from each copy's fit, so it also measures the noise's own bias of a
  nonlinear quantity (FA's, MK's at low SNR). How far crlb's SD holds depends on the quantity
  (docs/validation.md, DTI and DKI against DIPY: three tissues, SNR 20, 50 and 100): MD's as the
  parameters' (MD is linear in them); FA's, AD's and RD's within the Monte Carlo's error where the
  tensor is anisotropic, up to about 15% long near isotropy (grey matter: DKI's protocol at SNR
  50, DTI's at SNR 20); DKI's MK within about 5% at SNR 100 and 10% at 50; DKI's AK and RK not:
  22% and 10% short in a crossing at SNR 100, 46% and 25% at 50, AK up to 15% long in grey
  matter. They follow D's principal eigenvector, which turns with the noise, and a first-order
  SD does not see that. For them, `draws` (next) or montecarlo, as `ProtocolDesign` scores a
  derived quantity (Protocol design, below). NaN where
  `derived` has no derivative: AD, RD, V1, AK and RK where λ1 = λ2 (no principal direction);
  MK and RK where two of D's eigenvalues are equal and W is not symmetric about the third axis
  (the axially symmetric truths `nominal` makes are: finite). A principal direction is folded into
  one hemisphere in each fit, so montecarlo's V1 near the fold (fibers in the x–y plane) is the
  folded vectors'. `vcov`, `stderror`, `cor` and `cond` stay the parameters'.
- **Derived quantities by draws: `draws = 2000`.** crlb then computes each derived quantity at
  2000 draws of the parameters from its Gaussian (centred on the noise-free fit, plus the noise's
  bias with `secondorder = true`; crlb's covariance): its bias the draws' mean less its true
  value, its SD the draws'. `propagate` from that result does the same. This keeps what the delta
  method drops, the quantity's own curvature: FA's rise near isotropy (grey matter at SNR 20,
  +0.045, montecarlo +0.047, the delta method 0; its SD 0.048, montecarlo 0.048, the delta method
  0.063) and AK's spread in a crossing (the delta method 22% short at SNR 100). Against EQUIP's
  fits across the validation's cases (docs/validation.md, DTI and DKI against DIPY: three tissues,
  three orientations, SNR 20, 50 and 100), with `secondorder = true` every bias and SD within 4
  standard errors (the largest SD 6.9% off), where the delta method has up to 58% off. At low SNR
  give `secondorder = true` with it: the parameters' own noise bias moves the centre (DKI at SNR
  20 without it: 13 of 72 biases beyond 4). The parameters' own numbers do not change. Each call
  uses the same standard normal samples. The factor varies continuously while the same
  parameters have positive SD and their correlation matrix is positive definite. A change
  of rank can change the samples abruptly. At 2000 draws a Gaussian SD has about 1.6%
  sampling error. A quantity nonfinite at more than 1% of the draws is NaN. About 3.5 ms a call
  for DTI and 9 ms for DKI, against 0.03 and 0.2 ms. Not yet with `uncertain`. These are draws of
  the parameters' Gaussian, not fits: where the parameters' own SDs fail (very low SNR, near a
  bound), montecarlo is the reference.
- **Any other function of the parameters: `propagate`.** The same delta method for a quantity
  the model does not derive, after the fact, from a crlb result: `propagate(c, p -> 1 / p.T1)`
  (R1 from a T1 fit), or several by name, `propagate(c, p -> (kfm = p.PSR * p.kmf, f = p.PSR /
  (1 + p.PSR)))`. `g` takes every parameter by name (the free ones as fitted, the fixed ones at
  the fit's values) and returns a number or a named tuple of numbers; the result has crlb's
  fields (`r.fit`, `r.truth`, `r.bias`, `r.sd`, `r.rmse`, the relative ones, and `r.cov`
  between several), numbers for a number, named tuples by name otherwise. With crlb's
  `secondorder = true`, the bias has the noise's own too, ∇g·b + ½ tr(∇²g C) (R1 = 1/T1 at SNR
  100: +0.034 1/s, longer than T1's +0.026 s because 1/T1 is curved). For DTI's FA and MD it
  gives the derived path's numbers exactly. Against montecarlo (the macromolecular fraction
  PSR/(1 + PSR), 4-point SIR, SNR 200): SD 1.005 of the prediction, bias within 0.5 standard
  errors. It is as good as crlb's own parameters: where they are off (the 5-point fit with kmf
  estimated, PSR's SD 33% above crlb's at SNR 200), so is g (21%). For a sweep,
  `propagate.(s.results, Ref(g))`; for montecarlo, compute g from `mc.result`'s estimates.
- **StatsAPI's names:** `informationmatrix(c)` (the Fisher information at the noise-free fit),
  `informationmatrix(c; expected = false)` (the observed information), `vcov(c)`,
  `stderror(c)`; `informationmatrix(m, θ; snr = 200)` at any values; `vcov(mc)`, `stderror(mc)`
  for a Monte Carlo.
- **Diagnostics, computed when called** (as `fitted(res)` and `residuals(res, y)` for a fit):
  `cond(c)`, the condition number of J₀ with each column scaled to unit length (how hard the
  data make the parameters to tell apart; free of units and of the parameters' values, and
  independent of the noise level; `Inf` when they cannot be determined), and `cor(c)`, the
  predicted correlations of the estimates (`NaN` for a parameter held on a bound); `cor(mc)` the
  measured ones. They are LinearAlgebra's `cond` and Statistics' `cor` (public in EQUIP); for a
  sweep, `cond.(s.results)`.
- **Leakage: which assumptions matter.** `leakage(m, s)` (or `leakage(m, θ; kmf = 12.5)`) gives,
  for each parameter the fit holds at a number, dθ̂/dc: how far the noise-free fit's answer
  moves per unit change in the value it assumes (the slope of Dortch 2018's Fig. 2B), at that
  fit. Times an error Δc it is the first-order bias, for every fixed parameter at once and
  without a fit per value; no noise involved. By fixed and then free parameter:
  `l.absolute.kmf.PSR` (PSR per s⁻¹), `l.relative.kmf.PSR` (per |true PSR|: −0.119, PSR 11.9%
  low per s⁻¹ of kmf assumed too high, 5-point, WM I) and `l.elasticity.kmf.PSR` (% per %, to
  compare fixed parameters with different units). From derivatives: −H_θθ⁻¹H_θc, the blocks of
  the cost's Hessian over the free and fixed parameters, which at the truth is
  −(JᵀJ)⁻¹Jᵀ∂g/∂c.
- **The noise's own bias: `secondorder = true`.** crlb's bias is first order in the noise: the
  bias of assuming something wrong (kmf = 12.5, a B1 map 5% high). A least-squares fit is also
  biased by the noise itself, at second order, because the signal is curved in its parameters:
  VFA's T1 at SNR 100 comes out 2.6% long with nothing wrong (crlb +0.0261 s; montecarlo, 40,000
  copies, +0.0256 ± 0.0013). It is the leading term, exact as the noise falls (measured to 0.3%
  from SNR 400 up); the next one, which it leaves out, adds 2.7% of it at SNR 100 and 12% at 50.
  `crlb(m, θ; snr = 100, secondorder = true)` adds it to `bias` (and
  the RMSE), keeps it apart in `c.noisebias`, shows it as a column, and gives the derived
  quantities theirs (DTI's FA at SNR 20: +1.18e-3, montecarlo +1.05e-3 ± 0.19e-3). For least
  squares it is Box's bias (J R Stat Soc B 1971) when the fit is exact; with a residual
  (something fixed wrong, or least squares on Rician magnitude data: the floor's bias plus the
  noise's) it is the general expansion, of which Box's is the special case. For a fit with
  `likelihood = :rician` (maximum likelihood, the default `method = :ml`) it is the expansion of
  the likelihood's equation about its pseudo-truth (Rilstone, Srivastava and Ullah, J
  Econometrics 1996), which is Cox and Snell's (J R Stat Soc B 1968) when nothing is wrong. With
  Gaussian noise and σ known, least squares is the maximum-likelihood fit and the two are the
  same. The maximum-likelihood fit removes the floor's bias but keeps a second-order bias of its
  own, from the signal's curvature and from the Rician likelihood's asymmetry near the floor.
  Measured (montecarlo, 20,000 copies, SNR 10): T2 in white matter +0.83 ± 0.10%, predicted
  +0.78%; T1 by inversion recovery +2.51 ± 0.12%, predicted +2.26% (first order: 0). With
  something fixed wrong (T2 decay, 32 echoes, an offset of 0.1 fitted as 0; montecarlo 40,000
  copies): T2 +45.6% predicted at SNR 10, +45.8 ± 0.13% measured; +55.75% and +55.8 ± 0.07% at
  SNR 20. Where it is as large as the floor's bias, maximum likelihood is not better
  than least squares: compare the two with `crlb(m, θ; snr, likelihood = :rician, secondorder =
  true)` and `crlb(m, θ; snr, noise = :rician, secondorder = true)` before scanning. `:mean`
  takes Box's bias on the Rician mean; not yet `:wmean`. Allocating: under 1 ms for DTI (a Rician
  fit's about 10 ms more for each 100 images), and the first call compiles (DTI 9 s, DKI 94 s).
  Sandwich only. Near a bound or at very low SNR the expansion fails: montecarlo.
- **Uncertain inputs: a fixed value that was measured.** A B1 map, a T1 map for MTsat: the fit
  holds the parameter at a value that has its own error. `crlb(m, θ; snr, B1 = 1.05, uncertain
  = (B1 = 0.03,))` predicts a fit with a B1 map 5% high (the bias, as without `uncertain`) whose
  values scatter with an SD of 0.03 (in B1's units; independent of the image noise, another
  scan): the covariance adds D·s²·Dᵀ, D = leakage's slope at the value the fit assumes, so the
  SD, RMSE and derived quantities include it, to first order in both errors (a derived quantity
  made from the input itself, as SIR's Sm from B1, takes that part too). `montecarlo` takes
  the same keyword and fits each copy with its own value, drawn from N(value, s²). Measured
  (T1MFA, flip angles 2–30°, T1 = 1 s, SNR 1000): T1's SD 0.0572 s predicted, 0.0577 ± 0.0003
  measured over 20,000 copies; the image noise alone gives 0.0223. Several at once, each
  independent of the others: QMTSIR's `uncertain = (kmf = 2.0, Sm = 0.05)`. Not yet with
  `likelihood = :rician`, `noise = :rician`, `simulate_with` or a protocol design.
- **Correlated inputs: a map made with another map.** An R1 map from variable flip angles is
  computed with the B1 map, so a B1 error moves it too (R1 goes as B1²: 2% per 1%). Give the
  input its own SD and its slope on the other: `uncertain = (B1 = 0.03, R1obs = (sd = σR1, B1 =
  slope))`, δR1obs = ε + slope·δB1. The R1 map's own model gives both:

  ```julia
  using EQUIP: leakage
  mr = R1MFA(FA = [3, 10, 20], TR = 0.015); θr = (M0 = 1000.0, R1 = 1.1, B1 = 1.0)
  σR1 = crlb(mr, θr; snr = 800).sd.R1                        # its noise
  slope = leakage(mr, θr).absolute.B1.R1                     # its slope on B1 (1/s per unit B1)
  crlb(m, θ; snr = 800, uncertain = (B1 = 0.03, R1obs = (sd = σR1, B1 = slope)))
  ```

  crlb adds D·V·Dᵀ with V the inputs' covariance (L·diag(sd²)·Lᵀ, L the identity and the
  slopes); montecarlo draws each copy's B1 and moves its R1obs with it. For pulsed MT the
  correlation helps: B1 pulls PSR one way directly and the other way through R1obs (PSR's
  SD 7.7% against 9.3% with the two taken as independent; bench/magnetizationtransfer/joint_r1.jl).
- **Fast, and in named pieces.** `crlb` makes a `CRLBCache` (the scenario's fit, once) and calls
  `crlb!`; reuse the cache for many noise levels or truths (sweeps do; the fit stays the
  cache's):

  ```julia
  using EQUIP: CRLBCache, crlb!
  c = CRLBCache(m, s)
  [crlb!(c, θ; snr) for snr in (50, 100, 200)]
  ```

  `crlb(m, s)` takes 19–34 µs (4- to 16-point SIR), `crlb(m, θ; kmf = 12.5)` 30–47 µs (the
  scenario is 10 µs of it), `crlb!` 5–14 µs, a sweep 6–17 µs a setting, and the
  allocation-free kernel inside 1–16 µs.
  Each step is a function of its own, summed over the observations one row of J at a time (as
  the solver sums JᵀJ), with one-call versions from a model and a scenario (or the truth θ and
  the changes as keywords; the derivatives are taken at the truth, with the fit choosing the
  free parameters):

  | Function | Gives |
  |---|---|
  | `noisecovariance(m, s; snr)` | Σ, the noise covariance (N×N) |
  | `noisefree(m, s)` | θ̂, the fit of the noise-free data (a `FitResult`) |
  | `bias(m, s)` | b = θ̂ − θ |
  | `jacobian(m, s)`, `jacobian(r)` | J = ∂g/∂θ (N×P), at the truth or at a fit's answer |
  | `hessian(m, s, y)`, `hessian(r, y)` | H = JᵀJ + Σᵢ rᵢ∇²gᵢ, the cost's Hessian |
  | `informationmatrix(m, s; snr)` | F = JᵀΣ⁻¹J |
  | `biasgradient(m, s)` | ∇b (implicit function theorem, or `method = :unrolled`) |
  | `sandwich(H, J, Σ)` | H⁻¹JᵀΣJH⁻¹, the least-squares fit's covariance |
  | `biasedcrlb(∇b, F)` | (I + ∇b)F⁻¹(I + ∇b)ᵀ, Eq. 3 |

  ```julia
  using EQUIP: noisefree, sandwich, hessian, jacobian, noisecovariance, biasedcrlb, biasgradient,
               informationmatrix
  r = noisefree(m, s)                                   # kmf held at 12.5: wrong
  sandwich(hessian(r, signal(m, θ)), jacobian(r), noisecovariance(m, s; snr = 200))
  biasedcrlb(biasgradient(m, s), informationmatrix(m, s; snr = 200))   # = crlb's two covariances
  ```
- Fits with the Rician noise model (`likelihood = :rician`, under "Free and fixed parameters"):
  give crlb and montecarlo the same keywords as the fit. `crlb(m, θ; snr = 10, likelihood =
  :rician)` predicts that fit (`method = :ml` by default; `:mean`, `:wmean`), its σ the noise
  given: for `:ml` the inverse Rician information (`ricianbound`'s) when nothing fixed is wrong;
  with a wrong fixed value, the likelihood's pseudo-truth (where its expected score is zero,
  found by Newton's steps: about 20 ms for 32 images; a bound holds a parameter only where that
  optimum is past it, the likelihood pulling the parameter out of the range) and the misspecified
  sandwich there. The
  fit of the magnitudes weighted by the Rician information, which the first order gives, is that
  pseudo-truth only to first order in the misfit, and near the floor it is up to half an SD off
  (the offset above at SNR 10: T2 +53% against the pseudo-truth's +43%). For `:mean` the
  sandwich with the Rician variance. For `:wmean` the same, weighted, but with a wrong fixed
  value not predicted (NaN): its weights, from its own previous values, then move its answer
  (T2 +54% against the weighted fit's +48%, at SNR 20) and add to its SD; montecarlo measures
  it. `montecarlo(m, θ; snr, noise =
  :rician, likelihood = :rician)` fits each copy that way, its crlb alongside the same fit's
  (checked: within 3 Monte Carlo standard errors for T2 decay at SNR 20, and for the 5-point SIR
  with kmf fixed at 12.5 at SNR 200). A scenario carries it too: `Scenario(m, θ; likelihood =
  :rician, method = :mean)`; sweeps follow. Not yet: protocol design, `leakage` and
  `cov = :biased` for these fits; montecarlo's with averages or σ per observation.
- Rician noise for a least-squares fit: `crlb(m, θ; snr, noise = :rician)` (with `averages`,
  `averaging` too), the same keywords as `montecarlo` and `simulate`, predicts a least-squares
  fit of magnitude data, its bias from the noise floor (exactly: the fit of the magnitudes'
  mean, `RicianMean`) and its SD (with the Rician variance). The default is `noise = :gaussian`
  (real-valued data), or `:rician` for a fit with `likelihood = :rician`; montecarlo's crlb
  alongside a least-squares fit stays the Gaussian one, so that the floor shows as the
  difference. `ricianbound(m, θ; snr, ...)` is the Cramér–Rao bound of Rician data (the information
  R(A/σ)/σ² per observation, as in Devan et al., Magn Reson Imaging 2020, Appendix), what no
  estimator beats; a signal of exactly 0, with no information, is refused there (unaveraged or
  averaged as complex data, `crlb` with `likelihood = :rician` gives the same bound and allows it;
  averaged as magnitudes, neither takes a null yet). `averaging = :complex` (the scanner's
  averages: the floor falls) or `:magnitude` (a spherical mean over directions: it stays).
  Fitting `RicianMean(m; σ)` itself removes the floor's bias when σ is known (its starts are found
  with the model's own signal, the floor left out, so the defaults work; it gives the model's
  derived quantities too, DTI's MD and FA), at 1–4 times the Gaussian fit's cost; `fit(m, data;
  likelihood = :rician, σ, method = :mean)` does that in one call. A `RicianMean` has the floor
  in its signal already, so another `RicianMean`, the Rician likelihood and Rician noise refuse it
  (`likelihood = :rician`, `noise = :rician`, `ricianbound`): give them `m`, and to predict or
  simulate a fit of the `RicianMean`, data from `m` (`simulate_with = m => θ`).
  `ricianmean`, `ricianvar`, `ricianinformation` for one value.
- Not modelled by crlb: bounds reached by noisy fits, nonlinearity at low SNR. That is what
  montecarlo is for.

### Does crlb hold for my protocol?

crlb predicts how a fit will behave from the shape of the misfit near its minimum. A sweep
over SNR shows where the prediction agrees with repeated fits for this protocol and tissue.

```julia
using Random
m = QMTSIR(; SIR_16POINT...)                  # 16 points, kmf fitted, in a lesion
s = montecarlo(m, nominal(m, :SIR_lesion); noise = :gaussian, snr = [100, 200], n = 2000,
               kmf = Free(), starts = :model, rng = MersenneTwister(1))
s[1]                                          # SNR 100, with what each verdict means
s[1].verdict.PSR                              # :tails
```
```
  snr  parameter  rel bias  crlb  SD/crlb         rel RMSE  crlb    converged  does crlb hold?
  100  PSR        14.2%     0.0%  1.965 ± 0.031   43.4%     20.9%   99.85%     off: tails
       R1f        -0.386%   0.0%  1.187 ± 0.019   2.25%     1.87%              off: tails
       ...
       M0f        0.0503%   0.0%  0.9846 ± 0.016  1.05%     1.06%              holds
  200  PSR        2.16%     0.0%  1.013 ± 0.016   10.8%     10.4%   100.0%     bias off: try secondorder = true
       R1f        -0.07%    0.0%  1.006 ± 0.016   0.943%    0.934%             holds
       ...
```

The tolerances match the validation's (docs/validation.md). The predicted SD must be within
10% of the fitted SD, and the predicted bias within 0.2 fitted SD of the measured bias.
The numerical columns show the initial prediction. The verdict and the single result's
`robust SD/crlb` ratio use the options named on that row, even if the prediction still misses.

- **holds** means both comparisons pass for this quantity, protocol, truth and noise.
- **holds with ...** means the second prediction (`mc.remedy`) passes. Where a derived
  quantity misses, `draws = 2000` can predict its bias and SD even where the derivative is
  undefined, as for FA at isotropy. A principal direction at isotropy remains arbitrary even
  if the spread of its components is predictable. For least squares on magnitude data,
  `noise = :rician` accounts for the noise floor with independent observations (`snr`, `σ`
  or diagonal `Σ`). Neither option is tried with `uncertain`.
- **off: tails** means the fitted SD is larger than predicted and the robust SD is within 15%
  of the prediction. The robust SD is 1.4826 times the median absolute deviation from the
  median. A few distant fits can raise it a little, hence the wider tolerance. Check `far`,
  the fraction beyond four robust SDs, and the estimates themselves. Here the fitted PSR SD
  is nearly twice the prediction. Of 46 far-out PSR fits, 22 have kmf below 3 s⁻¹ and 24
  above 60 s⁻¹. Noise can carry a fit toward either end of the shallow valley. At SNR 200
  the predicted and fitted SDs agree.
- **off: spread** means the fitted SD is smaller than predicted, or the SD is off and the
  robust SD also differs by more than 15%. Check bounds, nonlinearity and the noise model.
  A bound can narrow the SD even when the robust SD agrees.
- **bias off** means the SD agrees and the bias misses. Where the first-order prediction
  supports it, try `montecarlo(...; secondorder = true)`. This accounts for the noise's own
  bias and brings PSR into agreement at SNR 200 here. It can be expensive to compile and
  is never turned on automatically. It is unavailable for `method = :wmean`.
- **inconclusive** means fewer than 500 copies were fitted or fewer than 99% of **all**
  copies converged. No remedy is computed. Check invalid inputs, starts and the solver's
  iteration limit. Statistics include unconverged fits and exclude unfitted and invalid copies.
- **–** (`:none`) means the fits did not vary or no finite comparison of SD and bias was
  available. For example, `:wmean` with a nonzero residual at the noise-free fit has no
  prediction.

Beside the verdicts, `mc.onbound` gives the share of each free parameter's fits on a bound, and
the printout names those above 1%. crlb knows nothing of bounds: fits stopped on one spread less than crlb predicts
(or, far from the truth, more), and so may the quantities correlated with them. With free water near
zero in white matter (SMT, viso 0.02, SNR 100), 47% of viso's fits sit on its bound at 0, and both
viso's spread and Dax's are narrower than crlb's: spread, with the bound named. Let the fits start
as `fit` starts them (`starts = :model`) to judge crlb for real data: starting at the truth can hide
local minima. A rule of thumb from the cases so far: where crlb's relative SD is above about 20%
(PSR's was 21% in the lesion at SNR 100), check it this way before designing with it.

## Protocol design

The protocol that minimizes the predicted error over tissues, Eq. 5 of Dortch et al., MRM
2018 by default: the worst scenario's sum of relative mean squared errors (bias² + SD², from
crlb's kernel) times the scan time. Each scenario is a tissue and what the fit assumes, so a
wrong assumption counts as the bias it causes.

```julia
using Random                                       # MersenneTwister: a repeatable search
tissues = [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]
ss = scenarios(QMTSIR, tissues; kmf = 12.5)        # the four tissues, the fit assuming kmf = 12.5
d = ProtocolDesign(QMTSIR(; SIR_4POINT..., magnitude = false), ss; snr = 200,
                   acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),   # to optimize, bounds (s)
                   constraints = m -> m.TI .+ m.TD .- 0.5,            # TR ≥ 0.8 s
                   scantime = m -> sum(m.TI .+ m.TD .+ 0.3))          # Σ(TI + TD + t_FSE)
d(QMTSIR(; SIR_4POINT..., magnitude = false))   # Eq. 5 of a protocol: 0.243395 (Table 2)
r = design(d; starts = 8, rng = MersenneTwister(1))
r.protocol, r.value             # 0.243255 (the paper's optimum before rounding: 0.2433)
r.rounded, r.rounded_value      # to the ms: 0.243304
```

- `d(x)`, x the varied values (the TIs, then the TDs), takes 8 µs here and allocates nothing:
  one cache per fit (the four tissues share one), the kernel once per scenario.
- A protocol where a free parameter ends on its bound in a scenario's noise-free fit scores
  `Inf`. crlb holds the parameter there (SD 0) but the noisy fits are not held, so such a
  protocol would otherwise look better than it is: with Sf bounded at −1.05 against a true −1.0
  in Table 2's design, 84 of the 100 best of 20,000 random protocols put Sf on the bound,
  scoring on median 0.44 of the same protocols' values without it. A scenario whose truth is
  on a bound of its fit is refused, a cautious rule: with nothing fixed wrong every protocol
  would score `Inf`; with something fixed wrong the noise-free fit can move inside under some
  protocols (T2DecayOffset with C fixed at 0 against a true 0.1: T2 from its bound at 0.05 to
  0.083), and the search would then choose among protocols by that bias.
- A model's own rules between acquisition fields are kept as constraints without being given:
  for pulsed MT (`QMTYarnykh`, `QMTRamani`) TR ≥ tm + ts, so a search over TR does not
  return a TR the MT pulse cannot fit in. Rules on one field (tm > 0) are the bounds' to keep.
- In one call, `design(m, ss; snr = 200, acquisition, constraints, scantime, starts = 8, rng)`:
  `ProtocolDesign`'s keywords and the search's together, the objective made inside (as
  `fit(m, data)` is `init` then `fit!`). (`design` was `optimize_protocol` until 2026-11-09.)
- Options: `weights` per parameter or derived quantity (next), `budget` (a fixed scan time
  instead of × T), `aggregate` (`maximum` by default, Vmax; `mean`, a quantile,
  `v -> sum(w .* v)` with tissue weights), `shared = (:TD,)` (one TD for every point), `cov`,
  `simulate_with` and `profile` (below).
- **For a derived quantity**: `weights = (FA = 1,)` names it (DTI's FA or MD, DKI's AK, MK, ...,
  the qMT models' MPF: what `derived` reports). Its bias and SD come from 2000 draws of the
  parameters (`draws`), centred on the noise-free fit plus its second-order noise bias, as
  `crlb(m, θ; secondorder = true, draws = 2000)` gives them, at every protocol tried. This
  requires `cov = :sandwich`. Unnamed free parameters weigh 0. The delta method's prediction can
  rank protocols wrongly: over 108 DKI protocols for AK (66 images, the split between b = 0 and
  two shells and the two b values varied, SNR 20), the delta method ranked them with
  correlation 0.76 against 4000 fits per tissue. Draws with second order scored 0.975 and picked
  the same five best as those fits. At 40,000 fits per tissue for the selected protocols, the
  delta method's pick had 14% higher relative mean squared error. For DTI's FA the two agree
  (bench/validation/dti_dki/design.jl, docs/decisions.md, 2026-12-21). Slower: per scenario and
  protocol about 0.1 ms for QMTSIR's MPF, 2 ms for DTI's FA, 6 ms for DKI's AK with a tissue's
  data (two thirds of it the draws), against microseconds. Reusing the same random numbers reduces noise when
  comparing protocols. `draws = 500` is quicker and ranked DKI's protocols nearly as well (0.944).

  ```julia
  m = DTI(b = [fill(0.0, 6); fill(1000.0, 30)], g = [uniformdirections(6); uniformdirections(30)])
  tissue(FA) = nominal(DTI; S0 = 1000, MD = 0.8e-3, FA, direction = (1, 0, 0))
  d = ProtocolDesign(m, scenarios(DTI, (wm = tissue(0.7), gm = tissue(0.1))); snr = 20,
                     acquisition = (b = (0.0, 3000.0),), scantime = m -> 1.0, weights = (FA = 1,))
  d(m)                            # 0.339: grey matter's (bias² + SD²)/FA², in about 4 ms
  ```
- **Data from another model**: `simulate_with = m2 => θ2`, as crlb's: the data from m2 (a
  tissue's own signal), the fit the scenario's, so the fitted model's own error (DKI's
  truncation at high b) counts as bias. m2's fields named as the protocol's (`b` and `g`, `TE`)
  come from each protocol. This applies to flags and scalars too. Use matching meanings
  and units. The other fields stay as given, so compute anything that depends on a varied
  field in the signal or in the positional constructor. Give one pair for all scenarios or
  a vector of pairs (`nothing` for a scenario whose data are the fitted model's own). The sandwich
  covariance only. DKI's AK over the grid above needs it: with the data from DKI's own signal,
  which past its minimum rises with b, the best second b looked like 2750, an artefact.
- **Valleys crlb does not see (`profile`)**: crlb takes the fit's cost near the truth as a
  bowl, its quadratic. Where another tissue fits the data nearly as well, the cost along the
  line between them is a long shallow valley instead, the noisy fits fall into it, and they
  spread many times wider than crlb says. A search on crlb alone finds just such protocols,
  since they are where crlb looks best: for SIR's PSR in a lesion with kmf free (SNR 100),
  crlb's optima scored 117–435 by Monte Carlo (relative MSE × T) against 0.7 by crlb, where the
  published 5- and 16-point schemes score 7.2 and 7.3. `profile = 0.5` makes the valley a
  constraint: in each scenario, each weighted free parameter is held 3 of crlb's SDs either side
  of the noise-free fit, the others refitted, and the cost must rise at both points at least
  half as much as crlb's quadratic says (a half measured best, in the lesion and in white
  matter: docs/decisions.md, 2026-12-23). A side past a bound is checked at the bound. Give the
  scenario a `BestOf` start for the parameter the valley runs along. Without it a fit can
  stay on the near side of the valley and the check pass. As in `fit`, one parameter per
  scenario can use `BestOf`. The profile tries the noise-free fit and each in-bounds value
  of that parameter unless it is itself held. A grid computed from the acquisition follows
  each trial protocol. With `profile` on, a trial that leaves no grid value in bounds fails.

  The check looks 3 SDs out, and a search presses against it: of the lesion's 5-point
  protocols that keep it, some rise again farther out and some stay flat to 20 SDs, and only
  Monte Carlo tells them apart (bench/design/profilefar.jl). So choose among the starts'
  protocols by fits, with `montecarlo(r)` (below), the scenario's fits starting as the real
  fits will (`design` does this and more by default: `by`, next item):

  ```julia
  using Random
  θ = nominal(QMTSIR, :SIR_lesion)
  s = Scenario(QMTSIR, θ; kmf = Free(start = EQUIP.BestOf([2, 5, 12, 30, 80])), starts = :model)
  m5 = QMTSIR(TI = collect(range(0.02, 2.0, 5)), TD = fill(1.0, 5), magnitude = false)
  d = ProtocolDesign(m5, s; snr = 100, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                     scantime = m -> sum(m.TI .+ m.TD .+ 0.3),
                     constraints = m -> m.TI .+ m.TD .- 0.5,
                     weights = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0), profile = 0.5)
  r = design(d; by = :crlb, starts = 4, rng = Xoshiro(5))   # 14 s on 4 threads
  c = montecarlo(r; noise = :gaussian, rng = Xoshiro(1))      # 11 s
  c.values                                                  # 19.5, 10.4, 6.7, 4.2
  c.index, c.value                                          # 4, and 4.32 on new noise
  montecarlo(d, r.protocol; noise = :gaussian).value        # the search's own pick: 16.8
  ```

  The search's own pick, the lowest crlb, was the worst here. Without `profile`,
  `design` checks the rounded protocol if it scores, otherwise the unrounded one if it scores.
  If it fails at a half, the warning names the scenario and parameter. Search again with
  `profile = 0.5` or check that protocol with `montecarlo`. One evaluation took 183 µs here
  against 1 µs (in white matter 56 µs). Each start costs one fit per side, six per side here.
  The condition applies only to free parameters.
- **crlb checked by fits (`design`'s `by`)**: by default (`by = :auto`) `design` scores crlb's
  pick by fits too (10 000 fits a scenario at the design's `noise`) and checks it three ways:
  crlb is finite (the protocol can determine the parameters); its value holds with every timing
  moved within half the rounding step (12 copies); and with the fit's starts moved ×1.3 (÷1.3
  where ×1.3 would cross a bound). Where crlb holds there (every weighted quantity's verdict
  `:holds`) and no check takes the value past twice, that pick is the result, about 10% later
  than the search alone (1.4 s more for SIR's four tissues). Where not, the recipe above runs by
  itself. crlb's search runs again with `profile = 0.5`, its starts are chosen by fits, and the
  one chosen is refined by Nelder–Mead on the objective by fits (`n` fits a scenario, 1000 by
  default, the same noise for every protocol). The candidates are checked on new noise and the
  least worst is returned; `r.by` says which (`:crlb`, `:auto`, `:refined`), and the printout
  lists them. In the lesion above (5 points, SNR 100, kmf from the grid, 8 starts), crlb's pick
  scored 133 by fits, the choice among the starts 3.5 and the refined 1.4, in 96 s on 4
  threads. `by = :fits` adds a search by fits from the template (differential evolution and
  Nelder–Mead, two starts; hours, `timelimit` 7200 s by default), which found 1.33 in the
  lesion; where crlb held, it found nothing better (docs/decisions.md, 2026-12-25). `by = :crlb`
  is the search alone, as before.

  Where every protocol compared fails a check, the one returned included, a warning says so.
  For T1 by inversion recovery (4 points, T1 from 0.6 to 2 s, SNR 200) every candidate's fits
  found a second solution with Sf's start moved. Each scenario's Sf (−0.95) was also the fit's
  start, so the search never saw a fit start away from the truth. The refined protocol then
  failed in a tissue with Sf = −0.80 fitted from the default start (T1 RMSE 66%), where the
  template holds. Give scenarios spanning the tissues expected (here, Sf).
- **The objective by fits (`montecarlo(d, p)`, `montecarlo(r)`)**: `montecarlo(d, p; noise)`
  measures what `d(p)` predicts. In each scenario `n` noisy copies (10 000 by default) at the
  design's noise are fitted with the scenario's fit, starts included, and their relative MSE is
  weighted, combined and multiplied by the scan time as the design does with crlb's. Where crlb
  holds the two agree: SIR in four tissues at SNR 200 with kmf fixed scored 0.248 by fits and
  0.243 by crlb. Where they differ, each scenario's verdict (`results[k].verdict`) says why.
  `montecarlo(r; noise)` scores every start's protocol on the same noise, keeps the best and
  scores it again on new noise, so that its value is not the luck of the noise that chose it.
  It returns the protocol chosen, its value, its place among the starts, every start's value
  and the rescoring's results. The noise is the design's (`ProtocolDesign(...; noise)`,
  `:gaussian` by default, what its crlb assumes; `:rician` adds the floor of magnitude images)
  unless given. The cost is `n` fits per scenario and protocol (10 000 SIR fits took 4 s on 4
  threads, where crlb takes microseconds). `design` uses it by default; this is for a search
  run with `by = :crlb`, or a protocol of your own. In a valley the fits' errors have
  heavy tails, so the scores are noisy: between two seeds, at 10 000 copies, the lesion's
  starts moved by up to 25%, though in the same order. Trust a difference between protocols
  only when it is larger than that, and quote the rescored value. The protocols are as the
  search left them: score a rounded one with `montecarlo(d, p)`.
- **What is not searched**: how many points go where. `design` varies the values of a fixed
  number of points (each b, TI, ...), not how many b = 0 images or directions a shell has; to
  compare such splits, evaluate each with `d(m)` (as many points as the design's model), as
  bench/validation/dti_dki/design.jl does, or search them yourself with `design(f, lower, upper)`
  (next section) with `f` calling `d`.
- **Sets of scenarios**: `scenarios` makes the truths a design is judged over, the modes of the
  paper's `calcVmax`: one tissue, several (`'multiple'`), or a box of true values
  (`'ranges'`: every combination of the values given, plus with `midpoint = true` the center,
  2⁴ + 1 = 17 for four parameters), or tissues × conditions for a robust design. `vary` is
  crlb's (true values, every combination, the fit unchanged); the keywords are the fit
  (`Sm = 0.83`: what it assumes, whatever the true Sm):

  ```julia
  box = scenarios(QMTSIR, nominal(QMTSIR); kmf = 12.5, midpoint = true, vary = (PSR = [0.05, 0.2],
                  kmf = [5, 20], R1f = [0.5, 1.5], Sf = [-1, -0.8]))                   # 17
  robust = scenarios(QMTSIR, tissues; vary = (Sm = [0.78, 0.83, 0.88],), kmf = 12.5, Sm = 0.83)  # 4 × 3
  crlb(m, robust; snr = 200)          # one crlb result per scenario (montecarlo too), a Sweep
  ```

  A set is points, not the box: corners and the midpoint need not contain a nonlinear model's
  worst case, and with `aggregate = mean` every point weighs the same (a discrete mean). The
  scale parameter (M0f) need not be varied: with `snr` relative to it, the relative errors do
  not depend on it.

  `vary` is crlb's (true values; the fit unchanged), and the result a `Sweep` whose results are
  the scenarios: `robust.settings` says which tissue and Sm each one has, and after `d(x)`,
  `robust.settings[argmax(d.values)]` is the worst. At Table 2's 4-point scheme, Eq. 5 is
  0.2434 over the tissues and 0.3274 with the true Sm 0.78–0.88 (the fit assuming 0.83), worst
  in WM I at Sm = 0.78. Each scenario costs 3–4 µs per evaluation: 243 (a 3⁵ grid) make one
  evaluation 0.8 ms.
- The search: differential evolution, each trial built from a member's neighbors in the
  population (local mating, which keeps several candidate optima in play longer), a trial value
  past a bound put back at random inside (not on the bound, where the population can pile up and
  settle in the wrong place), for at most 1000 generations (fewer once a start's population has
  converged), then Nelder–Mead
  (Optim.jl's), then a rearrangement step (one point moved onto another's settings and the
  protocol polished again, kept when better: optimal protocols repeat a few settings, and a
  search can end with the right settings but the wrong number of points on each), from 8
  independent starts, each from random protocols within the bounds (the model given sets the
  number of points and the fields not optimized; its optimized values are not used, unless
  `includeprotocol = true` puts them into one start) (`starts`; run on Julia's threads, which change the speed, never the answer:
  start Julia with `-t auto`; the starts run in parallel, at most one per thread, so more threads
  than starts cannot help; repeatable with `rng`); the result rounded to the ms by a search of its own (rounding each
  value to the nearest ms can raise one of the tissues that tie at the optimum), of every start
  that reached the best the one that rounds best (their protocols differ in the last digits). It finds both
  Table 2 optima (4-point 0.2433, 5-point 1.6020) in seconds, every start. The hardest of the
  twelve test problems, an 8-point SIR, is found by about nine starts in ten
  (bench/design/ablation2.jl).
- How sure the answer is: the printed result says how many starts reached the best (within
  0.01%) and how rare a better optimum would have to be. If none of n independent starts found a
  better one, a start finds it (if it exists) with probability below 3/n, with 95% confidence
  (the rule of three): 8 starts, below 38%; 50 starts, below 6%; 500, below 0.6%. So more starts,
  not repeated runs, buy certainty: 10 starts run 50 times are 500 starts, and `design(d; starts
  = 500)` says the same in one call. Each start's value and protocol are in the result
  (`r.starts`, `r.startprotocols`), to see whether starts that agree in value agree in protocol.
- The search's internals, for a problem the defaults do not suit (rarely needed), by name:
  `design(d; tuning = (outofbounds = :clamp,))`. `outofbounds` (`:random`, or `:clamp` to place a
  value past a bound on it), `neighbors` (8, local mating's window), `convergence` (1e-6),
  `polishiterations` (200 per value searched), `rearrange` (true), and the step's `shortpolish`
  (20), `movespolished` (5) and `maxrounds` (10); `?design` says what each does, and a misspelled
  name is an error that lists them. docs/design.md has the comparisons: with
  simulated annealing and a genetic algorithm, with 22 configurations of Julia's optimization
  packages on six design problems (bench/design/suite.jl), and with BlackBoxOptim on twelve
  (bench/design/bbostep.jl; its bound repair, taken into this search, is what made it better on
  the 8-point SIR: why8.jl).

### An objective of your own: MTR's CNR efficiency

`ProtocolDesign` judges a protocol by a fit's errors. For a quantity calculated from the images
(MTR), or anything else, give the objective yourself: `design(f, lower, upper)` searches `f(x)`
(a number to minimize) over the values x within the bounds, with the same search. `f` builds its
protocol from x with the model's own constructor, so which values vary, which are shared between
images and which stay put is plain code; `constraints(x)` (values that must all be ≥ 0) are
checked first, and `f` is called only where they hold; `start`, a point the search includes;
`round`, a step per value (none by default). The result's `protocol` and `rounded` are x.

```julia
# MTR's CNR between white matter and a lesion per √(scan time): one MT image and its MT-off
# reference, one TR and flip angle for both (the reference's readout the MT image's), a SAR limit
protocol(x) = QMTYarnykh(offset = [x[1], 0.0], B1e = [x[2], 0.0], tm = 0.012, ts = 0.002, TR = x[3], FA = x[4])
function cnrefficiency(x)
    p = protocol(x)
    g(y) = mtr(y[1], y[2])
    a, b = propagate(p, wm, g; snr = 800), propagate(p, lesion, g; snr = 800)
    return abs(a.truth - b.truth) / sqrt(a.sd^2 + b.sd^2) / sqrt(2 * x[3])
end
r = design(x -> -cnrefficiency(x), [2e3, 1.0, 0.02, 3.0], [20e3, 12.0, 0.1, 30.0];   # a maximum, negated
           start = [2e3, 6.0, 0.030, 10.0],
           constraints = x -> [25.6 - x[2]^2 * 0.012 / x[3], x[3] - 0.014],         # SAR; TR ≥ tm + ts
           round = [100, 0.1, 0.001, 0.5])
protocol(r.rounded), -r.rounded_value
```

examples/mtr_design.jl runs it (illustrative tissues; 3 s): 2 kHz, 6.5 µT, TR 20 ms, 13°, at
the SAR limit, a CNR per √s of 31.0 against 25.6 for 2 kHz, 6 µT, TR 30 ms, 10°. The offset and
TR end on their lower bounds; allowed down to 1 kHz the search goes there (32.1), where
Yarnykh's model is least exact: at 1-2 kHz its signal is 5-79% above `QMTMAMT`'s (the
two-pool Bloch equations), so these optima are to be checked with that model before they are
relied on. The objective is called from several threads at once (a start each): it must not
share buffers between calls.

## Data files

`using EQUIP` reads and writes NIfTI files with their BIDS sidecars, through
[MRImages](../MRImages/) (in this repository: MRI images in and out of files, like Python's
nibabel, for any package to use). MATLAB `.mat` files work after `using MAT`. DICOM (and
Philips PAR/REC): convert it first with [dcm2niix](https://github.com/rordenlab/dcm2niix)
(`dcm2niix -b y -z y -o out/ dicomdir/`), which writes the NIfTI file and its sidecar, the
DICOM headers' values in BIDS names and units.

```julia
data, info = readdata("sub-01_MESE.nii.gz")         # 4-D, observations last; TE from the sidecar
mask = readmap("brain.nii.gz", info) .> 0          # checked against the data's size and geometry
res = fit(T2Decay(TE = info.found[:TE]), data; mask)
writemaps("results/sub-01_", res, info; stderror = true)   # T2map.nii.gz, S0map, status, SSE, ...
```

- `readdata(paths)`: one 4-D NIfTI file, or one file per observation (stacked in the order
  given; their size and geometry checked), the intensity scaling applied; `precision = Float32`
  for half the memory. `info.found` holds what the sidecars say: `EchoTime` → `TE`,
  `InversionTime` → `TI`, `RepetitionTime` → `TR` (s), `FlipAngle` → `FA` (degrees), `b`
  from an FSL `.bval` beside the data, and `g` (a direction per image) from a `.bvec` beside that
  (checked as `diffusionencoding` checks them), or from the files named, `readdata("dwi_eddy.nii.gz";
  bval = "dwi.bval", bvec = "dwi_eddy.eddy_rotated_bvecs")` (eddy's rotated directions have names
  of their own; either may be named alone, the other then taken from beside the data). Nothing is
  converted: seconds and degrees, as in BIDS.
- MATLAB: `readdata("data.mat:S")` (the variable `S`; `data.mat` alone if it holds one array),
  observations along the last dimension after up to three spatial ones (`nx×ny×nz×N`,
  `nx×ny×N`, or `nvoxels×N` for voxels already masked); `readmap("data.mat:mask", info)`;
  `readvalues("protocol.mat:TI")`. `writemaps` then writes one `.mat` file, a variable per map
  in the data's own shape (or NIfTI in another image's geometry: `like = readimage(ref)`).
- `writemaps(prefix, res, info)`: one NIfTI file per map in the data's geometry, with BIDS
  names where they exist (`T1map`, `R1map`, `T2map`, `S0map`, ...), the status and SSE maps,
  and with `stderror = true` the standard errors; beside each a JSON sidecar recording how it
  was made: the model, its acquisition, the fit's keywords as given (`"Fit"`), every parameter
  as the fit used it, the model's defaults included (`"Parameters"`: `"Sm": {"Role": "fixed",
  "Value": 0.83}`, `"R1m": {"Role": "tied", "To": "R1f"}`, `"PSR": {"Role": "free", "Start":
  0.1, "Lower": 0, "Upper": 1}`, null for no bound), the precision, EQUIP's version.
  Gzipped as the data were: `.nii.gz` maps for `.nii.gz` data, `.nii` for `.nii`; `compress =
  true` or `false` chooses. gzip is slow, about 1 s a map at 512×512×80, 10 times the writing
  itself: a whole-brain fit's six maps took 8 s to write gzipped and 0.7 s not. Keep
  intermediate files uncompressed, above all in a loop, and gzip at the end if space matters
  (`gzip results/*.nii`; `pigz`, on several cores, is faster).
- (`readdata`, `readmap` and `writemaps` were `loaddata`, `loadmap` and `savemaps` until
  2026-11-12: one verb pair, read and write, for every file function.)
- `readvalues(path)`: numbers from a text file (one per line, or an FSL `.bval` as it is);
  `readbvec(path)`: an FSL `.bvec` as its 3×N matrix; `diffusionencoding(bval, bvec)`: both,
  as a directional model's `b` and `g` (from file names or from those arrays).
  `writetable(path, rows)`: crlb's and montecarlo's rows as TSV.
- Any image: `img = readimage(path)` gives `img.data`, `img.header` (the geometry), `img.meta`
  (the sidecar, every entry as it is); `writeimage(path, MRImage(values, img))` writes values
  in its geometry. `findmeta(img, "echo")` finds the sidecar's entries by name (any case,
  nested too), `headerinfo(img)` shows the header readable; from the command line,
  `equip info file.nii.gz [--find echo]`.

## Command line

The four parts as one command, `equip`, for work without writing Julia: NIfTI (or MATLAB) data
in, maps out, tables as TSV. A companion package in `cli/`. Once: `julia --project=cli -e 'using Pkg; Pkg.instantiate()'` (a few minutes, the
first time); then `cli/bin/equip` (put `cli/bin` on your `PATH`).

```bash
equip fit T2Decay t2.nii.gz                                   # TE from the BIDS sidecar
equip fit QMTSIR sir.nii.gz --protocol SIR_5POINT --kmf free,start=10 --mask brain.nii.gz
equip fit ADCDecay dwi.nii.gz --b @dwi.bval --weights @nex.txt --stderror --out res/sub-01_
equip fit DTI dwi.nii.gz                                       # b and the directions from dwi.bval, dwi.bvec
equip fit WatsonNODDI dwi.nii.gz --bvec dwi.eddy_rotated_bvecs  # the directions eddy rotated
equip fit WatsonNODDI dwi.nii.gz --extraneurite zeppelin         # an option's function, by name
equip fit DKI dwi.nii.gz --out res/sub-01_                     # MK, AK, RK, MKT maps too
equip fit DTI dwi.nii.gz --likelihood rician --sigma sigma.nii.gz   # magnitude data at low SNR
equip crlb QMTSIR --protocol SIR_4POINT --tissue SIR_WM_I,SIR_GM,SIR_lesion --snr 100,200 --kmf 12.5 --out crlb.tsv
equip montecarlo QMTSIR --protocol SIR_4POINT --tissue SIR_WM_I --snr 200 --noise rician --kmf 12.5 --seed 1
equip design QMTSIR --protocol SIR_4POINT --tissue SIR_WM_I,SIR_WM_II,SIR_GM,SIR_lesion --snr 200 \
    --kmf 12.5 --acquisition TI=0.01..10,TD=0.01..10 --readout 0.3 --out sir4.cnf
equip fit --config sir4.cnf sir4_data.nii.gz                   # fit data acquired with it
equip fit QMTSIR --help                                        # a model's flags
equip fit T2Decay data.mat:S --TE @data.mat:TE --mask data.mat:mask   # MATLAB in, maps.mat out
equip info sub-01_T2w.nii.gz --find echo                       # the header and the sidecar
```

- Flags are named after the model's fields (`--TI`, `--TE`, `--b`: a comma list,
  `start:step:stop`, or `@file`, one value per line or an FSL `.bval`) and parameters, by
  `fit`'s rules: `--kmf 12.5` fixes, `--kmf free,start=10,lower=0` estimates, `--R1m R1f` ties,
  `--Sm map.nii.gz` fixes to a map. A value given wins over the data's sidecar (with a warning
  if they differ). Times in seconds.
- A directional model's b-values and gradient directions come from the `.bval` and `.bvec`
  beside the data, with its name (dcm2niix's); `--bval FILE` and `--bvec FILE` name others, as
  eddy's rotated directions (`--bvec dwi.eddy_rotated_bvecs`); `--b` gives the b-values as
  numbers; `--scaleb yes` sets them by the vectors' lengths (b·|g|², for protocols that encode b
  so).
- Magnitude data at low SNR: `--likelihood rician --sigma SD` fits the Rician model
  (`fit(m, data; likelihood = :rician, σ, method)`), with `--sigma` the noise SD of each
  channel, a number or a map (`sigma.nii.gz`, or `file.mat:NAME`; voxels where it is 0 or NaN
  are not fitted), and `--method ml` (maximum likelihood, the default), `mean` or `wmean`.
  EQUIP does not estimate σ: give one from your own measurement or tool. The maps' sidecar
  records `Likelihood`, `Sigma` (as typed: the number or the map's file) and `Method`.
- `--save run.cnf` writes the command as a file of flags, one per line (FSL's style), the
  acquisition used included; `--config run.cnf` reads one, and flags after it win.
- The truth for `crlb`, `montecarlo` and `design`: `--tissue` (several: one scenario each) and
  `--truth NAME=value,...`; `--vary NAME=values` for true values swept or boxed; `--uncertain
  NAME=SD,...` for a fixed value that was measured (`--B1 1.05 --uncertain B1=0.03`: a B1 map
  5% high, its values with an SD of 0.03). `--noise` is
  always given for `montecarlo`. `design` takes its bounds as `NAME=lower..upper`, the scan time
  as `--readout` (SIR-FSE) or `--scantime "sum(TI .+ TD .+ 0.3)"`, Eq. 5's weights as
  `--weights PSR=1,R1f=0`; `--out` writes the protocol it finds as a config file. `--by`
  (`auto`, `crlb` or `fits`), `--noise` (the fits', `gaussian` by default) and `--timelimit` as
  `design`'s keywords ("Protocol design", "crlb checked by fits").
- A command starts in about 1–2 s (Julia starting and loading EQUIP; the work itself is
  milliseconds for crlb and small datasets). A case outside the precompiled ones (another
  model's crlb, a new combination of sweep axes) compiles once in that call, a few seconds.
  Faster start-up (a system image, a resident service) is on the roadmap.
- MATLAB files as `file.mat:NAME` wherever a file goes (the data, `--mask`, a map, `@file`
  values); the maps are then written to one `PREFIX_maps.mat`, or as NIfTI with
  `--like ref.nii.gz`. `--format nifti|mat|both` chooses for any data: `both` writes NIfTI data's
  maps as NIfTI and as one `PREFIX_maps.mat` (what MATLAB's `load` reads without a toolbox). MAT
  is loaded only by a command that reads or writes a `.mat` file (about 0.4 s).
- NIfTI maps are gzipped as the data are (`.nii.gz` maps for `.nii.gz` data); `--compress yes`
  or `no` chooses. Uncompressed is much faster to write on a whole brain (about 1 s a map less):
  `--compress no` for intermediate results, and `gzip` at the end.

### From MATLAB

`matlab/` holds MATLAB functions that run the command line for you, for people who do not use
Julia (instructions from installing Julia on: [matlab/README.md](../matlab/README.md)).
`equip_setup` installs and checks (once, and after each update); `equip_fit` fits and returns the
maps as a struct, from NIfTI files or MATLAB arrays, with the command line's options as name-value
pairs; `equip` runs any command as text:

```matlab
maps = equip_fit('QMTSIR', 'SIR.nii', 'mask', 'MASK.nii', ...
                 'TI', [1007 10 278 10] / 1000, 'TD', [10 4174 2730 684] / 1000, 'kmf', 12.5);
imagesc(maps.PSR(:, :, 10)); axis image; colorbar
equip('fit QMTSIR --help')
```

They call Julia directly (not the bash script), found without the terminal's PATH, so they work
when MATLAB is started from the Dock and on Windows; NIfTI data's maps are also written beside the
data. Times in seconds (`equip_fit` stops when they look like milliseconds).

## How it works

```
parameters(m) + keywords          ──setup──▶  FitSpec   free names, bounds, starts, fixed values
FitSpec + model + buffers         ──init───▶  FitCache  made once (a copy per chunk of voxels)
one voxel's data                  ──fit!───▶  FitResult numbers
a dataset                         ──fit────▶  FitResult maps; threads over chunks of voxels
```

Inside each LM step, the free values θ become dual numbers and are merged with the fixed values
into the full named tuple `p`. Then `signal!` fills a buffer of duals (values plus derivatives),
and JᵀJ, Jᵀr and the SSE are summed from it. The Jacobian matrix itself is never stored.
Before the first step, each voxel's start is set from the roles: numbers and maps as given; the
model's own estimates from the data for parameters declared `:data`; those declared `:loglinear`
from Gauss–Newton steps on ln y (the log-residuals' derivatives from the same dual numbers); then
a `BestOf` parameter at
the value that fits that voxel best, with the `:scale` parameter at its least-squares value for
each (or, without `BestOf`, for the start).

The code is in layers; each only uses the ones before it (`fit/` and `sim/` use `models/`
alone):

```
src/
  EQUIP.jl                the module: dependencies, exports and public names, includes
  models/                 interface.jl (MRIModel, Free, Fixed, signal!, ...), builtin.jl (includes)
    relaxometry/          t1_ir.jl, t1_sr.jl, t1_mfa.jl, t2_decay.jl, t2_biexp_decay.jl
    diffusion/            adc_decay.jl, adc_kurtosis.jl
    magnetizationtransfer/ rf.jl (lineshapes, RF pulses, saturation and inversion),
                          blochmcconnell.jl (the two-pool equations and their solutions),
                          sir.jl, cw.jl, pulsedmt.jl (what the pulsed models share),
                          yarnykh.jl, ramani.jl, sledpike.jl, mamt.jl, derived.jl, mtr.jl
  fit/                    levmar.jl (solver), setup.jl (roles -> FitSpec), result.jl
                          (FitResult), starts.jl (each voxel's starting point),
                          loglinear.jl (the :loglinear start), cache.jl (init), voxel.jl
                          (fit!, and fit for one voxel), dataset.jl (fit for a dataset,
                          threaded; refit)
  sim/                    from true values to data: tissues.jl (TISSUES, nominal),
                          noise.jl (snr, σ or Σ; noisecovariance), simulate.jl
  errors/                 a fit's errors against the truth (bias, SD, RMSE): scenario.jl
                          (Scenario: a truth and the fit judged against it), derivatives.jl
                          (crlb's pieces: CRLBCache, the sums, the formulas), crlb.jl (the
                          kernel, crlb, crlb!), montecarlo.jl, compare.jl (a dataset fit, e.g.
                          simulated maps), diagnostics.jl (cond, cor, leakage), sweep.jl
  design/                 design.jl (ProtocolDesign: the objective), search.jl (design)
```

`docs/design.md` records the design decisions.
