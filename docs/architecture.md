# EQUIP's architecture: the code as it is

What is built, where it lives, the rules it keeps, how accurate it is and how fast. Read this
for the code; [status.md](status.md) for where the work stands (branches, what is in progress,
what waits on the owner); [design.md](design.md) for why each thing is as it is (the decision
log and the roadmap, indexed at its top); [guide.md](guide.md) for what users see. Updated
2026-11-28. Only what is built is described here: plans are in design.md's roadmap, rejected
approaches in its index ("Tried and not adopted").

## What EQUIP is, and the choices that shape it

Voxel-wise fitting of quantitative MRI models, an alternative to qMRLab: millions of small,
independent fits (models generally with 10 parameters or fewer), then the errors of those fits
predicted before scanning and protocols designed from them (Dortch et al., Magn Reson Med
2018;80:1824 is the formulation). The owner is an MRI physicist learning Julia.

The choices everything else follows from (reasons in design.md, "Fitting pipeline" and
"Performance notes"):

- **A solver of its own**: Levenberg–Marquardt for one voxel on static arrays (`SVector`,
  `SMatrix` from StaticArrays: the number of free parameters is part of the type, the compiler
  unrolls the arithmetic, nothing is allocated). Box bounds by projection, with a dead-zone rule
  (`_lost_influence`). Measured faster than LsqFit (about 19×) and NonlinearSolve (3.7× its
  TrustRegion) on the 4-point SIR (design.md, Performance notes).
- **Exact derivatives from dual numbers** (ForwardDiff): a model writes only its signal; the
  fit's Jacobian, crlb's Hessians (nested duals) and every sensitivity come from it. Every
  function a model calls must take dual numbers (tables carry their own derivative rule).
- **Prepare once, solve many**: `init` turns a model and a fit's keywords into a `FitCache`
  (roles resolved, buffers made, the acquisition in the working precision); `fit!` then fits a
  voxel with no allocation. Datasets go over threads in chunks (`Threads.@spawn`).
- **Parameters by role**: each parameter is `Free` (estimated, with a start and bounds), `Fixed`
  (a number or a map, one value per voxel), or tied to others by a function. The user changes
  roles by keyword (`fit(m, data; kmf = Free(), B1 = b1map)`), never by editing the model.
- **Both precisions**: Float64 and Float32 (half the memory for big datasets): the solver, the
  parameters and the outputs; what is computed with stored Float64 data (pulses, tables) stays
  Float64 in between (CONTRIBUTING.md, "Precision").
- **One noise model** (`snr`, `σ` or `Σ`, src/sim/noise.jl) shared by `simulate`, `crlb` and the
  designs, so a prediction and a simulation assume the same thing.

## The layers, in the order a call goes through them

```
numerics/ duals.jl: _plain      inner.jl: inner      tables.jl: quintic Hermite and Chebyshev tables
          quadrature.jl: _gausslegendre01 (the Gauss–Legendre rule, FastGaussQuadrature's)
          bessel.jl: _i01e (e^(−x)·I₀ and e^(−x)·I₁, Chebyshev series fitted to besselix)
  │
models/   a model: its acquisition (a struct), parameters(m) (roles, starts, bounds), signal!(out, m, p)
  │
fit/      setup.jl: roles + keywords → FitSpec      cache.jl: init → FitCache
          starts.jl, loglinear.jl: each voxel's start      levmar.jl: the solver
          voxel.jl: one voxel      dataset.jl: maps on threads, refit
          result.jl: FitResult      statistics.jl: σ̂, vcov, AIC/BIC from the fit's JᵀJ
          rician.jl: magnitude data, likelihood = :rician
  │
sim/      tissues.jl: TISSUES, nominal      noise.jl: snr/σ/Σ      simulate.jl      rician.jl: ricianbound
  │
errors/   scenario.jl: Scenario (a truth + the fit judged against it; its roles checked by fit's
          `_check_roles`, as a fit's are)
          derivatives.jl: crlb's pieces, allocation-free      crlb.jl: crlb, crlb! (bias, SD, RMSE;
          derived quantities by the delta method or, with `draws`, at draws of crlb's Gaussian)
          montecarlo.jl: the fits' errors, and crlb's verdict against them (crlb again with the
          options that can mend it, only where it fails)      compare.jl
          diagnostics.jl: cond, cor, leakage
          propagate.jl: propagate(c, g)      sweep.jl: over SNR and true values; scenarios
          images.jl (unmerged): propagate(m, θ, g), a quantity calculated from the images (MTR)
  │
design/   design.jl: ProtocolDesign (Eq. 5; scenarios grouped by fit, each group's cache shared;
          a group on parameters alone takes crlb's kernel only, allocation-free; one with derived
          quantities in `weights` adds the second-order bias and draws; data from another model,
          `simulate_with`, rebuilt under each protocol)
          search.jl: design (DE, Optim's Nelder–Mead, rearrangement)
          profile.jl: `profile`, the cost along each weighted parameter held ±3 crlb SDs out,
          refitted with the scenario's own fit and cache (its bounds both at the value held)
          objective.jl (unmerged): design(f, lower, upper), a search for an objective of your own
          montecarlo.jl: montecarlo(d, p), the objective by fits (each scenario through
          errors/montecarlo.jl at the design's noise and weights), and montecarlo(r), the
          starts' protocols chosen by it, the best rescored on new noise
          byfits.jl: design(d; by): crlb's search (search.jl's `_search`), its pick checked by
          fits; where crlb does not hold or the pick fails a check, the search with the profile
          condition, its starts chosen by fits, the choice refined by Nelder–Mead on the
          objective by fits (`_FitsObjective`, the same noise for every protocol); `by = :fits`
          adds the search by fits; every candidate checked, the least worst returned
          each objective's methods for the search beside its type (search.jl's header lists them)
  │
io/       encoding.jl: .bval/.bvec      data.jl: readdata, readmap      maps.jl: writemaps      tables.jl
```

`src/EQUIP.jl` includes them in this order and holds what users see: the exported names, for
ordinary work, and the `public` ones, tools called as `EQUIP.name` or brought in by name
(CONTRIBUTING.md, "What users see"); `src/precompile.jl` is the
precompile workload (most built-in models' fits: not DKI's or the SMT models'; the lab's
pulsed-MT protocol, QMTSledPike's and QMTMAMT's included; crlb, montecarlo, a design; about
150 s to precompile on 4 cores, first calls then under 0.3 s, QMTSledPike's 2 s for its
tables).

## The model interface (src/models/interface.jl)

A model is a struct `<: MRIModel` holding its acquisition (one value per image in every vector
field; a pulse shape is held whole, as an `RFPulse`), and two methods:

- `parameters(::Type{<:M})`: a named tuple, each parameter's default role: `Free(start, lower,
  upper)` (start a number, `:scale`, `:data`, `:loglinear`, or `BestOf(values)`), `Fixed(value;
  lower, upper)` (bounds for when a fit frees it), a number, or a tie (`R1m = :R1f`, or a
  function of other parameters)
- `signal!(out, m, p)`: the signal of every image for the values `p` (a named tuple, every
  parameter by name), into `out`; any number type (plain or dual); allocating nothing

Optional hooks: `datastart(m, y, p)` (starts from the data), `relabel`, `derived(m, p)`
(quantities reported after the parameters, e.g. DTI's FA, qMT's MPF; with their errors by the
delta method), `fromderived` (`nominal(m; MPF = 0.12)`). `signal(m, θ)`, `resolve`, `nobs` and
`defaults` are built on these. A model in one step: `@mrimodel` (src/models/macro.jl, from a
function of one observation; its `@hoist` lines, at the start of the body, computed once for all
observations by a generated `_hoisted` method and passed to the body as arguments; a call in the
body to another `@mrimodel` model, `R2Decay(TE; S0, R2 = 1 / T2)`, resolved when the model is
defined and written as `_modelsignal`, that model's signal of one observation, inlined); as a
file to edit: `newmodel` (src/models/template.jl, which writes the `@hoist` lines at the top of
`signal!`, and each called model as a function of the file's own).

Shared pieces a model may use: `inner(a, b)` (src/numerics/inner.jl, every dot product); `_QuinticTable`
(src/numerics/tables.jl, a function of one variable tabulated with its first two derivatives, with its
own dual-number rule: the super-Lorentzian's G, the Watson stick's kₗ, the Rician factor R; read only inside
its range, `_intable`, the function computed exactly outside: the rule in tables.jl's header) and Chebyshev series in a
few variables (src/numerics/tables.jl, `_chebcoefficients`, `_chebeval`: the Graham rate's and Sled &
Pike's Sf tables); the Gauss–Legendre rule on [0, 1], `_gausslegendre01` (src/numerics/quadrature.jl,
FastGaussQuadrature's nodes, made once: the dispersed stick's, the super-Lorentzian's, Graham's
rate); the scaled Bessel functions e^(−x)·I₀ and e^(−x)·I₁, `_i01e` (src/numerics/bessel.jl: the
Rician functions and fit, Bingham's and Watson's quadratures); the diffusion
compartments `iso`, `stick`, `zeppelin`, `powder` (src/models/diffusion/compartments.jl), their
dispersed views `watson`, `bingham` and the averaged tensor's signal `tensoraverage`
(dispersion.jl), `fiberdirection`, `uniformdirections`,
`DiffusionDirections`, `checkencoding` (directions.jl); for qMT the lineshapes `lorentzian`,
`gaussian`, `superlorentzian` and the rate they give, `saturationrate` (W = π·ω1²·g, every
pulsed-MT model's and Yarnykh's MTR correction's; QMTMAMT's pulse segments take
`_saturationrate(ω1, g)`, g evaluated once per image), with `γH` beside it (the proton's γ in rad/s
per µT, which makes its ω1 from a B1 in µT; a constant like π, made by IrrationalConstants'
`@irrational`, so it takes the precision of the number it multiplies), `RFPulse` (Float64:
stored data), the stock shapes `blockpulse`, `gaussianpulse` and `sincpulse` (the last two
qMRLab's; on 25-µs and 20-µs rasters by default, the segments a model plays) and the published
`composite7tpulse` (Dortch et al., NeuroImage 2013: 64 segments, phases not 0 or 180°, an
inversion pulse only), `inversionefficiency`, `saturationefficiency`, `_symmetricpulse`,
Graham's rate (all in rf.jl, in four sections: lineshapes, RF pulses, saturation and inversion,
numerics); and the two-pool Bloch–McConnell equations with their solutions, the operators each pulsed
model's TR is written with (the free pool turned clockwise about Ω = (ω1x, ω1y, Δω), Δω the
free pool's resonance above the RF's frequency, a B0 map's sign, as in `inversionefficiency`;
blochmcconnell.jl, in four sections: the equations; the tools that
solve them; the operators on the spoiled state (Mzf, Mzm), from the least of the equations kept to
the most; a TR). The operators: `_recovery` (no RF: relaxation and exchange), `_saturation` (RF as
a rate on each pool), `_instantpulse(Sf, Sm)` (an instantaneous pulse) and `_instantexcitation`
(the same with My kept, for the signal), and a pulse played through the equations,
`_blochmcconnell` (their 5×5 matrix) and `_playedpulse` (piecewise, each segment's exact
exponential, or continuous, an ODE solver), then `_spoil`; a TR is their product and its
`_steadystate`. Each is an affine map held as its pair (E, c) of [E c; 0 1], `_Affine`, its `*` the
matrices' product without their constant row; the exponentials beside them, `_exp2x2` (2×2, in
closed form) and `_expaffine` (a segment's, 4-D pairs: Padé with Higham's shared powers, the
generator's zero row never multiplied); a symmetric pulse's map built from the middle out, one
exponential for each mirror pair of segments (`_symmetricpulse`; the stock pulses exactly
symmetric). `mamtsegments(m; B0, tol)` (mamt.jl): QMTMAMT's MT
pulse on the fewest segments within `tol` of the pulse as given (the samples averaged,
`_resegmented`; the model rebuilt, `_withmtpulse`), for fitting. A generator that is not finite
(an MT pulse on resonance) gives NaN, not an error.


## Hand-written numerical tools

EQUIP uses established numerical libraries wherever possible, and its own code only where a package
was measured and ours is meaningfully faster or does what the package cannot (dual numbers,
allocations, accuracy; the owner, 2026-12-03; CLAUDE.md, Style). The general tools are in src/numerics/, each file saying which package and
why (the quadrature nodes, made once and not inside a signal, a package's: FastGaussQuadrature's
Gauss–Legendre and Gauss–Chebyshev rules); the matrix exponentials, MT's alone, beside the equations they solve
(magnetizationtransfer/blochmcconnell.jl, since 2026-12-03); the algorithms stay with their pipelines. Each was compared on 2026-12-01 (docs/design.md,
the "tried and not adopted" table):

| Tool | Where | Package measured | Why ours | Benchmark |
|---|---|---|---|---|
| `_plain` | numerics/duals.jl | ForwardDiff's `value` | peels every layer of nested duals, not one | none needed |
| `inner` | numerics/inner.jl | LinearAlgebra's `⋅` (StaticArrays' method) | 3× faster on duals of many partials (`⋅` calls a scalar `dot` per term and reorders with `@simd`) | bench/dot/dot.jl, bench/dot/inline.jl |
| `_QuinticTable` | numerics/tables.jl | DataInterpolations (QuinticHermiteSpline, the same method), Interpolations (cubic spline) | 2.5-4.6× faster with a fit's dual numbers than DataInterpolations' (as accurate); Interpolations' misses the second derivatives crlb uses (6.9e-4, 0.78) | bench/tables_interpolations.jl |
| `_chebeval` | numerics/tables.jl | FastChebInterp | 8.7× faster in a fit (fixed variables kept plain); no FFTW (GPL) | bench/tables_fastchebinterp.jl |
| `_i01e` | numerics/bessel.jl | SpecialFunctions' `besselix` (AMOS); tables.jl's own Chebyshev sum | Rician-mean fits 17-28× faster than through `besselix`, exact derivatives on dual numbers; its two series in one loop, against tables.jl's `_clenshaw`: Rician fits 13-18% and BinghamNODDI's 31-35% faster | design.md, tier 2, "Step 1, measured"; decisions.md, 2026-12-11 |
| `_exp2x2` | magnetizationtransfer/blochmcconnell.jl | StaticArrays' 2×2 `exp` | accurate near equal eigenvalues (StaticArrays': 3e-3 in Float32 where a fit can go) | bench/magnetizationtransfer/exp2x2_staticarrays.jl |
| `_expaffine`, `_Affine` | magnetizationtransfer/blochmcconnell.jl | StaticArrays' 5×5 `exp`, ExponentialUtilities | 1.7-2× faster with duals; no allocations | bench/magnetizationtransfer/mamt_expu.jl |
| the Levenberg–Marquardt solver | fit/levmar.jl | LsqFit, NonlinearSolve, FastLevenbergMarquardt | EQUIP's core (small fits, allocation-free, both precisions) | bench/solvers.jl |
| `design`'s global step (jDE with local mating and random bound repair) | design/search.jl | 24 configurations (BlackBoxOptim, Metaheuristics, NLopt, Optim, TikTak, QuadDIRECT) on 6 problems, 6 held out | its bound handling (a value past a bound placed on it): the most reliable on 11 of 12 problems (bench/design/walk.jl, heldrun.jl); not the 8-point SIR's interior optimum, which BlackBoxOptim's own code reaches more often (sir8.jl). Its polish is Optim's Nelder–Mead (2026-12-01: measured as good as EQUIP's own, which it replaced). After the polish, the rearrangement step (every single-point copy given a short polish, the 5 best polished fully, the best kept if better, repeated); the copy move it replaced (a trial's point made a replicate, copystrategies.jl) removed 2026-12-02. A value past a bound put back at random inside, not on the bound (BlackBoxOptim's repair, the cause of its edge on the 8-point SIR: why8.jl), with 1000 generations: every one of the twelve problems' best in 45-50 runs of 50 (ablation2.jl; the 8-point SIR 0 → 45). Its internals, each default the measured one, in one named tuple, `_TUNING` (search.jl), changed by name with `design(...; tuning = (...))`; 8 starts by default, not per thread, each a task (the step's polishes as tasks too, tried and removed 2026-12-03: design.md) | bench/design/suite.jl, mating.jl, walk.jl, heldrun.jl, sir8.jl, polish8.jl, copymove.jl, copystrategies.jl, sir8_families.jl, rearrange.jl, ablation.jl, bbostep.jl, bbo_knobs.jl, why8.jl, repair12.jl, ablation2.jl |

## Built-in models

| area | models | file (src/models/) | where |
|---|---|---|---|
| T1 | `T1IR`, `R1IR`, `T1IRTD`, `R1IRTD` | relaxometry/t1_ir.jl | main |
| | `T1SR`, `R1SR`; `T1MFA`, `R1MFA` | relaxometry/t1_sr.jl, t1_mfa.jl | main |
| T2 | `T2Decay`, `R2Decay`, `T2DecayOffset`, `R2DecayOffset` | relaxometry/t2_decay.jl | main |
| | `T2BiexpDecay`, `R2BiexpDecay` | relaxometry/t2_biexp_decay.jl | main |
| diffusion | `ADCDecay`, `ADCKurtosis` | diffusion/adc_decay.jl, adc_kurtosis.jl | main |
| | `DTI`; `DKI` (MK, AK, RK, MKT derived as DIPY's) | diffusion/dti.jl, dki.jl | main |
| | `SMT`, `SMTFreeWater`, `SMTT2` (spherical means) | diffusion/smt.jl | main |
| | `StickZeppelin`, `StickZeppelinBall`, `BallStick` | diffusion/multicompartment.jl | main |
| | `WatsonNODDI`, `BinghamNODDI` (each with `extraneurite = tensoraverage` or `zeppelin`) | diffusion/noddi.jl | main |
| | `IVIM` | diffusion/ivim.jl | main |
| qMT | `QMTSIR`, `QMTSIREqualR1` (selective inversion recovery) | magnetizationtransfer/sir.jl | main |
| | `QMTCW` (CW saturation; holds the family's parameters and R1f tie) | magnetizationtransfer/cw.jl | main |
| | `QMTYarnykh` (interleaved pulsed MT, Yarnykh: the MT pulse a rectangle of the same energy) | magnetizationtransfer/yarnykh.jl | main |
| | `QMTRamani` (interleaved pulsed MT, Ramani: CW at the MT pulses' mean power; for now also a train of MT pulses, its TR the pulses' period) | magnetizationtransfer/ramani.jl | main |
| | `QMTSledPike` (interleaved pulsed MT, Sled & Pike: the free pool's instantaneous saturation Sf, from per-image tables for a shaped pulse; the macromolecular pool's rectangular pulse) | magnetizationtransfer/sledpike.jl | main |
| | `QMTMAMT` (interleaved pulsed MT, MAMT: the two-pool Bloch–McConnell equations through the MT pulse; the excitation played by default, or instant with `excitation = nothing`; the RF `rf = :piecewise`, the pulses' segments, or `:continuous`, an ODE solver; its operators in magnetizationtransfer/blochmcconnell.jl, the excitation's spectrum and Graham's rate in magnetizationtransfer/rf.jl); `mamtsegments` | magnetizationtransfer/mamt.jl | main |
| noise | `RicianMean(m)` (any model's Rician mean) | rician.jl | main |

Time and rate forms are separate types. The relaxometry models are written with `@mrimodel`, the
equation once, in the rate form, and the time form calling it (`T2Decay(TE; S0, T2) =
R2Decay(TE; S0, R2 = 1 / T2)`: a body may call another `@mrimodel` model, below), and so are
the diffusion models without directions (ADCDecay, ADCKurtosis, IVIM, its segmented start and
`relabel` hooks after it, and the SMT models) and the multi-compartment ones (StickZeppelin,
StickZeppelinBall, BallStick: the fiber's direction, and D⊥, `@hoist` lines, computed once per
voxel before the loop, by `_hoisted`; their `derived`, `datastart` and `relabel` hooks after
them), and NODDI's two (WatsonNODDI, BinghamNODDI: the distribution an `@hoist` line; the
extra-neurite average an option that is a function, `extraneurite = tensoraverage` or `zeppelin`,
called with the same arguments, a type parameter of the model as any option but true/false);
DTI and DKI are written by hand, as a pair (DKI's signal is DTI's plus the kurtosis term, both on
the tensor weights, `_tensorweights` against `_tensorvector`); the macro's constructor repeats
an acquisition field given as one number (one TR,
one TD) once per observation (`_fillacq`, interface.jl, which the inner constructors of QMTSIR,
QMTSIREqualR1 and QMTCW call too), and `newmodel` writes the same constructor out; the others by
hand (builtin.jl's header gives both ways). The four pulsed-MT models are interleaved (an MT pulse
before every excitation; a train of MT pulses before the readout is the other sequence, its models
to come: docs/status.md), a file per approximation of the MT pulse; what they share is in
magnetizationtransfer/pulsedmt.jl: one acquisition constructor (`_interleavedacquisition`), the
pulses' checks (`_playedpulses`) and the rule TR ≥ tm + ts (`_interleavedviolation`). They take
Henkelman's parameters by delegation (`parameters(::Type{<:QMTYarnykh}) = parameters(QMTCW)`). MTR
and MTsat are calculations, not models: `mtr(S, Sref)`, `mtr(y; reference)` and MTR's B1 corrections
`b1correctedmtr` (Yarnykh's analytical, Ropele's regression) in magnetizationtransfer/mtr.jl (the
fuller MTR archived in `experiments`); `mtsat` (Helms' closed forms at the nominal flip angles),
`b1correctedmtsat` (Helms' residual B1 correction by C) and `mtsatcalibration` (C for a protocol
from the pulsed-MT models) in magnetizationtransfer/mtsat.jl. Both files alike: each calculation's
equations in its method for numbers, which the method for arrays broadcasts. Tissue presets
(`TISSUES`, e.g. `SIR_WM_I`, `DKI_WM`) and protocols (`SIR_5POINT`, `SMT_PROTOCOLS`) are in
src/sim/tissues.jl and the model files. The command line (`equip fit`) covers the relaxometry,
diffusion (not SMT) and SIR models, not the CW or pulsed-MT ones, nor MTR or MTsat
(cli/src/models.jl); an option that is a function is given by name, from those the command line
offers for it (`--extraneurite zeppelin`; `_FUNCTIONS`), and written by name in the results'
sidecar (`_jsonvalue`, src/io/maps.jl).

## Outside src/

- **MRImages/**: a package of its own, kept in this repository for now: images in and out of
  NIfTI files with BIDS sidecars, `.bval`/`.bvec`, MATLAB through an extension (loaded with MAT).
  EQUIP reads data through it (src/io/). DICOM is converted with dcm2niix, not read.
- **ext/EQUIPMATExt.jl**: only a precompile workload for .mat files (StaticArrays invalidates
  MRImages' own; design.md, "MRImages").
- **ext/EQUIPOrdinaryDiffEqTsit5Ext.jl**: the ODE solve, `_odesolve` by Tsit5, for QMTMAMT's
  `rf = :continuous` (the physics in magnetizationtransfer/blochmcconnell.jl); loaded with
  `using OrdinaryDiffEqTsit5`, so EQUIP does not depend on SciML.
- **cli/**: the `equip` command (package EQUIPCLI, cli/bin/equip): `fit`, `crlb`, `montecarlo`,
  `design`, `info`; MAT loaded only when a command names a .mat file.
- **matlab/**: MATLAB functions over the command line for users without Julia (`equip_fit`,
  `equip_setup`, `equip`; matlab/README.md); tested in GNU Octave, not in MATLAB.
- **test/**: setup.jl (packages, test models, `CASES`: every built-in model with true values for
  every parameter, `@test_noalloc`, the independent references: SIR's matrix form, pulsed-MT SPGR
  played TR by TR, MAMT by RK4, Gauss–Legendre nodes) and the groups unit/, integration/,
  validation/ (runtests.jl's `GROUPS`; CLAUDE.md has the commands and the rules).
- **bench/**: speed.jl (the main paths), solvers.jl (against other packages, its own
  environment), and studies by area (bench/magnetizationtransfer/, bench/noddi/, bench/simd/, ...), each with its
  measurements in its header and in design.md. **examples/**: one script per part, runnable.

## Rules the code keeps

These are checked by the tests; a change that breaks one is a regression.

- **Allocation-free where it matters**: `fit!` (one voxel), `signal!`, crlb's kernel and pieces
  (`crlb!`, derivatives.jl), `ProtocolDesign`'s objective on parameters (not with a derived
  quantity weighted: its draws allocate). Checked by `@test_noalloc`.
- **Type-stable**: `@inferred fit!(c, y)` for every model in `CASES`.
- **Both precisions**: every model in `CASES` fitted noise-free in Float64 and Float32.
- **Thread-safe**: a `FitCache` per task; models and settings immutable; no global state but the
  read-only tables.
- **Values by name**: parameters, truths, uncertain inputs and bounds are named tuples
  (`(B1 = 0.05,)`), checked in one place (`_byname`).
- **Units, fractions, readability**: the conventions in CLAUDE.md, Style (seconds and 1/s inside,
  fractions 0 to 1, each model's equations in its own `signal!`).

## Numerical accuracy

What is required, and what has been measured. A number the implementation produced is a
regression value, not a check (CLAUDE.md, Tests).

**Standards the tests hold**

| what | standard |
|---|---|
| noise-free recovery from default starts (`CASES`) | Float64 within 1e-6 relative, Float32 within 1e-3 |
| a signal against its independent reference | the reference's own accuracy (below), typically 1e-10 to 1e-14 |
| dual-number derivatives against central differences | 1e-6 relative (steps of 1e-6 of the value; 1e-4 for signals made by large matrix exponentials, whose rounding is about 1e-13) |
| crlb against montecarlo | within Monte Carlo standard errors (z-scores; test/validation/agreement.jl) |
| a refactoring | results bit for bit, or to rounding with the size stated (signals ~1e-15, fits ~1e-13), every model's starts and fits, both precisions |

**Measured accuracy of the approximations and references** (details in design.md)

| piece | accuracy | against |
|---|---|---|
| super-Lorentzian G, table (rf.jl) | 1e-12 (first derivative 1e-10, second 1e-8) | QuadGK in BigFloat |
| Watson stick's kₗ, table (NODDI) | Jacobians 4e-13, Hessians 1.4e-8 of the series | the 8-shell series it replaced |
| QMTSIR closed form (Li et al. 2010) | 1e-14 (random values 1e-10) | the matrix form (Dortch 2018, Eq. 1), RK4 3e-13 |
| QMTYarnykh | 7e-15; 1e-12 | the lab's MATLAB; the sequence played TR by TR |
| QMTCW (closed form) | 1e-12 | the two-pool linear system |
| QMTMAMT (5×5 exponentials) | 3.8e-13 (a block), 7.3e-14 (64 segments); CW limit 2e-13 | SciML's Vern9 at 1e-13 (bench/magnetizationtransfer/mamt_ode.jl); Henkelman's form |
| a smooth MT pulse in K segments | O(τ²); spikes where an offset is near a multiple of 1/τ; under 1e-6 with 1/τ ≥ 2× the largest offset | the continuous pulse by Vern9 |
| the stock pulses' defaults (MT pulse 25 µs, excitation 20 µs) | QMTMAMT 1.1e-5 (the excitation's sampling; 10 µs: 2.2e-6), QMTSledPike 1.0e-5 | every 5-µs sample played (2026-11-29) |
| StaticArrays' 5×5 `exp` at large \|Hτ\| | 5e-15 (1 kHz) to 2.5e-13 (100 kHz) | BigFloat |
| `_expaffine`, a segment's exponential on (4×4, vector) | 2.6e-18 to 4.7e-15 at every Padé degree and with squarings; derivatives 1.4e-16 | StaticArrays' 5×5 `exp` (2026-11-30) |
| QMTMAMT's mirrored product (a symmetric pulse) | 1e-13 | the plain product in order |
| the Bessel functions' Chebyshev series (`_i01e`, src/numerics/bessel.jl) | 3e-14 | `besselix` (AMOS) |
| their derivatives on dual numbers | at and near 0, 1.4e-14; first 4e-13 to x = 50, then about 1e-15·x (3e-10 at 2.5e5); second 4e-12 to x = 50, then about 1e-15·x² (1e-4 at 2.5e5); the Rician mean's own, 1.2e-10 at most | 512-bit power and asymptotic series (2026-12-12) |
| `inner` against LinearAlgebra's `⋅` | the last bits | (the order of the sum) |

**Known model approximations** (physics, not numerics): Yarnykh's pulsed MT is above MAMT near
resonance (white matter, 12-ms block: +20% and +79% at 1 kHz for 4 and 8 µT, +9% and +5% at
2 kHz, under 0.1% from 50 kHz); Ramani's CWPE biases PSR −29% at 10°; the excitation's saturation
of the bound pool, by model: neglected in `QMTYarnykh` (the excitation on the free pool alone) and
`QMTRamani` (the excitations neglected); included in `QMTMAMT` (played, at Graham's spectral rate;
instant with `instant = true`) and `QMTSledPike` (instant, by its integrated rate), unless
`excitation = nothing` (the free pool alone, as Yarnykh's): compare with a paper under the same
excitation; ideal spoiling.

## Performance

Measured in cloud containers, which vary 10–25% run to run: compare rows within one run, not
across sessions. No baseline file is stored yet (roadmap item 21); `bench/speed.jl` prints the
main paths' times (about 1–2 minutes), bench/magnetizationtransfer/speed.jl the qMT models'.

| what | time | source |
|---|---|---|
| one voxel: QMTSIR 4-point | 0.41 µs a voxel on 4 threads | design.md, "Batching" |
| one voxel: T1IR, T1MFA | 1.7, 0.7 µs (1 thread) | Performance notes |
| 368k voxels, T2Decay 32 echoes / SIR 5-point | 0.16–0.19 s / 0.24 s on 4 threads | Performance notes |
| whole brain, 294,912 voxels, 4 threads: DTI, DKI | 1.4 s, 10.0 s | bench/magnetizationtransfer/brain.jl (2026-11-26) |
| … StickZeppelinBall, WatsonNODDI, WatsonNODDI with `zeppelin` | 3.2 s, 15.4 s, 30.6 s | same |
| … BinghamNODDI, BinghamNODDI with `zeppelin` | 95 s, 177 s | same; bench/noddi/four_brain.jl |
| … QMTSIR, QMTSIREqualR1 | 0.18 s, 0.13 s | bench/magnetizationtransfer/speed.jl (2026-11-27) |
| … QMTYarnykh, QMTRamani, QMTCW (13 images) | 2.2 s, 0.9 s, 0.85 s | same |
| the lab's pulsed-MT protocol, 262,104 voxels, 4 threads (11 images, 25-ms Gaussian) | QMTYarnykh 4.0 s, QMTRamani 1.5 s, QMTSledPike 24 s (2026-11-29); QMTMAMT 86 min from its default start (pulse at 25 µs), 5.9 min with the guide's recipe (QMTSledPike's maps as the start, ftol 1e-5, the pulse at 200 µs; 2026-11-30) | bench/magnetizationtransfer/brain_pulsed.jl; mamt_step.jl |
| QMTMAMT, one signal (7 images) | the excitation instant: 6.2 µs a block, 231 µs 64 segments; a fit's Jacobian 121 µs and 1.8 ms (against Tsit5: 37–870× faster). Played (the default): 0.20 ms a 4-image signal, 1.1 ms a Jacobian (bench/magnetizationtransfer/mamt_excitation.jl) | bench/magnetizationtransfer/mamt_ode.jl (2026-11-28); against Yarnykh's: status.md, next step 2 |
| against other solvers (4-point SIR, 4 threads, µs a voxel) | EQUIP 0.94, NonlinearSolve TrustRegion 3.5, LsqFit 18, NonlinearSolve LM 155 | bench/solvers.jl |
| solver size | P = 7: 2.4 µs, P = 22: 64 µs, P = 28: 74 µs a fit | Performance notes |
| precompiling EQUIP / `using EQUIP` / first calls after | about 150 s on 4 cores / 1.45 s / under 0.3 s (a clean install, 130 s, then 20 s for the pulsed-MT models, 2026-12-18) | src/precompile.jl; docs/decisions.md (2026-12-18) |

Where the time goes, and what did not help, is in design.md's Performance notes and its index
("Tried and not adopted").
