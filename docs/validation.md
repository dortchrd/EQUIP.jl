# Validation: how far each model has been checked

Every model climbs four stages, in order. A stage is passed when its checks, set in advance (below),
hold; the table says where each model stands and what the evidence is. This page is the record; the
README shows a summary, and a pinned GitHub issue,
[dortchrd/EQUIP.jl#1](https://github.com/dortchrd/EQUIP.jl/issues/1), gets a comment when a
model moves up a stage (its table kept as the README's). Started
2026-11-28 (the owner: "a staged validation of each model on real data with a status update on
GitHub to let users know").

## The stages

| stage | data | what is checked |
|---|---|---|
| **1. Verified** | none | the signal against independent references: the paper's equations written out, limits with known answers, another implementation's signal (the lab's or a reference toolbox's forward model, where it can be run); the derivatives against central differences; both precisions (Float64, Float32) |
| **2. Benchmarked** | simulated, the truth known | the fits recover the truth with the bias and SD crlb predicts (Monte Carlo within its standard errors); the same simulated data through reference software, the estimates compared, with the settings matched and with each tool's defaults (both reported: matched, a difference points to a bug; defaults, to what a user moving between tools sees); convergence; speed to a given accuracy. For the qMT models, the signal also against general solvers of the same physics: SciML's ODE solvers (OrdinaryDiffEq.jl) and MRIgeneralizedBloch.jl (the bound pool's generalized Bloch model) |
| **3. Internal** | the lab's own data | fits converge in tissue; residuals consistent with the noise; maps without artifacts; region-of-interest (ROI) means within published ranges; agreement with the reference software on the same data |
| **4. External** | shared or public data (HCP for diffusion; the lab's shared SIR data) | as stage 3, from scripts in this repository that anyone can run on the same data; ROI values against the literature; scan–rescan repeatability where retest data exist (HCP has them) |

Why the benchmark comes before the real data: on simulated data the truth is known, so when EQUIP
and a reference tool disagree, the truth says which is right; on real data they can only be seen to
differ. Real data then checks what simulation leaves out (artifacts, B1 and B0, motion, the noise
floor).

**Families, not types.** Models that share their code are validated together: the rate forms with
the time forms (`R2Decay` with `T2Decay`: each its own equation, the tests check that they
agree), the NODDI variants with `WatsonNODDI`.
One representative per family gets the full check, the others a lighter one that their shared
code allows.

**Pass criteria** (a draft, fixed per family before its stage 2, 3 or 4 is run, and recorded with
the results): stage 2, bias and SD within the Monte Carlo standard errors of crlb's, and the
estimates' difference from a reference tool's, settings matched, well inside the noise's SD
(median under 0.1 SD); stages 3 and 4, at least 99% of tissue voxels converged, Bland–Altman limits
against the reference tool small next to the spread between subjects, ROI means inside the
published ranges.

## Where each model stands

✓ passed · ◐ partly (what is missing is said) · – not yet. Stages 1 and 2 from the test suite as
of 2026-11-28 (`test/`, by file); a first pass, each row with its evidence. Stage 2's comparisons
with reference software are not yet run for any model, so no model has passed stage 2 in full.

| family | models | 1 | 2 | evidence and what is missing | 3 | 4 |
|---|---|:-:|:-:|---|:-:|:-:|
| T2 decay | `T2Decay`, `R2Decay`, `T2DecayOffset`, `R2DecayOffset` | ✓ | ◐ | exp(−TE·R2) written out (through `ADCDecay`, the same code); time and rate forms agree; the offset form against an `@mrimodel` copy. Monte Carlo against crlb at SNR 50 (validation, agreement); the Rician fits (validation). To do: against qMRLab's `mono_t2` | – | – |
| T2 bi-exponential | `T2BiexpDecay`, `R2BiexpDecay` | ◐ | ◐ | its one-component limit is `T2Decay`; no written-out two-component check. crlb and Monte Carlo (integration, montecarlo_sweeps) | – | – |
| T1 inversion recovery | `T1IR`, `R1IR`, `T1IRTD`, `R1IRTD` | ✓ | ◐ | `T1IRTD` against Li et al. 2010 Eq. 1 written out and its limits, `T1IR` its long-TD limit; time and rate forms agree. crlb, the Rician fits, the second-order bias (validation). To do: qMRLab's `inversion_recovery` | – | – |
| T1 saturation recovery | `T1SR`, `R1SR` | ◐ | ◐ | time and rate forms agree; no written-out check. Noise-free recovery only | – | – |
| T1 variable flip angle | `T1MFA`, `R1MFA` | ✓ | ◐ | an `@mrimodel` copy of the equation, fits identical; a B1 map. crlb, the second-order bias (validation). To do: qMRLab's `vfa_t1` | – | – |
| ADC, kurtosis | `ADCDecay`, `ADCKurtosis` | ✓ | ◐ | exp(−b·ADC) written out; the kurtosis form's K = 0 limit. The Rician fits (`ADCDecay`) | – | – |
| Diffusion tensor | `DTI`, `DKI` | ✓ | ◐ | the tensor's signal written out; DKI's MK, AK, RK as DIPY defines them; the log-linear start. crlb against simulated fits, the Rician fits, the second-order bias (validation). To do: DIPY on simulated data | – | – |
| Spherical mean | `SMT`, `SMTFreeWater`, `SMTT2` | ✓ | ◐ | the compartments' spherical means against Gauss–Legendre quadrature and Kaden's closed forms; Devan et al. 2020's protocols. crlb against simulated fits. To do: Kaden's SMT tool | – | – |
| Multi-compartment | `StickZeppelin`, `StickZeppelinBall`, `BallStick` | ✓ | ◐ | the compartments against quadrature and closed forms; an `@mrimodel` copy. Simulated fits against crlb | – | – |
| NODDI | `WatsonNODDI`, `BinghamNODDI` (each `extraneurite = tensoraverage` or `zeppelin`) | ✓ | ◐ | the Watson series against quadrature; the powder limit (ODI = 1); Bingham at β = 0 equal to Watson's; Tariq et al. 2016's indices against their Table 1. Simulated fits against crlb. To do: AMICO and the NODDI toolbox | – | – |
| IVIM | `IVIM` | ◐ | ◐ | the segmented start; noise-free recovery. To do: a written-out check; DIPY's IVIM | – | – |
| SIR qMT | `QMTSIR`, `QMTSIREqualR1` | ✓ | ◐ | the matrix form (Dortch et al. 2018, Eq. 1), an RK4 of Li's Eq. 2; the one-line form against the matrix form. Dortch 2018's Fig. 1 and Table 2 (Monte Carlo against crlb; the design). To do: the lab's MATLAB and qMRLab's `qmt_sirfse` on simulated data | – | – |
| CW qMT | `QMTCW` | ✓ | ◐ | Henkelman's closed form against the two-pool linear system; the free pool alone against Bloch's CW steady state. Noise-free recovery | – | – |
| Pulsed qMT (SPGR) | `QMTYarnykh`, `QMTRamani` | ✓ | ◐ | Yarnykh's against the lab's MATLAB (7e-15) and the sequence played TR by TR; Ramani's against Henkelman's at the CW power equivalent. Bias studies in bench/magnetizationtransfer/ (Ramani's against Yarnykh's; B1, B0 and R1 errors). To do: qMRLab's `qmt_spgr`; against MAMT, the ODE solvers and the generalized Bloch model | – | – |
| Pulsed qMT, exact | `QMTMAMT` | ✓ | ◐ | an RK4 of Portnoy & Stanisz's Eqs. 1a–1d (3.6e-10; a shaped pulse with a negative lobe, 3.2e-10); the CW limit (Henkelman's, 2e-13); Yarnykh's far from resonance (second order in ω1/Δω). Against SciML's Vern9 (bench/magnetizationtransfer/mamt_ode.jl, 2026-11-28): 3.8e-13 and 7.3e-14, a smooth pulse's segments needed, 37–870× faster than Tsit5. The excitation played (`excitation`, the default) and two RF solvers (`solver`: segments, or SciML's ODE solvers): each against RK4 played the same way (2.2e-10), against each other (1.7e-11 a block excitation; 9.9e-8 the default sinc, held samples against interpolated; their pulse maps 2e-9), Graham's rate's CW and Parseval limits, the Ernst equation as the excitation shortens; speed, the segments' length and the excitation's effect on fits (bench/magnetizationtransfer/mamt_excitation.jl: PSR −2.5% when the excitation is taken as instant). To do: MRIgeneralizedBloch.jl (where the bound pool's rate approximation holds); fits on simulated data against crlb | – | – |
| Pulsed qMT, Sled & Pike | `QMTSledPike` | ✓ | ◐ | one pool with T2f → ∞ against a steady state written by hand, Sf from `inversionefficiency` (1.6e-9); the FWHM of ω1² against the Gaussian's analytic one; against QMTMAMT (−0.75% at 1 kHz, under 0.05% from 5 kHz, block); Sf's tables against Sf from the samples (2e-5 at 1 kHz); the Jacobian. PSR's bias against QMTMAMT played, block and Gaussian (bench/magnetizationtransfer/pulsed_fits.jl). To do: against the lab's MATLAB or qMRLab's `qmt_spgr` (SledPikeRP) on simulated data | – | – |
| Rician noise | `RicianMean` (any model's) | ✓ | ✓ | the Bessel functions against `besselix` (3e-14); the Rician fits per model, in tissue and in CSF (validation) | – | – |

## Data and reference software, per family (to confirm)

- Diffusion: the Human Connectome Project (HCP) for stage 4 (its data-use terms: the data are not
  redistributed; the scripts and the results are shared). DIPY (DTI, DKI, IVIM), AMICO and the NODDI
  toolbox (NODDI), Kaden's SMT tool (SMT).
- SIR qMT: the lab's data (stage 3), a shareable set (stage 4; where it is hosted: to decide); the
  lab's MATLAB and qMRLab's `qmt_sirfse`.
- Pulsed and CW qMT: qMRLab's `qmt_spgr` with its example data; SciML's ODE solvers and
  MRIgeneralizedBloch.jl for the physics; the lab's MT data (to find).
- T1 and T2: qMRLab (`inversion_recovery`, `vfa_t1`, `mono_t2`); the lab's data (to find).

The scripts go in bench/ (its own environment, so the reference packages are not EQUIP's
dependencies), one per family, taking the data's paths; their results, with the data, the
software's versions and EQUIP's commit, go in this page.

## Stage 2 against reference software: the runs

### DTI and DKI against DIPY: the plan and pass criteria (fixed 2026-12-20, before the run)

The owner: "main validation is that we match DIPY ... our fit should be faster and match their
results ... so maybe do gaussian as main to check they are the same and rician to show maybe where
ours is better". The same least-squares objective on the same values should give the same answer
whatever the noise; where it can part is at low SNR (EQUIP's bounds, local minima, the stopping
rules), and that is reported where it happens.

**The data.**

- DIPY 1.12.1 (NumPy 2.5.5, SciPy 1.18.1), the version whose values stage 1 checks against; EQUIP at
  the commit the results name.
- Protocols: DTI, 6 images at b = 0 and 30 directions at b = 1000 s/mm²; DKI, 6 at b = 0 and 30
  directions at each of b = 1000 and 2000 (`uniformdirections(30)` on each shell).
- Tissues, each at three random orientations: white matter with one fibre; two fibres crossing at
  90° (60/40); grey matter, nearly isotropic. DTI's tensors are given directly; DKI's D and W are
  those of two Gaussian compartments (intra- and extra-axonal in white matter, a slow and a fast one
  in grey), W from the compartments' variance. CSF (isotropic, 3.0e-3 mm²/s, W = 0), one
  orientation, is reported apart. The data come from each model's own signal: the fitting is tested,
  not how well the model describes tissue.
- Noise at b = 0 SNR 20, 50 and 100 (S0 = 1000, σ = S0/SNR), 2,000 draws per case: Gaussian, and
  Rician (the magnitude of complex Gaussian noise), the same values given to both tools.
- DIPY raises every value below 1e-4 (its `MIN_POSITIVE_SIGNAL`) to 1e-4 before it fits; EQUIP fits
  the values given. EQUIP is therefore fitted twice: to the values DIPY fits (the comparison with
  DIPY: the same numbers) and to the raw values (the comparison with crlb, whose noise is Gaussian).

**The fits.**

- Matched: EQUIP's default (least squares from its two-pass WLS start, D's diagonal held in [0,
  4e-3] mm²/s) against DIPY's `NLLS` (least squares from its OLS start, unbounded; `fail_is_nan =
  True`, so that a failure shows).
- The start: EQUIP's (`solver = LM(maxiter = 0)`) against DIPY's `WLS`, both OLS then WLS weighted
  by the predicted signal².
- Each tool's default: DIPY's `WLS` against EQUIP's least squares, what a user moving between them
  sees. Reported.
- On the Rician data, EQUIP's `likelihood = :rician` (σ known), methods `:ml` and `:mean`. Reported.
- Compared: S0, D's six elements, V's fifteen (DKI; DIPY's W times its MD²), MD, FA, AD and RD, and
  DKI's MK, AK, RK and MKT (DIPY's defaults, which EQUIP's are: stage 1).

**Pass criteria**: Gaussian noise, the tissue cases (CSF reported apart).

1. EQUIP against DIPY's `NLLS`, on the same values: in each case and for each quantity, the median
   |EQUIP − DIPY| below 0.1 of the Monte Carlo SD (EQUIP's, over the case's 2,000 fits). Reported
   with it: the 99th percentile, and for the voxels more than 0.1 SD apart, which fit has the lower
   SSE and whether EQUIP's ended on a bound.
2. EQUIP's start against DIPY's `WLS`, on the same values: in every voxel where EQUIP's start is not
   on a bound, D's elements within 1e-8·MD of each other and V's within 1e-8·MD².
3. Convergence: at least 99% of each case's voxels converged in EQUIP (status ConvergedX, F or G);
   DIPY's results finite.
4. crlb, on the raw values: in each case and for each quantity, the Monte Carlo bias (from the
   truth) and SD against crlb's (`secondorder = true`), as z-scores in Monte Carlo standard errors
   (SD/√n for the bias, SD/√(2(n − 1)) for the SD). Within 3, allowing for chance (0.27% of the
   comparisons beyond 3 when all agree): none beyond 4, and at most 1% beyond 3. A miss that shrinks
   as the SNR rises and is gone at SNR 100 is recorded as the limit of crlb's range, not a failure;
   one at SNR 100 fails.
5. Speed, reported: per voxel on one thread (EQUIP's `fit!` voxel by voxel; DIPY with its linear
   algebra on one thread), and EQUIP's dataset fit on every thread.

**Reported, Rician noise**: EQUIP against DIPY's `NLLS` again (criterion 1, expected to hold: the
same objective on the same values); the bias and SD, from the truth, of the least-squares fits, of
`:ml` and of `:mean`, for each quantity and SNR, beside crlb's predictions (`noise = :rician` for
least squares, `likelihood = :rician` for the Rician fits).

The scripts: bench/validation/dti_dki/ (its README says how to run them): simulate.jl, fit_dipy.py
(with its requirements.txt), compare.jl. The results: below, once run.
