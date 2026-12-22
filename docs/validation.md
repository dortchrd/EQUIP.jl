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
with reference software: DTI and DKI against DIPY, run 2026-12-20 and again 2026-12-22 (below), its verdict the owner's;
the other models not yet, so no model has passed stage 2 in full.

| family | models | 1 | 2 | evidence and what is missing | 3 | 4 |
|---|---|:-:|:-:|---|:-:|:-:|
| T2 decay | `T2Decay`, `R2Decay`, `T2DecayOffset`, `R2DecayOffset` | ✓ | ◐ | exp(−TE·R2) written out (through `ADCDecay`, the same code); time and rate forms agree; the offset form against an `@mrimodel` copy. Monte Carlo against crlb at SNR 50 (validation, agreement); the Rician fits (validation). To do: against qMRLab's `mono_t2` | – | – |
| T2 bi-exponential | `T2BiexpDecay`, `R2BiexpDecay` | ◐ | ◐ | its one-component limit is `T2Decay`; no written-out two-component check. crlb and Monte Carlo (integration, montecarlo_sweeps) | – | – |
| T1 inversion recovery | `T1IR`, `R1IR`, `T1IRTD`, `R1IRTD` | ✓ | ◐ | `T1IRTD` against Li et al. 2010 Eq. 1 written out and its limits, `T1IR` its long-TD limit; time and rate forms agree. crlb, the Rician fits, the second-order bias (validation). To do: qMRLab's `inversion_recovery` | – | – |
| T1 saturation recovery | `T1SR`, `R1SR` | ◐ | ◐ | time and rate forms agree; no written-out check. Noise-free recovery only | – | – |
| T1 variable flip angle | `T1MFA`, `R1MFA` | ✓ | ◐ | an `@mrimodel` copy of the equation, fits identical; a B1 map. crlb, the second-order bias (validation). To do: qMRLab's `vfa_t1` | – | – |
| ADC, kurtosis | `ADCDecay`, `ADCKurtosis` | ✓ | ◐ | exp(−b·ADC) written out; the kurtosis form's K = 0 limit. The Rician fits (`ADCDecay`) | – | – |
| Diffusion tensor | `DTI`, `DKI` | ✓ | ◐ | the tensor's signal written out; DKI's MK, AK, RK as DIPY defines them; the log-linear start. crlb against simulated fits, the Rician fits, the second-order bias (validation). DIPY 1.12.1 on simulated data (below; second run 2026-12-22, criteria 2 and 4 amended): the fits match DIPY's NLLS and converge, the start is DIPY's WLS where its first pass is not clamped, crlb holds for the parameters and, by draws, the derived quantities; two counts one over the 1% allowance, the verdict the owner's | – | – |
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

**Amended 2026-12-22, after the first run and before the second** (the owner, approving the
proposal: "Merge and rerun validation"). Two criteria are changed for what the first run showed; the
first run's results stay recorded as they were judged under the criteria as first written (below).

- Criterion 2: in every voxel where EQUIP's start is not on a bound and its first pass (OLS) was not
  clamped to D's bounds, D's elements within 1e-8·MD of DIPY's `WLS` and V's within 1e-8·MD². Where
  the first pass was clamped, EQUIP's start against the WLS weighted by the clamped OLS, what EQUIP
  computes (reported). Why: EQUIP clamps each pass before the next and DIPY does not, a step the
  criterion as first written did not allow for (the first run, criterion 2).
- Criterion 4, for the derived quantities only: crlb's bias and SD from `crlb(...; secondorder =
  true, draws = 2000)` in place of the delta method, the z-scores in the fits' and the draws'
  standard errors combined (2000 each: the draws' own sampling error is as large as the fits'). The
  parameters' comparison and the rule (none beyond 4, at most 1% beyond 3, a miss that shrinks with
  the SNR and is gone at 100 the limit of crlb's range) unchanged; the delta method's numbers
  reported beside them. Why: the first run found the parameters distributed as crlb says and the
  delta method's first-order SD short for AK and RK (22% at SNR 100); draws are how EQUIP now
  predicts a derived quantity's error, and how a protocol design scores it (decisions.md, 2026-12-20
  and 2026-12-21).
- In the Rician report, crlb's derived quantities by draws too.

The scripts: bench/validation/dti_dki/ (its README says how to run them): simulate.jl, fit_dipy.py
(with its requirements.txt), compare.jl. The results of both runs: below.

### DTI and DKI against DIPY: the results (run 2026-12-20)

EQUIP 0.1.0-alpha.1 (src as tagged) with the scripts at 8968c85, Julia 1.13.3 on 4 threads; DIPY
1.12.1, NumPy 2.5.5, SciPy 1.18.1, Python 3.13.18; one cloud container (Linux, x86_64). 60,000
voxels per model: 27 tissue cases and 3 of CSF, 2,000 draws each. Of the Gaussian values, 10,002
(DTI) and 90,986 (DKI) were below 1e-4 and raised by DIPY; none of the Rician ones. The data come
back the same from simulate.jl's seeds; compare.jl's output and CSV files are not kept in the
repository.

| criterion | DTI | DKI |
|---|---|---|
| 1. EQUIP against DIPY's `NLLS` | met: largest median 4.5e-6 SD | met: largest median 2.5e-3 SD (MK) |
| 2. the start against DIPY's `WLS` | missed as written: 3.9e-3·MD, in 1 voxel; 8.9e-11·MD in the rest | missed as written: 2.1·MD, in 178 voxels; 4.8e-10·MD in the rest |
| 3. convergence | met: every tissue voxel | met: every tissue voxel |
| 4. crlb | met: the parameters at every SNR; the derived quantities miss in grey matter at SNR 20 only | the parameters met; the derived quantities missed (5 beyond 4 at SNR 100) |
| 5. speed, one thread | 8.9 µs a voxel; DIPY's `NLLS` 97.8 (11×) | 116.8 µs; DIPY's `NLLS` 206.6 (1.8×) |

The owner decides what criteria 2 and 4 mean for stage 2; the row above keeps ◐ until then.

**1. EQUIP against DIPY's `NLLS`: met.** In every tissue case, on both noises, the median
difference is under 5e-6 SD in DTI and 2.5e-3 SD in DKI (the worst quantity MK in every DKI case),
the 99th percentile under 3.4e-5 and 4.4e-2 SD. No DTI tissue voxel is more than 0.1 SD apart; in
DKI, 6 and 3 of grey matter's 6,000 at SNR 20 and 50 (7 and 2 on the Rician data), all in MK, none
on a bound, their SSEs equal: the same fit, its MK computed differently (below, "MK near equal
eigenvalues"). CSF, reported apart: its signal at b = 1000 is at the noise at SNR 20 (50 against σ
= 50; 2.5 at b = 2000), and the tools part where EQUIP's fit stops at a bound, which DIPY's does
not have. DTI at SNR 20: 200 of 2,000 voxels more than 0.1 SD apart, EQUIP's on a bound in 194,
DIPY's SSE the lower in 197; none at SNR 50 and 100. DKI: 1,986, 1,668 and 1,026 at SNR 20, 50 and
100, most on a bound, DIPY's SSE the lower at 20 and 50, EQUIP's at 100 (712 of 1,026); EQUIP's
fit converged in 40%, 70% and 88% of DKI's CSF voxels.

**2. The start against DIPY's `WLS`: missed as written.** The largest difference is 3.9e-3·MD in
DTI and 2.1·MD in DKI. The cause is a step the criterion did not allow for: EQUIP clamps each pass
to the bounds (D's diagonal in [0, 4e-3] mm²/s) before the next, and DIPY does not, so where the
first pass (OLS) leaves the bounds the two second passes are weighted by different predictions.
That happened in 1 DTI voxel and 178 DKI voxels (1% of DKI's at SNR 20), all at SNR 20 and each
with values raised to 1e-4, whose logarithm (−9.2) pulls an OLS hard. In those voxels EQUIP's
start is the WLS weighted by the clamped OLS (to 3.9e-15·MD and 3.0e-12·MD, recomputed apart); in
all the others it is DIPY's WLS, to 8.9e-11·MD (DTI) and 4.8e-10·MD (DKI), and DIPY's WLS is the
exact two-pass WLS (a least-squares solve, to 4e-12). The final fits do not depend on it: criterion
1 holds in those voxels too. Written with the clamp known, the criterion would read "in every voxel
where EQUIP's first pass is not clamped". loglinear.jl's comment ("the start is then DIPY's WLS")
needs the same qualifier.

**3. Convergence: met.** Every tissue voxel converged in EQUIP, on both noises; DIPY's results were
all finite (its `NLLS` warned in 66 of DKI's Gaussian CSF voxels).

**4. crlb.** Comparisons beyond 3 (beyond 4 in brackets), the tissue cases:

| SNR | DTI, parameters | DTI, derived | DKI, parameters | DKI, derived |
|---|---|---|---|---|
| 20 | 0 of 126 | 12 of 72 (12) | 4 of 396, 1.0% (0) | 79 of 144 (72) |
| 50 | 0 of 126 | 0 of 72 | 1 of 396, 0.3% (0) | 39 of 144 (33) |
| 100 | 1 of 126, 0.8% (0) | 0 of 72 | 2 of 396, 0.5% (0) | 13 of 144 (5) |

The parameters meet the criterion in both models at every SNR. DTI's derived quantities miss only
in grey matter at SNR 20 (FA, AD and RD near isotropy; FA's SD z −13.8), and not at 50 and 100: the
limit of crlb's range, met under the rule. DKI's derived quantities miss, and at SNR 100 too: AK's
SD in all three crossing orientations (z about 14; Monte Carlo 0.0329, crlb 0.0257, 22% short) and
RK's (z about 6). The fits are not the cause. Drawing the parameters from crlb's own Gaussian (its
bias and covariance, 20,000 draws) and computing the derived quantities from the draws gives the
fits' distribution: 2, 1 and 0 of 144 comparisons beyond 3 at SNR 20, 50 and 100, none beyond 4
(the largest 3.4); AK's SD in the crossing at SNR 100, 0.03284 against the fits' 0.03285. So the
parameters are distributed as crlb predicts, and what falls short is crlb's SD of a derived
quantity, first order in the parameters (its gradient times the covariance). A likely reason: AK
and RK are K taken along and across D's first eigenvector, which turns with the noise, and K(n) is
stationary along an axis of the tissue's symmetry, so the eigenvector's turning enters them at
second order, which the first-order SD does not see. Under the rule as written this fails
criterion 4 for DKI's derived quantities.

**5. Speed** (µs a voxel; DIPY on one thread, its linear algebra too):

| | EQUIP, one thread | DIPY `NLLS` | DIPY `WLS` | EQUIP, 4 threads |
|---|---|---|---|---|
| DTI, tissue | 8.9 | 97.8 | 18.5 | 2.6 |
| DTI, CSF | 19.6 | 126.5 | 17.5 | – |
| DKI, tissue | 116.8 | 206.6 | 357 | 29.7 |
| DKI, CSF | 951 | 1126 | 347 | – |

EQUIP's time is the whole fit, its start included: in tissue it is faster than DIPY's `WLS` alone.
DKI's CSF is slow in both: its signal at b = 2000 is below the noise, and EQUIP's fit often stops
at its iteration cap there (converged in 40% to 88% of the voxels, above).

**Rician noise (reported).** Criterion 1 again: met, to the same figures as on Gaussian noise (the
same objective on the same values). The bias from the truth, % of the truth, white matter (the
mean of the three orientations), crlb's prediction in brackets:

| quantity | SNR | least squares | `:ml` | `:mean` |
|---|---|---|---|---|
| DTI MD | 20 | −0.7 (−0.8) | +0.2 (+0.1) | +0.2 (+0.1) |
| DTI FA | 20 | −0.2 (−0.3) | +0.3 (+0.3) | +0.3 (+0.3) |
| DKI MD | 20 | +0.4 (+0.5) | −0.6 (−0.5) | −0.7 (−0.6) |
| DKI FA | 20 | +2.2 (+1.9) | +0.7 (+0.4) | +0.5 (+0.3) |
| DKI MK | 20 | −22.9 (−9.0) | −31.7 (−17.3) | −32.2 (−17.5) |
| DKI MK | 50 | −3.0 (−1.6) | −4.1 (−2.6) | −4.1 (−2.7) |
| DKI AK | 20 | +25.0 (+24.1) | −12.3 (−14.9) | −14.5 (−16.7) |
| DKI AK | 50 | +3.7 (+3.5) | −1.5 (−1.7) | −1.5 (−1.7) |
| DKI RK | 20 | −44.2 (−43.9) | −44.4 (−34.8) | −44.2 (−34.7) |
| DKI RK | 50 | −7.0 (−7.0) | −7.0 (−5.6) | −7.0 (−5.6) |

- DTI at SNR 20: the Rician floor's bias is small (MD −0.7% by least squares) and the Rician fits
  remove it (+0.2%); crlb predicts each to 0.1%.
- DKI's parameters against crlb: least squares, 7 of 1,188 comparisons beyond 3, none beyond 4;
  `:ml`, 11 and 3; `:mean`, 20 and 6.
- DKI's derived quantities at SNR 20: the Rician fits remove the floor's bias but not the bias of
  the derived quantities' curvature, and in least squares the two partly cancel (MK −22.9% against
  −31.7% by `:ml`, AK +25.0% against −12.3%; RK −44% either way). So the Rician fit is not uniformly
  the better for DKI's derived quantities at SNR 20; by SNR 50 the biases are a few percent (AK
  +3.7% by least squares, −1.5% by `:ml`). crlb's second-order bias gives least squares' AK and RK
  to about 1%, the Rician fits' less closely, and MK's sign but about half its size at SNR 20.

**MK near equal eigenvalues** (an observation; mk_quadrature.jl). From the same D and V (DIPY's
fits at SNR 100, 40 voxels per tissue), MK against the mean of K(n) over the sphere by quadrature
(40 and 80 nodes agree): with distinct eigenvalues (the crossing), EQUIP's is that mean to 1.3e-12
and DIPY's to 1.2e-5. Where two eigenvalues are within 2.5% of each other (white matter's λ2 and
λ3, grey matter's), both switch to limit forms (DIPY's threshold, which EQUIP copies), and EQUIP's
MK is up to 2.4e-4 off, DIPY's up to 1.2e-3. Here that is under 0.5% of MK's SD at SNR 100, so no
criterion turns on it. It corrects two statements: dki.jl's comment that MK matches the sphere's
mean to 12 digits (so in the general branch only), and the stage-1 test's note that DIPY's MK is at
most 4e-5 off (1.2e-3 near equal eigenvalues). A narrower threshold, or a series about equality,
would bring EQUIP's error down.

### DTI and DKI against DIPY: the second run (2026-12-22, criteria 2 and 4 amended)

EQUIP at `main` 625b47a with the amended scripts (3bf0d04, branch `validation-2`), Julia 1.13.3 on 4
threads; DIPY 1.12.1 as before; one cloud container. Everything regenerated from scratch: the
simulated data and DIPY's fits came back byte for byte the same as the first run's, and EQUIP's fits
the same (its Monte Carlo SDs of the parameters, all 870, identical). What changed is the two
criteria and crlb's prediction of the derived quantities (draws).

| criterion | DTI | DKI |
|---|---|---|
| 1. EQUIP against DIPY's `NLLS` | met: largest median 4.5e-6 SD | met: largest median 2.5e-3 SD (MK) |
| 2. the start, where the first pass is not clamped | met: 8.9e-11·MD (1 voxel clamped) | met: 4.8e-10·MD (178 voxels clamped) |
| 3. convergence | met: every tissue voxel | met: every tissue voxel |
| 4. crlb, the derived quantities by draws | met: 1 of 594 comparisons beyond 3, none beyond 4 | none beyond 4; two groups one over the 1% allowance (below) |
| 5. speed, one thread | 12.9 µs a voxel; DIPY's `NLLS` 131 (10×) | 145 µs; DIPY's `NLLS` 270 (1.9×) |

**2.** Where the first pass is clamped, EQUIP's start is the WLS weighted by the clamped OLS, to
3.9e-15·MD (DTI) and 3.0e-12·MD (DKI). As first written (every voxel) the figures are the first
run's, 3.9e-3·MD and 2.1·MD.

**4.** Comparisons beyond 3 (beyond 4 in brackets), the tissue cases; the derived quantities by
draws, the delta method's beside them for comparison:

| SNR | DTI, parameters | DTI, derived | DKI, parameters | DKI, derived | delta method: DTI, DKI derived |
|---|---|---|---|---|---|
| 20 | 0 of 126 | 0 of 72 | 4 of 396, 1.01% (0) | 0 of 144 | 12 (12), 79 (72) |
| 50 | 0 of 126 | 0 of 72 | 1 of 396 (0) | 0 of 144 | 0, 39 (33) |
| 100 | 1 of 126 (0) | 0 of 72 | 2 of 396 (0) | 2 of 144, 1.4% (0) | 0, 13 (5) |

By draws, the derived quantities that missed by the delta method now agree: DKI's AK in the crossing
at SNR 100, Monte Carlo's SD 0.0329 against 0.0336 by draws (z −1.0; the delta method's 0.0257, z
13.8), and DTI's FA, AD and RD in grey matter at SNR 20. Nothing is beyond 4 in any tissue case.
Read strictly, two groups go one comparison over "at most 1% beyond 3":

- DKI's parameters at SNR 20, 4 of 396 (1.01%; 3 allowed). The same four as in the first run, whose
  write-up rounded it to 1.0% and counted it as met.

- DKI's derived quantities at SNR 100, 2 of 144 (1.4%; 1 allowed): FA's and AD's bias in grey
  matter, one orientation (z −3.1 and −3.2), two quantities that move together (both follow λ1), in
  the case whose fits also have two parameters beyond 3 (Dxy 3.4, V1222 3.6). With 20,000 draws in
  place of 2000 the two are −1.8 and −2.0: the 2000 draws' own sampling error in the bias (FA's
  0.0080 by 2000 draws, 0.0070 by 20,000) on top of a fits' sample a little off.

When all agree, 0.27% of the comparisons fall beyond 3 by chance, and comparisons within a case
share its 2000 fits, so such a group is not unexpected over the twelve counted. The verdict on the
two, the owner's.

**5. Speed** (µs a voxel; DIPY on one thread, its linear algebra too). The container ran both tools
about 30% slower than in the first run; the ratios held (DTI 11× then, DKI 1.8×):

| | EQUIP, one thread | DIPY `NLLS` | DIPY `WLS` | EQUIP, 4 threads |
|---|---|---|---|---|
| DTI, tissue | 12.9 | 131 | 22.9 | 2.8 |
| DTI, CSF | 26.5 | 149 | 22.7 | – |
| DKI, tissue | 145 | 270 | 366 | 38.8 |
| DKI, CSF | 1293 | 1484 | 507 | – |

**Rician noise (reported).** Criterion 1 again met, to the same figures. The bias from the truth, %
of the truth, white matter (the mean of the three orientations), crlb's prediction in brackets, its
derived quantities now by draws:

| quantity | SNR | least squares | `:ml` | `:mean` |
|---|---|---|---|---|
| DTI MD | 20 | −0.7 (−0.7) | +0.2 (+0.2) | +0.2 (+0.2) |
| DTI FA | 20 | −0.2 (−0.3) | +0.3 (+0.2) | +0.3 (+0.2) |
| DKI MD | 20 | +0.4 (+0.7) | −0.6 (−0.4) | −0.7 (−0.4) |
| DKI FA | 20 | +2.2 (+2.2) | +0.7 (+0.7) | +0.5 (+0.6) |
| DKI MK | 20 | −22.9 (−21.8) | −31.7 (−30.2) | −32.2 (−30.3) |
| DKI MK | 50 | −3.0 (−2.8) | −4.1 (−3.9) | −4.1 (−3.9) |
| DKI AK | 20 | +25.0 (+26.3) | −12.3 (−11.1) | −14.5 (−12.8) |
| DKI AK | 50 | +3.7 (+4.5) | −1.5 (−0.7) | −1.5 (−0.7) |
| DKI RK | 20 | −44.2 (−42.8) | −44.4 (−42.9) | −44.2 (−42.7) |
| DKI RK | 50 | −7.0 (−7.4) | −7.0 (−7.4) | −7.0 (−7.4) |

The fits are the first run's; the predictions of the derived quantities are not. By the delta method
crlb gave DKI's MK at SNR 20 as −9.0% (least squares) and −17.3% (`:ml`); by draws −21.8% and
−30.2%, against the fits' −22.9% and −31.7%. Over the tissue cases, DKI's derived quantities beyond
3: 5, 6 and 8 of 432 (least squares, `:ml`, `:mean`; 1, 3 and 3 beyond 4), against 127, 134 and 134
by the delta method; DTI's, 0 of 216 each (12 before). The parameters unchanged: DKI 7, 11 and 20 of
1,188 beyond 3 (0, 3 and 6 beyond 4), DTI 1 of 378 each.
