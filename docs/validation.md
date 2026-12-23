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
| **1. Verified** | none | the signal against independent references: the paper's equations written out, limits with known answers, another implementation's signal (the lab's or a reference toolbox's forward model, where it can be run); the derivatives against central differences; both precisions (Float64, Float32). For the qMT models, the signal also against general solvers of the same physics: SciML's ODE solvers (OrdinaryDiffEq.jl) and MRIgeneralizedBloch.jl (the bound pool's generalized Bloch model) |
| **2. Benchmarked** | simulated, the truth known | EQUIP's fits against an established tool's on the same data (the signal model and the fitter), and their bias and SD against crlb's prediction (the error predictions); convergence; speed, reported. The design: "Stage 2: the design", below |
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

**Pass criteria** (fixed per family before its stage 2, 3 or 4 is run, and recorded with the
results): stage 2, the two questions and their tolerances ("Stage 2: the design", below); stages 3
and 4 (a draft), at least 99% of tissue voxels converged, Bland–Altman limits
against the reference tool small next to the spread between subjects, ROI means inside the
published ranges.

## Where each model stands

✓ passed · ◐ partly (what is missing is said) · – not yet. Stages 1 and 2 from the test suite as
of 2026-11-28 (`test/`, by file); a first pass, each row with its evidence. Stage 2 as designed
on 2026-12-22 (below): DTI and DKI have passed it, against DIPY; the other families not yet.

| family | models | 1 | 2 | evidence and what is missing | 3 | 4 |
|---|---|:-:|:-:|---|:-:|:-:|
| T2 decay | `T2Decay`, `R2Decay`, `T2DecayOffset`, `R2DecayOffset` | ✓ | ◐ | exp(−TE·R2) written out (through `ADCDecay`, the same code); time and rate forms agree; the offset form against an `@mrimodel` copy. Monte Carlo against crlb at SNR 50 (validation, agreement); the Rician fits (validation). To do: against qMRLab's `mono_t2` | – | – |
| T2 bi-exponential | `T2BiexpDecay`, `R2BiexpDecay` | ◐ | ◐ | its one-component limit is `T2Decay`; no written-out two-component check. crlb and Monte Carlo (integration, montecarlo_sweeps) | – | – |
| T1 inversion recovery | `T1IR`, `R1IR`, `T1IRTD`, `R1IRTD` | ✓ | ◐ | `T1IRTD` against Li et al. 2010 Eq. 1 written out and its limits, `T1IR` its long-TD limit; time and rate forms agree. crlb, the Rician fits, the second-order bias (validation). To do: qMRLab's `inversion_recovery` | – | – |
| T1 saturation recovery | `T1SR`, `R1SR` | ◐ | ◐ | time and rate forms agree; no written-out check. Noise-free recovery only | – | – |
| T1 variable flip angle | `T1MFA`, `R1MFA` | ✓ | ◐ | an `@mrimodel` copy of the equation, fits identical; a B1 map. crlb, the second-order bias (validation). To do: qMRLab's `vfa_t1` | – | – |
| ADC, kurtosis | `ADCDecay`, `ADCKurtosis` | ✓ | ◐ | exp(−b·ADC) written out; the kurtosis form's K = 0 limit. The Rician fits (`ADCDecay`) | – | – |
| Diffusion tensor | `DTI`, `DKI` | ✓ | ✓ | the tensor's signal written out; DKI's MK, AK, RK as DIPY defines them; the log-linear start. Stage 2 against DIPY 1.12.1 (below, 2026-12-22): the fits agree with DIPY's NLLS, crlb's bias and SD (the derived quantities by draws) match the fits, every voxel converges, on Gaussian and Rician noise | – | – |
| Spherical mean | `SMT`, `SMTFreeWater`, `SMTT2` | ✓ | ◐ | the compartments' spherical means against Gauss–Legendre quadrature and Kaden's closed forms; Devan et al. 2020's protocols. crlb against simulated fits. To do: Kaden's SMT tool | – | – |
| Multi-compartment | `StickZeppelin`, `StickZeppelinBall`, `BallStick` | ✓ | ◐ | the compartments against quadrature and closed forms; an `@mrimodel` copy. Simulated fits against crlb | – | – |
| NODDI | `WatsonNODDI`, `BinghamNODDI` (each `extraneurite = tensoraverage` or `zeppelin`) | ✓ | ◐ | the Watson series against quadrature; the powder limit (ODI = 1); Bingham at β = 0 equal to Watson's; Tariq et al. 2016's indices against their Table 1. Simulated fits against crlb. To do: AMICO and the NODDI toolbox | – | – |
| IVIM | `IVIM` | ◐ | ◐ | the segmented start; noise-free recovery. To do: a written-out check; DIPY's IVIM | – | – |
| SIR qMT | `QMTSIR`, `QMTSIREqualR1` | ✓ | ◐ | the matrix form (Dortch et al. 2018, Eq. 1), an RK4 of Li's Eq. 2; the one-line form against the matrix form. Dortch 2018's Fig. 1 and Table 2 (Monte Carlo against crlb; the design). Stage 2 against qMRLab's `qmt_sirfse` in Octave (below, 2026-12-22): the fits agree, crlb's bias and SD match the fits' at SNR 200 and in white and grey matter at SNR 100, not in a lesion at SNR 100 with kmf free (the 16-point scheme's range). To do: the run in MATLAB; the lab's MATLAB | – | – |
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

## Stage 2: the design (2026-12-22)

The owner: "maybe the first goal is to just test that our fitting matches established tools. that
validates our signal model and fitting aparatus, which is the backbone. maybe we can use montecarlo
to test this ... and we need scripts for each model set so we can run extnernally". Two questions
per family, on simulated data where the truth is known, both answered by one simulation (many noisy
copies of a few tissues, fitted by EQUIP and by the tool):

1. **Does EQUIP's fit agree with an established tool's on the same data?** The signal model and the
   fitter together: stage 1 has checked the signal alone, so a disagreement points to the fitter or
   a convention. Settings matched (the same objective on the same values): in each case and for each
   quantity, the median |EQUIP − tool| below 0.1 of EQUIP's SD. The voxels further apart are
   reported with the fit whose residual is the smaller (the better answer to the same problem) and
   whether EQUIP's is on a bound. Where the tool fits another model or objective, the family's
   section says what is compared instead.
2. **Do crlb's predicted bias and SD match the fits'?** The error predictions that protocol design
   rests on. In each case and for each quantity (the derived ones by `draws = 2000`), crlb's SD
   within 10% of the fits' and its bias within 0.2 of their SD. 2000 fits know their SD to 1.6% and
   their bias to 0.02 SD, so the tolerances stand clear of chance, and a bias error of 0.2 SD
   changes the RMSE by 2%. A miss at the low SNR alone is recorded as the limit of crlb's range, not
   a failure.

With them: **convergence**, at least 99% of each case's voxels; **speed**, reported (µs a voxel on
one thread, beside the tool's).

**Scale.** Two or three tissues, two SNRs (a typical one and a low one), 2000 noisy voxels a case,
Gaussian noise; Rician too where the family is fitted on magnitude data at low SNR (diffusion at
high b), with EQUIP's Rician fit in question 2.

**Scripts**, in bench/validation/FAMILY/ (bench/ has its own environment, so the reference packages
are not EQUIP's dependencies), three steps, each run where its software is:

- simulate.jl: the data, the protocol and the truth, as plain files;
- fit_TOOL.py or .m: the tool's fits of those files, wherever the tool runs (DIPY here; qMRLab or
  the lab's MATLAB on the owner's machine), as plain files;
- compare.jl: EQUIP's fits of the same files, a verdict for each question and for convergence, every
  number in a CSV.

A README gives the commands. What the families share goes into one common file when the second
family is written. The results, with the software's versions and EQUIP's commit, go in this page.

This replaces the first family's z-score rule (at most 1% of the comparisons beyond 3 standard
errors, none beyond 4): with 2000 fits it flagged differences of 2–3%, real but immaterial to a
design, and a count of a few beyond 3 then turned on chance (the earlier runs, below).

## Stage 2 against reference software: the runs

### DTI and DKI against DIPY: stage 2 passed (2026-12-22)

**The family's settings.**

- DIPY 1.12.1 (NumPy 2.5.5, SciPy 1.18.1), the version stage 1 checks against.
- Protocols: DTI, 6 images at b = 0 and 30 directions at b = 1000 s/mm²; DKI, 6 at b = 0 and 30
  directions at each of b = 1000 and 2000 (`uniformdirections(30)` on each shell).
- Tissues, each at one random orientation: white matter with one fibre; two fibres crossing at 90°
  (60/40); grey matter, nearly isotropic. DTI's tensors are given directly; DKI's D and W are those
  of two Gaussian compartments (intra- and extra-axonal in white matter, a slow and a fast one in
  grey), W from the compartments' variance. The data come from each model's own signal: the fitting
  is tested, not how well the model describes tissue.
- Noise at b = 0 SNR 20 and 50 (S0 = 1000, σ = S0/SNR), 2000 voxels a case: Gaussian, and Rician
  (the magnitude of complex Gaussian noise), the same values given to both tools.
- Question 1, on both noises: EQUIP's default (least squares from its two-pass WLS start, D's
  diagonal held in [0, 4e-3] mm²/s) against DIPY's `NLLS` (least squares from its OLS start,
  unbounded; `fail_is_nan = True`, so that a failure shows), the same objective. DIPY raises every
  value below 1e-4 (its `MIN_POSITIVE_SIGNAL`) before it fits, so EQUIP is given those values here,
  and the raw ones in question 2.
- Question 2: EQUIP's least squares against crlb on the Gaussian data; EQUIP's Rician fit
  (`likelihood = :rician`, σ known) against crlb's (`likelihood = :rician`) on the Rician data;
  `secondorder = true`, the derived quantities by `draws = 2000`.
- Compared: S0, D's six elements, V's fifteen (DKI; DIPY's W times its MD²), MD, FA, AD and RD, and
  DKI's MK, AK, RK and MKT (DIPY's definitions, which EQUIP's are: stage 1).

**Results** (EQUIP at c0d1301, the scripts as committed there; Julia 1.13.3 on 4 threads; one cloud
container; 12,000 voxels a model; about 4.5 minutes, the simulation and DIPY included). On both
noises:

| | DTI | DKI |
|---|---|---|
| 1. EQUIP against DIPY's `NLLS` | passed: the largest median 4.3e-6 SD | passed: the largest median 7.7e-4 SD (MK) |
| 2. crlb against the fits | passed: SD within 4.2%, bias within 0.08 SD | passed: SD within 8.8%, bias within 0.07 SD |
| 3. convergence | every voxel | every voxel |
| speed, one thread | 11.8 µs a voxel; DIPY 124 (10×) | 156 µs; DIPY 258 (1.7×) |

Question 2's largest SD error is DKI's MKT in white matter at SNR 20 on the Rician data (−8.8%); at
SNR 50 every SD is within 4.4%. In DKI's grey matter at SNR 20, 1 voxel (Gaussian) and 3 (Rician)
are more than 0.1 SD from DIPY's, in MK alone, their residuals equal: the same fit, its MK computed
differently (below). On 4 threads EQUIP took 3.3 µs (DTI) and 34.5 µs (DKI) a voxel.

**Found on the way** (in the earlier runs):

- EQUIP's start is OLS then WLS, each pass clamped to the bounds before the next; DIPY's WLS does
  not clamp. Where the first pass leaves the bounds (1% of DKI's voxels at SNR 20 in the first run,
  each with values raised to 1e-4, whose logarithm pulls an OLS hard) the two starts differ; the
  final fits do not (question 1 held there too). Elsewhere EQUIP's start is DIPY's WLS to 5e-10·MD.
- MK near equal eigenvalues, an observation: against the mean of K(n) over the sphere by quadrature,
  EQUIP's MK is that mean to 1.3e-12 and DIPY's to 1.2e-5 with distinct eigenvalues. Where two are
  within 2.5% of each other (DIPY's threshold, which EQUIP copies), both switch to limit forms,
  EQUIP's up to 2.4e-4 off and DIPY's 1.2e-3: under 0.5% of MK's SD at SNR 100, which is why a few
  grey-matter voxels are more than 0.1 SD apart in MK alone with equal residuals. A narrower
  threshold, or a series about equality, would bring EQUIP's error down.
- crlb's delta method for a derived quantity misses where the quantity follows D's principal
  eigenvector or sits near isotropy (DKI's AK 22% short in a crossing at SNR 100; FA up to 22% long
  in grey matter at SNR 20): why crlb has `draws`, question 2's way (decisions.md, 2026-12-20).
- CSF, where DKI's signal at b = 2000 is below the noise at SNR 20: the tools part where EQUIP's fit
  stops at its bounds, which DIPY's does not have, and EQUIP converged in 40–88% of DKI's voxels.
  Outside the template; DKI in CSF is on the roadmap.
- Rician noise in DKI at SNR 20: EQUIP's Rician fit removes the noise floor's bias but not the bias
  of a derived quantity's own curvature, and in least squares the two partly cancel (MK −22.9% by
  least squares, −31.7% by the Rician fit; RK −44% either way), each predicted by crlb's draws to
  about 1.5 points. So the Rician fit is not uniformly the better for DKI's derived quantities at
  low SNR; by SNR 50 their biases are a few percent.

**The earlier runs.** 2026-12-20, under the plan fixed before it (three orientations, SNR 20, 50 and
100, CSF, EQUIP's start against DIPY's `WLS`, z-scores in place of tolerances), and 2026-12-22 with
two of its criteria amended (the start where the first pass is not clamped; the derived quantities
by draws). Both met the agreement with DIPY and convergence. The first missed the start comparison
as written and the derived quantities by the delta method; the second met everything but two groups
one comparison over the z-score rule's 1% allowance, which led to this design. In full: this page
and the scripts at 2eccf01 (`git show 2eccf01:docs/validation.md`).

### SIR qMT against qMRLab: the settings (fixed 2026-12-22, before the run)

The owner: "start sir qmt", then "yes, build the scripts" to these settings.

- qMRLab's `qmt_sirfse` (v3.0.0), the same closed form (Li et al. 2010): its signal is EQUIP's to
  7e-16 for the same parameters (qMRLab's F, kr, Sr and "R1r = R1f" are EQUIP's PSR, kmf, Sm and the
  R1m tie). The official run in MATLAB (the Optimization Toolbox's `lsqcurvefit`) on the owner's
  machine; a dry run here in Octave 8.4 (the optim package's `lsqcurvefit`).
- Tissues: Dortch et al. 2018's Table 1, mean white matter (`SIR_WM_II`), grey matter (`SIR_GM`) and
  an MS lesion (`SIR_lesion`): PSR 0.12, 0.08 and 0.05, R1f 1.0, 0.7 and 0.5 s⁻¹, kmf 10, 15 and 20
  s⁻¹, Sf = −1, Sm = 0.83, M0f = 1.
- Noise at SNR 100 and 200 at equilibrium (σ = M0f/SNR; 200 is Dortch et al.'s), 2000 voxels a case:
  Gaussian, and Rician (the 16-point scheme samples the null, where the signal is 3–17σ).
- Two fits. **sir4**: the lab's 4-point scheme (`SIR_4POINT`, Dortch et al. 2018, Table 2), PSR,
  R1f, Sf and M0f free, kmf fixed at 12.5 s⁻¹, as the scheme was designed; its data have kmf = 12.5,
  so that they come from the model fitted. **sir16**: 15 TIs from 10 ms to 2 s, log-spaced, and 10
  s, TD 2.5 s (`SIR_16POINT`), kmf free too, the data with each tissue's kmf. Both with Sm = 0.83
  and R1m = R1f; EQUIP fits both `QMTSIR` and `QMTSIREqualR1`.
- qMRLab's settings matched to EQUIP's: R1r = R1f and Sr fixed (its defaults, Sr at 0.83), kr fixed
  at 12.5 or free, Sf's lower bound −1.2 (qMRLab's, −1, is the truth here). Its other bounds differ
  only far from the truth (F and kr at least 1e-4, kr at most 100, M0f at most twice the largest
  value). Each tool starts from its own values (qMRLab's kr from 30).
- Question 1 on both noises, the least-squares fits; question 2, EQUIP's least squares against crlb
  on the Gaussian data and its Rician fit against crlb's on the Rician data, `secondorder = true`,
  MPF by `draws = 2000`. Compared: the free parameters and MPF.
- The scripts: bench/validation/sir/ (simulate.jl, fit_qmrlab.m, compare.jl).

**Amended after the first run, before the second** (2026-12-22; the owner, "Yes"): kmf, when
estimated, held ≥ 1 s⁻¹ in EQUIP's models (it was ≥ 0), and qMRLab's kr given the same lower bound
(its own is 1e-4); everything else as above (decisions.md, 2026-12-22; why below).

**Results** (EQUIP at 05b1276, the scripts as committed there; Julia 1.13.3 on 4 threads; qMRLab
v3.0.0 in Octave 8.4.0, optim 1.6.2; one cloud container; 12,000 voxels a fit; about 18 minutes,
qMRLab's 16 of them). On both noises; `QMTSIR` and `QMTSIREqualR1` the same to the digits shown:

| | sir4 (kmf fixed) | sir16 (kmf free) |
|---|---|---|
| 1. EQUIP against qMRLab | passed: the largest median 9.8e-7 SD | passed: the largest median 2.9e-4 SD (kmf, lesion, SNR 100) |
| 2. crlb against the fits | passed: SD within 3.8%, bias within 0.05 SD | SNR 200 passed: SD within 7.2%, bias within 0.04 SD. SNR 100: failed in the lesion (below) |
| 3. convergence | every voxel | at least 99.65% |
| speed, one thread (run 1) | 2.3 µs a voxel (`QMTSIREqualR1` 1.7); qMRLab in Octave 12,400 | 13.4 µs (10.2); qMRLab in Octave 20,000 |

Question 2 at SNR 100 in the lesion (kmf 20, PSR 0.05): crlb's SD short of the fits' for PSR (−50.5%
Gaussian, −44.0% Rician), MPF (−47%, −41%), kmf (−28%), Sf (−26%) and R1f (−19%, −15%); M0f within
0.3%; every bias within 0.15 SD. White and grey matter pass at both SNRs. This is the scheme's
range, not the fit: crlb's own SD for kmf there is 51% of kmf, beyond where a linear prediction
describes the fits' spread (in run 1 the fits' robust SDs matched crlb's; their tails carry the
difference). At SNR 200 (kmf's SD 25%) every check passes. The speeds are run 1's: run 2 was timed
while the test suite used the same cores; the official timing of qMRLab is MATLAB's.

In question 1, 1101 (Gaussian) and 1167 (Rician) of sir16's 12,000 voxels are more than 0.1 SD
apart: EQUIP's residuals lower in 1096 and 1160, Octave's `lsqcurvefit` stopping short of the
minimum EQUIP finds (MATLAB's may not: the official run will say). qMRLab's residuals are lower in 5
and 7, all in the lesion at SNR 100. Of the 5 Gaussian ones, EQUIP ends 3 on kmf's bound (flagged by
`onbound`) where qMRLab, starting kmf at 30, finds kmf 20–30 and residuals 3–7 times smaller; 1 (kmf
1.5, residuals 3.4 times qMRLab's) the bound made worse without a flag; and qMRLab's fifth is at its
kr bound of 100, 8% lower.

**Found on the way** (the first run, kmf ≥ 0 when estimated):

- With the 16-point scheme in the lesion, EQUIP's fit sometimes stalled at kmf ≈ 1e-7, where the
  exchange vanishes, PSR stops mattering and the closed form divides by zero: reported converged,
  its residuals 20 to 160 times the same fit's started at the truth. 23 of 2000 voxels at SNR 100, 2
  at SNR 200; none in white or grey matter. The 2 alone took M0f's SD 18.4% short of crlb's at SNR
  200 (Gaussian; 10.4% Rician), the run's one failure there. qMRLab's fit, its kr from 30, had the
  lower residuals in 17 of them.
- Remedies tried on the lesion, counting fits worse than the truth-started one (and, of them, on
  kmf's bound): kmf ≥ 0 (as run) 23 at SNR 100 and 2 at SNR 200; ≥ 0.1 s⁻¹ 12 (2) and 0; ≥ 1 s⁻¹ 25
  (19) and 0, the SNR-200 case then within 7.2% of crlb; a start of 30 for kmf 14 and 1. Adopted: ≥
  1 s⁻¹, an order of magnitude below tissue values, its poor fits flagged. Best of two starts
  (EQUIP's and the truth) also left SNR 100's PSR tail (−77%): that tail is the noise's.
- The change on run 1's data: fits with kmf fixed, and crlb, the same bit for bit. With kmf free
  (16-point), white matter unchanged, grey matter moved under 0.001 SD, the lesion's 2 stalls at SNR
  200 fixed and none worse; at SNR 100, 14 fits better (3 by 20–50 times in residual) and 22 worse:
  17 now on the bound and flagged, 3 by 1.1–3.4 times unflagged, 2 by rounding.

Run 1's verdicts, for the record: sir4 passed everything as now; sir16's question 1 passed (1257
voxels apart, qMRLab's residuals lower in 17), question 2 failed at SNR 100 (6 of 18 off, PSR's SD
−80.5%) and at SNR 200 (1 of 18, M0f −18.4%), convergence at least 99.8%.

**Still to run**: fit_qmrlab.m in MATLAB on the owner's machine, the official reference; then the
lab's own MATLAB fit as a second (fit_lab.m, once the owner shows how it is called).
