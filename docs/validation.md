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
