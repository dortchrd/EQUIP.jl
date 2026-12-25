# Changelog

EQUIP, MRImages (MRImages/) and EQUIPCLI (cli/), newest first. Until EQUIP is public the three
share one version, a prerelease of 0.1.0 (CONTRIBUTING.md, "Versions and releases"): each entry is
a snapshot, installed by its tag (README.md, "Install and test").

## Unreleased

### Changed

- **`design` checks crlb's pick by fits by default (`by = :auto`), and refines it by fits where
  crlb fails.** crlb's rounded pick is fitted 10 000 times a scenario at the design's noise and
  checked: crlb finite, the value with every timing moved within half the rounding step, and
  with the fit's starts moved ×1.3. Where crlb's verdict holds for every weighted quantity and
  the pick passes, it is the result, as before (about 10% more time: SIR's four tissues, 1.4 s
  on a 13-s search). Otherwise the search runs again with `profile = 0.5`, its starts are chosen
  by fits, the choice is refined by Nelder–Mead on the objective measured by fits (`n` fits a
  scenario, 1000 by default), and the least worst candidate is returned. In a lesion with kmf
  free crlb's pick scored 133 by fits, the result 1.4, in 96 s. `by = :fits` adds a search by
  fits from the template (hours; `timelimit`, 7200 s by default), and `by = :crlb` is the search
  alone, its results unchanged bit for bit. The result's new fields `by`, `fits`, `checks` and
  `candidates` say what was compared, and a warning says when every protocol compared fails a
  check. The command line's `equip design` takes `--by`, `--noise` and `--timelimit`
  (docs/guide.md, "Protocol design"; docs/decisions.md, 2026-12-25).
- **`ProtocolDesign(...; noise = :gaussian)`**: the noise the fits have where protocols are scored
  by fits (`:rician` for magnitude images); `montecarlo(d, p)` and `montecarlo(r)` take it by
  default, where the noise had to be given.

### New

- **`montecarlo(d, p; noise)` and `montecarlo(r; noise)`**: a design's objective measured by
  fits rather than predicted by crlb, for one protocol (each scenario's fits at the design's
  noise, weights, aggregate and scan time, so the two compare number for number, with crlb's
  verdict for each scenario), and the protocols of a search's starts chosen by it, the best
  scored again on new noise. Apart from `design`: n fits per scenario and protocol, seconds
  where crlb takes microseconds (docs/guide.md, "Protocol design"; docs/decisions.md,
  2026-12-24).
- **`crlb(...; draws = 2000)`**: the derived quantities (DTI's FA, DKI's MK, AK, RK, ...) at
  2000 draws of the parameters from crlb's Gaussian, in place of the delta method, and
  `propagate` from that result the same: each quantity's bias the draws' mean less its true value,
  its SD theirs. The default, `draws = nothing`, is unchanged (docs/guide.md, "Derived quantities
  by draws"; docs/decisions.md, 2026-12-20).
- **`ProtocolDesign(...; weights = (FA = 1,))`**: a design for a derived quantity (DTI's FA, DKI's
  AK, MPF, ...), each scored by `draws` draws (2000 by default) centred on the noise-free fit plus
  its second-order noise bias, as `crlb(...; secondorder = true, draws)`; the free parameters not
  named weigh 0. Over 108 DKI protocols the delta method's pick for AK had 14% more error than
  this one's, which Monte Carlo confirmed best (docs/guide.md, "Protocol design";
  docs/decisions.md, 2026-12-21).
- **`ProtocolDesign(...; simulate_with = m2 => θ2)`**: data from another model in a design, as in
  crlb (a tissue's own signal, a fit's assumptions judged by their bias), m2's fields named as the
  protocol's taken from each protocol. Acquisition timing rules apply to both models.
- **Does crlb hold? `montecarlo` says, quantity by quantity**: its result judges crlb's
  prediction against the fits as the validation does (SD within 10%, bias within 0.2 SD) and
  gives a verdict (`mc.verdict`): holds; holds with options crlb has (`draws = 2000`,
  `noise = :rician`, computed only where needed in `mc.remedy`), including draws at isotropy
  and independent noise given as a diagonal covariance. A larger fitted SD with the robust SD
  within 15% of the prediction suggests tails. A smaller fitted SD or disagreement in both
  measures gives `:spread`. Where only bias is off, the printout suggests `secondorder = true`
  if available and not already enabled. Fewer than 500 fitted copies or convergence below 99%
  of all copies gives `:inconclusive`. A missing comparison or no variation gives `:none`.
  New fields `robustsd`, `far` and `onbound` accompany the verdict in results and table files.
  See docs/guide.md, "Does crlb hold for my protocol?" and docs/decisions.md, 2026-12-23. The
  other numbers are unchanged bit for bit.

- **`ProtocolDesign(...; profile = 0.5)`: valleys crlb does not see**. A protocol also breaks a
  constraint where the fit's cost, along a weighted free parameter held 3 of crlb's SDs from the
  noise-free fit, rises less than half as much as crlb's quadratic: there another tissue fits
  nearly as well and the noisy fits spread far wider than crlb says. For SIR's PSR in a lesion
  with kmf free, crlb's own optima scored 117–435 by Monte Carlo against 0.7 by crlb; with
  `profile = 0.5` and the best start kept by Monte Carlo (the guide's recipe), 3.1–4.9, below
  the published schemes' 7.2–7.3. Without it, `design` warns when the protocol it returns fails
  the check. Off by default, every design result unchanged (docs/guide.md, "Protocol design";
  docs/decisions.md, 2026-12-23).

### Fixed

- **`QMTSIR` and `QMTSIREqualR1` with kmf estimated (`kmf = Free()`) keep kmf ≥ 1 s⁻¹**, not ≥ 0.
  Towards 0 PSR stops mattering, and a fit could stall there, its residuals 20 to 160 times the
  noise's, reported converged: 23 of 2000 lesion voxels at SNR 100 and 2 at SNR 200 with the
  16-point scheme. Fits with kmf fixed (the default, the 4-point scheme) are unchanged bit for bit;
  with kmf estimated, fits that reach 1 s⁻¹ are flagged (`onbound`) (docs/decisions.md, 2026-12-22;
  docs/validation.md, "SIR qMT against qMRLab").
- `onbound` of a dataset's fit is 60 times faster (4 ms to 0.06 ms for 10 000 voxels), the same
  result: each parameter's map is checked as a whole rather than voxel by voxel through a name.
- Protocol searches keep observations in acquisition order when sorting could separate a
  b-value from its gradient direction, or a measurement from its noise level or fit weight.
  Float32 directions are promoted consistently when scoring a protocol or its b-values.

## 0.1.0-alpha.1 (2026-12-20, tagged `v0.1.0-alpha.1`)

The first snapshot for the lab: the models, fits, predicted errors and protocol design that
README.md and docs/guide.md describe, after the audit and cleanup of December 2026.

### For code written against `main` before it

No version was released before this one (`main`'s Project.toml said 0.3.0). Scripts written
against it need these changes:

- **Renamed.** `NODDI` is `WatsonNODDI`; `NODDIConvolved` is `WatsonNODDI(...; extraneurite =
  zeppelin)`; `BinghamNODDIConvolved` is `BinghamNODDI(...; extraneurite = zeppelin)`;
  `directionset` is `uniformdirections`. `BinghamNODDI` keeps its name and, with its default
  `extraneurite = tensoraverage`, its model. `SMTFreeWater`'s free-water fraction `fiso` is
  `viso` (as in NODDI), in keywords and results.
- **The command line** reads counts and seeds as whole numbers written as such: `20`, not `20.0`
  or `2e1` (a number read as a float first could be rounded, a seed past 2^53).
- **No longer exported, now public** (79 names): write `EQUIP.name`, or `using EQUIP: name`.
  `BestOf`, `CRLBCache`, `CRLBResult`, `Comparison`, `DataInfo`, `DesignResult`,
  `DiffusionDirections`, `FitResult`, `FitStatus`, `LM`, `LeakageResult`, `MRIModel`, `MRImage`,
  `MonteCarloResult`, `Propagation`, `RFPulse`, `RicianMean`, `Sweep`, `TISSUES`, `aic`, `aicc`,
  `bias`, `biasedcrlb`, `biasgradient`, `bic`, `bingham`, `binghamtensor`, `checkencoding`,
  `cond`, `cor`, `crlb!`, `datastart`, `defaults`, `dof`, `dof_residual`, `fiberdirection`,
  `fit!`, `fromderived`, `gaussian`, `hessian`, `informationmatrix`, `init`, `inner`,
  `inversionefficiency`, `iso`, `jacobian`, `leakage`, `loglikelihood`, `lorentzian`,
  `mamtsegments`, `newmodel`, `noisecovariance`, `noisefree`, `onbound`, `powder`, `readbvec`,
  `readvalues`, `refit`, `relabel`, `residualsd`, `resolve`, `ricianbound`, `ricianinformation`,
  `ricianmean`, `ricianvar`, `rss`, `sandwich`, `saturationefficiency`, `saturationrate`,
  `signal!`, `sphericalmean`, `stick`, `superlorentzian`, `superlorentzianextrapolated`, `tissue`,
  `vcov`, `watson`, `watsontensor`, `zeppelin`

### Results that differ from `main`'s, on the same inputs

- **Rician fits.** A `RicianMean(...)` fit finds each start (the scale, `:data`, `:loglinear`,
  `BestOf`) on the model it wraps, then fits the Rician mean from there: 2–13 iterations where it
  took 6–33, to the same optimum (Float64 within 3e-8, Float32 within 2e-4).
  `RicianMean(T2Decay(...))` with its default starts now converges (`main` ran T2 to its lower
  bound), and a T1IR fit at SNR 10 that ended at T1 = 0.0018, "converged", ends at 0.82 (truth
  0.9). A signed model (`T1IR(...; magnitude = false)`) fits as its magnitude form does, by
  either route (`RicianMean` or `likelihood = :rician`): its starts and its first, least-squares
  fit are of |S|, as the data are magnitudes (`main` ended at T1 = 0.0018 from noise-free data,
  truth 0.9). `ricianvar` returns Float64 at least (Float32 lost digits: 0.8% at A/σ = 300).
- **crlb.** With `likelihood = :rician, method = :ml` and something fixed wrong, the prediction
  is taken at the likelihood's pseudo-truth (T2 decay with its offset fitted as 0, SNR 20: T2's
  bias +55.75%, montecarlo's +55.8%, where `main` predicted +62.8%), and a bound holds a
  parameter only while the likelihood pushes it out of range. `method = :wmean` with something
  fixed wrong returns NaN, with a line saying why (its weights move with the noise); montecarlo
  runs as before. At a signal null (an inversion recovery's, A = 0, or within rounding of it) the
  `:ml` prediction is the likelihood's (`main` let the weighted fit, which gives that observation
  weight 0 or nearly, stand: M0 1.0 where the likelihood's optimum is 0.793), and the ML
  information matrix there is the likelihood's (191, where `main` gave 383, twice `inv(vcov)`);
  elsewhere it differs from `main`'s in the last digits (1e-15, relative).
- **Inputs refused** with an error naming them, where `main` read past the end of an array or
  returned nonsense: an empty map (a fixed value's, a start's, σ's), a map indexed other than
  from 1, a model with no observations, `RicianMean(...; σ)` not finite and positive, a design's
  x indexed other than from 1, and a σ map given to `stderror` or `vcov` indexed other than from
  1. `RicianMean`'s `averages` must be whole numbers ≥ 1, one number or a vector, as `simulate`'s
  (`Inf` gave σ 0, 0.25 a σ twice as large). `ricianbound` at a signal of exactly 0, where the
  information is 0, says so (it stopped on σ = Inf) and, for unaveraged or complex-averaged data,
  names `crlb(...; likelihood = :rician)`, which allows it. A `RicianMean` given to another
  `RicianMean`, the Rician likelihood or Rician noise (`likelihood = :rician`, `noise = :rician`,
  `ricianbound`), which would count its noise floor twice: give them the model inside it.
- **Command line.** A protocol search whose given protocol scores 0 says the percentage cannot be
  computed, a change past the integer range is printed in full, and one past Float64's range is
  said in words (`main` stopped with an error before writing `--out`).
- **Protocol design.** A protocol that puts a free parameter on its bound in a noise-free fit
  scores `Inf` (its SD 0 there is not the noisy fits'), and a scenario whose truth is on its
  fit's bound is refused.
- **In the last digits.** Five MT models (signals within 1e-13, relative; parameters 3e-12:
  the pulse's rotation, γH and the pulse evaluation); `BinghamNODDI` and `SMTT2` in Float32
  (within 1e-5, relative). The rest identical, the time and rate forms included.

docs/decisions.md has each change, its reasons and measurements (2026-12-04 to 2026-12-19).
