# Where the work stands (2026-12-23)

The page to read first when coming back: the branches, what is open, what is next, and what waits on
the owner. The code as it is: [architecture.md](architecture.md). The decisions since the audit
(2026-12-04): [decisions.md](decisions.md); before them, with their measurements, the roadmap by
item number, and what was tried and not adopted: [design.md](design.md), an archive (indexed at its
top). What was merged when, with its checks, and what each tier built: [history.md](history.md)
(this page's own earlier sections, moved there on 2026-12-04, at its end).

## Now: `v0.1.0-alpha.1` tagged (2026-12-20); stage 2 designed, DTI and DKI passed, SIR run

Validation's stage 2, designed 2026-12-22 (the owner: "maybe the first goal is to just test that our
fitting matches established tools"; docs/validation.md, "Stage 2: the design"; decisions.md,
2026-12-22): per family, one simulation answers two questions, does EQUIP's fit agree with an
established tool's on the same data (median |difference| under 0.1 SD), and do crlb's bias and SD
match the fits' (SD within 10%, bias within 0.2 SD; derived quantities by draws), with convergence
and speed beside them. Three scripts per family in bench/validation/FAMILY/ (simulate.jl,
fit_TOOL.py or .m, compare.jl), so the reference tool can run on another machine. DTI and DKI, the
first family, passed (branch `validation-2`, from `main` at 625b47a, merged 2026-12-22;
validation.md, "DTI and DKI against DIPY"): every check on Gaussian and Rician noise, crlb's SD
within 8.8% and bias within 0.08 SD, EQUIP 10× (DTI) and 1.7× (DKI) faster than DIPY's NLLS on one
thread; the run about 4.5 minutes. Its two earlier runs (2026-12-20 and 2026-12-22, under the first
plan's z-score rule) are condensed there, in full at 2eccf01. Waiting on the owner: the GitHub
issue's comment that DTI and DKI moved up a stage. SIR qMT, the second family (branch
`validation-sir`, from `main` at f1edc02, merged 2026-12-23; validation.md, "SIR qMT against
qMRLab"): qMRLab's `qmt_sirfse` v3.0.0 in Octave here, the 4-point scheme (kmf fixed) and a 16-point
one (kmf free), three tissues, SNR 100 and 200. The first run found the 16-point fit stalling at kmf
≈ 0 in a lesion, reported converged; kmf, when estimated, is now held ≥ 1 s⁻¹ (the owner, "Yes";
decisions.md, 2026-12-22; fits with kmf fixed unchanged bit for bit). The second run: every check
passes but crlb's SD in the lesion at SNR 100 with kmf free (PSR −50%), the 16-point scheme's range
(crlb's kmf SD 51% there). Next for SIR: fit_qmrlab.m in MATLAB on the owner's machine (README in
bench/validation/sir/), the official reference; the lab's MATLAB fit as a second once the owner
shows how it is called; Then the next family; tag 0.1.0-alpha.2 (the owner's). Later, apart from
validation (the owner: "the goal here is accuracy"): a thread-scaling benchmark (DTI and DKI,
whole-brain size, 1, 2, 4 threads here and 8+ on the owner's machine), recorded in architecture.md's
speed table.

crlb's verdict in `montecarlo` (branch `crlb-verdict`, from `main` at 86ce422; merged 2026-12-23;
history.md): the
owner asked for "a function that checks whether the Cramér–Rao bounds are accurate for a given
protocol ... and why", after SIR's lesion showed crlb off at SNR 100. Each `montecarlo` result now
judges crlb quantity by quantity as the validation does, with crlb again under the options that can
mend it where it fails (draws, the Rician mean; second order only pointed to, its compile too
slow to try unasked). The review (Codex's `crlb-verdict-review`, 6f021e2, taken into
`crlb-verdict` with the bench records restored) distinguishes excess spread with a robust
SD within 15% of the prediction (`:tails`) from narrowing at bounds (`:spread`). It checks the
SD used for each verdict, including draws at isotropy and independent noise given as a diagonal
covariance. At least 500 fitted copies and convergence of 99% of all copies are required.
See decisions.md, 2026-12-23, guide.md, "Does crlb hold for my protocol?" and
bench/crlb_review/verdict.jl and verdict_checks.jl. Every other number unchanged bit for bit;
`onbound` 60× faster; the validation group as fast as on `main`. Branches to delete (the owner's:
a session cannot): `crlb-verdict`, `crlb-verdict-review`, `validation-sir`. Next, proposed and
waiting on the owner: one validation script over every model, centred on `montecarlo`'s verdict,
with figures.

The owner's hybrid protocol search (crlb, a noise-free profile of the misfit, Monte Carlo
polishing): prototyped on `design-profile-proto` (bench/design/profile/, its decisions.md
paragraph of 2026-12-23), then built on `design-profile` (from `main` at 75b2c0c) and merged into
`main` with its review (2026-12-24, by `design-profile-review`; history.md):
`ProtocolDesign(...; profile = 0.5)`, the cost along each weighted free parameter held at ±3 of
crlb's SDs (src/design/profile.jl), and `design` warning when a result found without it fails
the check. Off by default: every design result bit for bit (bench records: 14 of 9 designs);
it agrees with the prototype's profile to the printed digits; tests in design.jl. Measured
(bench/design/profilecondition.jl, profilefar.jl): white matter as the prototype (Monte Carlo
0.34–0.45); the lesion's 6 and 8 points 3.1–6.5; its 5 points 4.1–19.5, the search's own pick
the worst. A continuous search pushes ρ at 3 SDs to exactly a half, and the valley can stay
flat past 3 SDs, where the check does not look (the prototype's 10 ms grid hid it). The owner
chose (2026-12-23): the 3-SD rule kept, Monte Carlo choosing among the starts as a recipe in the
guide, not a step in `design`. Documented (guide, decisions.md, architecture.md, CHANGELOG).
Codex's review (01c523d) fixed starts computed from the acquisition, starts checked in every
scenario sharing a cache, and the check after an infeasible search; the final check (b17dcea)
dropped its static-vector grid for four inversion recovery models (decisions.md, 2026-12-23).

Then the Monte Carlo step as functions, on `design-montecarlo` (from `main` at b7db9c5; merged
2026-12-24, history.md; the owner, 2026-12-24: "Build both now"): `montecarlo(d, p; noise)`, the design's
objective by fits, and `montecarlo(r; noise)`, the starts' protocols chosen by it and the best
rescored on new noise (src/design/montecarlo.jl; guide, "Protocol design"; decisions.md,
2026-12-24). `d(x)` unchanged bit for bit (164 protocols of four designs); design file 173
tests. Next, if the owner wants it: **polishing by Monte Carlo** as an experiment, not an API:
a bench script that polishes the lesion's chosen 5-point protocol (Nelder–Mead on the Monte
Carlo objective, the noise held fixed), rescores it on new noise over a few seeds, and reports
its gain over choosing; `polish(r)` only if the gain is well above the scores' noise (more than
about 10%; the lesion's scores moved up to 25% between seeds at 10 000 copies).

A search that needs no specialist knowledge, measured on `design-auto-proto` (from `main` at
6affc6e; the owner, 2026-12-24: "measure design prototype above on separate branch"):
bench/design/auto/measure.jl, decisions.md (2026-12-24), no package code. Monte Carlo choosing
among the profile search's starts works without the user's knowledge only if kmf's fits start
from a grid; then it matches or beats the guide's hand recipe in 17–87 s. **Waiting on the
owner**, which of these to build: (1) QMTSIR's and QMTSIREqualR1's kmf, when freed, starts from
a grid, as T1IR's T1 does (a start for when a `Fixed` is freed, beside its bounds; kmf-free fits
then about 5× slower, and their results change where the protocol is poor); (2) `montecarlo(d,
p)` and `montecarlo(r)` start their fits as `fit` does, whatever the scenario says; (3)
`profile = 0.5` by default where it applies (2–6× the search's time; with kmf fixed the same
protocol). The search without the profile can go (never the winner). DKI not measured: its
search over 66 b-values takes hours a start, and its crlb ranked protocols as Monte Carlo did.
Monte Carlo is cheap for SIR (16 protocols in 1–3 s), so polishing by it is affordable. The
profile as a default, over the suite's other designs (bench/design/auto/profiledefault.jl): no
change where crlb holds (4–6× the time), better where a valley is near (T1 at 4 points, the
biexponential), 42–418× slower where none passes (MT: 757 s); choosing by fits never worse, 0–8
s. Proposed to the owner: choose by fits by default (`noise` in ProtocolDesign), and search again
with the profile only where the fits say crlb does not hold for a weighted parameter. Then a
search judged by fits alone (bench/design/auto/fitsonly.jl, the owner: "full MC method without
crlb"): in the lesion, 1.33 against auto's 3.61, 27 minutes; crlb and the profile both rank that
protocol badly. On three more cases (the script's header): 2.7× better than auto's in four
tissues with kmf free, one genuine and one artifact in white matter, 24% worse than crlb's with
kmf fixed. Beyond SIR it gamed the fit in both cases tried (fitsonly_suite.jl). The polish by fits
from auto's pick (the owner's idea, fitspolish.jl): 6–22% better, always genuine, minutes; three
checks catch every gamed protocol (robustness.jl). Waiting on the owner: which goes in the default.

Then built, on `design-by` (from `design-auto-proto` at acb0863; the owner, 2026-12-25: "Build
this API"): `design(d; by = :auto | :crlb | :fits, n = 1000, timelimit = 7200)` and
`ProtocolDesign(...; noise)` (src/design/byfits.jl; decisions.md, 2026-12-25; guide, "Protocol
design", item "crlb checked by fits"). `by = :crlb` bit for bit as before (three designs). Two
changes to the approved plan, from measurements while building (bench/design/auto/byfits.jl):
the fit's starts moved ÷1.3 where ×1.3 would cross a bound, and crlb's pick checked even where
its verdict holds; plus a warning where every protocol compared fails a check, and `r.by` the
returned protocol's stage (`:crlb`, `:auto`, `:refined`, `:fits`). The command line takes
`--by`, `--noise` and `--timelimit`. Not merged: the owner decides. Left as it is: kmf's start
(a fixed 12.5 unless the scenario gives a grid), so a lesion design with kmf free still needs
the scenario's `BestOf` (proposal 1 above).

Derived quantities by draws (branch `crlb-draws`, from `validation` at 1e1b1b6; merged 2026-12-22): the
owner chose draws over a second-order variance (decisions.md, 2026-12-20). Built: `crlb(...;
draws = 2000)` and `propagate` from its result, the default unchanged bit for bit (every crlb
record of the baseline the same; the default's time and allocations the same). Tests: derived.jl
(the draws' numbers, `propagate`, the factorization's scaling, the refusals) and agreement.jl
(against 4000 fits; validation group). The draws' factor is the Cholesky factor of the
correlations while positive definite. Nearby protocols then get nearby draws at fixed rank. Part B,
built after its demonstration (decisions.md, 2026-12-21; bench/validation/dti_dki/design.jl):
`ProtocolDesign`'s `weights` may name a derived quantity, scored by draws (2000) centred on the
noise-free fit plus its second-order noise bias, and `simulate_with` gives a scenario data from
another model, rebuilt under each protocol. Over 108 DKI protocols for AK, that score ranks them as
Monte Carlo does (0.975) and picks its best, where the delta method's pick has 14% more error;
for DTI's FA every way agrees. Searches keep acquisition order where sorting could separate
b-values from directions or noise levels from observations (Codex's review, 7a6c7e0, adopted;
v0.1.0-alpha.1 returns DTI and DKI protocols with b moved off its direction, fixed on `main`
with crlb-draws's merge). Tests include design.jl (the derived
score against crlb's, data from another model against crlb's at two protocols, the refusals, a
search). Not searched: how many points go where (b = 0 images, directions per shell): `d(m)`
compares such splits. The second-order bias rewritten for speed (decisions.md, 2026-12-21): a
DKI AK evaluation with tissue data 134 → 19 ms, the biases unchanged to 7e-15 SD; the draws are
now most of what remains. Both branches merged into `main` (a fast-forward, 2026-12-22; history.md).
Codex's review of e4edcf5 (2026-12-22): one fix, the second-order bias when two parameters'
derivatives nearly align (decisions.md, 2026-12-22), merged into `main` (history.md). A sweep of
the code against CONTRIBUTING.md (branch `code-sweep`, from `main` at 736795e): comments, layout
and names, one wrong figure in the docs (AK's 28% short is 22%), results bit for bit the same
(decisions.md, 2026-12-22); merged into `main` (history.md).

The owner tagged `main` at 8247a0e on 2026-12-20: `v0.1.0-alpha.1`, annotated ("EQUIP 0.1.0-alpha.1:
the first prerelease snapshot for the lab"), CHANGELOG's entry dated the same day. The README's
install lines now resolve it: from a clean depot, EQUIP and MRImages 0.1.0-alpha.1, the trees of
8247a0e (checked on Julia 1.13, without precompiling; CI passed at 8247a0e: EQUIP, MRImages and the
command line on Julia 1 and 1.11). Then: B, validation (above); gate 1 of C, the lab installing
the tag, open. Both under "The audit", below.

Before the tag: the final independent check, by another session, of `main` at d20076e, verdict go
(the owner: "No further review round or refactoring is needed unless there is concrete new evidence
of a release blocker"). It found one more way to count the Rician floor twice, a `RicianMean`
wrapped in another, which now errors (decisions.md, 2026-12-20), fixed on `alpha-final` and merged
into `main` by that session (c964615). Then this session: the docs, with CHANGELOG's alpha.1 date;
and the fix's error message, comments and constructor written to CONTRIBUTING's rules (the owner:
"fix wording and syntax [that] is not consistent with what we have decided").

A fourth session reviewed `alpha-review-2` (c50ec1a) and advised holding the tag: a Float32
signed-model regression in the Rician fit's first pass (the blocker), a `RicianMean` given the
Rician likelihood (a fixed value as a number or a map gave different fits), `ricianbound`'s
advice under magnitude averaging, and a comment. This session reproduced the four, fixed them on
`alpha-review-2` and verified the branch itself (decisions.md, 2026-12-20; CHANGELOG.md's alpha.1
entry); CI passed at ed0cb6e (EQUIP, MRImages and the command line on Julia 1 and 1.11). Merged
into `main`, a fast-forward from 24d87b9 (the owner: "merge into main").

Left for after the tag:
- `ricianbound` at a signal of exactly 0 is refused, the message naming `crlb(...; likelihood =
  :rician)` for unaveraged or complex-averaged data, which gives the same bound there (with
  magnitude averaging nothing takes the null yet). Taking it in would have crlb treat an
  observation without information alike in its covariance and both information matrices (a
  finite σ in its place would count the row in `informationmatrix`): a change to crlb's shared
  sums.
- The tests that match an error message's wording rather than the name or value it is about
  (CONTRIBUTING, "Tests"): up to a few hundred `occursin` checks of text across the suites (not
  all of them on messages), the command line's oldest among them. Those added or touched in the
  alpha rounds match names and values; the rest is a sweep of its own.

The pre-tag review's fixes (9d4dee4's eleven findings) were merged into `main` before it (a
fast-forward to bea0ab8, then 24d87b9; the owner: "merge into main once CI passes"; CI passed at
bea0ab8: EQUIP, MRImages and the command line on Julia 1 and 1.11).

## Done: the outside review's six steps (2026-12-15 to 12-18)

A second session reviewed `audit-cleanup` (accuracy, speed, overengineering, readability, edge
cases, readiness to release: 26 findings, each reproduced here). The owner approved the plan ("Go
ahead with plan"); the decisions in it: decisions.md, 2026-12-15.
1. The small fixes, each with a test (done: decisions.md, 2026-12-15).
2. crlb's Newton steps to the Rician ML optimum recheck the bounds (done: decisions.md,
   2026-12-15).
3. The Rician numerics: the RicianMean fits' speed, `ricianvar` in Float64 at least, and
   RicianMean's whole start on the wrapped model (done: decisions.md, 2026-12-15 and 12-17).
4. Docs: the review's findings 8, 12, 14, 15 and 17, and how the branch's results differ from
   `main`'s (done: decisions.md, 2026-12-17).
5. Tests: five diffusion models missing from the all-model loops; weak tests (rician.jl's text
   check of "0.05", diffusion.jl's `rtol = 0.2`). Done (decisions.md, 2026-12-17), with DKI's
   `fit!` made allocation-free on the way; then crlb's kernel at 22 parameters the same way, the
   dataset fit's allocations explained (its maps and a cache per chunk), and the thirteen other
   SD tests as ratios (decisions.md, 2026-12-18).
   Before step 6, the owner's: crlb's kernel reads as the equations, `@_inlineifsmall` removed
   (decisions.md, 2026-12-18).
6. Then A5 (below), done (2026-12-18): the installs tested, the versions prereleases
   (0.1.0-alpha.1), CHANGELOG.md, the load and compile times measured; then, the owner: "Do both":
   the lab's pulsed-MT protocol in the precompile workload, bench/voxelfit to `experiments`
   (decisions.md, 2026-12-18); then merged into `main` and tagged.

## The audit: the plan (2026-12-04): the code cleaned up first, then validation

**The order** (the owner, 2026-12-04: "I really want to clean up code first. Then work on
validation. Once code is set"): A, below, first; B once A is done. The SIR comparison's design
(route (b), below) is agreed in outline and waits for A.

**A3 done: the MT files (2026-12-05), then diffusion, relaxometry and the rest of src/ (the
file-by-file reviews, 2026-12-10 to 12-14).** sir.jl first, the worked example, which the owner
reviewed; then the other MT files the same way (mpf, now derived; mtr, mtsat, cw, lineshapes,
rfpulses, blochmcconnell, spgr, mamt and the ODE extension): no dates, quotes, timings, bench
pointers or history in the code; lines of at most 100 characters; trap warnings kept, one or two
lines each; authors named, not "his". Comments, docstrings and line breaks only. Every such commit
is checked to change no code: each file parsed before and after, comments, line numbers and
docstrings dropped, a rewrapped message's string pieces joined, the two compared (a script run by
hand, kept in the session's scratchpad; it caught a one-character change in a trial, and a variable
introduced by mistake in the ODE extension). Code found on the way, left for A4 (step 4, below).

**The owner's review of the MT files, file by file** (started 2026-12-05): derived.jl first
(was mpf.jl; SIR's `derived` moved in, MPF's helper beside them: decisions.md, 2026-12-05);
QMTSIREqualR1 stays (decisions.md); unknown names given to `nominal` refused once, in
`_fromderived`, for every model (decisions.md). mtr.jl: Ropele's check as one condition;
mtsat.jl: the protocol check once per call, the voxel's closed forms on their own,
`mtsatcalibration` for the pulsed SPGR models alone. Two rules added to CONTRIBUTING.md on the
way (a function's steps marked by blank lines; a short comment for every function), applied to
derived.jl, mtr.jl and mtsat.jl, and to each file as it is reviewed. cw.jl: the proton's γ, now
`γH`, moved beside `saturationrate` (now rf.jl), whose ω1 every use makes, and made a
constant like π (IrrationalConstants, now in Project.toml), so `signal!` holds the physics
alone; QMTCW keeps its acquisition as given, a type parameter per field, its constructor's
nested ternary gone and its checks commented (decisions.md, 2026-12-05; Project.toml changed:
wait for CI before merging this into `main`). lineshapes.jl: `_slG`'s nested check as one named
condition; the quadrature's steps and two of its lines commented, `2_MAGIC_U` written
`2 * _MAGIC_U`; values, table and speed unchanged. Then lineshapes.jl and rfpulses.jl merged
into rf.jl, in four sections (lineshapes; RF pulses; saturation and inversion; numerics), the
code moved unchanged (decisions.md, 2026-12-05). rf.jl's parts from rfpulses.jl: the stock
pulses' Hann window written once (`_stockpulse`, the envelopes pure shapes); Graham's rate's
two long anonymous functions named (`subtracted`, `bump`); `_rfenergy` a generator, not an
anonymous function unpacking `zip`'s pairs (`mapreduce` over two arrays allocates: QMTSIR's
`signal!` calls it); the stock pulses' and the table's checks as named conditions; steps marked
and the unclear lines commented; pulses, Sm, Sf, the spectrum, the rate, the table and speed
unchanged. Then `blockpulse` moved to the stock shapes (one docstring for the three), `RFPulse`'s
checks and its Float64 commented; the precision policy revised (CONTRIBUTING.md, "Precision";
decisions.md, 2026-12-05) and a one-voxel `derived` made to return the fit's precision. The
stock pulses keep the duration as given; `inversionefficiency` and `_spectrumandslope` made
type-stable for Float32 inputs (a test for the first); `_slGscaled`'s `x / 1.0` explained. rf.jl's
review done. Then (2026-12-06) the constants moved beside their first use (`_PIVOT_MIN`,
`_B0THRESHOLD`, dispersion.jl's 16-node rule) and `_checkpulse` to spgr.jl, its only caller; the
free pool's rotation made clockwise, as the Bloch equation turns protons and as the group's
RotationMf.m does (its design script played the pulse last-first, the scanner in order: the
paper's design maps of Sf were mirrored in B0; Sm is not affected), and the 7 T composite pulse
added, `composite7tpulse` (decisions.md, 2026-12-06; no other result changed). Then rf.jl's
section 4, the super-Lorentzian's G and Graham's rate, rewritten for reading in order (the
owner's request: named intermediate quantities, each step's comment before its code, the
measurements moved to bench/magnetizationtransfer/mamt_excitation.jl and the tests; no new
helpers); results bit for bit but Graham's rate (within 6e-16), speed the same. Found then
and fixed: with the super-Lorentzian's singularity exactly on a grid frequency, ±(k + ½)/(16·T)
(B0 = 531.25 Hz with a 1-ms excitation, outside Graham's table), the rate was −Inf and QMTMAMT's
signal NaN; the integrand's limit, 0, now (tested). Then blochmcconnell.jl the same way, with
the five points proposed for it: the tools in subsections 2a-2c, each Padé degree's polynomials
written out before its code, the operators written as the header's equations, the measurements
left to architecture.md and the bench files. Two type fixes with it: the ODE path's sample
times a vector for any K (a range, or an empty vector for one sample, before: the owner agreed),
and `_expaffine`'s NaN, for a generator that is not finite, in the generator's type (a Float64
in a Float32 fit before, so Float32's `_expaffine` inferred a union; tested). The compiled code
the same in Float64 and with dual numbers, and their results bit for bit (every function, the
MT signals, Jacobians, Hessians and fits; the ODE path too); speed the same. In Float32 the
played pulse's map is compiled as Float64's now, the compiler fusing other multiply-adds: within
3e-7 (a few of Float32's last digits), QMTSledPike's Float32 fits within 4.4e-6, QMTMAMT's
unchanged; a 200-segment map 13% faster in Float32.

Then spgr.jl, in two commits. First its readability, with the points listed for it:
`_pulsedspgr`'s MT-pulse checks as four checks that each state their whole condition, before
the work; QMTSledPike's Sf an `if`/`elseif` block (a named condition: the table was built for
this image), the excitation's rate, net flip angle (mamt.jl's `_netflip`, no longer summed
inline) and duration in one `if` block, the cached recoveries in `if` blocks, the free pool's
saturation named; QMTRamani's steady state with its formula; `_SfTable` in numbered steps, its
check a loop; `_b1eperdegree`, `_fwhmfraction` and `_acquisitionviolation` with named
quantities and loops; the failed-table warning without its timing, the tables' measured
accuracy left to the tests. Results bit for bit (signals in Float64, Float32 and a Float32
model, Jacobians, fits, the tables, the helpers, the constructors' messages), but for 3 of 343
Hessian values, one rounding step apart (3e-16): in one process the same new file gave the old
values in one run and these in another, so the compiler's order of work, not the change, sets
them. Speed the same (old and new in one process, three runs: each version's best within 1%
on every path; between runs the copies swung by up to ±33%, the same code included).
`_sledpikesf` inferred, each of its variables one type, in Float64, Float32 and dual numbers.
Second, the acquisition kept as given (decisions.md, 2026-12-05), as QMTCW's: `_pulsedspgr`'s
`per` one ternary and the length check, no conversion to Float64; a type parameter per field in
QMTYarnykh, QMTRamani, QMTSledPike and QMTMAMT; plain `γH` in their `signal!`s, and QMTMAMT's
two other lines that assumed a float acquisition (−2π·Δ with π in Δ's type, not B1e's, an
error for integers; the excitation's time in TR's floating-point type). Results bit for bit
(Float64, dual numbers, a Float32 model: signals, Jacobians, Hessians, fits); an integer
acquisition gives the Float64 signals and Jacobians exactly, a Float32 one a converted model's
(tested). A Float64 acquisition with Float32 parameters, which no fit takes, moves within
4.5e-7: γ now in the parameters' precision. Speed the same. Third, a fix found in the first
(the owner agreed): a Float32 fit never used QMTSledPike's Sf tables, since `_with_precision`
converts tm (and B1e, when made from `mtflip`) to Float32, no longer equal to the table's
Float64 key (Float32(0.012) ≠ 0.012), so every signal played the pulse's samples, in Float32.
The keys are now compared in the acquisition's floating-point type (tested: tables replaced by
Sf = 0, the Float32 model's signals are the Float64 model's). For a Gaussian MT pulse, a
Float32 signal 23× faster (115 to 5 µs) and its Jacobian 39× (778 to 20 µs); more accurate
too, as the samples played in Float32 lost 1.5e-4, the table (evaluated in Float64) 7e-7. The
Float32 fits of the four tabulated models in the recordings: within 4.9e-7 of the Float64
fits, from up to 1.1e-3. Float64 results bit for bit.

Then mamt.jl's readability: the QMTMAMT constructor's acquisition named (no `f[1:6]...`
splat), its excitation kind an `if`/`elseif` block (the nested ternary), its extension check an
`if` block; `_acquisitionviolation` a loop, as spgr.jl's; the instant excitation's map with Sm
named; the played excitation's and the MT pulse's amplitudes, saturation and offset named inner
functions and quantities (no long anonymous functions in `signal!`); the excitation's map
remade in an `if` block, as the recoveries; the signal's last step named; `mamtsegments`'
threaded signals a function, its search `all(passes, k:k+2)`; `_resegmented`'s symmetry an
`if` block (it was `cond && for`), its overlaps and result named; `_withmtpulse` with the B1e
ratio named; blank lines between steps. Results bit for bit (signals in Float64, Float32 and a
Float32 model, Jacobians, a Hessian, fits, `:continuous`, the helpers, `mamtsegments`' choices
and messages, the constructor's messages); `signal!`'s compiled code the same instructions in
Float64, Float32 and dual numbers (only its stack slots in another order), inferred and
allocation-free; speed the same (old and new in one process, alternating: every path within 3%).

Then pulsed MT's two sequences and its files (decisions.md, 2026-12-07): spgr.jl split by
approximation into pulsedmt.jl (what the interleaved models share), yarnykh.jl, ramani.jl and
sledpike.jl, beside mamt.jl; `_pulsedspgr` now `_interleavedacquisition`, `_playedpulses` the
pulses alone, the TR rule one function (`_interleavedviolation`); QMTRamani's docstring says
how to use it for a train. Results bit for bit. The train models: "Open: magnetization
transfer", item 6.

The owner (2026-12-06) wants that readability throughout EQUIP: CONTRIBUTING.md, "Code that reads as
its mathematics". The plan: file by file, folded into the review, each with its results checked bit
for bit (or to rounding, stated) and its speed measured old against new in one process, one commit
per file for the owner to read: the MT files first (blochmcconnell, with its five points; spgr,
mamt; rf.jl, mtr, mtsat and cw were already done, the owner, 2026-12-07; sir.jl, the worked example,
already reads so: the owner agreed, 2026-12-06); then the numerics (numerics/tables.jl,
models/rician.jl), diffusion (dispersion.jl's Watson series first, then noddi, dki, dti, smt),
relaxometry, the fit (levmar, loglinear, rician, statistics), the errors (crlb, derivatives,
montecarlo, sweep), design (search, design), and last the plumbing (interface, setup, io), where
there is less mathematics. The MT files' readability is done (2026-12-07), and pulsed MT's
organization and names settled (above); MT closed (the owner, 2026-12-07: "i think mt is done"),
with CI green at aedc2d9 and the validation group run on `audit-cleanup` (80 of 80; CI runs it only
on `main`). Next: relaxometry (the owner, 2026-12-07), before the numerics and diffusion. Its first
file is a trial (the owner, 2026-12-07, torn between the built-ins' one style and the macro, which
suits forms that are the same model written twice): t1_sr.jl with each form written with
`@mrimodel`, its own equation in T1 or R1, in place of the time form converting and calling the rate
form. R1SR's fits are the same; T1SR's within the solver's tolerance (2e-8), its signals within one
rounding step, its fits 1–15% slower (four runs; it divides by T1 at each observation); the length
check's message now the macro's. The owner liked it (2026-12-07: "I really like these"; the bounds
stay as defaults in builtin.jl, each docstring saying how to widen them), so the other files follow:
t2_decay.jl and t2_biexp_decay.jl done the same way (rate forms bit for bit; time forms within the
solver's tolerance, 9e-8, the same iterations, 8–13% slower; `:loglinear` and `relabel` work
unchanged; `relabel`'s chained condition now one named condition). Then t1_ir.jl and t1_mfa.jl
(2026-12-08), after two points from the owner. An option whose default is `true` or `false`
(`magnitude`) is now a `Bool` field in a macro model, as in hand-written ones; the command line
reads it so. One TR or TD is filled into a vector by a one-line method after the macro, as before.
Rate forms bit for bit, time forms within the solver's tolerance (4e-8 in Float64; 0.004 CRLB sd in
Float32), 7–8% slower; no method ambiguities. Relaxometry is all macro-written now (decisions.md,
2026-12-08). Found on the way: since T1SR, `newmodel` on a built-in wrote a file that did not load
(it used EQUIP's `_TMIN`, `_t1grid` and Statistics' `mean` without importing them); it now imports
each by name, and every relaxometry model written out loads in a bare module with the same fits
(T2BiexpDecay's up to its `relabel`, a hook not written). The macro now fills (tried on t1_mfa.jl,
kept for all, the owner, 2026-12-08: decisions.md): its constructor repeats an acquisition field
given as one number once per observation, so a design can vary it; the fill lines are gone from
t1_ir.jl and t1_mfa.jl, and `newmodel` writes the same constructor out (a written-out T1IRTD given
one TD: the same fits). Then the relaxometry files' comments brought to CONTRIBUTING.md, section 4
(2026-12-08; code and docstrings unchanged, checked on the parsed code): the measurements, dates and
history out of the headers (docs/design.md keeps them), each header's assumptions in (the owner:
perfect spoiling for MFA, T2* folded into M0 "along with receive gain etc - this is always case for
M0", said once in builtin.jl), and the T1 and T2 bounds' comments in builtin.jl without dates and
quotes (`_DMAX`'s waits for the diffusion pass). Citations from the owner's list (the qMRLab T1
chapter, qmrlab.org/mooc/t1-mapping): MFA Fram 1987 (fitted to the signal, not linearized), the
long-TR IR form Hahn 1949 and Drain 1949, the TD form Li 2010, saturation recovery Pykett &
Mansfield 1978; T2 decay none. Diffusion next, before the numerics (the owner, 2026-12-08), starting
with the three models with one equation per observation: ADCDecay, ADCKurtosis and IVIM now written
with `@mrimodel` (decisions.md, 2026-12-08), their fits the same bit for bit, at the same speed.
Their comments then brought to the standard (2026-12-08, the owner: "do all of those and check
refs"; code unchanged, checked on the parsed code): each header with its equation, citation and
assumptions (IVIM: f the signal fraction at the TE, rising with TE; ADCKurtosis of
direction-averaged data not DKI's mean kurtosis), `_DMAX`'s comment in builtin.jl without dates and
quotes. The citations checked on PubMed, whose search API answers through www.ncbi.nlm.nih.gov
(already allowed; `/entrez/eutils/esearch.fcgi`, `esummary.fcgi`, `efetch.fcgi`): ADCDecay's Le
Bihan 1986 added; Pekar 1992's abstract is on the precision of f, so it now supports that sentence,
not the segmented fit; Stejskal & Tanner not added (not in PubMed, Crossref blocked). The rest of
the three files then (the owner: "finish those files"): IVIM's `relabel` and `datastart` to
CONTRIBUTING.md, section 5 (named conditions in place of mixed `&&`/`||`, blank lines between the
steps, the weighted line's sums explained), its option listed as one, ADCDecay's bound sentence;
IVIM's starts (200 000, both precisions, every fallback), `relabel` and fits identical, bit for bit,
no allocation. Then `iso` kept for the multi-compartment models (decisions.md, 2026-12-09): IVIM's
signal in exponentials, as its paper writes it, bit for bit; the examples follow. Then SMT (the
owner: "i want to do smt next"): its three models with `@mrimodel` (decisions.md, 2026-12-09), the
header's assumptions from Kaden 2016 and Devan 2020, both read in full on PMC (`efetch.fcgi?db=pmc`
through the same host; Devan's Tables 1 and 2 match the presets and protocols), the citations'
volumes and pages (Zhang 2012, Veraart 2018, McKinnon & Jensen 2019, Bagnato 2019), the D_ax bound
cited to Kaden; SMTFreeWater's free-water fraction renamed `viso`, as NODDI's; two diffusivity
bounds, `_DFREE` (3.05e-3, free water's) for the intrinsic ones and `_DMAX` (4e-3) for the apparent
ones (decisions.md, 2026-12-09); smt.jl's order (the models, then `sphericalmean`, then the
protocols); the hand-written fills (QMTSIR, QMTSIREqualR1, QMTCW) as inner constructors with
`_fillacq`, now in interface.jl (decisions.md, 2026-12-09); DTI and DKI (the owner: "lets do dti
next", then dki): their assumptions and citations, written by hand as a pair on the shared tensor
weights, after a day with DTI in `@mrimodel` and DKI's macro form measured 13–20% slower
(decisions.md, 2026-12-10). The nested `ntuple`s and `map`s in `_symeigen` (dti.jl) and DKI's
`fromderived` written as named steps (the owner, 2026-12-10: "talk about nested maps"), then as
local functions and broadcasting, with the three `map(...) do` blocks (dki.jl, template.jl,
montecarlo.jl): CONTRIBUTING.md section 5's "named inner functions" (the owner: "I find map do
with large anonymous functions harder to read"); results identical. DKI's truth from MK, AK and
RK: AK and RK directly, MK by linearity, refused for an isotropic D, `DKI_CSF` given by MKT = 0
(decisions.md, 2026-12-10). Gradient directions for several shells: each shell's own set,
measured against sets interleaved across the shells and nested ones (decisions.md, 2026-12-10).
directions.jl to the standard (its header's history out, the docstrings rewrapped and completed,
the force a local function, broadcast: the same sets, bit for bit), and `directionset` renamed
`uniformdirections`; `cond(c)` with J₀'s columns scaled to unit length, not by the true values
(decisions.md, 2026-12-11). compartments.jl and multicompartment.jl to the standard (comments,
docstrings and layout; `_upperdirection`'s condition named; checked again after `@hoist`);
`_meanexp`'s series below 0.005 (decisions.md, 2026-12-11); `function stick end`'s explanation
moved to CONTRIBUTING's pitfalls (a blank line or a comment drops a docstring). dispersion.jl
and noddi.jl to the standard, and the four NODDIs made two, WatsonNODDI and BinghamNODDI, each
with the option `extraneurite = tensoraverage` (new, in dispersion.jl) or `zeppelin`, a function
as QMTCW's `lineshape`; the command line takes it by name (decisions.md, 2026-12-11); then
dispersion.jl's layout gone over again (blank lines and comments; `tensoraverage` beside each
distribution's tensor, `_binghamaxes` beside `bingham`), and `newmodel` writing a definition's
docstring once, as it is (its signature had been written twice). Open there:
the angles from a unit vector, written out four times (multicompartment.jl twice, noddi.jl
twice), a helper beside `fiberdirection`; BallStick's `f` beside SMT's `vax` and NODDI's `vic`
(Behrens writes f). Work left to the compiler to hoist (the owner, 2026-12-11): it moves
arithmetic out of a loop, not function calls. QMTMAMT's lineshape now once per image
(decisions.md, 2026-12-11); blank lines between steps in mamt.jl, blochmcconnell.jl and
sledpike.jl. The T1 models stay as they are for now, on the roadmap to revisit (decisions.md,
2026-12-11; "Recorded, not ranked", below). `@hoist` added to `@mrimodel`, and StickZeppelin,
StickZeppelinBall and BallStick made with it, the same as by hand bit for bit and as fast
(decisions.md, 2026-12-11); template.jl's comment on the compiler corrected with it. Then src/models
gone over once more for layout and comments (2026-12-11): blank lines between steps, a comment above
each function, two timings out of interface.jl's comments, mixed `&&`/`||` checks named and
three nested ternaries made `if` blocks (interface.jl, macro.jl, template.jl; newmodel's files, the
models' display, the error messages and the macro's expansions identical to before). rician.jl
is left for the numerics, which it belongs to (history and dates in its comments, two nested
ternaries). bench/speed.jl against `main` after it (2026-12-11, two rounds each, 4 threads): as fast
within the container's noise, except the time forms' division at each observation, accepted
with relaxometry's `@mrimodel` (decisions.md, 2026-12-07): T2Decay's and T2DecayOffset's fits
11–16% slower there, 7–9% measured again in one process (decisions.md, 2026-12-11: kept); the
rate forms, QMTSIR, crlb, the sweep, Monte Carlo, leakage and the design unchanged. Then the
numerics' comments and layout (2026-12-11: tables.jl, quadrature.jl, inner.jl, duals.jl,
rician.jl; dates, timings and bench pointers out, the reasons pointing to design.md; Simpson's
weights once, `_simpsonweight` in quadrature.jl; the Rician values bit for bit). Then the
numerics' structure, item 6 below: the Bessel functions keep their own Chebyshev code (tables.jl's
measured slower in fits), moved from rician.jl to src/numerics/bessel.jl unchanged (2026-12-11,
decisions.md; the values bit for bit). Then the ranges (2026-12-12): one rule, stated in
tables.jl's header, and `_intable` for the three quintic tables; the Rician R table, the one that
took NaN into the table, now sends it to its expansion, its 40 and expansion written once; every
value bit for bit (decisions.md). Then the lists (2026-12-12): builtin.jl's model files one line
each under relaxometry, diffusion and MT; EQUIP.jl's exports grouped by section and numerics a
layer of its own (layout only: the same 158 names, the same statements in order). Then the
file-by-file review of the files the model files' review left (the owner, 2026-12-12: interface.jl,
macro.jl, template.jl, rician.jl): interface.jl done (its header an outline, Free's error and
printing beside it, a heading for what a model defines, MRIModel's example with its `import`
line, `_isstart` and `_tofloat` named, the display's condition named; behaviour the same: roles,
their errors and printing, the display, resolve's errors). The export split (item 2, below)
done the same day (78 exported, 81 public; decisions.md). macro.jl done: its header an outline of
what the macro writes, the file top-down (the macros, `_mrimodel`, reading the definition, the
expression helpers, the functions the generated code calls), the two largest pieces of
`_mrimodel` its own functions (`_mmstruct`, `_mmsignal`), `_isnamed` shared by `_mmcalls` and
`_ishoist`, `_mmhoisted` renamed `_mmhoistline`, `_mmrole`'s unused argument gone, the docstring
examples with their `using EQUIP:` lines; the generated code the same for every `@mrimodel`
definition (92 cases: the built-in models, the tests', the misuse errors, `newmodel`'s files).
template.jl done: its header with what is in the file, `_mrimodel_source`'s fallback moved to
macro.jl, `_writemodel`'s five macro-only arguments keywords and two of its steps their own
functions (`_fieldlines`, `_docblock`), `_roletext` an `if`; the written files' comments above
their lines (54 lines over 100 characters in the 39 files checked, 10 now, all from the models'
own names), their internal names (`_TMIN`) marked as such; the written code the same for every
file (39: the built-in `@mrimodel` models, the tests', four blank ones); and the written
constructor's count named `nobservations`, which no longer overwrites an option or field `n`.
rician.jl done: its header names what the fit and crlb use, titled sections, the switch to the
expansions (A/σ = 1000) and the quadratures' grid each written once, `ricianmean`'s stale reason
for the switch corrected (the Bessel series cover [8, ∞); the expansion is exact to rounding
there), values bit for bit (the mean, variance and information with their derivatives, R's
table, the ratio, the moments, RicianMean's signals); and two fixes: `RicianMean` refuses σ ≤ 0
and averages ≤ 0 (a wrong mean without a word before), and passes `fromderived` on (`nominal`
of a RicianMean took no MPF). The four files' review is finished. Next:
validation, by the plan; item 6's package choice (DataInterpolations for the quintic tables)
stays the owner's, deferred.

Then the owner asked to finish src/models first (2026-12-12), three items. (1) The time forms
call their rate forms, done: a body may call another `@mrimodel` model by name
(`T2Decay(TE; S0, T2) = R2Decay(TE; S0, R2 = 1 / T2)`), the equation in one place; rate forms bit
for bit, time forms by rounding, their fits 5–10% faster (decisions.md, 2026-12-12). (2) Eight
anonymous functions and nested maps in src/models made plainer, done (the owner: fine in places
like interface.jl, sparingly). (3) A final audit of src/models, done: docstring examples that
bring in the public names they use, one style of section heading, comments with history or
plans, builtin.jl's header since `@hoist`, two unnamed mixed conditions (decisions.md,
2026-12-12, "src/models' last pass"). src/models is finished. KomaMRI.jl's layout in several
packages and its versioning, discussed: its versioning rules adopted (CONTRIBUTING.md, "Versions
and releases"), no other change; the owner will revisit the layout after the full audit
(decisions.md, 2026-12-12, "Versioning"). The Bessel functions' derivatives at x = 0 and just
above (the owner's review): i1'' was −1.5 at 0, and lost digits just above; now the series of
I₁(x)/x below 1e-3, results otherwise the same bit for bit (CONTRIBUTING.md, section 6).

src/fit reviewed (2026-12-13; decisions.md): the ten files to the standard, results bit for bit;
`_spec` in named steps; one `_check_roles` for fits and scenarios (a fit's bounds error names the
parameter); "on the roadmap" out of two errors. Then a second pass for the owner's checks (comment
length, blank lines between steps, no needless nested maps or anonymous functions): long comments
cut to their reasons, blank lines added, `_firstvoxel` for the three `map(x -> _pick(x, 1, T),
...)`, named locals in `_movable` and `_check_roles`; results bit for bit. src/sim reviewed
(2026-12-13; decisions.md): the four files to the standard, with the same three checks; `_noisy` for
the noise draw; `ricianbound` checks its averages. src/errors reviewed (2026-12-13; decisions.md):
the nine files to the standard, with the same three checks; one Cholesky inverse (the fit's
`_cholinverse`); `_quantityerrors` for the derived quantities' errors; the `vary` error message no
longer suggests the pairs form; five displays share `_print_table`. src/design reviewed (2026-12-13;
decisions.md): the three files to the standard, with the same three checks; `_drawnot`; each
objective's methods beside its type (search.jl's header lists them); `ProtocolDesign`'s constructor
in named steps; `_perpoint` (an `acquisition` field of Bools refused). crlb's review (2026-12-13;
decisions.md; the owner's four questions): `:ml` with something fixed wrong now at the likelihood's
pseudo-truth (`_mlpseudotruth`, about 20 ms for 32 images), checked against montecarlo near the
floor; `:wmean` with something fixed wrong NaN, montecarlo its reference (the owner: "keep NaN for
:wmean"); a protocol with a parameter on its bound scored `Inf` in a design, a truth on a bound
refused; the docs on Rician noise, averaging and Box against Cox–Snell. src/io reviewed (2026-12-14;
decisions.md): the four files to the standard, with the same three checks; `_maplist`; a sidecar
value that is neither a number nor a list named in its error; crlb's `@_piece` renamed
`@_inlineifsmall`. That finishes src/. A2's rest done (2026-12-14; decisions.md): the
refusals removed, `mamtsegments` tested against `rf = :continuous`, the docstring examples
runnable given the user's data, and an example for each of the 37 public names that had none.
A4 done (2026-12-14). Next by the owner's order: A5, then validation; each gets
the same three checks.

From here the owner makes small, cosmetic edits in github.dev, on `audit-cleanup`; the session
pulls them (CONTRIBUTING.md, "Working on a change") and checks them: whether the parsed code
changed or only comments and layout, the 100-character lines, and the tests where code changed.

The findings (main at b5dcfd6): the physics reads well (the MT `signal!` methods are sequences
of named operators); the density is around it. src/ has 15,659 lines (7,245 of code), 261
`throw` checks, ~140 lines quoting timings, 64 dated comments, 29 pointers into bench/, 133 lines
over 110 characters, 164 exports; bench/ 91 scripts; design.md 10,767 lines. Examples: keywords
taken only to be refused (`ProtocolDesign`'s `noise`, `averaging`, `vary`, `uncertain`;
`_noise_refused`); errors written to teach (errors/derivatives.jl, the `fit`, `fits`, `starts`
keywords); the same check in two or three places (no free parameters, lower above upper, `snr`
or `σ`); `Free`, `Fixed` and `BestOf` converting to Float64; `_spec` (fit/setup.jl, 105 lines,
six jobs) and `ProtocolDesign` (80); `mamtsegments`; two Chebyshev implementations. The `T(...)`
conversions in the solver stay: they keep a Float32 fit in Float32.

The owner's question behind it (2026-12-04): a path toward sharing EQUIP and starting model
validation. The finding that matters most: no model has passed validation.md's stage 2 (no
comparison with reference software run), while the work since 2026-11-28 went into more qMT
variants; the repository is already public (MIT). So the cleanup is bounded to what testers touch
and to the model files the owner reviews against the papers. (Proposed with validation in
parallel; the owner chose the cleanup first, above.)

**The owner's decisions** (2026-12-04 and -05), which amend A–C below, are in
[decisions.md](decisions.md): the cleanup first, the feature freeze, the flagships, SIR's
comparison by route (b), `mamtsegments` checked against `rf = :continuous`, `tuning` and
`rf = :continuous` kept for now, design.md frozen.

**Standards: CONTRIBUTING.md, approved by the owner (2026-12-05)**, after markup section by
section (conditions, the math as the paper writes it, where the checks go, exports and
`public`, the owner's rules from CLAUDE.md, the test pitfalls). CLAUDE.md's Style and Tests
sections are now a pointer to it; CLAUDE.md keeps what only sessions need. A1 done.

**SIR validation, stage 2: route (b)**: the design proposed in the session of 2026-12-04 (the
three steps: signals, matched fits, each tool's defaults; the 4-, 5- and qMRLab's 25-point
protocols; the four SIR tissues and a random spread; bench/validation/qmtsir/), to agree with
the owner once the cleanup is done. Open for then: the lab's MATLAB fitting function, qMRLab
installed, the Optimization Toolbox (qMRLab's fit needs it).

**A. On `audit-cleanup`, in order.** Every code change checked as CLAUDE.md says for refactoring
(starts and fits of every model in both precisions, bench/speed.jl before and after; the suite's
allocation and inference checks); the hot paths (`signal!`, `levmar`, `_crlb!`) get layout and
names only, unless a change is measured.
1. **Done (2026-12-05): CONTRIBUTING.md, approved.** The rules as first proposed: a check stays where without it the result is silently wrong
   (ties, `:loglinear` at a bound, per-image lengths) or the error comes from deep inside with no
   clue what to fix (files, geometry); it goes where Julia's own error says the same (an unknown
   keyword, a broadcast's `DimensionMismatch`, `PosDefException`, a `MethodError` at the call) or
   where it only teaches. Comments carry no dates, timings or bench pointers (git keeps them; a
   decision without its design.md entry gets one, else the comment is deleted, not moved). Lines
   of at most 100 characters, one keyword per line; a setup function doing several jobs split
   into named steps.
2. The interface, before any polish: exports for ordinary work, the rest `public` (done
   2026-12-12: 78 exported, 81 public, decisions.md); the keywords that only
   refuse removed; `mamtsegments` checked against `rf = :continuous` (the owner's decisions,
   above); the exported names' docstrings (signature, units, an example that runs). Done
   2026-12-14 (decisions.md), the public names' examples too. `γH` (the
   proton's γ, rf.jl) `public` with a docstring (the owner, 2026-12-05; done 2026-12-12), as are
   `saturationrate` and the lineshapes.
3. The model files to mtr.jl's standard: done. MT 2026-12-05; diffusion and relaxometry in the
   src/models review (2026-12-10 to 12-12); then fit, sim, errors, design and io (12-13, 12-14).
   Comment-only commits checked by diffing the code with the comments stripped.
4. Checks and conversions at the user's boundary: done (2026-12-14; decisions.md). Every
   model's `signal!` and every reader of stored data inferred and allocation-free (Float64,
   Float32, duals of each; `_rfenergy` now a loop); the 72 checks of the five boundary files
   under rule 1 (one repeat removed, `Scenario` and `init` share `_noisemodel`); conditions
   named; `acquisition`'s and `scantime`'s messages kept. MRImages and the command line then
   had the same review (2026-12-15; decisions.md): layout and comments, helpers for what was
   written twice, `equip crlb` and `equip montecarlo` refusing design's weights by parameter,
   and counts and seeds refusing anything but whole numbers.
5. Ready to install, done (2026-12-18; the measurements in decisions.md). Done: installing from a
   clean depot on Julia 1.11 and 1.13 (a tag's address, the README's two lines, as 1.11 needs
   MRImages added first; `] dev`; the command line from a clone); the versions, prereleases until
   EQUIP is public (CONTRIBUTING.md, "Versions and releases"): all three 0.1.0-alpha.1, EQUIPCLI's
   `EQUIP = "0.1"`; CHANGELOG.md, its first entry what differs from `main`; `using EQUIP` 1.45 s
   (Optim's share 0.24 s) and precompiling 130 s; the first fits against `main`'s (T2Decay 10 ms,
   once a session). Proposed with the versions, no change made: Optim kept, T2Decay's 10 ms left.
   Then, the owner: "Do both": (a) the lab's pulsed-MT protocol in the precompile workload, its four
   models (QMTYarnykh, QMTRamani, QMTSledPike, QMTMAMT) fitted as the lab fits a dataset:
   precompiling about 150 s, their first use in a session 0.1–2.2 s instead of 1.6–13 s; (b)
   bench/voxelfit (cited nowhere; it needs the archived one-shot version to run) moved to
   `experiments`, the other 90 bench/ scripts, cited by the decisions they measured, kept. Then
   merged into `main` and, after three more reviews, tagged `v0.1.0-alpha.1` (2026-12-20).

Deferred until validation is under way: the internals of crlb, derivatives and search; one
Chebyshev implementation (the Rician fits' hot path, so with its benchmark). (design.md, also
deferred here, was frozen on 2026-12-05: decisions.md.)

**B. Validation, once the code is set** (the owner's order, above; validation.md's stages).
The flagship families, one per area and the lab's own: `QMTSIR`; pulsed qMT on the lab's
11-image protocol with `T1MFA` (its R1); `T1IR`; `DTI` and `DKI`.
1. Stage 2 on simulated data against reference software: DIPY (Python, can run in a cloud
   session); qMRLab and the lab's MATLAB (`qmt_sirfse`, `qmt_spgr`, `vfa_t1`,
   `inversion_recovery`: MATLAB on the owner's computer, the data and the comparison made here).
2. Stage 3 on the lab's data for the flagships.
3. EQUIP's own claim: crlb's predicted SD against the SD of repeated scans (a phantom scanned
   5–10 times with the SIR or pulsed-MT protocol, at the measured SNR).
4. Polarity restoration as a second route for magnitude inversion recovery, beside the magnitude
   and Rician fits (decisions.md, 2026-12-20; design.md, "Polarity restoration"): restoration
   for each protocol, first QMTSIR's four- and five-point protocols, compared by bias, precision,
   convergence and the ambiguity of the sign choice (PSR with kmf fixed), in a Monte Carlo that
   restores the signs inside each trial; and the tissue ranges in which the expected signs hold.
   With TD varying by TI the sign can change more than once in TI order, so one zero crossing is
   not enough there. Restored data go to the `magnitude = false` forms by least squares; the
   Rician likelihood stays on the measured magnitudes. Nothing changes in the code before then.

**C. Sharing, in gates.** Gate 1, the lab (after A5): lab members install v0.1.0-alpha.1 and fit
their own data (stage 3), issues on GitHub. Gate 2, invited testers (the flagships past stage 2, one
past stage 3): the README gives each model's stage and its known limits. Gate 3, public: MRImages
registered first, then EQUIP (the General registry needs every dependency registered; a path source
will not do); a Zenodo DOI; a JOSS paper and/or an MRM paper (B3). No new models or options until
gate 2. Before registering, decide (the owner's, recorded 2026-12-15): the command line uses eight
internal names, `EQUIP._found`, `_BIDS` and `_rows`, and MRImages' `_isnifti`, `_ismat`,
`_readheader`, `_matpath` and `_matloaded`. From the first release, under the versioning rules, an
EQUIP 0.1.1 that changed one would break EQUIPCLI 0.1.0, which accepts any EQUIP 0.1; harmless while
all three install from one commit, as the prereleases do. Either make those names public, or pin the
command line's compat to exact versions.

**Done on `audit-cleanup`, from another agent's handoff** (observed at a4e1ddb on Julia 1.11.9):
- cli/bin/equip ran `julia -m EQUIPCLI`, which Julia 1.11 does not have (1.12 added it), so on
  1.11, which EQUIPCLI declares, every command failed ("unknown option `-m`"); now `-e` and
  `--`. A test runs the launcher itself, on the Julia running the tests (`--help` and a fit);
  checked on 1.11.9 (CI and here) and 1.13.3.
- Nine allocation checks failed when the tests run directly on 1.11 (CI's 1.11 job, Pkg.test,
  forces the bounds checks and so skips all of them). Seven measured from a test set's scope,
  where 1.11 counts boxing the call's result: now inside functions. Two were real: leakage's
  kernel allocated 3536 bytes a call, a closure capturing `T = Float64` as a `DataType`; fixed,
  with an `@inferred` beside the check that CI's 1.11 job does run. CLAUDE.md, Tests: both
  pitfalls.

The earlier 9-step plan (this session, before the owner's MTR and MTsat cleanup), mapped: its
CLAUDE.md rules (A1), validation-only options (A2), API (A2; its layering rule is already EQUIP.jl's
include order, nothing to add), comments (A3; its docs/internals.md dropped: deleted, not
moved), docstrings (A2), dependencies (A5), bench (A5), docs (deferred), release (A5, C).

## Handoff: the audit session (2026-12-04)

**What it is for.** The owner's plan once the last two MT items were done (MTsat with its B1
corrections, and a check of QMTMAMT's simulation and fitting; both merged 2026-12-04): a session
to audit and clean up EQUIP toward a version for testers outside the lab, the documents and the
level of the comments first. Ask the owner for the audit's scope and order before changing code;
merges only when the owner says (CLAUDE.md, Working agreements).

**Where `main` stands.** `main` (a8762b6, 2026-12-04) holds everything; no work in progress on
any branch. Checked: Pkg.test 3810 (unit + integration) and the validation file `agreement` (16)
locally; CI passed on `main` at a8762b6. The last session's work, merge by merge with its checks:
history.md, the entries of 2026-12-04; the reasons: design.md items 5 and 6.

**The owner's preferences from the last sessions, to carry into the audit** (CLAUDE.md, Style,
has the rules in the owner's words; design.md item 5, "Julia's promotion, the essential checks
only", and item 6, "`saturationrate`, the rate shared", the cases that set them):
- Simple and readable before clever or defensive: the smallest change that serves the goal.
- Calculations on images (MTR, MTsat and their corrections): each one's equations in its method
  for numbers, broadcast by its method for arrays; Julia's own promotion, broadcasting and errors;
  only the checks for invalid voxels and singular calculations (NaN), with one `oftype(result,
  NaN)` so dual numbers and broadcasting keep one type; no validation of every possible input.
- Fundamental physics shared once many models compute it alike (`saturationrate`, in five-plus
  models); each model's own equations stay in its `signal!`.
- Interfaces: a required argument positional, not a lone required keyword
  (`b1correctedmtsat(MTsat, B1, C)`); names that say what the values are (`indices`, not
  `images`); code laid out to read (one keyword per line, named inner functions, an `if` block
  rather than a long `&& ||` chain).
- Comments say why, once: a file's header and its docstrings not repeating each other.

**Candidates for the audit, found and not yet done:**
1. Comments and docstrings: done for all of src/ (A3: MT 2026-12-05; the rest 2026-12-10 to
   12-14).
2. Documents: design.md is long (its index at the top gives each item's status); the guide's MT
   sections grew with each change; README.md's front page against the guide.
3. The same simplicity elsewhere: input validation and type conversions outside mtr.jl and
   mtsat.jl were not reviewed against the owner's preferences above.
4. bench/: bench/magnetizationtransfer/ holds many scripts (ten mamt_*.jl), each a dated record
   of a measurement with its EQUIP references current; keep, consolidate or archive them, the
   owner's call. A benchmark framework with a stored baseline: design.md item 21.
5. Known code items, the owner's to decide: `propagate(m, θ, g)` differentiates every parameter;
   crlb's second order on QMTMAMT compiles for 171 s on its first call (nested dual numbers through
   `_expaffine`).
6. **The numerical tables and series: review as one** (the owner, 2026-12-04: "feels like a mix
   and hodge podge"). What there is now:
   - one variable, quintic Hermite (`_QuinticTable`, src/numerics/tables.jl): the
     super-Lorentzian's G (rf.jl, `_SL_TABLE`), the Watson stick's kₗ(β)
     (diffusion/dispersion.jl, `_STICK_TABLE`), the Rician R(s) (rician.jl; a four-point
     Lagrange table until 2026-12-03);
   - several variables, Chebyshev series read by Clenshaw's recurrence (`_chebcoefficients`,
     `_chebeval`, src/numerics/tables.jl; nodes from FastGaussQuadrature): Graham's rate in (T2m,
     B0) (rf.jl, `_GrahamTable`, built per excitation) and Sled & Pike's Sf in (T2f, B1, B0)
     (sledpike.jl, `_SfTable`, built per image when the model is made, checked to 1e-4, else Sf from
     the pulse's samples);
   - a second, separate Chebyshev implementation for e^(−x)·I₀ and e^(−x)·I₁ in place of
     SpecialFunctions' `besselix` (Rician fits 7-105× faster): `_chebcoeffs` (its own nodes) and
     `_clenshaw2` (two series in one loop), in src/numerics/bessel.jl since 2026-12-11, kept apart
     from tables.jl's (decisions.md, 2026-12-11: tables.jl's sum made Rician fits 13-18% and
     BinghamNODDI's 31-35% slower);
   - Gauss–Legendre (`_gausslegendre01`, src/numerics/quadrature.jl, FastGaussQuadrature's
     nodes): the super-Lorentzian outside its table, the Watson dispersion's fallback, Graham's
     spectral sums;
   - one rule for ranges (tables.jl's header, 2026-12-12): each user checks the plain value (a
     quintic table with `_intable`, a Chebyshev series on [−1, 1]) and sends anything else,
     NaN and Inf too, to the exact function, a quadrature, an expansion or the pulse's samples:
     never extrapolated, never an error.
   The choices and the packages measured: design.md item 30, "The one-variable tables against
   the interpolation packages" (which method where, and why), and the "tried and not adopted"
   table (FastChebInterp: 8.7× slower in a fit, FFTW a GPL dependency); architecture.md,
   "Hand-written numerical tools". Not measured: ApproxFun (its license, its dependencies, FFTW
   among them or not, and its speed with dual numbers, under the owner's rule for packages). For
   the audit: whether fewer methods would do (the Bessel functions' Chebyshev onto tables.jl's:
   measured, kept apart, 2026-12-11), one pattern for ranges, checks and fallbacks (done
   2026-12-12, above), where each lives (src/numerics/ or the model file; the Bessel functions
   moved to src/numerics/), and the reasons said once. Measured in whole fits on 2026-12-04 (the owner: "Before
   committing to maintaining our own interpolation routines ... benchmark actual model fitting
   times"; bench/tables_packages_fits.jl, its header the figures; design.md item 30, "The tables
   against the packages again, in fits"): keep EQUIP's Chebyshev tables (in QMTSledPike's fit
   ChebyshevApprox 2.8× slower and 673 KB allocated a voxel, FastChebInterp 2.3× and GPL; crlb's
   Hessians 4.8× and 7.6×); for the quintic tables DataInterpolations' QuinticHermiteSpline is
   EQUIP's interpolant, with dual numbers passed in NODDIConvolved (now WatsonNODDI with
   `extraneurite = zeppelin`) 1.66× slower, with EQUIP's chain rule 5-9% slower there and nothing measurable elsewhere, for 20 more packages and about
   25 lines of EQUIP's basis gone: the owner's choice, deferred (2026-12-04: "Peak hours for now.
   Just note it."). The Bessel functions' Chebyshev code is apart from that choice.

**Housekeeping, the owner's:** delete `design-montecarlo` and `weights-doc`, merged (Branches, below). Testing on the
owner's computer is still blocked (no Remote Control folder).

## Branches

| branch | what it is |
|---|---|
| `main-pre-audit` | `main` as it was before the audit (b5dcfd6), kept in case (the owner, 2026-12-04: "keep main just in case") |
| `main` | **Start a session here**, new work on a branch made from it, merged when the owner says. Everything merged; tagged `v0.1.0-alpha.1` at 8247a0e (2026-12-20; CI passed there); the last merge on 2026-12-24 (`weights-doc`). Every merge, with its checks: history.md |
| `design-montecarlo` | `montecarlo(d, p)` and `montecarlo(r)`: a design's objective by fits, and the starts' protocols chosen by it (made from `main` at b7db9c5, 2026-12-24); merged into `main` (2026-12-24, a fast-forward), the same as `main` then; to delete |
| `design-by` | `design(d; by)` and `ProtocolDesign(...; noise)`: crlb's pick checked by fits by default, refined by fits where it fails (made from `design-auto-proto` at acb0863, 2026-12-25); not merged |
| `design-auto-proto` | The knowledge-free search's prototype (made from `main` at 6affc6e, 2026-12-24): bench/design/auto/measure.jl and a decisions.md paragraph; no package code; kept until the owner decides |
| `weights-doc` | ProtocolDesign's docstring on what a weight of 0 does, and bench/design/weights.jl (made from `main` at 407df1e, 2026-12-24); merged into `main` (2026-12-24, a fast-forward); to delete |
| `design-profile-proto` | The hybrid search's prototype (made from `main` at 75b2c0c, 2026-12-23): bench/design/profile/ (its scripts not in `main`) and a decisions.md paragraph; no package code; kept, as a prototype |
| `experiments` | the archive of prototypes not adopted; its README says how to get each back (design.md, "Tried and not adopted"); holds `mtr`'s fuller MTR (2026-11-28) and bench/voxelfit (2026-12-18) |
| `bestof-proto` | the dictionary start, on hold (roadmap item 4); every commit also in `experiments`; kept (the owner, 2026-11-29) |
| `lean` | where `main` started on 2026-11-08; in `experiments`; kept (the owner, 2026-11-29) |
| `claude-oneshot` | the first version (VoxelFit, 2026-10-14); in `experiments`; kept (the owner, 2026-11-29) |

To delete, the owner's to do (every commit in `main`): `design-montecarlo`, `weights-doc`. The others merged
were deleted by 2026-12-24 (GitHub checked that day: the branches above remain), among
them `audit-cleanup`, `alpha-review-2`, `alpha-final`, `tables-packages-2`, `crlb-verdict`,
`crlb-verdict-review`, `validation-sir`, `design-profile`, `design-profile-review` and
`profile-style`. A session cannot delete a branch (GitHub refused, 403); naming a branch already
deleted makes git refuse the whole push, so `git ls-remote --heads origin` first, then `git
push origin --delete ...`. Deleted earlier: history.md. The owner holds every merge
(2026-11-27: "Hold all merges until I say so"). The remote moved from dortchrd/voxelfit.jl to
dortchrd/EQUIP.jl: old clones need `git remote set-url origin
https://github.com/dortchrd/EQUIP.jl.git`.

## Open: magnetization transfer

What is built (guide: "Pulsed MT with SPGR", "MTR", "MTsat", "qMT's names"; architecture.md): `mtr`, `b1correctedmtr`
(Yarnykh, Ropele), `mtsat`, `b1correctedmtsat`, `mtsatcalibration`; QMTCW, QMTYarnykh,
QMTRamani, QMTSledPike, QMTMAMT (its fitting recipe in the guide, checked against crlb and
generalized Bloch: design.md item 6), QMTSIR; `saturationrate`; `design` and `propagate` for
protocols (examples/mtr_design.jl, examples/mtsat_design.jl).

**Next, if MT work continues** (each small; the owner reviews each before the next):
1. QMTMAMT's speed against Yarnykh's in bench/magnetizationtransfer/speed.jl.
2. examples/mtr_design.jl again with QMTMAMT: do its 1-2 kHz optima, found with Yarnykh's model
   where it is biased, hold? (Its header points here; examples/mtsat_design.jl already checks its
   protocols with QMTMAMT.)
3. The owner's objectives as recipes on what exists (no new API): MTR's SNR, ∂MTR/∂PSR, per
   noise, CNR, B1 and R1 robustness, scan time, SAR (B1e²·tm/TR as a constraint); `tm` searched.
4. The lab's protocol's crlb with the maps' errors; the scanner's pulses as samples (the lab's MT
   pulse shapes); Sled & Pike against qMRLab or the lab's MATLAB. Scanner pulses (the owner,
   2026-12-06: "some of those pulses are propeatary and cannot be included with equip"): EQUIP
   gets one function, a waveform's samples (real, signed, or complex) and its duration to an
   `RFPulse` scaled to a flip angle or a peak B1, as `_stockpulse` builds the stock shapes; no
   waveform in EQUIP, its tests (synthetic shapes) or its docs; the shapes kept by their users
   (files read in their own scripts, e.g. `readdlm`); vendor file readers only when one is needed.
   To decide then: N samples as N segments of T/N (a Philips `linspace(0, pw, N)` lists both
   ends).
5. MTR maps written with a provenance sidecar, and `equip mtr` (with MATLAB; waits for CI: it
   touches the command line); MTsat's roadmap (Lipp's 7T pipeline, Rowley's method, the exact A
   and R1, ihMTsat: design.md item 5); spoiling as played (design.md item 6, "not immediate").
6. Train models (decisions.md, 2026-12-07): a train of MT pulses, then the readout, then
   recovery (an MT preparation). Until then QMTRamani, its TR the pulses' period. To come, each
   in its approximation's file: `QMTMAMTTrain` (the pulses played), `QMTSledPikeTrain`,
   `QMTYarnykhTrain`, built when the lab's train protocols are known: the pulses and their gaps;
   the readout, one excitation or a segmented one (TSE, EPI, a FLASH block); the recovery
   before the next train; one offset per train or several. Then, not before: each
   approximation's operators for one MT pulse made functions, which the interleaved model's
   `signal!` and the train's both use; a `_trainacquisition` beside `_interleavedacquisition`,
   the MT pulse's two forms (B1e and tm, or a shape and its flip angle) shared by the two.

Measured, not adopted: 4th-order Magnus for the MT pulses (decisions.md, 2026-12-14;
bench/magnetizationtransfer/magnus/); to revisit if frequency-modulated pulses are played inside
QMTMAMT.

**Open, the owner's to decide:**
- Which lineshape holds on resonance: with the super-Lorentzian, generalized Bloch gives SIR's
  1-ms block Sm ≈ 0.46 against the Gaussian rate's 0.83, and SIR cannot separate Sm from a fast
  R1m; a measurement to decide it (design.md item 6, "QMTMAMT fast enough to fit", 11).
- The excitation's saturation of the bound pool in Yarnykh's and Ramani's models (QMTMAMT plays
  it; without it PSR comes out 2-12% low against generalized Bloch: design.md item 6).
- The sequence's structure (an MT pulse every TR, every N excitations, or MT-prepared TSE: item
  6, above); which B1 and B0 methods the lab acquires.
- Whether to tell qMRLab and the Spinal Cord Toolbox that their MTsat mixes Helms' and the
  actual-angle pipelines (5-6% left at B1 = 1.2: design.md item 5).
- For protocol design with QMTMAMT at the lab's SNR: crlb understates T2f's SD 2.8 times and
  kmf's 1.1 times (the guide says so; test/validation/agreement.jl), so judge those with
  `montecarlo`.

## To revisit after the qMT models (the owner, 2026-11-28)

The owner: "make sure to keep points above on our radar. I want to revisit after we add mamt and
ode and maybe sled pike." Each is small; none blocks the models. Those are in now; take these up with the owner:

1. ~~`QMTMAMT`'s MT pulse, given three ways~~: done (the owner: "just use 2 - maybe use stock
   pulses for now and we can give scanner specific ones later"): a block from `B1e` and `tm`, or
   `mtpulse` and `mtflip`; `mtshape` removed. Next with it: stock pulse shapes (to propose to the
   owner first: which shapes, and how each is set: duration, bandwidth, segments).
2. ~~`_MT_NAMEHINTS`~~: dropped (the owner: "drop it - can just put this in the readme"), with
   the hook it used; the conventions are a table in the guide ("qMT's names"), the README
   pointing to it.
3. ~~Two stale bits of code~~: done (the export comment says b and g; `_mtamplitude` written
   into `signal!`, its arithmetic unchanged).
4. **What the trim removed** (design.md item 5, "Trimmed"; `mtr`, archived in `experiments`): MTR maps, the owner:
   "yes need this". Maps are calculated now (`mtr(data; reference = k, mask)`, then `writeimage`);
   what is missing is writing them with a provenance sidecar and the command line (`equip mtr`,
   and with it MATLAB): to propose to the owner. Image quantities at low SNR (second order, Monte
   Carlo): not asked for.
5. **Branches** (the owner: "yes move stuff not archived and that may come back into
   experiments"): done for the archive: `mtr` in `experiments` (f605956, 2026-11-28);
   `bestof-proto` was already there, through `combined-proto` (archived 2026-11-23). After the
   merge (2026-11-29), the six merged branches to delete, by the owner (Branches, above);
   `bestof-proto`, `lean` and `claude-oneshot` kept (the owner).

## The priorities, and what is left in each

The order agreed with the owner on 2026-11-08 is in design.md's Roadmap ("Priorities"); what
each built is in history.md. Left:

1. **The prerelease**: done (2026-11-08; called 0.3.0 then, never tagged; its snapshots for the
   lab are now 0.1.0-alpha.N: decisions.md, 2026-12-18).
2. **Bias from noise at low SNR** (items 13, 16, 20): built but estimating σ (step 3, on hold:
   the owner, 2026-11-12, "let's hold off on different ways to estimate noise sd"); DKI in CSF
   with the Rician fit (item 20); `:wmean`'s second-order bias; propagation by draws (item 16);
   a protocol design, `leakage`, `weights` and averages for the Rician fits.
3. **Protocol design** (items 3, 14, 19): a protocol from a number of points (item 14); an
   objective on a derived quantity (MK's SD, not W1111's); the search's crlb and leakage from
   one kernel; the worst case inside a box.
4. **Derived quantities** (item 19): standard-error maps (`FA_SE`); `compare` for them; an
   angular error for V1; `vary` over them in `scenarios()`; T1 from R1, SMT's D⊥.
5. **Models** (items 5, 6, 7, 17, 25, 31): MTR and MTsat built (with B1 corrections), B1 and B0
   maps; pulsed qMT built (QMTMAMT, QMTSledPike; open items above); free-water DTI; DKI's constraints imposed; SAGE (prototyped: rates
   or times, R2* ≥ R2, the DSC layout to decide); joint models (SIR with a two-pool VFA first).
6. **Starts across all models** (item 4, after the models): plausible ranges per model, every
   start tested over them in both precisions, the dictionary start (`bestof-proto`), an example
   `datastart`.
7. **Nerve SMT**, when the lab sends its values (item 18; below).

MATLAB (item 10): built for a first user's test with SIR data (2026-11-14); tested in Octave,
not in MATLAB or on Windows; the user's report not yet recorded.

**Recorded, not ranked** (design.md has each): the tests consolidated area by area when work
touches an area, and a benchmark framework with a stored baseline (item 21); DKI's RTK, KFA,
Kmax and DIPY's numerical MK, AK, RK (19); Bayesian estimation (15); VarPro, log coordinates,
solver backends, GPU (11, 12); later (the owner, 2026-11-23): DKI's and DTI's Jacobian written
out, stopping tolerances learned per model, the branch-free `exp` (26), Bingham–NODDI faster;
the other start changes (ADCKurtosis and T2DecayOffset on `:loglinear`, `BestOf(fits = k)`,
neighbours; item 4); the B-matrix, `rotinv`, cylinders, spheres, N sticks (17); phantoms (2);
the LsqFit bridge and a "coming from" page (8); protocol files, formats, MRImages in its own
repository with Julia 1.10 (9); `--init`, a server, Python, an installer (10); preprocessing
(22); a units switch (23); the names review (24); myelin water, DCE, the sinc gradient echo
(12); `equip mtr` (with CI: it touches the command line); spoiling as played, in place of
ideal spoiling (isochromats or extended phase graphs; the owner, 2026-11-28: "not immediate";
design.md item 6).
The T1 models' exp(−TR/T1) (T1MFA, R1MFA) and exp(−TD/T1) (T1IRTD, R1IRTD) once per signal where
TR (TD) is one value, not per image: fits 16–24% faster (decisions.md, 2026-12-11; the owner,
2026-12-11: "put on roadmap for t1 in future - we will revisit"). How: the pulsed-MT models'
check against the image before (QMTYarnykh's free recoveries, an `if` around two lines, as the
measured T1 copies did), or in general design.md item 28's distinct values, found when the
model is made, which `@mrimodel` could apply to any acquisition field.

## The owner's own

- Open (2026-11-13): Dortch et al. 2018, Fig. 1: did it show the 5-point SIR (kmf fitted), and
  at which SNR? At 10,000 copies crlb predicts the 4-point at SNR 200 within Monte Carlo error,
  but not the 5-point: PSR's SD is 1.28 of crlb's at SNR 200, 1.04 at 400, within error from
  800 (design.md, tier 2, "Step 6, built and measured").
- Later: whether to delete `lean`; whether to adopt one working branch at a time (proposed:
  made from `main`, merged when the owner has seen it, then deleted).

## Waiting on the lab (nerve SMT steps 3 and 4: the protocol evaluator, then the search)

- nerve v_ax, D_ax, compartment T2s, T1; the nerve's dispersion
- the b = 0 SNR, the shortest TE at each b, the time per slice, the number of slices, today's
  protocol
- complex or magnitude averaging; whether the scanner can export complex (or phase) images
- the registration SNR floor, and of which image
- the complex- and magnitude-averaged nerve DTI pair, to measure the floor in the lab's own data
