# Where the work stands (2026-12-03)

The page to read first when coming back: the branches, the work in progress, what is next, and
what waits on the owner. The code as it is: [architecture.md](architecture.md). The reasons and
measurements, the roadmap by item number, and what was tried and not adopted:
[design.md](design.md) (indexed at its top). What was merged when, and what each tier built:
[history.md](history.md).

## Branches

| branch | what it is |
|---|---|
| `main` | **Start a session here.** Everything: the released work (EQUIP 0.3.0 and since); `mamt-check`, `mtr-native` and `saturationrate`, merged on 2026-12-04 (one fast-forward, the owner: "merge all three when it passes"; Pkg.test 3810 and the agreement file 16 locally): item 2's QMTMAMT check, MTR and MTsat on Julia's promotion, `saturationrate` shared, `b1correctedmtsat(MTsat, B1, C)` (history.md); `mtsat-simple`, merged on 2026-12-04 (a fast-forward, the owner: "merge when it passes, then start item 2"; Pkg.test 3804 locally): mtr.jl and mtsat.jl simplified alike, `b1correctedmtsat` (history.md); `mtsat`, merged on 2026-12-04 (a fast-forward, the owner: "merge then start on item 2"; Pkg.test 3799 locally): MTsat and the B1 corrections of MTsat and MTR (history.md); `mpf-once` and `tables-packages`, merged on 2026-12-03 (the owner: "merge both"; `mpf-once` a fast-forward, `tables-packages` by a merge commit, both from the same `main`; Pkg.test 3765 locally on each, and the files they touch tested together after merging): MPF's formula once (`_mpfderived`, mpf.jl); the one-variable tables measured against the interpolation packages, the Rician R(s) on the quintic table (history.md); `quadrature`, merged on 2026-12-03 (a fast-forward, the owner: "merge when it passes"; Pkg.test 3765 locally, CI passed on the branch, f608c5d): quadrature nodes from FastGaussQuadrature, and the owner's rule for EQUIP's own numerics (history.md); `mt-layout`, merged on 2026-12-03 (a fast-forward, the owner: "merge when it passes"; Pkg.test 3765 locally, CI passed on the branch, 21a4dcc): the MT folder's layout, the operators named for the physics, QMTMAMT's `rf = :piecewise | :continuous` (history.md); `sir-sm-map`, merged on 2026-12-03 (a fast-forward, the owner: "merge when it passes"; Pkg.test 3764 locally): SIR with its pulse reports Sm beside MPF (a map with a B1 map), crlb's derived quantities take an uncertain input's direct effect (history.md); `random-starts`, merged on 2026-12-03 (a fast-forward, the owner: "keep the protocol, merge random-starts"; Pkg.test 3757 and the command line's 189 locally, CI passed on the branch, 602826a, and on `main`, 485f0c8): `design` from random starts only, the protocol given only with `includeprotocol = true`; SIR_4POINT's documentation (history.md); `serial-step`, merged on 2026-12-03 (a fast-forward, the owner: "merge when it passes"; Pkg.test 3755 locally, CI passed on ad51ae8): the rearrangement step serial again, the parallel step removed (history.md); `parallel-step`, merged on 2026-12-03 (a fast-forward, the owner: "Yes"; Pkg.test 3755 locally, CI passed on 11240c8): the rearrangement step's polishes as tasks (results identical), bench/design/polishcmp.jl (Nelder–Mead kept as the polish) (history.md); `bench-threads`, merged on 2026-12-03 (a fast-forward, the owner: "merge bench-threads"; a benchmark and documents only): bench/design/threads.jl, `design` on 1-12 threads on the owner's two Macs, results identical at every thread count (history.md); `design-rounding`, merged on 2026-12-02 (a fast-forward, the owner: "yes merge it"; Pkg.test 3755 locally, CI passed on 2853bfe): the rounded protocol from every start at the best, the rounding's single steps bounded (history.md); `design-tuning`, merged on 2026-12-02 (a fast-forward, the owner: "merge when CI passes"; Pkg.test 3752 and the command line's 189 locally, CI passed on the branch, d1d99bc): `design`'s `tuning` keyword, 8 starts by default, each start's protocol, the rule-of-three printout (history.md); `bbo-why`, merged on 2026-12-02 (a fast-forward, the owner: "yes merge and build it"; Pkg.test 3743 and the command line's 189 locally, CI passed on the branch, 0a7e962): the protocol search's random bound repair and 1000 generations again, the benchmarks that found it (history.md); `design-search`, merged on 2026-12-02 (a fast-forward, the owner: "yes remove the copy move then merge"; Pkg.test 3741 and the command line's 189 locally, CI passed on 22c4f8d): the protocol search's rearrangement step, 5000 generations by default, the copy move removed (history.md); `mt-audit` and `mamt-speed`, merged on 2026-12-01 (a fast-forward, the owner: "run the full local suite then merge mamt-speed"; Pkg.test 3738 and validation 78 locally, CI passed, 87d6d94): the MT code audit, QMTMAMT fast enough to fit, src/numerics/, the crlb fix, and the protocol search's local mating, Optim's Nelder–Mead and learned copy move (history.md); and the MT work merged on 2026-11-29 (a fast-forward, the owner: "push into main"): the shorter qMT names (`QMTCW`, `QMTYarnykh`, `QMTRamani`), the design fix (`ProtocolDesign` ranks a pulsed-MT candidate with TR < tm + ts infeasible), the MTR trim (`mtr(y; reference)`, `propagate` on images, `design(f, lower, upper)`), `QMTMAMT` (the excitation played by default, two RF solvers: `MatrixExponential()` or SciML's ODE solvers through an extension), `QMTSledPike` (Sf from per-image tables), the shared two-pool operators (longitudinal.jl), Graham's rate, `superlorentzianextrapolated`, the stock pulses. CI passed on it (a4bb7e0) |
| `experiments` | the archive of prototypes not adopted; its README says how to get each back (design.md, "Tried and not adopted"); holds `mtr`'s fuller MTR (2026-11-28) |
| `bestof-proto` | the dictionary start, on hold (roadmap item 4); every commit also in `experiments`; kept (the owner, 2026-11-29) |
| `lean` | where `main` started on 2026-11-08; in `experiments`; kept (the owner, 2026-11-29) |
| `claude-oneshot` | the first version (VoxelFit, 2026-10-14); in `experiments`; kept (the owner, 2026-11-29) |

Deleted by the owner (by 2026-12-02; every commit of each in `main`): `qmtode-proto`,
`mtr-trim`, `qmt-names`, `mamt-proto`, `mtr` (also archived in `experiments`),
`claude/peaceful-lovelace-lybjbl`, `mt-audit`, `mamt-speed`, `design-search`, `bbo-why`,
`design-tuning`, `design-rounding`, `bench-threads`, `parallel-step`, `serial-step`, `random-starts`. To delete, the owner's to do: `sir-sm-map`, `mt-layout`, `quadrature`, `mpf-once`, `tables-packages`, `mtsat`, `mtsat-simple`, `mamt-check`, `mtr-native`, `saturationrate` (a session cannot delete a
branch: GitHub refused this session's delete, 403; naming a branch already deleted makes git
refuse the whole push, so `git ls-remote --heads origin` first). The owner holds every merge
(2026-11-27: "Hold all merges until I say so"). The remote moved from dortchrd/voxelfit.jl to
dortchrd/EQUIP.jl: old clones need `git remote set-url origin
https://github.com/dortchrd/EQUIP.jl.git`.

## Done: mtr.jl and mtsat.jl simplified alike (merged 2026-12-04)

The owner, in two rounds: mtsat.jl in mtr.jl's conventions, then both simplified further (design.md
item 5, "Simplified to mtr's conventions"). Each calculation's equations in its method for numbers,
broadcast by the method for arrays; `mtsat`, `b1correctedmtsat(MTsat, B1, C)` and
`mtsatcalibration` independent; `b1correctedmtr`'s default `:yarnykh` as documented; singular
corrections NaN; invalid acquisitions an error. The tests, the example and the guide moved to it.
Pkg.test 3804 locally; merged into `main` on 2026-12-04 (history.md).

## Done: item 2, QMTMAMT's simulation and fitting checked (merged 2026-12-04)

The owner's second MT item before the audit session: "double check and clean up some of this
MAMT simulation stuff and data fitting" (design.md item 6, "Fitted end to end, and checked
again"). Done: the simulation's code and tests read again, nothing wrong; three stale statements
fixed; the guide's fitting recipe on 2000 noisy copies against crlb at three SNRs: the fits reach
crlb where first order holds, but at the lab's SNR crlb understates T2f's SD 2.8 times and kmf's
1.1 times (the guide says so); a new test of it in test/validation/agreement.jl; crlb's second
order on QMTMAMT found to compile for 171 s on its first call (noted, not changed). Not done,
for the owner: the ten mamt_*.jl bench scripts are the record of their measurements (each header
dated), so left as they are; their EQUIP references are current, but running them all again is a
long run (minutes to tens of minutes each), the owner's to ask for. Merged into `main` on
2026-12-04 with `mtr-native` and `saturationrate` (history.md): MTR and MTsat on Julia's
promotion with the essential checks only (design.md item 5, "Julia's promotion, the essential
checks only"); `saturationrate(ω1, lineshape, T2, Δ)` shared by every pulsed-MT model (design.md
item 6, "`saturationrate`, the rate shared"); `b1correctedmtsat(MTsat, B1, C)`;
`mtsatcalibration(m, θ; indices)`.

## Done: MTsat and the B1 corrections of MTsat and MTR (merged 2026-12-04)

The owner's item 1 of the last two MT items before handing EQUIP to an audit session (item 2: check
and clean up QMTMAMT's simulation and fitting). Built as MTR is, a calculation (design.md item 5,
"MTsat, and MTR's B1 corrections: built"): `mtsat(S_MT, S_PD, S_T1; FA, TR, B1, C, mask)` →
(MTsat, R1, A), Helms 2008's closed forms in Helms' B1 pipeline (MTsat at nominal angles, then
(1 − C)/(1 − C·B1)), checked against qMRLab, the Spinal Cord Toolbox, hMRI and the papers; C
required with B1, and `mtsatcalibration(m, θ)` computes it from EQUIP's qMT models (0.38-0.39 for the MPM
protocol, Helms measured 0.40); `b1correctedmtr(MTR, B1; method = :yarnykh | :ropele)`. Found: qMRLab and the
Spinal Cord Toolbox mix the pipelines (5-6% residual at B1 = 1.2): told to the owner. On the
roadmap: Lipp's 7T pipeline, Rowley's full method, the exact A and R1. Then, the owner's asks:
the names `mtsatC` and `mtrb1` became `mtsatcalibration` and `b1correctedmtr`; MTsat stays a
calculation; examples/mtsat_design.jl searches a non-MPM protocol (+16% CNR per √s over MPM at its
MT power, offsets from 2 kHz; +14% by QMTMAMT). Pkg.test 3799 locally; merged into `main` on
2026-12-04 (history.md).

## Done: the protocol search's 8-point SIR (merged 2026-12-02)

No search reached the 8-point SIR's best: its good protocols repeat a few settings, and the
search ended with the right settings but the wrong number of points on each, a move it never
accepts. Built and merged (design.md, "The plan: ProtocolDesign", the entries from "Why the
8-point SIR's best is out of reach"; history.md): after the polish, the rearrangement step
(every single-point copy given a short polish, the 5 best polished fully, the best kept,
repeated) and up to 5000 generations; the copy move removed. A start now reaches the 8-point
SIR's best about 44% of the time, 8 starts 99% (before: never); `design` there about 44 s
against 5 s, the other problems at most 6 s. Decided: design's own search, not BlackBoxOptim
(bench/design/bbostep.jl: better on the 8-point SIR, worse where optima sit on bounds, the 4-point
SIR's best in 17 of 50 runs). Open, not urgent: the starts that still end in another arrangement
of the 8-point SIR (half of them), which BlackBoxOptim's search avoids for reasons not found;
BlackBoxOptim as an option, design.md item 32 (estimated 2-4 hours).

On `bbo-why` (from `main`, 2026-12-02): why BlackBoxOptim's search avoids that arrangement.
Step 1 (bench/design/bbo_knobs.jl): not its population, its F and CR adaptation or its budget;
its window a little. Step 2 (bench/design/why8.jl): its random bound repair alone takes design's
search to the 8-point SIR's best in 50 of 50 runs (design's own 22); the cause found. Then the
twelve problems (bench/design/repair12.jl): at random, every problem's best in 48-50 runs of 50,
at 1.1-2.3 times the evaluations; half and half does not fix the 8-point SIR. The ablation again
with random repair (bench/design/ablation2.jl): the step, local mating and jDE still needed; 5000
generations not (at 1000 every problem's best of 8 at 100%, at a third to a half of the
evaluations). Built on `bbo-why` (the owner: "Do it"): random bound repair (`_repair`,
search.jl) and `generations = 1000` again; checked (design.md's entry): the twelve problems'
best on every seed, faster (the 8-point SIR 44 → 38 s), Pkg.test 3743, the command line's 189,
CI passed (0a7e962); merged into `main` (the owner: "yes merge and build it"). Built on
`design-tuning` (the owner's questions, 2026-12-02; design.md's entry): 8 starts by default (not
2 per thread: the same answer on every machine); each start's protocol in the result; the
printout counts the starts at the best (0.01%) and states the rule of three; the internals by
name (`tuning = (...)`). The defaults give the same results as before; Pkg.test 3752, the
command line's 189; CI passed on the branch (d1d99bc); merged into `main` (the owner: "merge when
CI passes"). CI passed on `main` after `bbo-why`'s merge (40f623b) and `design-tuning`'s (872bb22).
On `design-rounding` (from `main`, 2026-12-02; design.md's entry): the rounded protocol from every
start at the best, and the rounding's single steps bounded (they crawled on pulsed MT); Pkg.test
3755; merged into `main` (the owner: "yes merge it").

## In progress: MT protocol optimization

**The goal** (the owner): optimize conventional MT acquisitions (TR, excitation flip angle, MT
power, offset, perhaps the MT pulse's duration) from tissue properties: predict the MT-weighted
and reference signals, MTR and its noise, with EQUIP's simulation, derivatives and design.
Objectives: MTR's SNR, its sensitivity to PSR (also per noise), tissue CNR, robustness to B1 and
R1, with scan time and SAR. **Keep it simple** (the owner, 2026-11-27: "i fear you are going
into overengineering territory. remember goals and keep it simple"): no MTR-specific framework;
the objectives as recipes on what exists.

**Done (in `main` since 2026-11-29).** The pieces the recipes use: `mtr(S, Sref)` and `mtr(y; reference)`
(every image against the reference named by index), `propagate(m, θ, g)` on images (truth, SD,
covariance, sensitivity), `design(f, lower, upper)` (the search over a plain vector, f building
its protocol with the model's constructor, constraints checked first); examples/mtr_design.jl the
recipe (design.md item 5, "Trimmed"). `QMTMAMT` (design.md item 6, "The exact reference"): the
two-pool Bloch equations through the shaped MT pulse, the reference Yarnykh's model was missing
(Yarnykh's is +20% and +79% above it at 1 kHz for 4 and 8 µT, +9% and +5% at 2 kHz); its tests
(design.md item 6, "Tested"); the TR ≥ tm + ts rule kept by `ProtocolDesign` for it too.

**Next, in order** (each small; the owner reviews each before the next):

0. ~~The owner's review of `mtr-trim`, and the merge of `qmt-names` into `main`~~ (merged, 2026-11-29).
1. ~~Tests for `QMTMAMT`~~ (done).
2. Its speed against Yarnykh's (a block: one 5×5 exponential an image; a shape: one a segment),
   by adding it to bench/magnetizationtransfer/speed.jl.
3. examples/mtr_design.jl again with `QMTMAMT`: do the 1-2 kHz optima found with Yarnykh's
   model hold? (They are where Yarnykh's is biased.)
4. The owner's objectives as recipes on what exists (no new API): MTR's SNR, ∂MTR/∂PSR, per
   noise, CNR, B1 and R1 robustness (`sensitivity.B1` times B1's SD, in quadrature), scan time,
   SAR (B1e²·tm/TR as a constraint); `tm` searched too.
5. ~~Merge `mtr-trim` into `main`~~ (merged with `qmtode-proto`, 2026-11-29; CI passed).
   Validation (docs/validation.md; the owner, 2026-11-28): the issue
   [dortchrd/EQUIP.jl#1](https://github.com/dortchrd/EQUIP.jl/issues/1), posted 2026-11-28, for
   users: its link to docs/validation.md points to `main` (since the merge, 2026-11-29); a comment
   there whenever a model moves up a stage (the owner pins it).
6. Then the qMT models, in the owner's order (2026-11-28: "revisit after we add mamt and ode and
   maybe sled pike"). **Built** (in `main` since 2026-11-29; design.md item 6, from
   "`QMTODE`: the excitation played" to "One model, two RF solvers"): QMTMAMT plays the excitation
   by default (a 1-ms Hann sinc, tbw 4; `excitation = nothing` the instant one), the bound pool
   saturated by it at Graham's spectral rate (its singularity subtracted); two RF solvers, one
   model: `rf = :piecewise` the pulses' segments (exact 5×5 exponentials), `rf = :continuous` an
   ODE solver (SciML's Tsit5, the extension; tolerance 1e-10, stepping on the samples), the
   independent check (they agree to 1e-7). The physics once, in blochmcconnell.jl (the generator, a
   pulse's map); the ODE model, first `QMTODE`, merged into it. What the excitation changes, at
   10°: MTR lower by up to 0.006, and the PSR fitted with the instant excitation 2.5% low
   (bench/magnetizationtransfer/mamt_excitation.jl). With it (the owner, 2026-11-29): the
   instant excitation with the bound pool's saturation by it (`instant = true`, Sm from Graham's
   rate); `superlorentzianextrapolated` as qMRLab's (the name final). Measured (bench/magnetizationtransfer/pulsed_fits.jl; design.md item 6, "The excitation instantaneous
   with its saturation ..."): instant + Sm within 0.4% of the played PSR to 10° (1.3% at 30°);
   with Graham's rate from a table and the excitation merged to 20 µs (built), a fit a voxel,
   played 7.2 ms, instant + Sm 2.4 ms, a brain on 32 threads 15 and 5 min; shaped MT pulses as
   segments 0.6 s a voxel, the ODE 4 s (not for whole brains). Next (the owner, 2026-11-29):
   Sled & Pike's model for shaped MT pulses, **built** (`QMTSledPike`; design.md item 6, "Sled &
   Pike's model ..."): PSR within 0.3% of QMTMAMT played for a Gaussian MT pulse; its RF played
   as segments. The lab's protocol (design.md item 6, "The lab's protocol, a whole
   brain"; bench/magnetizationtransfer/brain_pulsed.jl): a brain of 262,000 voxels in 24 s with QMTSledPike on 4
   threads, QMTMAMT 7.5-9.3 h. Next: the lab's protocol's crlb with the maps' errors; the
   protocol optimisation; QMTMAMT's shaped-pulse speed (open); the scanner's pulses as samples;
   Sled & Pike against qMRLab or the lab's MATLAB; benchmark B (MRIgeneralizedBloch.jl) for the bound pool
   during the excitation, held. Spoiling stays ideal (on the roadmap). Perhaps Sled & Pike's
   (their rectangular-pulse and CW approximations, as qMRLab's `qmt_spgr` has them). After those,
   the list below, "To revisit after the qMT models".

**QMTMAMT for fitting** (in `main` since 2026-12-01; design.md item 6, "QMTMAMT fast enough to fit").
The owner: MAMT, the reference for shaped MT pulses, "fast enough for fitting". Measured on the
lab's protocol (1000 voxels): the guide's recipe ("Fitting `QMTMAMT`"; the owner: "Recipe for
now"), three settings: Sled & Pike fitted first (15 s a brain), QMTMAMT from its maps,
`solver = LM(ftol = 1e-5)`, the MT pulse at 200 µs (the coarsest raster whose spectral copies
stay off water for these offsets, chosen by the error it leaves in the fitted parameters:
bench/magnetizationtransfer/mamt_step.jl). Then the code (the owner: "Try both"): a symmetric
pulse's mirror segments share their exponential, and each exponential on the pair (4×4 block,
vector), `_expaffine`, with shared powers: one Jacobian 3.4-3.6× faster, results to rounding.
Together: 5.4 ms a voxel against 288 for the default fit this morning (53×), the lab's brain
5.9 min on 4 threads, 44 s on 32, the maps within 1.2e-3 SD of the default fit's in 99% of
voxels; the default fit itself now 86 min (from 5.2 h). The pulses' steps also found by a scan
of every segment count for a tolerance (the owner's idea, mamt_step.jl): at 0.1 SD, 424 µs and
77 µs, 3.0 ms a voxel, 3.3 min a brain on 4 threads (the maps within 0.06 SD). Then a simpler
calibration, the one proposed as an EQUIP function (bench/magnetizationtransfer/mamt_calibrate.jl:
the signals within tol/2 σ of a fine reference for each pulse, B0's range doubled as the margin,
generous tissue ranges): five protocols (the lab's and four from the literature) calibrated in
2-20 s each, 3.5-8.8× faster Jacobians, the lab's brain in 3.4 min on 4 threads; a count per
image would save at most 1.7×, so not now. Then made safe (the owner: "back a little off the
cliff"; nine protocols with Sled & Pike's and Cercignani's from their papers): B0 on a grid, the
first of three passing counts, the tissues' corners tested (T2f's ends, B1's top, R1obs's
bottom), each choice verified on fresh tissues (8 of 9 within budget; Sled & Pike's 40-image
protocol 1.3× over): Jacobians 3.1-8.5× faster than the defaults'. Built as one specific
function (the owner asked for that, not a general calibrate): `mamtsegments(m; B0 = 200, tol =
1e-4)`, the MT pulse's segments, seconds; the guide's recipe now uses it (the lab's brain in 4.3
min on 4 threads, 32 s on 32). With it the guard: a voxel with its MT pulse exactly on resonance
no longer stops a dataset's fit. The physics near resonance checked against generalized Bloch
(MRIgeneralizedBloch.jl; bench/magnetizationtransfer/mamt_gbloch.jl): QMTMAMT's single-frequency
form matches it for real protocols (0.01-0.10 σ, PSR within 0.22%, offsets down to 234 Hz); the
hybrid (Graham's average with the pulse's time course) not adopted, no better; Graham's constant
rate 0.5-0.9 σ off for strong MT pulses; at 150 Hz and under no rate form holds. The excitation's
Graham constant rate checked too: within 0.01 σ and PSR 0.05% of gBloch. Pulses in between swept
(0.5-20 ms, 30-600°, the B0 band): QMTMAMT's choices hold where its pulses live; strong pulses
near resonance and short intense ones need gBloch. SIR's 1-ms block inversion in gBloch: Sm 0.83
with the Gaussian lineshape (the rate right), 0.46 at T2m 12 µs with the super-Lorentzian; if
that is tissue's, SIR's PSR with Sm 0.83 is 23-28% low. But SIR cannot separate Sm from a fast
R1m (bench/magnetizationtransfer/sir_sm.jl): MPF 0.212 with Sm 0.45 and R1m 4 /s fits exactly as
standard SIR values (PSR 0.12-0.14). Open, for the owner: which lineshape holds on resonance, and
a measurement to decide it (design.md item 6, "QMTMAMT fast enough to fit", 11). Tested: models (1654), starts_solver,
integration (1782), validation (78) locally; CI on the branch passed (1b6cb99: EQUIP, the
command line, MRImages, Julia 1 and 1.11). Merged into `main` 2026-12-01; design.md item 6,
"QMTMAMT fast enough to fit".

**Open, the owner's to decide:** the excitation's saturation of the bound pool (QMTMAMT plays
it; Yarnykh's and Ramani's models neglect it: how much it matters, to measure); the sequence's structure (an MT pulse every TR, as
now, or every N excitations, or MT-prepared TSE); the lab's MT pulse shapes (as samples);
MTsat, a model or not; which B1 and B0 methods the
lab acquires. Testing on the owner's computer is still blocked (no Remote Control folder).

## The MT code audit of 2026-11-29 (in `main` since 2026-12-01)

The owner: "lets do a code audit of the new qMT stuff", then "i agree do 1-10", with the files
laid out first (src/models/qmt/ → src/models/magnetizationtransfer/: spgr.jl Yarnykh, Ramani
and Sled & Pike under one header; longitudinal.jl, was twopool.jl, between pulses (merged into
blochmcconnell.jl by `mt-layout`, 2026-12-03);
blochmcconnell.jl the RF pulses, both solvers and QMTMAMT; bench/qmt/ →
bench/magnetizationtransfer/). Each item, its measurements and what was not changed:
design.md item 6, "The MT code audit". In short:

- **What users see.** `QMTSledPike(...; tables = false)` builds no Sf tables (for many models
  in a script or a search), and a table failing its check warns when the model is made. The
  stock pulses' default raster coarser (gaussianpulse 25 µs, sincpulse 20 µs; the owner:
  "Coarser defaults"), the rule for choosing one stated once (gaussianpulse's docstring):
  QMTMAMT's defaults within 1.1e-5 of every 5-µs sample played (1.2e-6 before; 10 µs for
  2.2e-6), QMTSledPike's within 1.0e-5 (1.8e-5 before).
- **What does not change results.** The file moves (bit for bit, 47 saved arrays); the TR as a
  product of 3×3 operators in Yarnykh's, Sled & Pike's and MAMT's `signal!` (rounding only:
  5e-15 in Float64, 3 ulp in Float32); QMTMAMT's excitation by one path; one Chebyshev tool for
  the Graham and Sf tables (3e-14); the comments without quoted conversation.
- **Checks run**: every group passing locally (unit 1935, integration 1782, validation 78) and
  CI on the branch (62306ef: EQUIP, the command line and MRImages, Julia 1 and 1.11). One bug
  found by them and fixed: the 3-D Chebyshev sum, first a recursion over the variables,
  allocated in every QMTSledPike fit (`fit!`'s allocation test; design.md item 6, the audit's
  item 6). Speed: main's for every MT model, QMTMAMT with the stock pulses' defaults 4.6× faster
  (design.md item 6, "Speed against main"); a 15% slowdown of Sled & Pike's Jacobian (and 24% of
  Yarnykh's signal) found and fixed (35b6b23: the operators as (E, c) pairs, the Chebyshev
  degrees read once). Unit, integration and CI (35b6b23) passing after it. Merged 2026-12-01.
- **Found, not changed** (the owner's to decide): `propagate(m, θ, g)` differentiates every
  parameter; the precompile workload leaves out QMTMAMT and QMTSledPike.

## The audit of 2026-11-28 (for the owner)

The owner asked for one ("a little drift lately ... some overengineering in the MT stuff").

**Drift in the documentation, fixed in the review.** CLAUDE.md's counts and times (about 2360
tests: about 3550 at the last full run; the unit group "about a minute": 5 minutes measured in a
cloud container), its file map (moved to architecture.md; it lacked src/fit/rician.jl and
src/sim/tissues.jl), the precompile workload's coverage (not DKI, the SMT models or MAMT). This
file: four branches listed "to delete" that were gone; the history mixed with the current state
(moved to history.md). design.md: headings saying "proposed" or "the plan" for what is built
(now indexed with a status each); item 6's plan bullets for MAMT ("as I recall") after it was
built; "Scope so far" from 2026-10-31. The guide: `mtr`'s list of models without MAMT, and the
MTR design's 1-2 kHz optima stated without saying they come from Yarnykh's model where it is
biased (both now said).

**Drift in the code, not yet fixed**: two small items, on the list "To revisit after the qMT
models" (below).

**A latent bug, in both protocol searches: fixed.** They built candidate protocols with the
model's positional constructor, which skips the keyword constructor's checks: a pulsed-MT
candidate with TR shorter than tm + ts gave finite signals, and `ProtocolDesign` returned TR =
5 ms for a 12-ms MT pulse as its optimum (Ramani's model, TR searched from 5 ms). In
`ProtocolDesign` (106ac33; in `main` since 2026-11-29): a model's rule between fields,
`_acquisitionviolation(m)` (TR ≥ tm + ts for the pulsed models, Te too where QMTMAMT plays its
excitation), joins the constraints' violation, and the search stops at 14
ms. In the search for an objective of your own: gone with the trim, since f builds its protocol
with the model's constructor and the constraints are checked before f is called.

**Overengineering in the MT work: trimmed** (in `main` since 2026-11-29; design.md item 5,
"Trimmed"): about 800 lines of src/ to about 310, results unchanged bit for bit. What
the audit left as it was is on the list below.

## To revisit after the qMT models (the owner, 2026-11-28)

The owner: "make sure to keep points above on our radar. I want to revisit after we add mamt and
ode and maybe sled pike." Each is small; none blocks the models. When those are in (next step 6
above), take these up with the owner:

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

1. **The prerelease**: done (0.3.0, 2026-11-08).
2. **Bias from noise at low SNR** (items 13, 16, 20): built but estimating σ (step 3, on hold:
   the owner, 2026-11-12, "let's hold off on different ways to estimate noise sd"); DKI in CSF
   with the Rician fit (item 20); `:wmean`'s second-order bias; propagation by draws (item 16);
   a protocol design, `leakage`, `weights` and averages for the Rician fits.
3. **Protocol design** (items 3, 14, 19): a protocol from a number of points (item 14); an
   objective on a derived quantity (MK's SD, not W1111's); the search's crlb and leakage from
   one kernel; the worst case inside a box.
4. **Derived quantities** (item 19): standard-error maps (`FA_SE`); `compare` for them; an
   angular error for V1; `vary` over them in `scenarios()`; T1 from R1, SMT's D⊥.
5. **Models** (items 5, 6, 7, 17, 25, 31): MTR (in progress, above), MTsat, B1 and B0 maps;
   pulsed qMT (MAMT, above); free-water DTI; DKI's constraints imposed; SAGE (prototyped: rates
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
