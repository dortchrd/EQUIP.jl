# Where the work stands (2026-11-28)

The page to read first when coming back: the branches, the work in progress, what is next, and
what waits on the owner. The code as it is: [architecture.md](architecture.md). The reasons and
measurements, the roadmap by item number, and what was tried and not adopted:
[design.md](design.md) (indexed at its top). What was merged when, and what each tier built:
[history.md](history.md).

## Branches

| branch | at | what it is |
|---|---|---|
| `main` | 18974d4 | the released work (EQUIP 0.3.0 and since): every built-in model but MAMT, under their old names; CI passed |
| `qmt-names` | 7ea8d90 | `main` plus two commits, waiting for the owner to merge (a fast-forward): the design fix, 106ac33 (`ProtocolDesign` ranks a pulsed-MT candidate with TR < tm + ts infeasible; below), and the shorter names, 7ea8d90 (`QMTCW`, `QMTYarnykh`, `QMTRamani` for `QMTCWHenkelman`, `QMTSPGRYarnykh`, `QMTSPGRRamani`; design.md item 6, "Shorter names"). Each passed the full `Pkg.test` (3552) and the precompile workload; CI runs on the branch (it changes the workload, so CI before merging) |
| `mtr-trim` | f323fbb | The MT work before the played excitation (`qmtode-proto` holds all of it). The MT work as it now stands, for the owner's review: `mamt-proto`'s work (MAMT, tested), `qmt-names` merged in (`QMTSPGRPortnoy` renamed `QMTMAMT`, the owner, 2026-11-28), and the MTR code trimmed (design.md item 5, "Trimmed") |
| `qmtode-proto` | (newest) | **Start a session here.** `mtr-trim` plus QMTMAMT's excitation played and its two RF solvers (segments, or SciML's ODE solvers through an extension; the ODE model, first `QMTODE`, merged in), the shared two-pool operators (twopool.jl), Graham's rate, `superlorentzianextrapolated`; for the owner's review. It adds a weak dependency (SciMLBase, an extension), so CI before merging |
| `claude/peaceful-lovelace-lybjbl` | 678cb6b | the session branch before the trim: `mamt-proto`, MAMT's tests, the documentation review; `mtr-trim` holds all of it |
| `mtr` | 500951f | MTR in its fuller version, unmerged: the references found from an acquisition, `MTRResult` and its map writer, image quantities' second order, uncertain inputs and Monte Carlo, `ObjectiveDesign`; archived in `experiments` (2026-11-28), so the branch can go |
| `mamt-proto` | 05815e3 | `mtr` plus MAMT (as `QMTSPGRPortnoy`), unmerged; `mtr-trim` holds it |
| `bestof-proto` | 0e2e123 | the dictionary start, on hold (roadmap item 4); every commit in `experiments` (through `combined-proto`), so the branch can go |
| `experiments` | 84aaf62 | the archive of prototypes not adopted; its README says how to get each back (design.md, "Tried and not adopted") |
| `lean` | fae57ba | where `main` started on 2026-11-08; holds nothing `main` lacks. Whether to delete it: the owner |
| `claude-oneshot` | bd6f278 | the first version (VoxelFit, 2026-10-14) |

The owner holds every merge (2026-11-27: "Hold all merges until I say so"). Sessions cannot
delete branches on GitHub: the owner does (`git push origin --delete NAME`); once `mtr-trim` is
accepted, `mtr`, `mamt-proto` and the session branch could go, `mtr` first archived in
`experiments` as the earlier prototypes were. The remote moved from dortchrd/voxelfit.jl to
dortchrd/EQUIP.jl: old clones need `git remote set-url origin
https://github.com/dortchrd/EQUIP.jl.git`.

## In progress: MT protocol optimization

**The goal** (the owner): optimize conventional MT acquisitions (TR, excitation flip angle, MT
power, offset, perhaps the MT pulse's duration) from tissue properties: predict the MT-weighted
and reference signals, MTR and its noise, with EQUIP's simulation, derivatives and design.
Objectives: MTR's SNR, its sensitivity to PSR (also per noise), tissue CNR, robustness to B1 and
R1, with scan time and SAR. **Keep it simple** (the owner, 2026-11-27: "i fear you are going
into overengineering territory. remember goals and keep it simple"): no MTR-specific framework;
the objectives as recipes on what exists.

**Done, on `mtr-trim`.** The pieces the recipes use: `mtr(S, Sref)` and `mtr(y; reference)`
(every image against the reference named by index), `propagate(m, θ, g)` on images (truth, SD,
covariance, sensitivity), `design(f, lower, upper)` (the search over a plain vector, f building
its protocol with the model's constructor, constraints checked first); examples/mtr_design.jl the
recipe (design.md item 5, "Trimmed"). `QMTMAMT` (design.md item 6, "The exact reference"): the
two-pool Bloch equations through the shaped MT pulse, the reference Yarnykh's model was missing
(Yarnykh's is +20% and +79% above it at 1 kHz for 4 and 8 µT, +9% and +5% at 2 kHz); its tests
(design.md item 6, "Tested"); the TR ≥ tm + ts rule kept by `ProtocolDesign` for it too.

**Next, in order** (each small; the owner reviews each before the next):

0. The owner's review of `mtr-trim`, and the merge of `qmt-names` into `main`.
1. ~~Tests for `QMTMAMT`~~ (done).
2. Its speed against Yarnykh's (a block: one 5×5 exponential an image; a shape: one a segment),
   by adding it to bench/qmt/speed.jl.
3. examples/mtr_design.jl again with `QMTMAMT`: do the 1-2 kHz optima found with Yarnykh's
   model hold? (They are where Yarnykh's is biased.)
4. The owner's objectives as recipes on what exists (no new API): MTR's SNR, ∂MTR/∂PSR, per
   noise, CNR, B1 and R1 robustness (`sensitivity.B1` times B1's SD, in quadrature), scan time,
   SAR (B1e²·tm/TR as a constraint); `tm` searched too.
5. Merge `mtr-trim` into `main` (after `qmt-names`): the full `Pkg.test`, then CI (the
   precompile workload runs `design`). Only when the owner says.
   Validation (docs/validation.md; the owner, 2026-11-28): the issue
   [dortchrd/EQUIP.jl#1](https://github.com/dortchrd/EQUIP.jl/issues/1), posted 2026-11-28, for
   users: its link to docs/validation.md points to `mtr-trim` until the merge, then to be changed
   to `main`; a comment there whenever a model moves up a stage (the owner pins it).
6. Then the qMT models, in the owner's order (2026-11-28: "revisit after we add mamt and ode and
   maybe sled pike"). **Built on `qmtode-proto`** (pushed 2026-11-29; design.md item 6, from
   "`QMTODE`: the excitation played" to "One model, two RF solvers"): QMTMAMT plays the excitation
   by default (a 1-ms Hann sinc, tbw 4; `excitation = nothing` the instant one), the bound pool
   saturated by it at Graham's spectral rate (its singularity subtracted); two RF solvers, one
   model: `solver = MatrixExponential()` the pulses' segments (exact 5×5 exponentials), `solver = Tsit5()` an
   ODE solver (SciML's, the extension; tolerance 1e-10, stepping on the samples), the
   independent check (they agree to 1e-7). The physics once, in twopool.jl (the generator, a
   pulse's map); the ODE model, first `QMTODE`, merged into it. What the excitation changes, at
   10°: MTR lower by up to 0.006, and the PSR fitted with the instant excitation 2.5% low
   (bench/qmt/mamt_excitation.jl). With it (the owner, 2026-11-29): the
   instant excitation with the bound pool's saturation by it (`instant = true`, Sm from Graham's
   rate); `superlorentzianextrapolated` as qMRLab's (the name final). Measured (bench/qmt/pulsed_fits.jl; design.md item 6, "The excitation instantaneous
   with its saturation ..."): instant + Sm within 0.4% of the played PSR to 10° (1.3% at 30°);
   with Graham's rate from a table and the excitation merged to 20 µs (built), a fit a voxel,
   played 7.2 ms, instant + Sm 2.4 ms, a brain on 32 threads 15 and 5 min; shaped MT pulses as
   segments 0.6 s a voxel, the ODE 4 s (not for whole brains). Next (the owner, 2026-11-29):
   Sled & Pike's model for shaped MT pulses, **built** (`QMTSledPike`; design.md item 6, "Sled &
   Pike's model ..."): PSR within 0.3% of QMTMAMT played for a Gaussian MT pulse; the RF solver
   `MatrixExponential()`. The lab's protocol (design.md item 6, "The lab's protocol, a whole
   brain"; bench/qmt/brain_pulsed.jl): a brain of 262,000 voxels in 24 s with QMTSledPike on 4
   threads, QMTMAMT 7.5-9.3 h. Next: the lab's protocol's crlb with the maps' errors; the
   protocol optimisation; QMTMAMT's shaped-pulse speed (open); the scanner's pulses as samples;
   Sled & Pike against qMRLab or the lab's MATLAB; benchmark B (MRIgeneralizedBloch.jl) for the bound pool
   during the excitation, held. Spoiling stays ideal (on the roadmap). Perhaps Sled & Pike's
   (their rectangular-pulse and CW approximations, as qMRLab's `qmt_spgr` has them). After those,
   the list below, "To revisit after the qMT models".

**Open, the owner's to decide:** the excitation's saturation of the bound pool (QMTMAMT plays
it; Yarnykh's and Ramani's models neglect it: how much it matters, to measure); the sequence's structure (an MT pulse every TR, as
now, or every N excitations, or MT-prepared TSE); the lab's MT pulse shapes (as samples);
MTsat, a model or not; which B1 and B0 methods the
lab acquires. Testing on the owner's computer is still blocked (no Remote Control folder).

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
`ProtocolDesign` (106ac33, on `qmt-names`; the push to `main` was blocked in the session): a
model's rule between fields, `_acquisitionviolation(m)` (TR ≥ tm + ts for the pulsed models,
`QMTMAMT` included on `mtr-trim`), joins the constraints' violation, and the search stops at 14
ms. In the search for an objective of your own: gone with the trim, since f builds its protocol
with the model's constructor and the constraints are checked before f is called.

**Overengineering in the MT work: trimmed on `mtr-trim`**, for the owner's review (design.md
item 5, "Trimmed"): about 800 lines of src/ to about 310, results unchanged bit for bit. What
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
4. **What the trim removed** (design.md item 5, "Trimmed"; branch `mtr`): MTR maps, the owner:
   "yes need this". Maps are calculated now (`mtr(data; reference = k, mask)`, then `writeimage`);
   what is missing is writing them with a provenance sidecar and the command line (`equip mtr`,
   and with it MATLAB): to propose to the owner. Image quantities at low SNR (second order, Monte
   Carlo): not asked for.
5. **Branches** (the owner: "yes move stuff not archived and that may come back into
   experiments"): done for the archive: `mtr` in `experiments` (f605956, 2026-11-28);
   `bestof-proto` was already there, through `combined-proto` (archived 2026-11-23). Left for the
   owner, deleting on GitHub: `mtr` and `bestof-proto` now; `mamt-proto` and
   `claude/peaceful-lovelace-lybjbl` (all their commits are in `mtr-trim`); `qmt-names` once
   merged (`git push origin --delete NAME`).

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
