# EQUIP's history: merges, branches and what each tier built

Moved here from docs/status.md on 2026-11-28, unchanged: the record of what was merged into
`main` and when, which branches were deleted or archived, and what each priority tier built, as
it was written at the time. For where the work stands now read [status.md](status.md); for the
code as it is, [architecture.md](architecture.md); for the reasons, [design.md](design.md).
Statements here such as "the branch is to delete" or "next" were true when written; status.md
says what is current.

## Branches

Merged into `main` (a fast-forward, 2026-12-26, the owner: "Merge once CI passes"; CI passed on
03feecd, all six jobs): `design-worst` (03feecd, from `main` at d94fd01). `design`'s check by fits
and its final choice follow the design's `aggregate`, the worst tissue by default, over the tissues
given and 100 random ones (they took the mean over the random ones); the worst tissue is printed
with its errors. `crlbonly = true` unchanged bit for bit (ten designs). Fixed on the way: `design`
stopped with an error where a weight named a parameter that another scenario's fit fixes. Unit 2169
tests, integration 2198 before that last fix, design.jl's 185 after it; the command line's 223.
Decisions.md, 2026-12-26.

Merged into `main` (a fast-forward, 2026-12-26, the owner: "Merge once CI passes"; CI passed on
56506a8, all six jobs): `design-by` (56506a8, from `design-auto-proto` at acb0863, whose prototype
commits came with it; `main` was at 6affc6e). `design` checks crlb's protocol by simulated fits on
100 random tissues within the ranges given and polishes by fits where crlb is wrong; `crlbonly =
true` is the search alone, bit for bit as before (ten designs). The profile condition and
`montecarlo(r)` removed, and `by = :auto | :crlb | :fits`, built and replaced on the branch. The
full suite 4352 tests, the command line's 223. Decisions.md, 2026-12-26.

Merged into `main` (a fast-forward, 2026-12-24, the owner: "Fast forward"): `weights-doc`
(5e9037a, from `main` at 407df1e). ProtocolDesign's docstring: a weight of 0 keeps the parameter
in the fit and out of the score, with what the choice traded in a lesion with kmf free;
bench/design/weights.jl measures it (reproduced exactly). Docstring only in src (the AST check).

Merged into `main` (a fast-forward, 2026-12-24, the owner: "Fast-forward main"; CI passed on
cddaba5, all six jobs): `design-montecarlo` (cddaba5, from `main` at b7db9c5).
`montecarlo(d, p; noise)`, a design's objective by fits, and `montecarlo(r; noise)`, the
starts' protocols chosen by it, the best rescored on new noise (src/design/montecarlo.jl); the
guide's recipe replaced by it. `d(x)` unchanged bit for bit at 164 protocols of four designs;
the full suite 4356 tests (17 new, in design.jl).

Merged into `main` (a fast-forward, 2026-12-24, the owner: "Fast-forward main"; CI passed on
dbac2a3, all six jobs): `profile-style` (63c8338, from `main` at dbac2a3). The profile condition's
comments, layout and refusal message brought to CONTRIBUTING.md after a rule-by-rule check of
the merged change, Codex's code included; code otherwise unchanged (the AST check); the design
file's 156 tests.

Merged into `main` (a fast-forward, 2026-12-24, the owner: "If satisfied, merge
design-profile-review into main"; CI passed on b17dcea, all six jobs): `design-profile-review`
(from `design-profile` at 9a495c8, itself from `main` at 75b2c0c). `ProtocolDesign(...; profile =
0.5)`, the cost along each weighted free parameter held ±3 of crlb's SDs out, and `design`'s
check of its result (decisions.md, 2026-12-23; guide.md, "Protocol design", "Valleys crlb does
not see"); the prototype stays on `design-profile-proto` (bench/design/profile/). Then Codex's
review (01c523d: starts computed from the acquisition, starts checked in every scenario sharing a
cache, no check after an infeasible search, the guide's count of fits) and the final check
(b17dcea: the review's static-vector grid for four inversion recovery models dropped, builtin.jl
as before). Checked: profile off bit for bit (14 records of 9 designs; Codex's 795 entries across
75b2c0c, 9a495c8 and 01c523d); locally the full suite (4339) and the design file (156) on
b17dcea; Codex's runs of 01c523d (4339, both design examples, the precompile workload on); CI on
Julia 1 and 1.11 (EQUIP, MRImages, the command line).

Merged into `main` (a fast-forward, 2026-12-23, the owner: "make sure it is consistent with our
formatting ... and merge"; CI passed on a5d83c7, all six jobs): `crlb-verdict` (from `main` at
86ce422). `montecarlo` judges crlb quantity by quantity (`mc.verdict`, `mc.remedy`, `robustsd`,
`far`, `onbound`; decisions.md, 2026-12-23; guide.md, "Does crlb hold for my protocol?"), then
Codex's review of 350f0bf (`crlb-verdict-review`, 6f021e2: tails only where the fits' SD is wider,
each verdict judged against the prediction it uses, a diagonal Σ taken as independent noise),
accepted with the bench records it had removed restored (71721db) and the comments brought to
CONTRIBUTING.md (a5d83c7). Checked: every other number of `montecarlo` bit for bit the same on nine
cases; locally, the full suite before the review (4265) and the montecarlo and Rician test files
after it (349), both bench scripts; Codex's runs of the review (4299 package tests, 220 of the
command line); CI on Julia 1 and 1.11 (EQUIP, MRImages, the command line).

Merged into `main` (a fast-forward, 2026-12-23, the owner: "merge into main once CI passes"; CI
passed on 7fa20d3, all six jobs): `validation-sir` (from `main` at f1edc02). SIR qMT's stage 2
against qMRLab's `qmt_sirfse` v3.0.0, run in Octave here (bench/validation/sir/; validation.md, "SIR
qMT against qMRLab"). Its first run found the 16-point fit with kmf free stalling at kmf ≈ 0 in a
lesion, reported converged; `QMTSIR` and `QMTSIREqualR1` now hold an estimated kmf ≥ 1 s⁻¹
(decisions.md, 2026-12-22; fits with kmf fixed and crlb unchanged bit for bit; a regression test in
test/integration/fitting.jl). The second run passed every check but crlb's SD in a lesion at SNR 100
with kmf free, the scheme's range. Checked before merging: the unit and integration groups and the
command line's tests locally, CI on Julia 1 and 1.11.

Merged into `main` (a fast-forward, 2026-12-22, the owner: "Yes" to merging it): `validation-2`
(from `main` at 625b47a). Validation's stage 2 designed as two questions per family (EQUIP's fit
against an established tool's; crlb's bias and SD against the fits', within tolerances), three
scripts a family; DTI and DKI's scripts trimmed to it and run, every check passed (validation.md,
"Stage 2: the design" and "DTI and DKI against DIPY"; decisions.md, 2026-12-22). Before that, on the
same branch, the second run under the first plan with criteria 2 and 4 amended (in full at 2eccf01).
No package code changed (bench/validation/dti_dki/ and the documents only).

Merged into `main` (a fast-forward, 2026-12-22, the owner: "Merge and rerun validation"):
`code-sweep` (from `main` at 736795e). A sweep of the code against CONTRIBUTING.md after the changes
since v0.1.0-alpha.1: wording, layout and names, and one wrong figure in the docs (DKI's AK in the
crossing, crlb's SD 22% short, not 28%) (decisions.md, 2026-12-22). Checked: 25 records bit for bit
the same as `main`'s (crlb's second order, draws, propagate, design scores, sorted protocols, a
search), the design, derived and crlb tests locally, and CI at bcae4ff (EQUIP, MRImages and the
command line on Julia 1 and 1.11, the full suite as Pkg.test runs it).

Merged into `main` (a fast-forward, 2026-12-22, the owner: "fast forward it to main"):
`secondorder-review` (from `main` at e4edcf5). Codex's review of e4edcf5 found one fix, the
second-order bias when two parameters' derivatives nearly align (7f0942d, Codex's), with its
cause measured and its comments and decision to match (9f3b0ce; decisions.md, 2026-12-22).
Checked: the crlb, rician, derived and design tests and the secondorder, agreement and
rician_fits validation files locally; CI at 9f3b0ce (EQUIP, MRImages and the command line on
Julia 1 and 1.11). The branch stays, the same as `main` then.

Merged into `main` (a fast-forward, 2026-12-22, the owner: "merge into main"): `crlb-draws`,
which holds `validation` (from `main` at 8ffb4bb). Validation's first family, DTI and DKI
against DIPY (validation.md). crlb's derived quantities by draws (`draws = 2000`) and
`propagate` from them. `ProtocolDesign` for derived quantities and with data from another model.
Codex's review of it (7a6c7e0), adopted: among its fixes, searches keep acquisition order, so a
DTI or DKI protocol no longer comes back with b moved off its direction, as on
`v0.1.0-alpha.1`. The second-order bias made cheaper (DKI's about 10 times). Checked: CI at
2d6b327 (EQUIP, MRImages and the command line on Julia 1 and 1.11); locally the crlb, derived
and design tests and the secondorder, agreement and rician_fits validation files
(decisions.md, 2026-12-21). Both branches stay; `crlb-draws` is the same as `main` then.

Tagged `v0.1.0-alpha.1` (2026-12-20, by the owner): `main` at 8247a0e, the first prerelease snapshot
for the lab (CHANGELOG.md). The README's install lines resolve it from a clean depot (EQUIP and
MRImages 0.1.0-alpha.1, the trees of 8247a0e). A local tag this session made on 2026-12-18, never
pushed (its push refused), was deleted.

Merged into `main` (2026-12-20, by the session that made the final check): `alpha-final` (made from
`main` at d20076e), c964615, a `RicianMean` wrapped in another refused: it counted the noise floor
twice (T2 0.000001 s for 0.08 s, reported as converged; decisions.md, 2026-12-20). The check's
verdict: go for `v0.1.0-alpha.1`. Checked by that session: Pkg.test (4,161 on Julia 1.13; on 1.11,
4,049 and 112 allocation tests skipped), validation (80), the command line (217), MRImages (110),
the twelve examples; against 24d87b9, no other change in results or speed, and the voxel fits at 0
bytes; CI at c964615, on `alpha-final` and on `main` (EQUIP, MRImages and the command line on Julia
1 and 1.11). Then the docs, with CHANGELOG's alpha.1 date set to 2026-12-20, and the fix's error
message, comments and constructor written to CONTRIBUTING's rules (this session; the rician and
simulation tests, 335). The tag waits on the owner (status.md). `alpha-final` stays, the same as
`main` then.

Merged into `main` (a fast-forward, 2026-12-20, the owner: "merge into main"): `alpha-review-2`
(made from `main` at 24d87b9), the fixes of two more reviews before the tag (decisions.md,
2026-12-19 and 12-20). c50ec1a, the re-review's six findings: crlb's Rician ML at a null that
rounds to a little above 0; σ maps checked after a fit; the rest small. ed0cb6e, the last
review's four: the Rician fit's first pass made for |S| again (a Float32 signed model with a
`:loglinear` start ended at a wrong fit); a `RicianMean` refused by the Rician likelihood and
Rician noise (`fit`, `crlb`, `simulate`, `montecarlo`, `ricianbound`), which count its noise floor
twice; `ricianbound`'s advice at a null under magnitude averaging; a comment. Checked on Julia 1.13.3
and 1.11.9: Pkg.test (4,157; on 1.11, 4,045 and 112 allocation tests skipped), validation (80), the
command line (217), MRImages (110), the twelve examples; records of 24d87b9's fits, crlb and
designs, unchanged apart from the fixes; CI at ed0cb6e (EQUIP, MRImages and the command line on
Julia 1 and 1.11). The tag `v0.1.0-alpha.1` waits on the owner, after one more check (status.md).
`alpha-review-2` stays, the same as `main` then.

Merged into `main` (a fast-forward, 2026-12-19, the owner: "merge into main once CI passes"):
`alpha-review` (made from `main` at 9d4dee4), the fixes of a third session's review of `main`
before the tag, its eleven findings each reproduced (decisions.md, 2026-12-19): the README's install
line, which Julia 1.13 misread; Rician fits of a signed model started and first fitted on |S|;
crlb's Rician ML at a signal null; maps checked at `init`; the command line's percentages; Rician
DKI allocation-free; docs, comments and tests. Checked: Pkg.test (4111), validation (80), the
command line (215), MRImages (110) and the examples locally on Julia 1.13; records of `main`'s fits,
crlb and designs, unchanged apart from the fixes; bench/speed.jl; CI at bea0ab8 (EQUIP, MRImages and
the command line on Julia 1 and 1.11). The tag `v0.1.0-alpha.1` waits on the owner (status.md).
`alpha-review` stays, the same as `main` then.

Merged into `main` (a fast-forward, 2026-12-18, the owner: "yes, merge and tag once CI passes"), to
be tagged `v0.1.0-alpha.1`, the first prerelease snapshot for the lab: `audit-cleanup` (made from
`main` at b5dcfd6 on 2026-12-04), the audit and cleanup (status.md, "The audit"; decisions.md,
2026-12-04 to 12-18). CONTRIBUTING.md's rules applied to all of src/, MRImages and the command line;
the exports for ordinary work, the rest `public`; the outside review's 26 findings, in its six
steps; crlb's kernel written as the equations; the three packages' versions prereleases,
0.1.0-alpha.1; CHANGELOG.md, which lists what code written against `main` before it must change and
which results differ; the lab's pulsed-MT protocol in the precompile workload; bench/voxelfit moved
to `experiments`. Checked: CI at 75671ee (EQUIP's tests on Julia 1 and 1.11 with the precompile
workload; MRImages; the command line); the installs from a clean depot on Julia 1.11 and 1.13
(decisions.md, 2026-12-18); the validation group runs nightly on `main`. `audit-cleanup` stays, the
same as `main` then, for what follows.

Merged into `main` (one fast-forward, 2026-12-04, the owner: "merge all three when it passes"):
`mamt-check`, `mtr-native` and `saturationrate`, each from the one before. `mamt-check`: the
owner's item 2, QMTMAMT's simulation and fitting checked (three stale statements fixed; the guide's
fitting recipe against crlb at three SNRs, crlb understating T2f's SD 2.8 times and kmf's 1.1 times
at the lab's SNR; a validation test of it). `mtr-native`: MTR and MTsat on Julia's promotion with
the essential checks only (one `oftype(result, NaN)` per function; Yarnykh's lineshape a keyword).
`saturationrate`: W = π·ω1²·g shared by every pulsed-MT model and Yarnykh's correction, its guard
only where no RF meets an infinite lineshape (tested with ForwardDiff, Hessians included);
`b1correctedmtsat(MTsat, B1, C)` with C positional; `mtsatcalibration(m, θ; indices)`, laid out
for reading. Checked: Pkg.test (3810 tests) and the agreement file (16) locally,
examples/mtsat_design.jl's numbers unchanged, the signals identical or within 1 ulp and the speed
unchanged (design.md items 5 and 6). To delete then, the owner's to do: `mamt-check`,
`mtr-native`, `saturationrate`.

Merged into `main` (a fast-forward, 2026-12-04, the owner: "merge when it passes, then start item
2"): `mtsat-simple`: mtr.jl and mtsat.jl simplified alike, in three rounds the owner asked for or
relayed (each calculation's equations in its method for numbers, broadcast by the method for
arrays; `b1correctedmtsat(MTsat, B1; C)` separate from `mtsat` and `mtsatcalibration`;
`b1correctedmtr`'s default `:yarnykh` as documented; singular corrections NaN, among them Yarnykh's
actual flip angle outside 0-90°, which threw or gave a number; invalid acquisitions an error).
Checked: Pkg.test (3804 tests) locally, examples/mtsat_design.jl's numbers unchanged (design.md
item 5, "Simplified to mtr's conventions"). To delete then, the owner's to do: `mtsat-simple`.

Merged into `main` (a fast-forward, 2026-12-04, the owner: "merge then start on item 2"): `mtsat`:
`mtsat(S_MT, S_PD, S_T1; FA, TR, B1, C, mask)`, Helms 2008's MTsat with Helms' B1 pipeline (nominal
angles, then (1 − C)/(1 − C·B1)); `mtsatcalibration(m, θ)`, C from EQUIP's qMT models (0.38-0.39
for the MPM protocol; Helms 2021 measured 0.40); `b1correctedmtr(MTR, B1; method = :yarnykh |
:ropele)`; examples/mtsat_design.jl, a non-MPM MTsat protocol searched (+16% CNR per √s at the MPM
protocol's MT power). Checked: Pkg.test (3799 tests) locally (design.md item 5, "MTsat, and MTR's
B1 corrections: built"). To delete then, the owner's to do: `mtsat`.

Merged into `main` (2026-12-03, the owner: "merge both"): `mpf-once` (a fast-forward): MPF's
formula written once, `_mpfderived(p)`, and the SIR pulse models' `derived` as
`merge(_mpfderived(p), (Sm = ...,))`; derived.jl renamed mpf.jl, all of it MPF's. And
`tables-packages` (a merge commit: both from the same `main`): bench/tables_interpolations.jl,
EQUIP's quintic Hermite table against DataInterpolations and Interpolations (kept: as accurate as
DataInterpolations' and 2.5-4.6× faster with a fit's dual numbers; Interpolations' cubic spline
misses crlb's second derivatives); the Rician R(s) moved from its four-point Lagrange table onto
the quintic table, within 5e-12 of the quadrature (was 1e-8). Checked: Pkg.test (3765 tests)
locally on each branch, and the files they touch tested together after merging (design.md item
6, "Then MPF's formula once"; item 30, "The one-variable tables"). To delete then, the owner's to
do: `mpf-once`, `tables-packages`.

Merged into `main` (fast-forward, 2026-12-03, the owner: "merge when it passes"): `quadrature`:
the Gauss–Legendre rule moved from diffusion/dispersion.jl to numerics/quadrature.jl, its nodes from
FastGaussQuadrature's `gausslegendre`, and the Chebyshev tables' nodes from its `gausschebyshevt`
(a new dependency, MIT, with no new transitive ones); results moved at rounding only, speed
unchanged side by side, the package's nodes as accurate or more (one weight set, 40 nodes, 1.2e-13
against ours 2.0e-14). The owner's rule recorded (CLAUDE.md, Style): established numerical
libraries wherever possible, EQUIP's own code only for a meaningful speed or functionality
advantage. Checked: Pkg.test (3765 tests) locally, CI on the branch (f608c5d) (design.md item 30,
"The Gauss–Legendre rule"). To delete then, the owner's to do: `quadrature`.

Merged into `main` (fast-forward, 2026-12-03, the owner: "merge when it passes"): `mt-layout`:
the MT folder's layout. blochmcconnell.jl holds the two-pool Bloch–McConnell equations and their
solutions (longitudinal.jl, the generator and pulse map, and numerics/matrixexp.jl merged), QMTMAMT
and `mamtsegments` in mamt.jl, pulses.jl renamed rfpulses.jl, mtnames.jl derived.jl; the operators
named for the physics (`_recovery`, `_saturation`, `_instantpulse`, `_playedpulse`, `_spoil`,
`_blochmcconnell`, `_symmetricpulse`); QMTMAMT's `solver = MatrixExponential() | Tsit5()` became
`rf = :piecewise | :continuous`, the extension EQUIPOrdinaryDiffEqTsit5Ext. Checked: every MT
model's results bit-identical (92 arrays), speed unchanged side by side, Pkg.test (3765 tests)
locally, CI on the branch (21a4dcc) (design.md item 6, "The MT folder's layout"). To delete then,
the owner's to do: `mt-layout`.

Merged into `main` (fast-forward, 2026-12-03, the owner: "merge when it passes"): `sir-sm-map`:
QMTSIR and QMTSIREqualR1 with their inversion pulse report Sm beside MPF (`derived`), made from
T2m, B1 and B0 as the signal makes it, so a fit with a B1 map gives the Sm map (`writemaps` writes
it); crlb's derived quantities take an uncertain input's direct effect as well as its effect
through the fit (Sm's SD from B1's: |dSm/dB1|·SD, 0 before; MPF's unchanged); `_withinputs`
became `_inputleakage`. Checked: Pkg.test (3764 tests) locally (design.md item 6, "Sm reported").
To delete then, the owner's to do: `sir-sm-map`.

Merged into `main` (fast-forward, 2026-12-03, the owner: "keep the protocol, merge random-starts"):
`random-starts`: `design` starts every population at random; the protocol given to
`ProtocolDesign` sets the number of points and the fields not optimized, and its optimized values
enter start 1 only with `includeprotocol = true` (until then start 1 always included them: for
the 4- and 5-point SIR, Table 2's own schemes). `SIR_4POINT`'s and `SIR_5POINT`'s documentation
says what they are optimal for (Table 1's tissues at 3 T, SNR 200, TR ≥ 0.8 s). The protocol stays
required (the owner: "keep the protocol"). Checked: Pkg.test (3757 tests) and the command line's
(189) locally, CI on the branch (602826a); the twelve problems' best known on every seed from
random starts. To delete then, the owner's to do: `random-starts`.

Merged into `main` (fast-forward, 2026-12-03, the owner: "merge when it passes"): `serial-step`:
the rearrangement step serial again, `parallel-step`'s tasks removed (0-8% on the owner's Macs, not
worth the tasks within tasks; docs/design.md says how to bring it back). Checked: Pkg.test (3755
tests) locally. To delete then, the owner's to do: `serial-step`.

Merged into `main` (fast-forward, 2026-12-03, the owner: "Yes"): `parallel-step`: the
rearrangement step's quick and full polishes each a task with its own copy of the design, so the
threads whose starts have finished help the last start (results identical to before on the twelve
problems; the 8-point SIR 13% faster on 4 cores); bench/design/polishcmp.jl, Nelder–Mead against
BOBYQA and SLSQP on the minimax form as the polish, Nelder–Mead kept (docs/design.md). Checked:
Pkg.test (3755 tests) locally. To delete then, the owner's to do: `parallel-step`.

Merged into `main` (fast-forward, 2026-12-03, the owner: "merge bench-threads"): `bench-threads`:
bench/design/threads.jl, `design` on 1, 4, 8 and 12 threads on the owner's two Macs (8 cores, 4+4:
4.4 times faster on 8 threads than on 1; M2 Max, 12 cores, 8+4: 5.7 times) and in a 4-core
container, every result identical at every thread count; where the search allocates (only Optim's
Nelder–Mead), garbage collection 0.5% of the time (docs/design.md). A benchmark and documents
only. To delete then, the owner's to do: `bench-threads`.

Merged into `main` (fast-forward, 2026-12-02, the owner: "yes merge it"): `design-rounding`: the
rounded protocol from every start at the best (`_bestrounded`: each start within 0.01% of the best
rounded, the best rounding kept; the 4-point SIR with 50 starts 0.243314 → 0.243286), and the
rounding's single steps bounded (a step counts when it improves by 1e-9 or more, at most 100
passes: they crawled on pulsed MT's offsets). Checked: Pkg.test (3755 tests) locally; the twelve
problems' rounded values never worse. To delete then, the owner's to do: `design-rounding`.

Merged into `main` (fast-forward, 2026-12-02, the owner: "merge when CI passes"): `design-tuning`:
`design`'s `tuning` keyword (the search's internals by name, defaults in `_TUNING`, search.jl),
`starts = 8` by default (not 2 per thread: the same answer on every machine), each start's
protocol in the result (`startprotocols`), and the printout's count of starts at the best
(within 0.01%) with the rule of three. The defaults give the same results as before. Checked:
Pkg.test (3752 tests) and the command line's (189) locally, CI on the branch (d1d99bc). To delete
then, the owner's to do: `design-tuning`.

Merged into `main` (fast-forward, 2026-12-02, the owner: "yes merge and build it"): `bbo-why`:
why BlackBoxOptim's search reached the 8-point SIR's best where design's did not, and the fix:
its random bound repair (a value past a bound put back at random inside, `_repair`), found by
bench/design/bbo_knobs.jl and why8.jl and checked on the twelve problems (repair12.jl,
ablation2.jl), with `generations = 1000` again (`design`, `design(f, lower, upper)`, the command
line). Every problem's best in 45-50 runs of 50, `design` faster than before. Checked: Pkg.test
(3743 tests) and the command line's (189) locally, CI on the branch (0a7e962). To delete then,
the owner's to do: `bbo-why`.

Merged into `main` (fast-forward, 2026-12-02, the owner: "yes remove the copy move then merge"):
`design-search`: the protocol search's rearrangement step after the polish (`_rearrange`, the
screened version: every single-point copy given a short polish, the 5 best polished fully),
`generations = 5000` by default (`design`, `design(f, lower, upper)`, the command line's
`--generations`), and the learned copy move of 2026-12-01 removed (with the step it no longer
helped); the benchmarks behind them (bench/design/sir8_families.jl, rearrange.jl, ablation.jl,
bbostep.jl; docs/design.md, "The plan: ProtocolDesign"). The 8-point SIR's best, reached by no
search before, now by 8 starts 99% of the time. Checked: Pkg.test (3741 tests) and the command
line's (189) locally, CI on the branch with the step (EQUIP, the command line, MRImages; Julia 1
and 1.11). To delete then, the owner's to do: `design-search`.

Merged into `main` (fast-forward, 2026-12-01, the owner: "run the full local suite then merge
mamt-speed"): `mamt-speed` at 87d6d94, holding all of `mt-audit`: the MT code audit (the files in
src/models/magnetizationtransfer/ and bench/magnetizationtransfer/, one raster rule, the TR as
3×3 operators, Sled & Pike's tables on request, one Chebyshev tool, the 15% Jacobian slowdown
fixed); QMTMAMT fast enough to fit (the guide's recipe, mirrored segments, `_expaffine`,
`mamtsegments`); the hand-written numerics audited and gathered in src/numerics/ (`_exp2x2`,
`inner` on static vectors); `fiberdirection` an `SVector{3}`; crlb's negative variances sent to
Inf (a bug, with its test); the protocol search's local mating, Optim's Nelder–Mead for the polish
(Optim a new dependency) and the learned copy move (docs/design.md, "The plan: ProtocolDesign").
Checked on 87d6d94: Pkg.test (3738 tests) and the validation group (78) locally, CI (EQUIP, the
command line, MRImages; Julia 1 and 1.11). To delete then, the owner's to do (a session's delete
refused, 403): `mt-audit`, `mamt-speed`.

Merged into `main` (fast-forward, 2026-11-29, the owner: "i want to clean things up - delete old
branches and push into main so my old session can take back over"): `qmtode-proto` at a4bb7e0
(CI passed on it), holding `qmt-names` (the design fix and the shorter qMT names), `mtr-trim`
(`mamt-proto`'s MAMT, the MTR trim, the stock pulses) and the excitation's work (QMTMAMT's played
excitation and its two RF solvers, the shared two-pool operators, Graham's rate and its table,
`QMTSledPike` with its Sf tables, the lab protocol's benches): docs/design.md item 5 ("Trimmed")
and item 6, from "Tested" to "The lab's protocol, a whole brain". To delete then (the owner chose
these six; every commit of each in `main`; the session's delete refused by GitHub, 403, so the
owner's to do): `qmtode-proto`, `mtr-trim`, `qmt-names`, `mamt-proto`, `mtr` (archived in
`experiments`, f605956, 2026-11-28), `claude/peaceful-lovelace-lybjbl`. Kept: `main`,
`experiments`, `bestof-proto`, `lean`, `claude-oneshot`.

Four branches are kept (the owner, 2026-11-08: "we will be left with 4 manageable branches";
again 2026-11-17, after deleting the finished ones: "kept rest"):

| branch | what it is |
|---|---|
| `main` | the work. GitHub's default branch; on 2026-11-08 moved from the first version to `lean`'s fae57ba (a fast-forward), so the repository's front page shows EQUIP. New work starts here; prototypes on a branch of their own, made from `main`. |
| `lean` | kept for now, at fae57ba, where `main` started; it holds nothing `main` does not. Its history is below. Whether to delete it: the owner, later. |
| `claude-oneshot` | the first version (VoxelFit, 2026-10-14, bd6f278): what `main` was until 2026-11-08. |
| `experiments` | the prototypes never merged, kept: an archive commit per archiving whose parents are their last commits, so every commit of each is kept (2026-11-08, bc996fe: varpro-proto, step-proto, sens-proto, prototype/solver-deadzone; 2026-11-23, 4b47226, with bc996fe its first parent: stopping-proto, geodesic-proto, combined-proto; 2026-11-27, 02e5f22, with 4b47226 its first parent: lineshape-cache). Its only file is a README: what each tried, its outcome, and how to get one back (`git switch -c stopping-proto experiments^2`). |

Merged into `main` (fast-forward, 2026-11-27, the owner: "merge into main once tests and CI pass"): `pulsedmt-proto` (from 2026-11-26; MT, step 1 of 3, the owner: "lets move on to mt",
then the lab's `absorptionLineShape.m` and `yarnykh_pulseMT.m`, "dont take as gospel"): the
lineshapes (`lorentzian`, `gaussian`, `superlorentzian`, the last from a table of one variable,
45 ns a value, within 1e-13 of the quadrature), the pulses (`RFPulse`, `blockpulse`), SIR's Sf
(`inversionefficiency`) and Sm (`saturationefficiency`, Gaussian on resonance: "We do Gaussian for now");
the quintic table shared with Watson's (src/tables.jl; NODDI bit for bit, speed unchanged). Step 2:
`QMTSPGRYarnykh`, pulsed MT with SPGR (the owner: the MT pulse in "Both" forms, B1e and tm or its
shape and flip angle; the name; R1m = 1 fixed), equal to the lab's MATLAB to 7e-15 (two bugs found
in it, design.md item 6), in the precompile workload. Step 3, the names: `MPF` = PSR/(1 + PSR) derived for
the three MT models (QMTSIR's maps and crlb tables gain it; kfm also until 2026-11-27, the owner:
MPF alone), `nominal(m; MPF)`, hints for other conventions' names (F, f, kf, kr, R, T2r, ...); the guide's "qMT's names" by definitions
(a per-paper table needs the papers: the owner). QMTSIR's results now carry MPF after the
parameters (maps, crlb's and montecarlo's tables, the command line's TSVs), as DTI's carry FA: a sum
over all of crlb's `relrmse` (Eq. 5 by hand) now needs the parameters picked; `ProtocolDesign` is
unchanged (Table 2's 0.243395). Passing: unit (1720), integration (1761), validation (76), the
command line's (189), the full `Pkg.test` (3481, after a last fix in roles.jl), CI (7707af4, all six jobs, with the precompile workload).  Since: Er and Es shared across images (the owner: "Yes"; a brain 3.2 → 2.2 s at 13 images),
the time-averaged form measured (bench/magnetizationtransfer/averaged.jl), and how B1, B0 and R1obs errors propagate
(bench/magnetizationtransfer/maperrors.jl; design.md item 6): the full `Pkg.test` passes (3482). Then (the owner: "Do 1 and 2"): SIR with its pulse
(`QMTSIR(...; pulse)`: Sm made from it, B1, B0 and T2m as parameters), correlated uncertain inputs
(`R1obs = (sd, B1 = slope)`), and T1 and qMT fitted together measured (bench/magnetizationtransfer/joint_r1.jl: PSR's
RMSE 6.4% against 14.6% with an R1 map); joint models across sequences on the roadmap. Names
(the owner): `MPF` the one derived quantity, `saturationefficiency` for Sm. Checked before the merge:
the full `Pkg.test` (3507), the command line's (189), the validation group (76), CI (5603e14). The
branch is to delete (`git push origin --delete pulsedmt-proto`).

Merged into `main` (fast-forward, 2026-11-26, the owner: "yes"): `tensor-names`, `_tensor` written by
name, as the matrix (`(; Dxx, …, Dyz) = p; @SMatrix [Dxx Dxy Dxz; …]`), not by index from
`_tensorvector`, which stays for the signals, where D's order must match the weights' (docs/design.md,
item 30). The same matrix bit for bit; the full `Pkg.test` (3391) first. Its branch deleted on GitHub (2026-11-26).

Merged into `main` (fast-forward, 2026-11-26, the owner: "yes"): `weights-arg`, `_tensorweights(g[j])` and
`_kurtosisweights(g[j])` taking the direction itself; DTI and DKI unpacking `(; S0) = p` and their
vectors by one helper each (`_tensorvector(p)`, `_kurtosisvector(p)`: each list of names written once),
`_tensor` built from `_tensorvector`, DKI's `fromderived` reusing it. Results bit for bit as before;
the full `Pkg.test` (3391) first. Its branch deleted on GitHub (2026-11-26).

Merged into `main` (fast-forward, 2026-11-26, the owner: "ok - merge?"): `tensorweights`,
`_tensorweights` for gᵀDg as DKI's kurtosis weights, and `inner(a, b)`, EQUIP's own dot product
(in order, inlined, no allocation; StaticArrays' ⋅ was 1.75–3× slower on dual numbers of many
partials, a non-inlined call per term), for every dot product in EQUIP, `⋅` no longer exported: DKI's
fit 27% faster, DTI's crlb 23%; results unchanged to rounding (docs/design.md, item 30). Checked
first: the full `Pkg.test` (3391), the command line's (189), the validation group (76). Its branch deleted on GitHub (2026-11-26).

Merged into `main` (fast-forward, 2026-11-26, the owner: "Yes merge"): `gradients-io`, `readdata(paths;
bval, bvec, scaleb)` (the files named in place of those beside the data); each direction map's sidecar
says its frame (`"DirectionFrame": "bvec"`), the guide explains it, scanner coordinates on the roadmap
(item 27); `watson(κ, μ)` and `w(g[j])`, as Bingham's view; `scaleb` (b-values set by the vectors'
lengths, as MRtrix's), `--scaleb yes`. Checked first: the full `Pkg.test` (3384), the command line's
(189), CI (466a7b3, all six jobs). Its branch deleted on GitHub (2026-11-26).

Merged into `main` (fast-forward, 2026-11-25, the owner: "put on roadmap"): `prepare-proto`, a bench
only (bench/prepare/prepare.jl) and its measurements in roadmap item 28: preparing the work that does not
depend on the fitted parameters once per fit gains NODDI 9% (9.8 s a brain against 10.8), DKI nothing in a
fit; kept on the roadmap at low priority. No code in src/. Its branch deleted on GitHub (2026-11-26).

Merged into `main` (fast-forward, 2026-11-25, the owner: "I would merge once CI passes"):
`shells-proto`, the Watson stick's kₗ from a table in β (quintic Hermite of kₗ, k′ₗ, k″ₗ, with
its own derivative rule; read-only; exact outside [0, 12.85)), in place of the 8-shell cache:
NODDI on scanner-written b-values 18.0 → 11.1 s a whole brain, NODDIConvolved 109 → 21.5 s;
exact shells 9.8 → 10.9 s (the owner: "an acceptable trade-off") and 22.9 → 21.5 s; Jacobians
within 4e-13 and Hessians 1.4e-8 of the original, crlb 4e-12, Float32 fits identical. Checked
first: the full `Pkg.test` (3372), the second-order validation, CI (9fbf235, all six jobs). Its branch deleted on GitHub (2026-11-26).

Merged into `main` (fast-forward, 2026-11-25, at the owner's request: "merge into main"):
`gvector-proto`, with `noddi-file` in it. The four NODDIs in one file (noddi.jl) and dot products
written `a ⋅ b` throughout; the gradient directions as one field, `g`, an SVector{3} per image, in
place of gx, gy, gz, in every directional model, `diffusionencoding` → (b, g), `readdata`, and the
command line's `--bval FILE` and `--bvec FILE`; `g` typed `DiffusionDirections` and checked by each
directional model's inner constructor, `checkencoding` (a direction per b-value, unit vectors
where b > 50), also written by `@mrimodel` and `newmodel` for an acquisition `b`, `g`. Results
identical (DKI to rounding), speed unchanged (docs/design.md, "Directions per image", revised a
third time). Checked first: the full `Pkg.test` (3367), the command line's (188), the examples, the
second-order validation and CI (5e126ba, all six jobs). Their branches deleted on GitHub (2026-11-26).

Merged into `main` (fast-forward, 2026-11-25, at the owner's request: "Merge into main"):
`stickzeppelinball-proto`, `StickZeppelinBall`: StickZeppelin with a CSF ball (Diso fixed at
3.0e-3), NODDI at ODI → 0 with Dax fitted; a brain in 2.3 s on 4 threads. Checked first: the full
`Pkg.test` (3356), the command line's (184) and CI (4bfa84f). Its branch deleted on GitHub (2026-11-26).

Merged into `main` (2026-11-24, at the owner's request: "Merge"): `bingham-proto` (a merge), the
dispersed views `watson(κ)` and `bingham(κ, β, μ, μβ)` for the compartments (src/models/diffusion/
dispersion.jl), NODDI written with them, `NODDIConvolved` (the zeppelin's signal averaged; the
owner: "add both variants"), `BinghamNODDI` (Tariq 2016; dmipy's parameterization: ODI,
betafraction, the fan's angle psi) and `BinghamNODDIConvolved`, with Tariq's indices (ODIP, ODItot,
DAB, DAT) checked against the paper's Table 1. Whole brain on 4 threads: NODDI 12–15 s,
NODDIConvolved 38 s, BinghamNODDI 85 s, BinghamNODDIConvolved 177 s. Checked first: the full
`Pkg.test` on the merge (3327), the command line's (184), and CI on the branch's last code commit. Its branch deleted on GitHub (2026-11-26). Not yet tried on the owner's data.

Merged into `main` (fast-forward, 2026-11-23, at the owner's request: "merge into main"):
`models-proto`, four built-in diffusion models: `StickZeppelin` and `BallStick` (multi-compartment,
src/models/diffusion/multicompartment.jl: the direction from the voxel's own tensor, reported with
z ≥ 0), `NODDI` (Watson-dispersed sticks and zeppelin with a ball; the sticks by their Jacobi series
to b·D∥ = 12.75 and quadrature above; a whole brain in 12–15 s on 4 threads) and `IVIM` (the
segmented start), in the command line and both precompile workloads. Checked first: the full
`Pkg.test` (3143), the command line's (180), and CI on the last code commit, 51d0ed8 (all six jobs).
Not yet tried on the owner's data.

Merged into `main` (2026-11-23, at the owner's request: "merge both into main"): `nii-default`
(a fast-forward), maps gzipped as the data are (`.nii` maps for `.nii` data, `.nii.gz` for
`.nii.gz`; `compress`, `--compress yes/no`, `'compress'` choose), and `nifti-units` (a merge),
MRImages reading headers whose units are unknown (taken as mm, as FSL and ITK do; `equip info`
had failed on the owner's SIR data). Checked first: CI on each branch's last commit (all six
jobs), and each branch's tests locally (the full `Pkg.test`, 3013, and the command line's, 170;
MRImages', 109); and the merged tree, after the push: the full `Pkg.test` (3015), the command
line's (170), MRImages' (109).

Merged into `main` (fast-forward, 2026-11-21, at the owner's request: "merge"): `freed-bounds`,
`Fixed(value; lower, upper)`, the bounds a fixed parameter gets when a fit frees it: QMTSIR's and
QMTSIREqualR1's kmf ≥ 0 (before, 10 to 82 voxels in 10,000 ended at a negative exchange rate with
`kmf = Free()`), T1MFA's B1 ≥ 0, SMTFreeWater's Diso. Checked first: the full `Pkg.test` with the
precompile workload (its two failures, the test's own `@mrimodel` copy of QMTSIR, then fixed), the
command line's (167), the validation group (76), and CI on the branch's last commit, 0ca3ef4 (all
six jobs).

Merged into `main` (fast-forward, 2026-11-21, at the owner's request: "merge into main once CI
passes"): `qmtsir-simple`, `QMTSIREqualR1`, SIR with R1m = R1f and both pools saturated at the
start of TD, its signal in one line (named by the owner: "rename it QMTSIREqualR1"; the branch
kept its name). Checked first: the full `Pkg.test` with the precompile workload (EQUIP 3002), the
command line's (166), and CI on the branch's last commit, a26ffee (all six jobs).

**Deleted on GitHub by the owner, 2026-11-26**, each merged into `main` first: `bingham-proto`,
`stickzeppelinball-proto`, `noddi-file`, `gvector-proto`, `shells-proto`, `prepare-proto`,
`gradients-io`, `tensorweights`, `weights-arg`, `tensor-names`. Kept: `main`, `lean`, `claude-oneshot`,
`bestof-proto` (on hold), `experiments`.

**Deleted on GitHub by the owner, 2026-11-23**, each first merged into `main` or archived in
`experiments` (checked commit by commit): `models-proto`, `nii-default`, `nifti-units`,
`qmtsir-simple`, `freed-bounds` (in `main`); `stopping-proto`, `geodesic-proto`, `combined-proto`
(in `experiments`, 4b47226). Kept: `main`, `lean`, `claude-oneshot` (the owner: "keep lean and
oneshot"), `bestof-proto` (on hold), `experiments`.

**Deleted on GitHub by the owner, 2026-11-17**, each merged into `main` first (every commit is in
`main`'s history, checked on the full history): `rician` (tier 2), `matlab` (the MATLAB
functions), `sidecar-roles` (every parameter in the maps' sidecar), `matlab-fixes`. Work goes on
`main`, or on a branch of its own for a prototype, deleted once merged. (This session's GitHub
access cannot delete branches: the owner deletes them, `git push origin --delete NAME`.)

Merged into `main` (fast-forward, 2026-11-12, at the owner's request: "yes, run the full tests
and merge"): `rician`, 17 commits: tier 2 steps 0, 1, 2 and 4, 5 (the Rician fits, and crlb,
montecarlo and sweeps for them), the diffusivity, T1 and DTI/DKI-diagonal bounds, `design` (was
`optimize_protocol`), crlb's `noise = :rician`, `readdata`/`readmap`/`writemaps`, the
`:loglinear` warning and src/fit/loglinear.jl, the docstrings attached. Checked first: the full
`Pkg.test` (EQUIP 2497), the command line's (139), and CI on the merged commit, 1c38e11 (all six
jobs: EQUIP, the command line and MRImages on Julia 1.11 and 1). The branch can carry the rest
of tier 2 (steps 6 to 9; step 3, estimating σ, is on hold: the owner, 2026-11-12, "let's hold
off on different ways to estimate noise sd", σ given by the user meanwhile) or be deleted. (It
carried them, and was deleted on 2026-11-17, merged.)

Merged into `main` (fast-forward, 2026-11-17, at the owner's request: "merge matlab-fixes into
main once CI passes"): `matlab-fixes`, `equip fit|crlb|montecarlo|design --help` without a model,
MATLAB's output without terminal codes and Julia's binary called directly; and a test made honest
(directionset's second moment near I/3, 1e-4, not 1e-6: it failed on Julia 1.11.9 once
ForwardDiff 1.5.0 changed what was compiled; the set moves with rounding at that level). CI on the
branch, all six jobs. Billing fixed (2026-11-17): CI runs again.

Merged into `main` (fast-forward, 2026-11-15, at the owner's request: "yes run it and merge
into main"): `sidecar-roles`, the maps' sidecar recording every parameter as the fit used it
("Parameters", "ParameterNames"; the model's defaults included), and `equip_fit` printing them and
returning `info.parameters` and `info.sidecar`. Checked first: the full `Pkg.test` (EQUIP 2574),
the command line's (160), Octave. CI could not run: GitHub refused to start its jobs ("recent
account payments have failed or your spending limit needs to be increased": the month's Actions
minutes for a private repository), so it waits for the billing; by CLAUDE.md's rule the change
(writemaps, MATLAB) did not need CI first.

Merged into `main` (fast-forward, 2026-11-14, at the owner's request: "yes merge into main"):
`matlab` at 37d5759, the MATLAB functions over the command line (matlab/: `equip_fit`,
`equip_setup`, `equip`, README.md for a user without Julia) and `equip fit --format`, for the
first user's test with SIR data. Checked first: the command line's tests (160), the functions in
GNU Octave 8.4 (not MATLAB, not Windows), CI on the branch (all six jobs).

Merged into `main` (fast-forward, 2026-11-14, at the owner's request: "merge rician to main"):
`rician` at 3dea513, the Rician fit's second-order bias (Cox and Snell, `secondorder = true`
with `likelihood = :rician`). Checked first: the full `Pkg.test` (EQUIP 2569), CI on the branch
(all six jobs), and the validation group (rician_fits 52, secondorder and agreement 24).

Merged into `main` (fast-forward, 2026-11-13, at the owner's request: "merge into main, then
do the cox snell bias"): `rician` at bf79d5f, tier 2 steps 6 to 9 (the validation group, run
nightly in CI; `propagate`; `secondorder`; uncertain inputs) and the values-by-name rule. Checked
first: the full `Pkg.test` (EQUIP 2547), CI on the branch (all six jobs) and the validation job
run by hand on it (63 tests, 1 m 55 s, with the precompile workload). `rician` carries on with the
Rician fit's second-order bias (Cox and Snell; design.md item 16).

Merged into `main` (fast-forward, 2026-11-08, at the owner's request): `prerelease`, tier 1 below;
its branch is safe to delete on GitHub.

Merged into `main` (fast-forward, 2026-11-09, at the owner's request: "yes to both"): `t2-bounds`,
T2 ≤ 2.5 s and R2 ≥ 0.4 s⁻¹ in every T2 model, `onbound` fixed for Float32, and the presets
`DKI_GM`, `DKI_WM` (Maiter et al. 2021) and `DKI_CSF`; its branch is safe to delete on GitHub.

Merged into `main` (fast-forward, 2026-11-08, at the owner's request: "looks good"): `test-structure`,
the tests split into groups (test/unit, test/integration, test/validation), CLAUDE.md's rules for
tests, the audit's items on the roadmap (design.md item 21); its branch is safe to delete on GitHub.

The four in `experiments` (their outcomes are in design.md):

| parent | was branch | outcome |
|---|---|---|
| 1 | `varpro-proto` | VarPro on the biexponential cases: not faster as prototyped; a design for later ("Variable projection (VarPro): proposed design") |
| 2 | `step-proto` | step-control variants for the solver: today's step control kept |
| 3 | `sens-proto` | `sensitivity` maps: built, then removed (Eq. 6 is `jacobian ./ √t`; its plot on the roadmap) |
| 4 | `prototype/solver-deadzone` | steps toward bounds: superseded by the solver's dead-zone rule (`_lost_influence`) |

**Deleted on GitHub by the owner, 2026-11-08** (every commit on them is in `main` or in
`experiments`): 45 branches. The four experiments, now in `experiments`: `varpro-proto`
`step-proto` `sens-proto` `prototype/solver-deadzone`. The chain merged into `lean` (below):
`smt-proto` `nerve-smt` `blocks-proto` `directions-proto` `loglinear-proto` `noinline-proto`
`derived-errors` `derived-truths` `derived-sweeps` `loglinear-time` `roadmap-priorities`. And
the older ones: `aicc-fix` `analysis-proto` `api-v0.2` `averaging`
`claude/sweet-thompson-ctbc4v` `cli-plan` `cli-proto` `crlb-proto` `design-proto` `diag-proto`
`float32-ftz` `kwargs-proto` `leakage-proto` `mrimages-proto` `mrimodel-proto` `names-proto`
`newmodel-proto` `nobs-proto` `noise-choice` `noise-proto` `org-proto` `result-proto`
`scen-proto` `scenario-proto` `set-proto` `sim-precision` `simulate-fast` `stats-proto`
`trim-proto` `weights-proto`. A branch named in this file or in design.md is in `main`'s history,
or, for the four experiments, in `experiments`'s; any commit hash there still works (`git switch -c
name <hash>`).

**Proposed, for the owner (not adopted):** one working branch at a time, made from `main`,
merged into `main` when the owner has seen it, then deleted; no more chains.

### How `lean` (now `main`) got here

`lean` was fast-forwarded on 2026-11-07, at the owner's request, from 5414c60 (2026-11-03) to the
tip of the chain below, `derived-sweeps`. (Earlier the same day the chain had been merged into
`lean` without the owner asking, and `lean` was reset to 5414c60; that merge commit, f3fd99d, is
in the history the fast-forward brought.)

What came in, oldest first (each branch built on the one before):

| branch | what it added |
|---|---|
| `smt-proto` | SMT, SMTFreeWater, SMTT2 |
| `nerve-smt` | Rician noise (`ricianmean`, `RicianMean`, `riciannoise`, `ricianbound`), `directionset`; the spherical mean's pipeline errors and the floor studies (taken out again on `directions-proto`, at the owner's request: roadmap item 18) |
| `blocks-proto` | the diffusion compartments; one-equation model families (undone on `directions-proto`, at the owner's request) |
| `directions-proto` | `diffusionencoding`, `fiberdirection`, `readbvec`; every model back in the standard format; the built-in `DTI` |
| `loglinear-proto` | `Free(start = :loglinear)`; the built-in `DKI` with MK, AK, RK, MKT as DIPY's; the `derived` hook |
| `noinline-proto` | crlb at many parameters (DKI's 22) |
| `derived-errors` | derived quantities in crlb and montecarlo (`c.sd.FA`) |
| `derived-truths` | `fromderived` and `nominal(DTI; MD, FA, direction)`; eigen derivatives at equal eigenvalues |
| `derived-sweeps` | tissue presets by derived quantities (`DKI_...`, Lätt et al. 2013); the truth by derived quantities in `Scenario`, `simulate`, `crlb`, `montecarlo`; sweeps over one (`vary = :FA => ...`) |

Then, fast-forwards on 2026-11-08 at the owner's request: `loglinear-time` (T2Decay on the shared
log-linear start, no `datastart` of its own; `:loglinear` for time constants; the start's first
pass made once per fit; the voxel fit called as a function above 8 free parameters: DTI −16%,
DKI −29%, T2Decay +14–28% at typical T2, converging everywhere) and `roadmap-priorities` (docs
only: the priority list below). Last full runs: EQUIP 2341, CLI 124, MRImages 103.

## The priorities' progress, as recorded to 2026-11-27 (agreed with the owner, 2026-11-08)

In order. The reasons, measurements and plans are in design.md (roadmap items by number; its
"Priorities" paragraph has the same list).

**1. Finish the prerelease**: done (2026-11-08, branch `prerelease`, merged into `main`;
design.md, "The prerelease: what was done", has the measurements)
- T2Decay's T2 at most 2.5 s (the owner): voxels with no decay end on the bound, flagged by
  `onbound`, instead of "converged" at about 1e10 s; tissue and CSF at 32 echoes unchanged.
  Extended (2026-11-09, branch `t2-bounds`): T2 ≤ 2.5 s in every T2 model and R2 ≥ 0.4 s⁻¹ in
  every R2 model, both forms alike; and `onbound` fixed for Float32 fits.
- `equip fit DTI` and `equip fit DKI`: the directions from the `.bval` and `.bvec` beside the
  data; the derived maps written.
- The precompile workload: DTI, crlb, montecarlo, a design (their first calls 1–3 s → under
  0.3 s; precompiling 46 → 65 s). DKI left out: from the package image its fit ran 20–70%
  slower. Open: QMTSIR, precompiled since before, measured 12–27% slower the same way.
- MIT license; versions EQUIP 0.3.0, EQUIPCLI and MRImages 0.1.0; CI (.github/workflows).
- An example per part (fit_maps, crlb, montecarlo, protocol_design); the README a front page,
  its full text in docs/guide.md.
- Shipped without pulsed qMT and NODDI (the owner); `python/` was not in the repository.
- Full runs: EQUIP 2347, CLI 139, MRImages 103. CI's first run: MRImages and the CLI pass on
  Julia 1.11 and 1.13; EQUIP failed on both, from older causes in two tests, both fixed: the
  flush test's probe (a lock), and on 1.11 the zero-allocation checks under the bounds checks
  1.11's `Pkg.test` forces (`fit!` allocates nothing on 1.11 as users run it; the checks are
  skipped when bounds checks are forced, `@test_noalloc`).

**2. Bias from noise at low SNR** (items 13, 16, 20). Built (2026-11-09 to 14, in `main`) but
step 3, estimating σ (on hold): design.md, "Tier 2, bias from noise at low SNR: the plan", ten
steps, each with how it is judged; left from it, DKI in CSF (item 20), `:wmean`'s second-order
bias, and propagation by draws (item 16). Decided
(the owner, 2026-11-09): the keyword is `likelihood`; MP-PCA waits, with the other
preprocessing (item 22); the diffusivity cap, 4e-3 mm²/s, in every fit ("cap everywhere").
Done on branch `rician` (2026-11-09 to 12; merged into `main` 2026-11-12): step 0, the baseline (bench/rician_baseline.jl;
design.md, "Step 0, measured"), and the cap (ADCDecay, ADCKurtosis, DTI's and DKI's diagonal;
Gaussian fits in tissue unchanged; the Rician fit in CSF 98–100% converged with it, 70–94%
without). What step 0 found: the Rician mean removes the floor's bias in tissue from SNR 10;
weighting it gains under 2.4% of SD, so it is not the gap; the gaps are the bias at SNR ≤ 10 and
in DKI's MKT (overcorrected, −13% at SNR 10), convergence where there is no information, and
speed (4–80× the Gaussian fit). Then (the owner: "make T1 cap 5 sec"): T1 ≤ 5 s and R1 ≥ 0.2
s⁻¹ in every T1 model (T1IR in CSF had run off, +290% at SNR 10); DTI's and DKI's diagonal
from 0 (a diffusivity is not negative: the Rician fits of DKI in CSF no longer run negative). Step 1 (the owner: "do step
1"): the Rician functions fast, in src/models/rician.jl (Chebyshev Bessel functions fitted to
`besselix` at precompile time, their exact derivatives on dual numbers, R(s) tabulated): a fit
of the Rician mean 6.5–28× faster, now 1–4× the Gaussian fit's cost; results unchanged (Float64
to 1e-8, Float32 within its own tolerance); `RicianMean` gives the model's derived quantities.
Then steps 2 and 4 together (the owner: "both now, ML the default"): `fit(m, data; likelihood
= :rician, σ, method = :ml | :mean | :wmean)`, σ a number or a map; least-squares fits
unchanged value for value. Measured (design.md, "Steps 2 and 4, built and measured"): the three
methods agree where the data hold information and remove the floor's bias from SNR 10; `:ml`
converges best where fits are hard, at `:mean`'s cost; at SNR 5 the Rician fits trade bias for
variance; DKI's MKT overcorrection is not the noise model's (every method alike). Step 5 (the
owner: "do 5"): crlb, montecarlo and sweeps take `likelihood = :rician` and `method` (a
Scenario carries them) and predict or measure that fit; each method is, to first order, a
least-squares fit crlb's kernel already computes (`:ml` the magnitude weighted by the Rician
information: `ricianbound` when nothing is wrong). Checked against montecarlo (T2 decay at SNR
20; the 5-point SIR with kmf wrong at SNR 200). Not yet: a protocol design for these fits,
`leakage`, `weights`, averages. The command line: `equip fit --likelihood rician --sigma SD`
(a number or a map) `[--method ml|mean|wmean]`, 2026-11-12. Step 9, uncertain inputs (2026-11-12):
`crlb(m, θ; snr, B1 = 1.05, uncertain = (B1 = 0.03,))` adds a measured fixed value's SD through
leakage's slope; montecarlo draws each copy's value (T1's SD 0.0572 s predicted, 0.0577 ± 0.0003
measured); `equip crlb` and `equip montecarlo` take `--uncertain B1=0.03`. 2026-11-13: values by
name are named tuples everywhere (`vary` no longer takes pairs; one check, `_byname`, with a
message for the missing comma); design's `weights` (per parameter) against everyone else's
(per observation) is on the names review (item 24). Step 8 (2026-11-13): `crlb(m, θ; snr,
secondorder = true)`, the noise's own bias to second order (Box 1971, with the residual's term
when something fixed is wrong), parameters and derived quantities; montecarlo within 1 standard
error in every case measured; the validation group's first file, test/validation/secondorder.jl.
Step 7 (2026-11-13): `propagate(c, p -> 1 / p.T1)`, crlb's errors for any function of the
parameters (the derived path's numbers for DTI's FA and MD; montecarlo for PSR/(1 + PSR)).
Step 6 (2026-11-13, branch `rician`): the validation group filled and run nightly in CI
(test/validation/: rician_fits.jl, the Rician fits per model; agreement.jl, bench/agreement.jl
moved and asserted, with `secondorder`; secondorder.jl). Measured (design.md, "Step 6, built
and measured"): the Rician fit removes the floor's bias in tissue (T2 +0.76% against least
squares' +41.2% at SNR 10) at the Rician bound's SD; not better than least squares where the
floor is not the main error (T1IR in WM, DKI's MKT −12.6%); without information, converged on
the caps; DKI in CSF does not converge (2–5%). Two roadmap items from it: the Rician fit's
second-order bias (item 16; built the same day, below) and DKI in CSF (item 20). The Rician
fit's second-order bias (2026-11-13, the owner: "do the cox snell bias"; branch `rician`):
`crlb(m, θ; snr, likelihood = :rician, secondorder = true)`, Cox and Snell's, predicts the
maximum-likelihood fit's remaining bias (T2 +0.78% at SNR 10, montecarlo +0.83 ± 0.10; T1IR
+2.26%, +2.51 ± 0.12; MKT from SNR 20), so crlb tells before scanning whether maximum
likelihood or least squares is less biased. DKI's MK is not predicted: not the fit's bias but
MK's own curvature, too strong for the delta method (its SD 1.5× the delta method's at SNR
20); the parameters drawn from crlb's normal distribution give montecarlo's MK, with no fits:
a roadmap item (item 16, propagation by draws). Design.md, "The Rician fit's second-order
bias". Found while answering the owner (2026-11-09): least squares on the
Rician mean weighted by 1/Var is within 4.5% of the Rician bound's SD at any SNR
(asymptotically), so maximum likelihood (step 4) is to be decided on the measurements.
2026-11-12 (names, item 24): crlb takes `noise = :rician` for least squares on magnitude data
(`riciannoise` removed); `readdata`, `readmap`, `writemaps` (were `loaddata`, `loadmap`,
`savemaps`); `:loglinear` kept, and `init` warns (once) where ln S is not linear in those
parameters, so the start is not the log-linear fit. Full runs on the branch: EQUIP 2496, CLI 139
(MRImages unchanged, not rerun).
- Rician fitting for every model (items 13 and 20, one item): `fit(m, data; likelihood
  = :ricianmean or :rician, σ)` (least squares on E|y|, then maximum likelihood), the Gaussian
  fit first, σ a fixed parameter so a map works as B1's does. Measured for DTI and DKI (MD 11%
  low at SNR 10).
- crlb's second-order noise bias, both terms, opt-in, tested against montecarlo: Box's bias of
  the parameters, and a derived quantity's ½ tr(∇²g·C).
- `propagate(c, g)` for any function of the parameters (the `derived` hook covers a model's
  own).
- Uncertain inputs: a measured B1 map's SD added to the covariance.
- With it, from the test audit (design.md item 21): the missing independent checks (the T1
  signals' analytic values, invariances, every model's Jacobian and DKI's index gradients against
  central differences, edge cases). (test/validation/ filled and run nightly in CI: step 6,
  done 2026-11-13.)
- Still to do from tier 2 (design.md): DKI in CSF with the Rician fit (item 20: bounds on the
  kurtosis, or a convergence test for a flat likelihood); the second-order bias for `:wmean`.

**MATLAB, for a first user's test** (2026-11-14, in `main`; item 10): `equip_fit` over
the command line, `equip_setup`, `equip`, matlab/README.md for a user without Julia; `equip fit
--format nifti|mat|both`. Tested in Octave 8.4, not in MATLAB or on Windows (design.md, item 10,
"First version built"). The first user tests it with SIR data.

**3. Protocol design** (items 3, 14, 19)
- A protocol from a number of points (item 14).
- An objective on a derived quantity (`ProtocolDesign` for MK's SD, not W1111's).
- The search's crlb and leakage from one kernel; the worst case inside a box.

**4. Finish derived quantities** (item 19)
- Standard-error maps from the fit's own covariance (`writemaps` writing `FA_SE`).
- `compare` (a dataset fit against truth maps) for derived quantities.
- An angular error for the principal direction (the cone of uncertainty) in place of V1's
  components, whose statistics break near the hemisphere's fold.
- `vary` over derived quantities in `scenarios()` (sweeps already take them).
- Derived quantities for the other models: qMT's kfm = kmf·PSR, T1 from R1, SMT's D⊥.

**5. Models** (items 5, 6, 7, 17)
- First, in this order (the owner): stick–zeppelin (examples/directional_models.jl has it by
  hand), ball–stick (one stick; N sticks later), IVIM (the segmented fit as its `datastart`). Built 2026-11-23 (branch `models-proto`).
  The two directional ones start from DTI's principal direction.
- Then: MTR, MTsat, B1 and B0 maps (item 5); pulsed qMT (item 6); NODDI (item 7); free-water
  DTI; DKI's constraints (K ≥ 0 in every direction) imposed, not only checked.
- Pulsed MT's lineshapes once per distinct offset: measured on `lineshape-cache` (about 10% a brain
  where offsets repeat), not adopted (specialized code for a marginal gain), archived in
  `experiments` (02e5f22); the branch is to delete (`git push origin --delete lineshape-cache`).
- Merged into `main` (fast-forward, 2026-11-27, the owner: "merge once tests and CI pass"):
  `cwmt-proto`, `QMTCWHenkelman` (Henkelman's closed form in the code, divided once) and
  `QMTSPGRRamani` (Ramani's CWPE; 3× faster, biased where the excitation matters: PSR −29% at 10°,
  −8% at 5°), and the qMT forward models self-contained (helpers inlined, the rule in CLAUDE.md's
  Style; bit for bit, speed unchanged); design.md item 6. Checked first: the full `Pkg.test`
  (3548), the command line's (189), the validation group (76), CI (4979f04). The branch is to
  delete (`git push origin --delete cwmt-proto`).
- On `mtr` (2026-11-27): MTR, steps 1 and 2 of 4: `mtr(S, Sref)` from two matched arrays, and
  `mtr(m, θ)`, `mtr(m, data)` with a qMT acquisition (references found and paired), written by
  `writemaps` as one `MTRmap` (each volume's offset, power and references in its sidecar);
  decided with the owner: MTR a calculation (not a model), fractions everywhere, the reference
  rules. Steps 3 and 4 too: MTR's errors from the images, `propagate(m, θ, g)` and
  `montecarlo(m, θ, g)` for any function of the images; `design(f, m)` for an objective of your
  own (examples/mtr_design.jl: MTR's CNR per √s, +21% over a common protocol). Before merging:
  the full Pkg.test, and CI first (the precompile workload runs `design`). Next: `equip mtr`;
  then MTsat (a model or not: the owner's to decide), B1 and B0 maps (design.md item 5). `qmt-family` merged (18974d4); the
  branch is to delete (`git push origin --delete qmt-family`).
- Joint models, several scans fitted as one (item 31, 2026-11-27): first SIR with a two-pool
  VFA. Pulsed qMT (item 6): `QMTSPGRYarnykh` built (2026-11-26), its VFA images already joint.
- SAGE (item 25, 2026-11-20): R2* and R2 from spin- and gradient-echo data (Keeling et al.,
  MRI 2024), the paper's Eq. 1 with δ = S0ᴵ/S0ᴵᴵ (three- or four-parameter as δ fixed or free),
  fixed starts. Prototyped and measured (design.md item 25); to decide: rates/times, R2* ≥ R2,
  the DSC file layout.

**6. Starts, across all models** (item 4; after the models, the owner: "let's build all models
first")
- Plausible ranges per model, from the presets and the literature.
- Every model's start tested over its plausible range, both precisions; outside it, tested only
  for failing safely (flagged, never "converged" at nonsense).
- The dictionary start: `BestOf` over several parameters, the candidate signals made once per
  fit (the shared first pass is already that for models linear in ln S).
- An example `datastart` (DESPOT1's linearization, IVIM's segmented fit).

**7. Nerve SMT, when the lab sends its values** (item 18; below)
- The protocol evaluator and the search (steps 3 and 4).
- The spherical mean's pipeline errors: taken out of the code on 2026-11-06; the code, tests and
  floor studies are in `main`'s history at commit a9c7be4 (`nerve-smt`'s last), to restore
  when this resumes.

## Other records moved from status.md (2026-11-28)

- Done (2026-11-09): `DKI_GM` and `DKI_WM` with AK (Maiter et al., Sci Rep 2021;11:8857, found
  at the owner's request) and `DKI_CSF` as free water; Lätt's regional presets still take AK in
  the call.
- Remote branches listed "to delete" on 2026-11-27 (`cwmt-proto`, `lineshape-cache`,
  `pulsedmt-proto`, `qmt-family`): gone from GitHub by 2026-11-28, each merged into `main` or
  archived in `experiments`.

## Moved from status.md on 2026-12-04, as written then

For the audit session's handoff, status.md was cut to the current state. What it held as the
record of the work, unchanged: the `main` row of its branch table (every merge to 2026-12-04),
then its sections on the work done and the audits.

**The `main` row, 2026-12-04:**

| branch | what it is |
|---|---|
| `main` | **Start a session here.** Everything: the released work (EQUIP 0.3.0 and since); `mamt-check`, `mtr-native` and `saturationrate`, merged on 2026-12-04 (one fast-forward, the owner: "merge all three when it passes"; Pkg.test 3810 and the agreement file 16 locally): item 2's QMTMAMT check, MTR and MTsat on Julia's promotion, `saturationrate` shared, `b1correctedmtsat(MTsat, B1, C)` (history.md); `mtsat-simple`, merged on 2026-12-04 (a fast-forward, the owner: "merge when it passes, then start item 2"; Pkg.test 3804 locally): mtr.jl and mtsat.jl simplified alike, `b1correctedmtsat` (history.md); `mtsat`, merged on 2026-12-04 (a fast-forward, the owner: "merge then start on item 2"; Pkg.test 3799 locally): MTsat and the B1 corrections of MTsat and MTR (history.md); `mpf-once` and `tables-packages`, merged on 2026-12-03 (the owner: "merge both"; `mpf-once` a fast-forward, `tables-packages` by a merge commit, both from the same `main`; Pkg.test 3765 locally on each, and the files they touch tested together after merging): MPF's formula once (`_mpfderived`, mpf.jl); the one-variable tables measured against the interpolation packages, the Rician R(s) on the quintic table (history.md); `quadrature`, merged on 2026-12-03 (a fast-forward, the owner: "merge when it passes"; Pkg.test 3765 locally, CI passed on the branch, f608c5d): quadrature nodes from FastGaussQuadrature, and the owner's rule for EQUIP's own numerics (history.md); `mt-layout`, merged on 2026-12-03 (a fast-forward, the owner: "merge when it passes"; Pkg.test 3765 locally, CI passed on the branch, 21a4dcc): the MT folder's layout, the operators named for the physics, QMTMAMT's `rf = :piecewise | :continuous` (history.md); `sir-sm-map`, merged on 2026-12-03 (a fast-forward, the owner: "merge when it passes"; Pkg.test 3764 locally): SIR with its pulse reports Sm beside MPF (a map with a B1 map), crlb's derived quantities take an uncertain input's direct effect (history.md); `random-starts`, merged on 2026-12-03 (a fast-forward, the owner: "keep the protocol, merge random-starts"; Pkg.test 3757 and the command line's 189 locally, CI passed on the branch, 602826a, and on `main`, 485f0c8): `design` from random starts only, the protocol given only with `includeprotocol = true`; SIR_4POINT's documentation (history.md); `serial-step`, merged on 2026-12-03 (a fast-forward, the owner: "merge when it passes"; Pkg.test 3755 locally, CI passed on ad51ae8): the rearrangement step serial again, the parallel step removed (history.md); `parallel-step`, merged on 2026-12-03 (a fast-forward, the owner: "Yes"; Pkg.test 3755 locally, CI passed on 11240c8): the rearrangement step's polishes as tasks (results identical), bench/design/polishcmp.jl (Nelder–Mead kept as the polish) (history.md); `bench-threads`, merged on 2026-12-03 (a fast-forward, the owner: "merge bench-threads"; a benchmark and documents only): bench/design/threads.jl, `design` on 1-12 threads on the owner's two Macs, results identical at every thread count (history.md); `design-rounding`, merged on 2026-12-02 (a fast-forward, the owner: "yes merge it"; Pkg.test 3755 locally, CI passed on 2853bfe): the rounded protocol from every start at the best, the rounding's single steps bounded (history.md); `design-tuning`, merged on 2026-12-02 (a fast-forward, the owner: "merge when CI passes"; Pkg.test 3752 and the command line's 189 locally, CI passed on the branch, d1d99bc): `design`'s `tuning` keyword, 8 starts by default, each start's protocol, the rule-of-three printout (history.md); `bbo-why`, merged on 2026-12-02 (a fast-forward, the owner: "yes merge and build it"; Pkg.test 3743 and the command line's 189 locally, CI passed on the branch, 0a7e962): the protocol search's random bound repair and 1000 generations again, the benchmarks that found it (history.md); `design-search`, merged on 2026-12-02 (a fast-forward, the owner: "yes remove the copy move then merge"; Pkg.test 3741 and the command line's 189 locally, CI passed on 22c4f8d): the protocol search's rearrangement step, 5000 generations by default, the copy move removed (history.md); `mt-audit` and `mamt-speed`, merged on 2026-12-01 (a fast-forward, the owner: "run the full local suite then merge mamt-speed"; Pkg.test 3738 and validation 78 locally, CI passed, 87d6d94): the MT code audit, QMTMAMT fast enough to fit, src/numerics/, the crlb fix, and the protocol search's local mating, Optim's Nelder–Mead and learned copy move (history.md); and the MT work merged on 2026-11-29 (a fast-forward, the owner: "push into main"): the shorter qMT names (`QMTCW`, `QMTYarnykh`, `QMTRamani`), the design fix (`ProtocolDesign` ranks a pulsed-MT candidate with TR < tm + ts infeasible), the MTR trim (`mtr(y; reference)`, `propagate` on images, `design(f, lower, upper)`), `QMTMAMT` (the excitation played by default, two RF solvers: `MatrixExponential()` or SciML's ODE solvers through an extension), `QMTSledPike` (Sf from per-image tables), the shared two-pool operators (longitudinal.jl), Graham's rate, `superlorentzianextrapolated`, the stock pulses. CI passed on it (a4bb7e0) |

### Done: mtr.jl and mtsat.jl simplified alike (merged 2026-12-04)

The owner, in two rounds: mtsat.jl in mtr.jl's conventions, then both simplified further (design.md
item 5, "Simplified to mtr's conventions"). Each calculation's equations in its method for numbers,
broadcast by the method for arrays; `mtsat`, `b1correctedmtsat(MTsat, B1, C)` and
`mtsatcalibration` independent; `b1correctedmtr`'s default `:yarnykh` as documented; singular
corrections NaN; invalid acquisitions an error. The tests, the example and the guide moved to it.
Pkg.test 3804 locally; merged into `main` on 2026-12-04 (history.md).

### Done: item 2, QMTMAMT's simulation and fitting checked (merged 2026-12-04)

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

### Done: MTsat and the B1 corrections of MTsat and MTR (merged 2026-12-04)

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

### Done: the protocol search's 8-point SIR (merged 2026-12-02)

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

### In progress: MT protocol optimization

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

### The MT code audit of 2026-11-29 (in `main` since 2026-12-01)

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

### The audit of 2026-11-28 (for the owner)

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
