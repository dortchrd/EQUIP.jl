# Decisions

The decisions that shape EQUIP, newest first, one paragraph each: what was decided, why, and the
measurement behind it when there is one. Read it to learn why the code is as it is before
changing it. Earlier decisions, with their full measurements and what was tried and not
adopted, are in [design.md](design.md), an archive since 2026-12-05, searched through its index.

To add one: a dated heading, then what, why (the owner's words, where the owner decided), and
where it shows in the code or the docs. A paragraph, not a report: a long measurement goes in
the bench/ script that made it, and the entry points there.

## 2026-12-26

**Review of the check by fits.** Keep the check and choice rules below. Label the check ratio
separately from the score and identify the fresh measurement of the selected tissue. Check
each supplied scenario for unmeasured quantities as well. With two T2 scenarios and weights
10 on S0 and 1 on T2, the largest total error came from S0 in the second scenario. T2's 125%
error in the first went unreported (88% overall). Preserve tissue order when an aggregate sorts
in place, and probe permutations at the random set's length, where a function of just the first
three entries can be recognized. Two zero losses agree, as when both meet an error target.

**`design`'s check by fits and its choice follow the design's `aggregate`, the worst tissue by
default, over the tissues given and the random ones** (the owner asked whether it "can silently
sacrifice performance in a clinically important tissue, such as a lesion"; it could; "Build merged
fix"; src/design/fitscheck.jl). As first built (the next entry), crlb's search and the polish
minimized the worst tissue, but the check and the final choice took the mean over 100 random
tissues. The mean hid failures at the ranges' corners, where random tissues hardly ever fall: a
range covering brain and lesion (SIR, 5 points, kmf free, SNR 800) was confirmed, "PSR 4.2%", with
a PSR error of 95% at the lesion's corner (crlb: 14%). Now polishing starts when the design's
objective over the tissues given, or the mean over the random ones, is by fits more than 25% above
crlb's; the lowest score is returned, the larger of the objective over the tissues given and over
the random ones; and the worst tissue is printed with its errors, with a warning where it does not
measure a weighted parameter. Measured on 29 designs, three seeds each, by the worst tissue among
those given and 500 random ones that no step had seen, against the best of the seven protocols
compared:

| the protocol returned | as first built | now |
|---|---|---|
| worst tissue's score, against the best candidate's (geometric mean) | +44% | +5% |
| more than 25% worse than the best candidate | 26% | 7% |
| more than twice as bad | 13% | 0 |

- *Both sets of tissues*: every failure the mean hid was in a tissue given, at a corner; T1 at 6
  points fails only between them.
- *The random tissues by their mean in the check*: the largest of 100 tissues at 100 copies is
  mostly noise (T2, where crlb is exact: 1.27–1.31 times its prediction). The tissues given share
  10 000 fits (at least 100 each), enough for their worst. This and the larger of the two sets in
  the choice are from an independent review (Codex's, 2026-12-26), as good as 500 copies in every
  tissue at a third of the fits.
- *25% stays*: crlb's protocol is crlb's best and fits seldom beat crlb, so how far the fits' score
  passes crlb's is about the most polishing can gain (rank correlation of the two 0.90; past 25%,
  94% of runs gained more than 25%, the rest Rician noise at SNR 10). By threshold, the share of
  runs polished and of runs that missed a gain over 5% (at 500 copies in every tissue): 5%, 80% and
  1.6%; 10%, 73% and 2.6%; 25%, 64% and 4.0%; 50%, 61% and 5.5%. Always polishing gained nothing
  typical where crlb was confirmed (the largest 31%: flip angles at SNR 25), at 1.4 times the
  search's time.
- *Not taken*: the 95th percentile (steadier than the maximum, and confirmed the brain and lesion
  failure 94% of the time); settings for the check in `tuning` (the threshold trades time for a few
  percent; the owner: "No new user options for now").
- *What it costs*: the mean over the range, up to 55% worse than a protocol chosen by the mean (two
  T2s); `aggregate = mean` asks for that one. The check takes 0.2 s (median, one thread).
- *What remains*: at the noise floor (T2, Rician, SNR 10) one run of 87 returned a protocol
  36% worse in its worst tissue than crlb's own. In a separate check with fixed candidates,
  changing the random tissues' copies from 100 to 500 changed the choice in 16 of 40 trials.
  With tissue seed 5574 and noise seed 9109, 100 copies chose TE [5, 53, 53, 232] ms and 500
  chose [5, 43, 61, 185] ms. Over T2 from 30 to 150 ms in 3 ms steps, 100,000 independent fits
  per tissue gave worst relative MSEs of 0.541 and 0.287. This is one pair at low SNR. The
  extra fits did not consistently favor the same protocol.
- An `aggregate` that needs one value per tissue given (a weight for each) cannot score random
  ones: those designs are scored on the tissues given alone, and the printout says so.
- *Fixed on the way*: with tissues given one by one, a weight on a parameter that one scenario's
  fit frees and another's fixes stopped `design` with an error after its whole search.

crlb's search is unchanged bit for bit (ten designs with `crlbonly = true`).

**`design` checks crlb's protocol by simulated fits, and polishes by fits where crlb is wrong;
`crlbonly = true` is its only option** (the owner: "a way to find opt protocol without specific
knowledge"; the ranges their idea; "Clean up, then build"; src/design/fitscheck.jl). crlb searches
over the ranges' corners and center; its protocol is scored by fits on 100 random tissues within
the ranges and kept when their mean is within 25% of crlb's prediction there; otherwise
Nelder–Mead on the objective by fits starts from crlb's two best and four random protocols, and
the best on new tissues and noise is returned. The check and the choice by the mean were replaced
the same day (the entry above). Measured on 20 cases, two seeds (bench/design/auto/default.jl at
56506a8), 14 of the cases not used to choose the method:

- *25% separates them.* Where the check passed, polishing anyway gained 0–6% of the mean; that hid
  worst tissues many times worse than crlb said (the entry above). One case gained 27–41%. Where it
  failed at ×2.5 or more, polishing gained ×1.4–420, save Rician noise at SNR 10 (×2.0–2.3: the
  noise floor, which no protocol avoids). One seed failed at ×1.3 and gained nothing: a needless
  polish of 19 s.
- *Random tissues, not the corners*: T1 at 6 points passes at the corners and center (×0.99) and
  fails between them (×400).
- *A score by fits below a tenth of crlb's is refused* (`_toogood`): in the lesion 14 of 16
  random protocols polished without the rule ended where the data determine almost nothing (crlb
  infinite, or 600 and more) and the fits stay at their start, near the truth: their scores of
  7–16 mean nothing. Genuine gains sit at 0.2 of crlb's or more. Applied inside the polish, it
  made the lesion's 4× faster.
- *Four random protocols*: polishing 16 gained 0–33% over 4 (T2, T1, lesion), at 4× the time.
- *Every fit starts as `fit` starts it* (`_fitstarts`), whatever the scenario says: started at the
  truth, a fit hides the second solution that a real one lands on. crlb's search does not
  depend on it; `montecarlo(d, p)` changed in the 7th digit where crlb holds.
- *Cost, one thread*: the check 0.02–0.6 s, the polish 1–55 s, beside crlb's search of up to 190 s.

crlb's search is bit for bit what it was (ten designs). Not taken: the mean over random tissues
as the polish's objective (T1 worse than with the worst corner), the second-order bias in crlb's
score (worse for four tissues, 4–125× slower), a time limit (a result would depend on the
machine). Not tested: how wide the ranges can be before one protocol is a poor compromise; pulsed
MT with B0 and B1 errors.

**Removed before their release: the profile condition, `by` and its checks, `montecarlo(r)`** (the
owner: "we have added code for profile. and methods for montecarlo etc. for polishing. some of this
may not be needed now"; "Clean up, then build"). Each was built for designs over a few discrete
tissues. Designed over a range of tissues (the owner's idea: the range's corners and center), crlb's
own search and a refinement by fits do better with less, measured as the mean score by fits
(relative MSE × T) in 200 random tissues within the range, two seeds each:

| | lesion, kmf free | four tissues' range, kmf free | T1 IR, 4 points |
|---|---|---|---|
| crlb's search, the discrete tissues | 62 | 6.8 | 0.32 |
| crlb's search over the range | 32 | 1.8 | 0.33 |
| with the profile condition, over the range | 37–44 | 6.1–6.8 | 0.33 |
| `by = :auto` as built, the discrete tissues | 2.3–7.1 | 2.0–2.6 | not scored |
| refined by fits, over the range | 2.4–2.8 | 1.3–1.4 | 0.0012 |

- **The profile condition** kept the search out of the lesion's valley (0 of 17 tissues flagged)
  only by choosing protocols that measure PSR poorly: relative RMSE 120–138%, against 31–33% for
  the refined protocols, whose valley is still there (12–15 of 17 tissues flagged) but no longer
  costs PSR. As a source of protocols to refine it never gave the winner in 16 runs.
- **`by = :auto`'s checks** (timings moved, starts moved, crlb finite) guarded a choice made on the
  same few tissues it was searched on; checking on tissues the search never saw replaces them.
  **`by = :fits`** took hours, and its result in the lesion (1.33, 2026-12-25 below) was one
  seed's: another gave 3.04.
- **`montecarlo(r)`** chose among a search's starts: choosing without refining scored 14 in the
  lesion against 2.4–2.8.

Kept: `montecarlo(d, p)`, `ProtocolDesign`'s `noise`, `montecarlo`'s verdict on crlb, the draws for
derived quantities. crlb's search is unchanged bit for bit (ten designs). The bench scripts stay,
each naming the commit it runs at.

## 2026-12-25

**`design(d; by)`: crlb's pick checked by fits by default, refined by fits where it fails.** The
owner approved the API ("Build this API"): `by = :auto` (the default), `:crlb` (the search alone,
bit for bit as before: three designs' protocols, values and evaluation counts) and `:fits`; and
`ProtocolDesign(...; noise)`, the noise the fits have, which `montecarlo(d, p)` and
`montecarlo(r)` now take by default (it had to be given). This reverses keeping Monte Carlo out of
`design` (2026-12-24) for the default only: a user who does not know crlb can fail gets the
checked protocol, and `by = :crlb` keeps the cheap search. `:auto` fits crlb's rounded pick
10 000 times a scenario and checks it: crlb finite, the value with every timing moved within half
the rounding step, and with the fit's starts moved ×1.3 (robustness.jl's three). Where crlb holds
(every weighted verdict `:holds`) and no check takes the value past twice (a 40% larger error,
against ±8% between seeds), that pick is returned; otherwise the search runs again with
`profile = 0.5`, its starts are chosen by fits, the choice is refined by Nelder–Mead on the
objective by fits (1000 fits a scenario, fixed noise), and the least worst candidate is returned,
`r.by` naming its stage. In the lesion (5 points, kmf from the grid, 8 starts) crlb's pick scored
133 by fits, the choice 3.5 and the refined 1.4, in 96 s; for SIR's four tissues with kmf fixed
crlb held (0.246 by fits against 0.243), 1.4 s for the checks on a 13-s search. Two changes to
the approved plan came from measurements while building it (bench records:
bench/design/auto/byfits.jl). First, ×1.3 put T1IRTD's Sf start (−0.95) on its −1.2 bound. At
SNR 15 crlb's pick then failed the check (3.4 against 0.128), though it fitted tissues with Sf
from −0.85 to −0.75 from −0.95 as well as the search by fits' protocol did; with Sf ÷1.3 and the
other starts ×1.3 it passes (0.128). A start on a bound is one no fit makes, so the move is now
÷1.3 where ×1.3 would cross a bound. Second,
crlb's pick is checked even where its verdict holds (as first planned, a holding verdict returned
it unchecked). Where every candidate fails a check the least worst is returned with a warning: T1
by inversion recovery in four tissues (4 points, SNR 200) failed for real. The scenarios' Sf was
the fit's start in every one, and the refined protocol's T1 RMSE reached 66% in a tissue with Sf
= −0.80, where the template holds. The command line has `--by`, `--noise` and `--timelimit`.

## 2026-12-24

**A protocol search without specialist knowledge, measured (a prototype, `design-auto-proto`).**
The owner: "Just would like a way to find opt protocol without specific knowledge. Right now
user won't know this. Even it it takes a long time it's fine." Today's good lesion protocol needs
the user to know four things beyond their goal: `profile = 0.5`, kmf started from a grid,
fits started as `fit` starts them (`starts = :model`), and `montecarlo(r)`. The prototype
(bench/design/auto/measure.jl) searches with and without the profile (8 starts each) and lets
Monte Carlo choose among every start's protocol. Over six SIR cases (a lesion at 5, 6 and 8
points, white matter, four tissues with kmf free, four with it fixed), the result decides where
the knowledge goes. With kmf as a user writes it (`Free()`, starting at 12.5) it scored 1.5–23.5
by fits against 0.42–4.1 with kmf from a grid. The profile's fits start from a parameter's grid
only where the scenario gives one, so without it they miss the valley, and Monte Carlo can only
choose among what the search supplies. With the grid it matched the guide's hand recipe or beat
it (four tissues 4.1 against 10.8; 8 points 3.9 against 3.4, another set of starts), in 17–87 s.
The search without the profile never supplied the winner where kmf is free (0 of 5). Monte
Carlo cost 1–3 s for 16 protocols. So the knowledge belongs in the model (where its fits get
lost) and in the defaults, not in a new function: nothing adopted yet; the owner decides the
changes (status.md). Then, whether the profile can be the default (the owner: "run the valley
check on the other designs"; bench/design/auto/profiledefault.jl): over the optimizer suite's
other designs it changed nothing where crlb holds (SIR, kmf fixed, 4 and 8 points) at 4–6× the
search's time. It improved the pick by fits where a valley lies near it (T1 by inversion recovery
at 4 points 33%, the biexponential T2 40%), and cost 42–418× where no protocol passes (the
biexponential; pulsed MT, 757 s against 2). Where every candidate fails far from the minimum (T1
at 6 points, MT), neither it nor the choice by fits helps: crlb was 100× to 200,000× optimistic
there, which only the fits' scores and verdicts showed. Choosing by fits was never worse than
crlb's pick and cost 0–8 s. The owner chose (2026-12-24, "Yes, check on evidence"): by default
the protocol is chosen by fits among the crlb search's starts, and the search runs again with
the profile only where the fits say crlb does not hold for a weighted quantity at that choice,
both sets then chosen by fits. In these twelve cases it gives always-on's picks without its
4–6× where crlb holds. Then the owner asked for "a full MC method without crlb, even if slow"
(bench/design/auto/fitsonly.jl): the same search judged by 1000 fits a protocol, the noise held
fixed, from the template. In the lesion (5 points) it found, in 27 minutes, a protocol scoring
1.33 on the yardstick against auto's 3.61, better in every parameter, its two starts agreeing.
crlb rates that protocol twice as bad as auto's and the profile rejects it, so no crlb-led method
reaches it. I had expected a search by fits to rediscover crlb's regions; it did not. On three
more cases: four tissues with kmf free, 1.32 against auto's 3.59 (97 minutes, robust to the fit's
starts); white matter, one start's protocol 2.4× better than auto's, the other's an artifact
(kmf unidentifiable there, and the grid's start at white matter's true kmf held the fit; shifted
off the truth, 4.5× worse than auto's); four tissues with kmf fixed, where crlb holds, 24% worse
than crlb's and 100 times slower. So a search by fits pays where crlb does not hold, and loses
where it does; it optimizes the protocol for the fit, and a winner must be checked with other
starts before it is trusted. Beyond SIR (bench/design/auto/fitsonly_suite.jl) it gamed the fit in
both cases tried: T1 by inversion recovery, a protocol on a cliff in its timings (the fit's T1
grid moves with the TIs), and the biexponential T2, eight echoes at three times for four
parameters. The owner then asked whether the polish alone could switch to fits where crlb fails
(fitspolish.jl): Nelder–Mead by fits from auto's pick improved it by 6–22% in every case, in
seconds to minutes, always genuine; from crlb's raw pick, more when genuine but gamed in three of
five. Three cheap checks catch every gamed protocol seen (robustness.jl): crlb Inf, the score
with the timings moved within the scanner's step, and the score with the fit's starts moved.
The owner asked whether a Gaussian fitted to the histogram of the fits would make the score less
noisy (gaussianscore.jl): it is noisier (±7–33% between seeds against ±5–8%), and it leaves out
the far fits, which are the errors crlb misses: crlb's failing pick scored 5× better than it is.
Not adopted.

**A design's objective by fits: `montecarlo(d, p)` and `montecarlo(r)`, apart from `design`.**
The protocols a search finds are chosen by Monte Carlo where crlb can mislead it (a valley:
2026-12-23), and the same objective had been rebuilt by hand three times (the DKI design bench,
bench/design/profilecondition.jl, the guide's recipe), each time with a chance to score
something other than the design: other weights, the mean for the worst, another noise. So the
scorer reads everything from the design: `montecarlo(d, p; noise)` fits each scenario as
`montecarlo` does at the design's noise (σ·√(T/B) with a budget) and combines the relative MSEs
with its weights, aggregate and scan time, so it compares with `d(p)` number for number (SIR in
four tissues at SNR 200, kmf fixed: 0.248 by fits, 0.243 by crlb). `montecarlo(r; noise)`
scores every start's protocol on the same noise (a paired comparison) and the best again on new
noise, its value then not the luck of the noise that chose it (the lesion's: 4.2 choosing, 4.32
rescored; the search's own pick 16.8). The owner kept both out of `design` (2026-12-24: "It
makes the computational expense explicit, allows users to inspect the analytical results
first, and preserves the ability to perform inexpensive protocol searches independently"): n
fits per scenario and protocol, seconds where crlb takes microseconds. Named `montecarlo`, not
`select` as first proposed, since DataFrames exports `select` and a script using both would
need it qualified. The noise is always given, as for `montecarlo`. The result is a named tuple,
not a type. The constraint check is `_rank`'s first lines split out, `d(x)` unchanged bit for
bit at 164 protocols of four designs. Polishing a protocol with Monte Carlo as the objective,
`polish(r)`, waits on an experiment: the objective jumps where fits change minimum, it can
overfit the noise it is searched on, and its gain over choosing is unknown (docs/status.md).

## 2026-12-23

**Profile review** (`design-profile-review`). A `BestOf` supplied as a function was skipped.
With the same five kmf starts as the guide, SIR_5POINT in the lesion then passed with zero
shortfall instead of failing by 0.228. Resolve the grid for each candidate and use the fit's
setup for each scenario, since the shared cache checks only its first member. A trial with
no grid value in bounds takes the full shortfall. Skip the final warning check when neither
protocol scored, since even the scan time can be undefined there. In the final check, the
review's static-vector grid for the four inversion recovery models was dropped: a start
computed from the acquisition is computed at each trial, as `fit` would for that protocol,
its values allocated (832 bytes for T1IR's), with no measurable time saved (alternate runs:
298–336 µs an evaluation with it, 256–332 without), and it put model names in the design layer.

**`ProtocolDesign(...; profile = 0.5)`: the profile condition in the search, Monte Carlo
choosing among its starts** (branch `design-profile`; bench/design/profilecondition.jl and
profilefar.jl; the owner chose the guide's recipe over a Monte Carlo step inside `design`). The
prototype's condition (next paragraph) is a constraint in the search's ranking: per scenario and
weighted free parameter, the fit's cost with that parameter held at ±3 of crlb's SDs, the others
refitted to the noise-free data, must rise at least half as much as crlb's quadratic (ρ =
Δ·(H⁻¹)ⱼⱼ/δ² ≥ 0.5: the prototype's D/9 when there are no weights and no misfit). Each held fit is
the scenario's own fit with the held parameter's two bounds at the value held, so nothing
compiles anew (as DKI needs), starting from the noise-free fit and from each `BestOf` value the
scenario gives. Off by default, 14 records of 9 designs are unchanged bit for bit, an evaluation
0.1 µs slower (2–6%). On, it matches the prototype's D to the printed digits on nine protocols,
and an evaluation costs 183 µs in the lesion (56 in white matter) against 1. The searches
reproduce the prototype in white matter (Monte Carlo 0.34–0.45) and in the lesion at 6 and 8
points (3.1–6.5), not at 5: 4.5–26 rounded to 10 ms, 4.1–19.5 unrounded, the search's own pick
(the lowest crlb) the worst. The continuous search presses ρ at 3 SDs to exactly a half, and
every protocol the condition admits is flat from 3 to 10 SDs (D 4.5–5.5); the good ones rise
again by 15–20 SDs (D 8.8–20.7 at 20), the bad stay flat (9.9: D 5.3 at 20) or dip (19.5: D 4.2
at 15). The prototype's 10 ms grid hid this. A check farther out would catch the dip but not
the flat valley, at more fits per evaluation, so Monte Carlo on `r.startprotocols` chooses (the
guide's recipe: 15.6, 9.4, 6.4 and 4.3 in 16 s; the best 3.95 on new noise, `r.protocol` 18.4),
as the prototype found that Monte Carlo pays among candidates that pass the profile. Without
`profile`, `design` checks the protocol it returns at a half and warns; the precompile
workload's short search now includes Table 2's protocol, so it does not warn at installation.
crlb's kernel now returns the noise-free fit's weighted sum of squares (`sse`).

**Protocol search with kmf free: crlb alone misleads; a profile condition corrects it** (prototype
on `design-profile-proto`, bench/design/profile/; the owner's hybrid proposal, explored before any
API). For SIR's PSR in a lesion at SNR 100, crlb's own search finds protocols it scores 0.67–0.69
whose Monte Carlo score is 117–435. The 16-point and 5-point schemes, which crlb scores 2.7 and 1.3,
score 7.3 and 7.2. The search crowds the points into about three settings, and crlb credits the
small differences between near-twins with information the fits do not get at that SNR: unrounded,
points 1e-5 s apart; rounded to 1 ms, crlb Inf. The noise-free profile of PSR shows it: D below 1
out to 10 SDs, against z². Searching on the second-order score helps but not enough (Monte Carlo
44–60): it is a local expansion too. Requiring D ≥ 4.5 at ±3 crlb SDs (the misfit rising at least
half as steeply as crlb's quadratic) does: 12 searches, Monte Carlo 3.7–7.6, all converged, 11 of
them below the schemes. The best on one seed scored 3.6 on independent noise, half the schemes'
error × time. Monte Carlo polishing pays among candidates that pass the profile (four 5-point optima
that crlb scores 1.18–1.21 range 4.0–7.6), not before it. Of a quarter, a half and the full
quadratic, a half is best in the lesion and in white matter (SIR_WM_I, slow exchange: Monte Carlo
0.34–0.43 against the schemes' 5.1 and 6.6, and 4.5–21 for crlb alone). A quarter lets long flat
valleys through (lesion 16–30; bench/design/profile/valleys.jl). The full quadratic costs precision
(white matter 0.63–0.84) or, in the lesion, drives crlb's SD so high that the low side goes
unchecked (7.7–33). Tried and not kept: the profile weighted by exp(−D/2) over PSR's range, as a
score without a threshold, ordered the protocols within each search (rank correlation with Monte
Carlo 0.51 over 46, crlb −0.18) but its scale was off 0.7–12 times. In the package as `profile`
(above). No published example is affected: the guide's and README's designs keep kmf fixed.

**The verdict after review: tails only where the fits' SD is wider; each verdict judged against the
prediction it uses** (Codex's review of 350f0bf, 6f021e2, accepted with its bench records restored).
Reserve `:tails` for an excess SD with the robust SD within 15% of the prediction. In SMTFreeWater
(the case in verdict_checks.jl with viso 0.10 at SNR 150), the robust SD agreed (0.949 times
predicted) but the fitted SD was only 0.663 times predicted. Of 2000 fits, 25.6% hit the bound and
none were far out. A narrower SD now gives `:spread`. In the guide's SIR example 22 of 46 far-out
PSR fits had kmf below 3 and 24 above 60 s⁻¹, correcting the earlier interpretation below. Judge
whichever prediction is used for the row. At isotropy FA's delta-method SD is NaN but draws agree
(SD ratio 0.998, bias within 0.046 fitted SD). A diagonal Σ permits the same Rician remedy as σ.
Skip comparisons without variation or finite statistics and skip draws for an unpredicted weighted
mean. The two sample thresholds use fitted copies for the count and all copies for convergence.

**montecarlo's verdict, checked: judged only from enough converged fits; tails told from spread by
the bulk** (the owner's seven questions on the verdict, below, before it is merged). Measured on
fits drawn from known distributions and on montecarlo runs where crlb is known to hold or fail
(bench/crlb_review/verdict_checks.jl). (1) Too few copies: the 3-standard-error allowance let crlb
"hold" when the fits could not tell: a crlb SD 20% off held 81% of the time with 100 copies, 35%
with 200, 0.9% with 500; a bias 0.3 SD off, 50% with 100. From 500 copies the allowance (9.5% of an
SD, 0.13 SD of a mean) is inside the tolerances and never binds, so it is dropped, and below 500
fitted copies the verdict is `:inconclusive` and no remedy is computed. (6) Unconverged fits: one
iteration from the truth (0% converged) gave PSR, M0f and MPF "holds" in the lesion at SNR 100,
where the converged fits' PSR SD is twice crlb's; below 99% converged the verdict is `:inconclusive`
too (realistic runs converge at 99.78–100%). (2) Tails against spread: more than 0.5% of the fits
beyond 4 robust SDs called tails even where the bulk was off as well (the lesion at SNR 50: robust
SD/crlb 1.58 for PSR, 0.83 for kmf with 16% of its fits on the bound at 1; free water near zero:
viso's a tenth, 47% of its fits on the bound at 0), and spread where a few fits far out (0.1–0.25%,
the lesion at SNR 150) moved the SD by 5–25% with the bulk in agreement. Now the bulk decides: tails
where its robust SD is within 15% of crlb's (the remedy's, where one was computed), spread
otherwise; the fraction far out is shown, not used. The tolerance is 15%, not 10%, because fits far
out pull the robust SD up a little: in the lesion at SNR 100 over 12 runs PSR's ranged 1.06–1.11 ×
crlb's and MPF's 1.07–1.13 × the draws' (at 10%, 5 of 12 called MPF spread); spread cases sit far
beyond it (1.5–1.6, 0.5, 0.1, 0.3). This reverses the paragraph below on the robust SD: alone it
cannot tell tails from spread when crlb's SD agrees, but once the SD is off it can, and the fraction
far out cannot (both can be off together). (3) Bounds: no verdict of their own (they shrink or widen
the spread of the quantity and of those correlated with it, which spread covers: Dax beside viso,
its own fits off the bound); the printout names each quantity with over 1% of its fits on a bound.
(4) Bias: second order stays suggested wherever crlb is first order. It mends the noise's bias in
the lesion at SNR 200 (PSR 0.204 to 0.020 SD, and the same with the data from Sm = 0.75 against 0.83
assumed) and at SNR 150 beside kmf's tails (PSR -0.21 to -0.28 SD to -0.05 to +0.01, 4 seeds);
suggesting it only where no quantity was off was tried and dropped, as it withheld the advice there.
Where it does not mend a bias (IVIM at SNR 30: S0's -0.32 SD beside f, D and D* off, +0.27 with it)
the run with it says so, without the suggestion. A bias from unconverged fits is now inconclusive
instead. (5) Remedies, unchanged: they keep the model, truth, noise level, data model and uncertain
inputs, change only `draws` and `noise`, and are named per quantity (DTI at SNR 10 on magnitude
data: the tensor with `noise = :rician`, FA with both). (7) No new option, names kept,
`:inconclusive` added. Every other number of `montecarlo` is unchanged bit for bit on nine cases.

**`montecarlo` judges crlb: a verdict on each quantity, and why** (the owner: "a function that
checks whether the Cramér–Rao bounds are accurate for a given protocol ... so the user knows ... can
I use it, or does it break down, and why"; "Yes" to putting it in `montecarlo`, which already runs
both halves, rather than a second function that would repeat its options). The judgement is the
validation's (crlb's SD within 10% of the fits', its bias within 0.2 of their SD), a difference
within 3 standard errors counting as agreement so that a few hundred copies cannot fail crlb by
chance. Where crlb fails, crlb is computed again with the cheap options that can mend it, each only
where it applies and something it mends is off: draws for a derived quantity, the Rician mean for a
least-squares fit of magnitude data. Second order was among them at first and was dropped: in the
validation group its one QMTMAMT remedy took 85 s to compile (DKI's 12 s), and the group 598 s
against main's 452 (447 without it); a bias it might mend is pointed out instead ("try secondorder =
true"), for `montecarlo(...; secondorder = true)` to check. Where they do not mend it, the fits far
out (more than 4 robust SDs from the median, 6 in 100 000 for Gaussian estimates of any SD) tell
tails from a spread off throughout. The robust SD itself was tried for this and dropped: a few
percent of fits far out move it 5–10%, and MPF in the lesion at SNR 100 flipped between the two on
it. On five cases (bench/crlb_review/verdict.jl) the verdicts are those found by hand: tails in the
SIR lesion at SNR 100 (PSR's SD twice crlb's, 2.3% of its fits far out, at both ends of the valley
as corrected above), at 200 the SDs hold and PSR's bias with second order, VFA holds at first order,
DTI's FA holds with draws, and T2 from magnitude data with `noise = :rician`. Every other number of
`montecarlo` is unchanged bit for bit; the verdict adds a few ms (the robust SDs 0.5–1.4 ms,
`onbound` 0.06 ms, the remedy crlb 0–3 ms) to a run of 36–86 ms at 10 000 fits, after `onbound` was
made 60 times faster for it.

## 2026-12-22

**`QMTSIR` and `QMTSIREqualR1`: kmf, when estimated, held ≥ 1 s⁻¹, not ≥ 0** (the owner, "Yes" to
the proposal, after SIR's first validation run). With the 16-point scheme and kmf free, a lesion's
fit (kmf 20, PSR 0.05) sometimes stalled at kmf ≈ 1e-7: there the exchange vanishes, PSR stops
mattering and the closed form divides by zero. Such a fit reported convergence with residuals 20 to
160 times the same fit's started at the truth: 23 of 2000 voxels at SNR 100, 2 at SNR 200 (white and
grey matter none), and the 2 at SNR 200 alone took M0f's SD 18% below crlb's. Of four remedies tried
on run 1's lesion data (validation.md, "SIR qMT against qMRLab"), a bound of 1 s⁻¹, an order of
magnitude below tissue values (5–20 s⁻¹), removed every stall at SNR 200 and left the case within 7%
of crlb; at SNR 100, 25 fits still ended worse than the truth-started one, 19 of them on the bound
and so flagged (`onbound`): data too noisy to tell kmf. A bound of 0.1 s⁻¹ left 12 there, only 2
flagged; a start of 30 left 14, and 1 at SNR 200. Fits with kmf fixed, and crlb at any tissue, are
unchanged bit for bit; with kmf free, 4916 of 12,000 16-point fits moved, all but 36 by less than
0.001 SD. qMRLab is given the same bound in the comparison (its own is 1e-4).

**Stage 2 of the validation redesigned: two questions, tolerances, three scripts a family** (the
owner: "what is the goal of this validation at this stage. i am starting to think we are doing too
much. maybe the first goal is to just test that our fitting matches establihsed tools ... maybe we
can use montecarlo to test this ... and we need scripts for each model set so we can run
extnernally"; then "yes" to the proposal). One simulation per family answers: does EQUIP's fit agree
with an established tool's on the same data (the signal model and the fitter; median |difference|
under 0.1 SD), and do crlb's bias and SD match the fits' (the error predictions; SD within 10%, bias
within 0.2 SD, the derived quantities by draws), with convergence and speed beside them. Tolerances
in place of the first plan's z-scores: with 2000 fits those flagged 2–3% differences, real but
immaterial to a design, and its counts beyond 3 turned on chance (two groups one over in the second
run). Dropped from the first family's plan: the start against DIPY's WLS, CSF, the three-method
Rician report, three orientations and three SNRs. The scripts in three steps (simulate.jl,
fit_TOOL.py or .m, compare.jl) so that a tool on another machine (MATLAB) can run its step there.
DTI and DKI, on the template's scripts, passed every check (validation.md, "DTI and DKI against
DIPY"; bench/validation/dti_dki/).

**DTI and DKI's criteria 2 and 4 amended, and the validation run again** (the owner, approving the
proposal: "Merge and rerun validation"). Criterion 2 now compares EQUIP's start with DIPY's WLS
where EQUIP's first pass is not clamped to D's bounds, the step the first wording left out.
Criterion 4 judges the derived quantities by crlb's draws (2000), in the fits' and the draws'
standard errors combined, since draws are how EQUIP now predicts a derived quantity's error and how
a design scores it; the delta method's numbers stay reported. Amended after the first run, before
the second, and said so in validation.md, where the first run's results stay as judged then. The
second run (main 625b47a, everything regenerated, the data and DIPY's fits byte for byte the first
run's) meets criteria 1 to 3; criterion 4 has nothing beyond 4 and two groups one comparison over
the 1% allowance (DKI's parameters at SNR 20, as in the first run; FA's and AD's bias in one
grey-matter case at SNR 100, within 2 by 20,000 draws), the verdict the owner's. By draws, the
Rician report's predictions of DKI's derived quantities come close (MK at SNR 20, −21.8% against the
fits' −22.9%; −9.0% by the delta method). EQUIP is 10× (DTI) and 1.9× (DKI) faster than DIPY's NLLS
on one thread (validation.md at 2eccf01, "the second run"; bench/validation/dti_dki/compare.jl).

**A sweep of the code against CONTRIBUTING.md, after the changes since the alpha** (the owner: "do a
quick audit check of all the new code changes we've made recently, especially those from Codex",
then "a full sweep of all the code"). Every file of src/, ext/, the command line and MRImages
scanned for what a script can check (line length, a comment above each function, section headings,
mixed or nested conditions, nested anonymous functions, `dot` for `inner`, history and timings in
comments), and the code changed since v0.1.0-alpha.1 read by hand. Changed (branch `code-sweep`):
Codex's comments and docstring sentences reworded in the documents' style (`_sortedprotocol`,
`_dataviolation`, `_derivedweights`, `_bydraws`, `ProtocolDesign`'s `simulate_with`, `budget` and
`cov`, `design`'s `protocol`, `propagate`'s covariance by draws, six test comments); `_thirdterm`'s
nested anonymous derivatives as named local functions; a `draws` check nested in an `if` moved
before it; `_derivedvalue`'s `w`, two weights under one name, split; a stale comment (`_static`) and
timing (crlb's second order for DKI, about 3 ms; the docstring's 8 ms predated the speed-up)
corrected; eight section headings dashed to 99; the ML step's `dot` now `inner`. Found by the
record: `_groupvalues!`'s `C<:CRLBCache`, which looked redundant, keeps its two methods unambiguous:
now said in a line. One figure was wrong in six places: DKI's AK in the crossing at SNR 100 had
crlb's SD "28% short", but Monte Carlo's 0.0329 is 28% above crlb's 0.0257, so crlb's is 22% short,
as the other figures (46% at SNR 50, FA's 15% long) are computed; now 22% everywhere (validation.md,
the guide, status.md, crlb's and propagate's docstrings, this file's 2026-12-20 entry). DKI's
variances span 16.6 orders (S0's to V1233's), so the two comments that gave 16 and 18 now both say
some 17. Results unchanged bit for bit over 25 records (crlb with `secondorder` by least squares,
Rician mean and ML; `draws`; `propagate`; design scores with parameters, derived quantities, noise
per point and another model's data; sorted protocols; a search), and the design, derived and crlb
tests pass. Left as they are: the nested Clenshaw closures in numerics/tables.jl (a two- and
three-dimensional Chebyshev sum in a fit's inner loop, which would need a speed measurement),
`_datamodel`'s check of the rebuilt model's length (adopted with Codex's review, 2026-12-21), and
the validation scripts' long blocks.

**The second-order bias when two parameters' derivatives nearly align** (found by Codex's review of
e4edcf5). `_noisebias` took its C from the kernel's sandwich and `_mlnoisebias` built it with
inv(H): explicit inverses, accurate entry by entry (the SDs), but the bias's terms need C Jᵀ, which
cancels when two columns of J nearly align and brings out their rounding. Both now solve with H:
D = H⁻¹JᵀW gives C = DΣDᵀ and C1 = DΣW (for ML, H⁻¹Jᵀ gives C and E[Va]), the same equations. Two
echoes 20 µs apart (T2 80 ms, S0 1000, σ 0.001), where Box's bias has a closed form, 18.916 µs:
least squares gave 5.483 and ML 27.542, both now 18.916 (test/integration/rician.jl). The error
grew about as the square of H's condition number (J's columns scaled to one), 2e-10 of the bias at
1e5, 5e-4 at 1e7 and 0.7 at 2.6e8, and now about as the number itself (4e-8 at 2.6e8). The
realistic protocols checked sit far below 1e7 (MWF's biexponential 290; T2s of 70 and 90 ms at
SNR 1e4, 1.3e6, main 2.5e-6 of the bias off), so nothing in practice changes: over 15 cases
(weights, correlated noise, a bound, data from another model, Rician ML and mean, QMTSIR, DTI, DKI)
at most 2e-14 SD; DKI's AK design scores at most 9e-15, in the same order; time unchanged (paired
ratios 0.96 to 1.03); allocations 1% more by least squares and 5% fewer by ML
(bench/crlb_review/secondorder_conditioning.jl).

## 2026-12-21

**The second-order bias, made cheaper (DKI's about 10 times).** Its terms are now sums of
matrix–vector products over the observations, with tr(C∇²gᵢ) computed once for each rather than
once per parameter. τ, the third-derivative term needed when the fit is not exact, is now the
gradient of Q second derivatives along the draws' factor of C. It used to be the gradient of all
N × P² second derivatives. C's eigenvectors gave τ wrong by 6.5e-5 SD, because they lose DKI's
kurtosis scales, 16 orders below S0's variance; the correlations' Cholesky factor keeps them.
Over 11 cases (least squares and Rician ML, exact and not, weighted, per-point noise), every bias
stayed within 7e-15 of its SD of the old value. Old and new are both within 5e-15 SD of a
256-bit reference. The design's scores were the same to 15 digits. DKI with tissue data: crlb
43 → 3.6 ms and 49 → 4.3 MB; Rician ML 73 → 30 ms (the rest is the pseudo-truth's steps). An AK
design over three tissues: 134 → 19 ms and 145 → 10 MB per evaluation; a 128-evaluation search
17.9 → 2.7 s on one thread and 7.3 → 1.0 s on four (dkitime scripts, not kept). The draws are now
two thirds of an evaluation: 2 µs per draw for DKI's derived quantities, MK and RK included. They
allocate 82 bytes per draw, which is not worth chasing. `draws = 500` is the user's lever.

**The review of crlb-draws, adopted; two findings left documented.** Every fixed finding
reproduced on 7226d53 and was gone on 7a6c7e0. Parameters-only designs were unchanged: the
155-entry record matched but for file paths in four messages, with the same bytes and time.
Covariances from draws finite for each pair stay as they are: each quantity's set misses at
most 1% of the draws (more makes it NaN), the design reads only the diagonal, and using
only the draws finite for all would change each SD. The data model stays rebuilt from its
fields by name, as the fitted protocol always has been. Mapping fields explicitly would be
new API, and that need has not come up twice.

**A second rotation of the AK grid.** Keeping the 108 protocols, SNR 20 and noise seeds
and drawing the three rotations with `Xoshiro(1701)` gave rank correlations 0.712 for the
delta method and 0.967 for 2000 draws with second-order bias. The latter again picked
6/20/40 images at b = 0/300/2000. At 40,000 fits its score was 0.5435 against 0.6201 for
the delta method's pick. With 500 draws the rank correlation was 0.986 this time. Both
counts picked the same protocol on both grids. Keep 2000 for its smaller sampling error.

**Keep the protocol that was scored.** Sorting b alone changed a DTI search's FA score from
0.32468 to 0.36737 when the returned model was evaluated. Keep acquisition order with directions,
flags, per-row noise or fit weights, derived quantities and separate data sources. The best,
rounded and per-start protocols then gave the recorded scores on one and four threads. Promote
Float32 directions as for `d(m)` (`d(x)` differed by up to 5.6e-8 relative). Check the rebuilt
data model's length and timing too. Otherwise a 14 ms pulse and delay could score at TR 10 ms.
The parameter objectives matched across 160 perturbations and four seeded searches, with no
additional allocations (four-point SIR about 11 µs, DKI about 55 µs).

**Use the candidate's truth and the draws' mean.** With the first echo's signal as the target,
moving the first echo from 10 to 100 ms scored 0.456 against the template's truth. Recomputing
the target at each protocol gives 1.18e-5, as `crlb` does. Refuse `cov = :biased` with
derived weights, as `crlb` refuses it with `secondorder`.
With the five-point SIR protocol and kmf fixed to 12.5, the MPF score was 0.1750 with Eq. 3,
a combination `crlb` refuses. The sandwich gives 0.1760 by both routes. For draws, subtract the
truth from the mean directly. In a decay example a quantity undefined only at the noise-free fit
gave NaN bias despite all 2000 draws being finite. Its bias is −200.011, the same as for the
unmodified quantity. The separate noise bias still needs a finite noise-free value.

**Protocol design for derived quantities: draws with the second-order bias, and data from another
model.** The demonstration asked for on 2026-12-20 (below), judged by montecarlo
(bench/validation/dti_dki/design.jl: 4000 fits a tissue at every protocol, each way's pick at
40,000). DTI's FA over 276 protocols (36 images: the b = 0 count and one b): every way of
predicting the error ranks them as Monte Carlo does (rank correlation 0.998), each pick within
0.1% of the best. DKI's AK over 108 protocols (66 images: the b = 0 count, the split between two
shells and both b values; the data from the tissue's compartments): the delta method ranks them
loosely (0.758) and picks one with 14% more error than the best (0.611 against 0.534); draws
alone, 0.809; the delta method with the second-order bias, 0.474 (it triples grey matter's error);
draws with it, 0.975, picking the best, its five best Monte Carlo's five, its error's size 0.93–1.01
of Monte Carlo's (median by tissue). The owner, on whether to try the split as well: "Give it a try
before we decide", then "Decide", then approved building it ("Yes"). So `ProtocolDesign`'s
`weights` may name a derived quantity, scored as `crlb(...; secondorder = true, draws)` scores it,
the free parameters not named weighing 0; and `simulate_with` gives a scenario data from another
model, the fields it shares with the protocol (DKI's b and g) taken from each protocol. Without that
DKI's design sees its own signal, which past its minimum rises with b, and the best second b moved
to 2750, an artefact. `draws` defaults to 2000: 500 ranked DKI's protocols 0.944 (the same pick,
the five best 13% worse on average against 9%) and saves little where the second-order bias
dominates. A scenario and protocol cost 0.1 ms for QMTSIR's MPF, 2 ms for DTI's FA, 70 ms for
DKI's AK (mostly the second-order bias), against microseconds on parameters; the quantities' names
are a type parameter of the draws' function (`_drawnquantities`), without which each draw
allocated (QMTSIR: 474 µs a scenario, now 35). Designs on parameters alone are unchanged: the
src/design record (155 entries, the searches included) bit for bit but two messages that now list
the new names, allocation-free, the same time (QMTSIR's objective 11.5 µs). Not searched: how many
points go where (b = 0 images, directions per shell); `d(m)` compares such splits, as the grid did.

**Draws: the Cholesky factor of the correlations, not their eigenvectors.** A design compares
nearby protocols with the same draws (one seed), so the draws must change little when crlb's
covariance does. Eigenvectors do not: they swap or change sign as eigenvalues cross. Scoring DTI's
276 protocols by FA with 2000 draws by eigenvectors ranked them 0.993 against Monte Carlo and picked
one 3% worse than the best; 20,000 draws, 0.998. The Cholesky factor of the correlation matrix is
continuous in it: 0.998 with 2000 draws, the pick within 0.1%. Eigenvalues remain where the
correlations are not positive definite but for rounding (|ρ| near 1). A correlation of 1e-4 moved
the eigenvector draws' first variance by 2.5% and the Cholesky draws' not at all (derived.jl tests
it). Against the validation's fits (draws.jl): with `secondorder`, every bias and SD within 4
standard errors (the largest SD error 6.9%), where the eigenvectors left one at 9.8%; without it,
DKI at SNR 20 has 13 of 72 biases beyond 4 (6 before, other draws, the same advice: give
`secondorder` at low SNR).

## 2026-12-20

**Derived quantities' SD: draws as an option; no second-order variance.** The validation (DTI and
DKI against DIPY) found crlb's first-order SD of a derived quantity right for MD and anisotropic FA,
but not for AK and RK (22% and 10% short in a crossing at SNR 100) or FA near isotropy (up to 15%
long), and its bias blind to a quantity's own curvature (FA's +0.045 near isotropy at SNR 20). Two
remedies were measured against the validation's fits. The second-order variance, ∇gᵀC∇g +
½ tr((HC)²), fixed the crossing's AK but overshot near isotropy (DKI at SNR 100: 11 of 72
comparisons beyond 4 standard errors, against 5 for first order), and it is incomplete at its
order (it leaves out a third-derivative term and the parameters' own O(σ⁴) covariance). Drawing the
parameters from crlb's Gaussian and computing each quantity at the draws matched the fits. The
owner: "proceed with Part A, retain second-order bias, and abandon the proposed analytical
second-order variance correction based on the measurements presented." So `crlb(...; draws =
2000)`, and `propagate` from its result: a quantity's bias is the draws' mean less its true value
(its curvature included, with or without `secondorder`), its SD theirs; the parameters' numbers and
the default (`draws = nothing`) unchanged, bit for bit. Measured as built (2026-12-21,
bench/validation/dti_dki/draws.jl): with `secondorder = true`, every bias and SD of the
validation's cases within 4 standard errors but one (DKI's MKT in white matter at SNR 20, 9.8%
off); without it, DKI at SNR 20 has 6 of 72 biases beyond 4 (the parameters' own noise bias moves
the centre), so the guide advises both at low SNR. 3.5 ms a call for DTI, 9 ms for DKI. The
covariance is factored through its correlation matrix: C's own eigenvalues are accurate only to its
largest entry, and DKI's run over 18 orders, which made the first build's MK, AK and RK 55–80% long
in a rotated crossing (caught against montecarlo; derived.jl tests the scaling, agreement.jl the
two cases against 4000 fits). Not the default: whether designs need it is the next question.

**Protocol design for derived quantities: a demonstration before any code.** `ProtocolDesign`'s
`weights` name parameters only, so a design for the most precise FA has no objective yet. Scoring
derived quantities (by first order, or by a fixed set of draws) is built only if a demonstration
shows it picks a better protocol: a DTI design for FA both ways, each winner's FA measured by
independent montecarlo fits; then one DKI design for AK. The owner: "Then demonstrate that Part B
actually improves acquisition design through independent Monte Carlo validation."

**DTI and DKI's stage 2: DIPY on Gaussian noise decides, Rician noise is shown.** The owner: "maybe
do gaussian as main to check they are the same and rician to show maybe where ours is better". DIPY
has no Rician-likelihood fit for DTI or DKI (its source, 1.12.1), so the comparison that can pass or
fail is the one both tools make: least squares, on the same values. DIPY raises every value below
1e-4 to 1e-4 before it fits, and Gaussian noise makes DKI's b = 2000 values negative often at low
SNR; EQUIP is given the values DIPY fits for that comparison, and the raw values for crlb's. The
plan and the pass criteria, written before the run: validation.md, "DTI and DKI against DIPY".

**Polarity restoration: not in the alpha; a question for validation.** Magnitude inversion
recovery (T1IR, R1IR, T1IRTD, R1IRTD, QMTSIR) can be fitted three ways: least squares on |S|, what
EQUIP does; polarity restoration, the magnitudes' signs inferred and restored and the signed model
fitted by least squares (Barral et al., MRM 2010; qMRLab); or the Rician likelihood (or the
expected Rician magnitude) on the magnitudes as measured. The owner: magnitude data "CAN be fitted
with a signed model if polarity is restored based on an appropriate assumption about the
underlying signal", a legitimate and established route to keep open. Restoring the signs neither
removes the noise floor nor recovers the complex data, so the Rician likelihood stays on the
nonnegative magnitudes, with |S| inside whatever the model's `magnitude` option; restored data go
to the `magnitude = false` forms by least squares, as now. The final check (another session)
measured restoration again. For T1IR, choosing between the two sign patterns around the smallest
magnitude did not make T1 consistently more accurate than the grid-start magnitude fit (as
design.md, "Polarity restoration", found). With TD varying by TI the sign can change more than
once in TI order, so one zero crossing is the wrong assumption. For QMTSIR, across 10,000 tissues
simulated from the SIR example, the signs were `---+` on the four-point protocol and `----+` on
the five-point; but in 4 of the 10,000 four-point fits with kmf fixed at 12.5, different sign
choices gave substantially different PSRs at essentially the same magnitude residual, an
ambiguity in the magnitudes themselves; and outside the tissue ranges tested the signs can
change. The owner: "Do not change the current implementation for the alpha release. This is a
scientific validation question to revisit afterward." The plan: status.md, B, item 4.

**One Rician mean per signal.** The final check of d20076e found that `RicianMean(w; σ)`
still added the noise floor twice when `w` was itself a `RicianMean`. For T2Decay at SNR 10
(TE 0.01 to 0.32 s by 0.01, S0 1, T2 0.08 s), that raised the last echo from 0.12638 to
0.17097. Fitting the single mean with the double one reported convergence at T2 0.000001 s.
The inner constructor now calls the same check as the Rician likelihood and noise. Both the
keyword and vector forms reject the second wrapper with `ArgumentError` on Julia 1.11 and
1.13. The single mean still gives T2 0.0800000 s.

**The last review of `alpha-review-2` (c50ec1a): a blocker and three smaller findings, fixed, and
the release checked in this session.** A fourth session reviewed `alpha-review-2` and advised
holding the tag (its report and evidence given to this session by the owner; not in the
repository). The owner: "Independently assess its findings and reproduce the numerical problems
before changing anything. Your job is to bring this branch to release readiness, including
performing your own final independent verification", with "No new abstractions, dependencies,
public names or options", and "The goal is a trustworthy lab alpha. Perfection is not the
release criterion." All four reproduced on c50ec1a and 24d87b9 (Julia 1.13.3) with this
session's own scripts; the fixes are the three entries below, each with a regression test.
Checked against records made on 24d87b9 (Julia 1.13.3): every model in CASES (its starts, fits,
statistics, both precisions; 372 records), crlb (109) and the design evaluations (155) are bit for
bit the same, and the review cases (102, the Rician fits through `init` among them) differ only
by the 12-19 changes (crlb near a null, the averages refused, `ricianbound`'s message). On Julia
1.13.3 and 1.11.9 the suites pass: unit + integration (`Pkg.test()`, 4,157; on 1.11, 4,045 and the
112 allocation tests that forced bounds checks skip), validation (80), the command line's (217)
and MRImages' (110), and the twelve examples; the Float32 scan below gives the same on both.
Timed against 24d87b9 on one machine, alternating twice: the Rician voxel fits (T2Decay, T1IR,
DTI, DKI, each method) at 0 bytes on both; their times, crlb's, `init`'s and `stderror`'s within
the machine's run-to-run noise (which reached ±40% on paths no change touched).

**The first fit's log pass is |S|'s again.** c50ec1a gave the first fit of a `likelihood =
:rician` fit (of |S|) `init`'s log pass, made for S. Setup checks a `:loglinear` start with the
acquisition in Float64; in Float32, S at an observation just past a null can round to the other
sign (signed R1IRTD, its first TI 1e-10 s past the null: S −5.96e-8 where |S| is +5.96e-8), and
the log fit leaves out that row: M0 0.016 for a truth of 1000, Mz_td0 −4987, "converged" (24d87b9:
M0 1000.997, Mz_td0 0.1498). `_rician_init` (src/fit/rician.jl) makes |S|'s log pass again, as
24d87b9 did, and still reuses `init`'s buffers. Chosen over the review's guard (remake it only
when a stored value is negative), which is right only by an argument about where S and |S| agree;
this one is right by construction, and gives back part of the bytes saved: `init`'s, counted as
on 12-19, 32,400 → 31,328 for T2Decay, 134,152 → 129,824 for DTI, 539,832 → 528,592 for DKI from
24d87b9 (c50ec1a: 29,488, 121,520, 505,184). On the review's grid (four delays, 12 TI spacings,
three lengths, 14 truths, the three methods: 6,048 Float32 fits) the signed form now gives the
magnitude form's fit, and 24d87b9's, in every case; c50ec1a's differed in 6,025 (in the last
digits, or far).

**A `RicianMean` refused by the Rician likelihood and by Rician noise.** A `RicianMean`'s signal
is the magnitude's mean, the noise floor in it. Fitted with `likelihood = :rician` the floor
counted twice, and a fixed value given as a number or as a map of the same number gave different
fits (T2 decay with an offset, SNR 100: T2 0.0798 against 0.000408; 24d87b9 gave 0.000408 for
both, from a start on the Rician mean). The same double count gave crlb with `likelihood =
:rician` and `ricianbound` an SD without a word (T2 0.00163, where the model's is 0.00159), and
crlb, montecarlo and simulate with `noise = :rician` the floor twice (a least-squares fit of the
RicianMean, T2 decay at SNR 10: a predicted T2 bias of +0.0116 s, 14%, for a fit whose bias is
0). The review's other fix, the per-voxel start on the same model as the cached one, would have
made the two agree on a double count; the owner: "If combining these interfaces is
scientifically inappropriate, explicitly refuse the combination rather than complicating the
implementation." So refused, by one check (`_refuse_ricianmean`, src/models/rician.jl) where the
likelihood or the noise meets a model: `init`'s Rician cache, crlb's (and its data model, with
Rician noise), `simulate` with `noise = :rician` (montecarlo's data) and `ricianbound`. The
message says to give them the model inside, and, to judge a fit of the RicianMean, data from it
(`simulate_with = m => θ`; checked: montecarlo's T2 bias 0.0004 ± 0.0002 s, its SD 0.0103 against
crlb's 0.0102, as `likelihood = :rician, method = :mean` gives).

**`ricianbound`'s advice at a null, and a comment's implication.** At a signal of exactly 0
`ricianbound` named `crlb(...; likelihood = :rician)`, which gives that bound and allows the
null; with magnitude averaging crlb refuses those data (the mean of NEX Rician values is not
Rician), so the message now says so there (move the observation off the null), and names crlb
only for unaveraged or complex-averaged data (the docstring and the guide too). `_mlexact`'s
comment (src/errors/crlb.jl) had the implication backwards: matching every magnitude makes the
expected score 0, not the reverse (at the null, with Sf and T1 fixed wrong, the ML fit's first
magnitude is 0.2323 for a true 0, and the score is 1.8e-14, the second observation's
cancelling). `init`'s time for `likelihood = :rician` is left as it is (the review, at c50ec1a:
T2Decay 26 → 31 µs on 1.13, 193 → 122 µs on 1.11): once per dataset. Corrections to the entry
below: the reason it gave for reusing S's log pass was wrong (above); and its "bit for bit"
leaves out `RicianMean` with `averages` given as `3f0` (σ/√3 from an Int now: the last digits
differ) and as a tuple (refused now: a number or a vector).

## 2026-12-19

**The re-review of `main` (24d87b9): its six remaining findings reproduced, and dealt with on
`alpha-review-2`.** The third session re-checked `main` after the fixes below: seven of the eleven
fixed, four in part, six findings left (its report and evidence given to this session by the owner;
not in the repository). The owner: "First, independently assess each remaining finding. Reproduce
the numerical issues yourself", fix the two release blockers, decide of the rest "whether the fix
is worthwhile before alpha", and "Avoid new abstractions, public names, options, dependencies or
architectural changes." All six reproduced on 24d87b9 (Julia 1.13.3); five are fixed and one is
refused in words, each with a regression test, with no new name or option. Checked against records
made on 24d87b9: every model in CASES (its starts, fits, statistics, both precisions), the Rician
fits through `init` (T2Decay, T1IR, IVIM, DTI, DKI; each method and precision), crlb and the design
evaluations are bit for bit the same, apart from the near-null crlb predictions and the refusals
below. On Julia 1.13.3 and 1.11.9 the suites pass: unit + integration (`Pkg.test()`, 4,131; on
1.11, 4,019 and the 112 allocation tests that forced bounds checks skip), validation (80), the
command line's (217) and MRImages' (110), and the twelve examples. Timed against 24d87b9 on one
machine, alternating twice: the Rician fits (T2Decay, T1IR, DTI, DKI, each method), crlb's Rician
and Gaussian paths and `stderror` with a σ map within run-to-run noise, the voxel fits at 0 bytes
on both; crlb at the rounded null takes 1.1–1.5 ms where it took 16 µs, as it took at the exact
null already (1.1 ms on both): the Newton steps now run there.

**crlb's Rician ML at a null that rounds to a little above 0.** `_mlexact` (src/errors/crlb.jl)
asked for a fitted magnitude of 0 only where an observation's weight is exactly 0. At a null that
rounds to a little above it (T1IR at its null with T1 1.5 and the times scaled with it: the
signal 2.2e-16; or 1e-14 from the null) the weight is tiny but not 0, the weighted fit passed as
exact, and with Sf and T1 fixed wrong M0 came out 1.0, where the likelihood's optimum is 0.7931649
(the review's first blocker). It now checks the unweighted residual over every observation:
0.7931648698 in all eight cases scanned (T1 0.7 to 3, 0 to 1e-12 from the null), within 5e-13 of
the exact null's; the cases away from the null are unchanged.

**σ maps after a fit, checked; Rician init's first cache made once; RicianMean's averages.**
`stderror(r; σ)` and `vcov(r; σ)` read a σ map by voxel without bounds checks, having checked only
its size, so a map indexed from 0 read past its end (the second blocker); `_covariances`
(src/fit/statistics.jl) now calls `_checkmap`, as `init` does. `likelihood = :rician`'s `init` made
`init`'s cache, then a second for |S| with new buffers and a new log pass; it now reuses `init`'s
(setup makes a `:loglinear` start only where S is positive there, so |S|'s log pass is S's):
`init`'s bytes 134,136 → 121,504 for DTI, 539,816 → 505,168 for DKI, 32,384 → 29,472 for T2Decay
(9d4dee4: 120,832 and 503,632), every fit bit for bit. `RicianMean`'s `averages` are checked by
`_check_averages`, as `simulate`'s and `ricianbound`'s are (whole numbers ≥ 1, for `:magnitude`
averaging too): `Inf` gave σ 0 and 0.25 a σ twice as large.

**The rest: the command line's overflow, the tests, the comments; `ricianbound` at a null refused
in words, and what waits.** The command line's design comparison says in words a ratio past
Float64's range (1e307 against 1e-10 overflowed to Inf before the BigInt; `--out` was lost). The
`generations` error names its value; the tests added or touched in the alpha rounds (the σ and
averages refusals, `generations`) match names and values, and DKI's Rician warm-up is
`@inferred`. The repeated history (a T1 of 0.0018) is gone from two comments (src/fit/starts.jl,
src/fit/rician.jl); the mechanism stays. `ricianbound` at a signal of exactly 0 stopped on "σ ...
got [Inf, ...]" (no information there, so its effective σ is infinite); taking the null in would
have crlb treat an observation without information alike in its covariance and both information
matrices, and a finite σ in its place would count the row in `informationmatrix`, the error fixed
below for `:ml`. So it is refused, naming the observation and `crlb(...; likelihood = :rician)`,
which gives the same bound (0.0723167 for T1, at the null and 1e-12 from it); taking it in waits
until after the tag (status.md). So does the sweep of the older tests that match a message's
wording (up to a few hundred `occursin` checks, the review's examples among them): fixing seven
of them now would be arbitrary.

**The pre-tag review of `main` (9d4dee4): its eleven findings reproduced, and fixed on
`alpha-review`.** A third session reviewed `main` before the tag and advised holding it (its report
and evidence were given to this session by the owner; they are not in the repository). The owner:
"First, independently assess each of the 11 findings. Reproduce the numerical issues yourself",
then fix them in order, "as small and readable as possible ... Avoid introducing new abstractions,
public options or architectural changes unless genuinely necessary." All eleven reproduced (Julia
1.13.3, and 1.11.9 for the install); the fixes are the four entries below, each with a regression
test, with no new public name or option. Checked against records made on `main` before them: the
fits (every model in CASES, its starts, both precisions), the Rician fits, crlb and the design
evaluations are bit for bit the same apart from the changes these entries describe. On Julia
1.13.3 the suites pass: unit + integration (`Pkg.test()`, 4,111), validation (80), the command
line's (215) and MRImages' (110), and the twelve examples; two of `main`'s tests had matched a
message's wording (RicianMean's σ), and now match its name and value, as CONTRIBUTING asks.
bench/speed.jl, `main` against the branch on one machine: every path within run-to-run noise
(rerun alternately where one looked slower), with no allocation added.

**Rician fits of a signed model: the starts and the first fit are of |S|.** The data are
magnitudes; a signed model (`T1IR(...; magnitude = false)`) scored against them by its own signal
starts on the wrong side of the null, and so did the least-squares fit that `likelihood = :rician`
makes first: from noise-free data (T1 0.9) both routes ended at T1 = 0.00185, "converged" (the
review's #2, from 2026-12-17's start on the wrapped model). `RicianMean` now finds its starts on
`_Magnitude(model)`, the |S| model crlb already used (`_startmodel`, src/fit/starts.jl), with
`datastart` passed through to the model, and `likelihood = :rician`'s first fit is of
`_Magnitude(model)` (src/fit/rician.jl); the Rician objectives (already of |S|) and the result's
model are as they were. A signed T1IR now fits as its magnitude form does, the same parameters
bit for bit by both routes (T1 0.9 within 1e-8); a positive model's fits are unchanged. The cost
is the |S| pass in the first fit: DTI's Rician fit 40.7 µs where `main` took 39.3 (the median of
four alternating runs; 0.7 µs measured alone), the other Rician fits within run-to-run noise.
Left as it is: in the keyword route, setup's check of a `:loglinear` start still looks at the
signed signal, so a signed model with such a start (none of the built-in ones) is refused there,
not fitted wrongly.

**crlb's Rician ML at a true null (an inversion recovery's zero crossing).** There the Rician
information is 0, so the weighted fit that finds the pseudo-truth gives the observation weight 0,
can fit the rest exactly, and was then taken as the likelihood's optimum, which it is not when the
model misses the null (T1IR at its null with Sf and T1 fixed wrong, σ 0.05: M0 1.0, where 1e-12
away gave 0.793; the review's #3). `_mlexact` (src/errors/crlb.jl) now also asks that the fit's
magnitude be 0 where the weight is, and otherwise the Newton steps on the expected score run: M0
0.7931648698, continuous with the point 1e-12 away and with an integration of the Rice density
apart from EQUIP's code (SpecialFunctions' Bessel function, a fine trapezoid sum: 0.7931648699,
within 1.3e-10). At the same null, with the model right, the ML information matrix was twice
`inv(vcov)` (383 against 191, the review's #4): it was rebuilt from the weights with σ²/R, where
R = 0 stood in as σ². `informationmatrix` and `hessian` now return the kernel's own two matrices
for `:ml` (`_informations`), equal to `inv(vcov)` at the null (191.2) and to `main`'s elsewhere
within 1.4e-16, relative; `:mean` and `:wmean` are as they were.

**Maps and other inputs checked once, at `init`.** A map is read without bounds checks in the
voxel loop and its first voxel already at setup, so an empty one, or one indexed other than from
1, read past its memory (the review's #5). `_checkmap` (src/fit/setup.jl) refuses both, for every
fixed value, start and Rician σ, by name, where the roles are checked; a design's x must be
indexed from 1 (`Base.require_one_based_indexing`); a model with no observations, and
`RicianMean`'s σ not finite and positive, are refused too (the review's #9). The voxel loops are
unchanged (checked bit for bit, and allocation-free: the roles are checked by a map over the
tuple, 0 bytes, as on `main`).

**The install line, the command line's percentages, Rician DKI's allocations, the docs; what
stays.** README.md installs with `Pkg.add(; url, subdir, rev)`: the Pkg prompt's
`add URL:MRImages#rev` is read on Julia 1.13 as an address ending in `:MRImages`, and a comment
after it breaks both versions (the review's #1); checked from new environments on 1.11.9 and
1.13.3, both resolving EQUIP and MRImages 0.1.0-alpha.1 from `main`. The command line's design
comparison says when the given protocol scores 0, and prints a change past the integer range in
full (`BigInt`) where it stopped before writing `--out` (#6). The Rician fit's first fit above
`_FIT_INLINE_MAXP` parameters reads the cache's fields before its `@noinline` call, as voxel.jl
says: Rician DKI allocated 7,984 bytes a voxel, now 0, its iterations and results the same (#7).
`informationmatrix`'s docstring adds that `vcov(c)` holds a parameter on a bound at variance 0
and adds the `uncertain` inputs' share, which the information counts neither of (#8); the
CHANGELOG adds `SMTFreeWater`'s `fiso` → `viso` and the command line's whole numbers (#10); the
dates, timings and bench paths left in src comments are gone, DKI's crlb kernel is checked with
`@inferred` where its allocations are, and the command line's error tests match the flag and the
value refused rather than whole sentences, as CONTRIBUTING asks (#11); bench/speed.jl's header
says what it times. Kept, as decided before: the search controls without examples, the two model
rewrites (the earlier review's #24 and #25), and `_crlbresult`'s noise arguments (its #21).

## 2026-12-18

**The lab's pulsed-MT protocol in the precompile workload; bench/voxelfit to `experiments`.** A5
measured both and proposed them; the owner: "Do both". The workload now fits the four pulsed-MT
models (QMTYarnykh, QMTRamani, QMTSledPike, QMTMAMT) as the lab fits a dataset, with
bench/magnetizationtransfer/brain_pulsed.jl's protocol (4-D data, a mask, the R1obs, B1 and B0
maps). Measured in one depot on 4 cores, without and with them: EQUIP precompiles in 124 s instead
of 105 s (about 150 s from a clean install, which took 130 s before), once per install or snapshot;
the first use in a session, building the model and its first fit, takes 0.09 s instead of 1.6 s
(QMTYarnykh, QMTRamani alike), 2.2 s instead of 13.2 s (QMTSledPike: its tables are computed each
session) and 0.4 s instead of 11.1 s (QMTMAMT); later fits are as fast either way. bench/voxelfit,
the comparison with the one-shot version (VoxelFit 0.1, branch `claude-oneshot`), is cited by no
document and needs that branch to run; it moved to `experiments` (its README, "Archived
2026-12-18"), its results staying in design.md ("Compared with the one-shot version"). The other 90
bench/ scripts are cited by name in decisions.md, design.md or architecture.md, the measurements
behind decisions, and stay. src/precompile.jl.

**Versions: prereleases, 0.1.0-alpha.N, until EQUIP is public; the installs tested from a clean
depot.** A5's plan raised EQUIP to 0.4.0 by CONTRIBUTING's rules; the owner: "the version tags feel
a bit arbitrary at this point. i have not releaseed anythig - can we call this prerelease or
something", then "Use alpha prereleases". No tag had been made, so nothing was released: the three
packages now share one version, a prerelease of 0.1.0 (`0.1.0-alpha.1`, raised by one at each
snapshot the lab installs, tagged `v0.1.0-alpha.N` on `main`), with one CHANGELOG.md; the rules by
package start at 0.1.0, when EQUIP goes public (CONTRIBUTING.md, "Versions and releases"). Julia
takes it: EQUIPCLI's `EQUIP = "0.1"` admits 0.1.0-alpha.N (checked on 1.11 and 1.13; a bound naming
a prerelease is refused as unreadable), and each map's sidecar names the snapshot ("EQUIP
0.1.0-alpha.1"). Installed from GitHub into empty depots (the branch's address, 4 cores): on 1.13,
`] add` by address works (200 s: the registry, the downloads, 65 packages compiled, EQUIP 136 s of
it); on 1.11 it fails ("MRImages has no known versions"): 1.11 does not read the `[sources]` of a
package added by address, so the README gives two lines, MRImages by its folder's address first,
which works on both; `] dev` and the command line from a clone work on both (`equip crlb` gives the
README's numbers). Measured there: `using EQUIP` 1.45 s, of which Optim and what only it brings
(SparseArrays most) 0.24 s and MRImages' 0.12 s; EQUIP's precompiling 113 s on `main` and 128–136 s
here. First fits after `using`, each model in a fresh process: none compiles, as on `main`, but the
four inversion-recovery models (3–5 ms, as on `main`) and T2Decay (10 ms, here only: its
`:loglinear` start's linearity check, `_loglinear_nonlinearity`, whose precompiled copy makes
run-time calls the workload did not save; a second fit dispatches nothing at run time, nor does a
dataset fit). Proposed with the versions, and no change made: Optim kept (its Nelder–Mead polishes
as well as EQUIP's own did: design.md, the design's search), T2Decay's 10 ms left. The lab's
pulsed-MT protocol (bench/magnetizationtransfer/brain_pulsed.jl) on first use in a session, building
the model and then fitting 8 voxels: QMTYarnykh 0.6 and 1.3 s, QMTRamani 0.6 and 1.5 s, QMTSledPike
9.0 and 6.3 s, QMTMAMT (the excitation instant, the pulse at 25 µs) 3.7 and 6.9 s; in the precompile
workload, to be measured against what it adds to the install.

**NODDI stays two models; its option names and ODI stay where they are.** The owner asked
whether a `NODDI` wrapper should call the two with an option, whether `tensoraverage` and
`zeppelin` are good names for `extraneurite`, and whether ODI belongs in dispersion.jl; then
"Leave NODDI as is". A wrapper would be a function returning a WatsonNODDI or a BinghamNODDI
(Bingham's two extra parameters keep them two models, 2026-12-12 below), so what takes a model
type (`Scenario`, `nominal`, the command line) would not know it, and results would still carry
the two names; `const NODDI = WatsonNODDI` would work everywhere but hide the distribution's
choice, so neither. `zeppelin` is the compartment itself, averaged over the orientations as the
sticks are; `tensoraverage` names Zhang's construction, the tensor averaged first, which is not a
compartment seen through the view: the two names differ because the two things do. ODI is
NODDI's form of κ, its bound the toolbox's, and ODIP, ODItot and DAB its reported indices, used
only in noddi.jl; dispersion.jl keeps the distributions in κ and β. `_kappa` moves there when a
second model needs ODI.

**crlb's kernel without `@_inlineifsmall`: it reads as the equations.** The owner: "The repeated
`@_inlineifsmall` calls make the mathematics difficult to read. I would prefer the code to read
directly against the equations", with the compile time at many parameters kept practical; after
the measurements, "Adopt v6". The kernel (`_crlb!`) now calls its pieces plainly (`M = meat(rows,
σ2, u, c.w)`, `C = sandwich(Hm, M)`; `K = crossgram(rows, c.fitbuf, u, c.w)`, `∇b =
biasgradient(Hm, K)`, `Fm = information(c.fitbuf, σ2)`), and they keep the `@inline` they had,
so the kernel compiles to one function at every P; the macro, its threshold
(`_CRLB_INLINE_MAXP`, 8) and the workaround that read the cache's fields first are gone. The
compile no longer runs away as it did on 2026-11-07 (DKI's 22 parameters unfinished after 23
minutes) because the P×P inverse is `_cholinverse` since 2026-12-13, which Julia keeps as a call,
and because `_infcov` (the Inf and 0 returned where the data cannot determine the parameters) is
built from u uᵀ: entry by entry, its 484 entries at P = 22 were inlined at three returns and took
most of the remaining compile time. Measured (bench/crlb_review/kernel_compile.jl, which has the
table): the first call at DKI's 22 parameters 23.2 s (22.9 before) on Julia 1.13, 31 s (21) on
1.11, design's first 20 s (15) and 27 s (11); unchanged within noise at 13 parameters and below;
then the kernel and the design objective as fast as before at every P, no allocation, the results
bit for bit (37 `CASES` models with both covariance forms, DKI at 10, 13 and 22, the objective,
both Julia versions). Not adopted: the macro alone removed (34–42 s at P = 22); the `@inline`
marks removed too, or `@noinline` on the nine costly pieces (compiles as before, but Julia then
calls every P×P piece even at P = 2: the small models' kernel 4–21% slower, the results changed
at rounding). One local, `rows` (J₀'s rows, first-order or nested duals), is a union of two
types, which Julia splits at its two calls at no measured cost. The fit's own threshold
(`_FIT_INLINE_MAXP`, voxel.jl) stays: its reason is DKI's fit run time, not compile time
(design.md, Building blocks, 2026-11-08).

**The same `@noinline` pitfall in crlb's kernel and the dataset loop; what the dataset fit
allocates.** The owner: "the other issues" (step 5's open items). crlb's kernel (`_crlb!`, what
design calls for every tissue of every candidate) read `c.jbuf`, `c.hbuf`, `c.fitbuf` and `c.w`
inside its `@_inlineifsmall` calls: above 8 parameters they became calls, and DKI's kernel allocated
496 bytes a call (DTI's none). They are now read once at the kernel's top; the dataset loop reads
the voxel's `view` before its `@noinline` call. Every `CASES` model's kernel (both covariance forms)
and the dataset fits of DKI and T2Decay are bit for bit the same (78 records); DKI's kernel
allocates nothing, and a test checks it at 22 parameters, both forms. What the dataset fit still
allocates is by design, for every model: its result maps (21 bytes a voxel for T2Decay, 189 for DKI)
and, per chunk, a task and a copy of the cache, so that threads share no buffers. Chunks grow with
the dataset (16 voxels at 2,000, 782 at 200,000 on 4 threads), so the per-voxel share falls: T2Decay
29 bytes a voxel at 200,000 voxels, DKI 301 at 80,000 (step 5's 143 and 1080 were measured on
2,000–4,000 voxels). `crlb!`'s own 48 kB a call for DKI (8 kB for DTI) is its result and its name
checks, paid once a call, not in design's loop. The thirteen other tests that compared an SD with `≈
… rtol` now test the ratio to the reference itself, as step 5's did.

## 2026-12-17

**A call-site `@noinline` and its arguments (the outside review, step 5).** The owner: "Read
arguments first and add DKI to CASES". Adding DKI to `CASES` (finding 18) showed its `fit!`
allocating 1664 bytes a voxel (1120 in Float32; `main` the same), the other models none. The cause
is Julia's, not the log start's: a `@noinline` written at a call applies to every call in its
expression, and `@noinline _loglinear_start(start, θ0, spec, c.buf, c.logpass)` (voxel.jl, above 8
free parameters) made the field reads `c.buf` and `c.logpass` real calls of `getproperty`, which
copied the 784-byte cache to the heap at each and boxed the field returned. The allocation profile
put the copies in `getproperty` at that line; `_fit_voxel`'s compiled code had no allocation of its
own. The fields are now read into locals before the call, the `@noinline` kept (2026-11-26's reason,
the dataset fit's speed at 22 parameters, stands): DKI's `fit!` allocates nothing, its fits bit for
bit the same (SSE and iterations over 20,000 voxels, both precisions), at the same speed (about 100
µs a voxel in Float64) and compile time (10 s). The pitfall is in CONTRIBUTING.md (6). Left for
later: the dataset fit at 22 parameters still allocates about 1080 bytes a voxel after this (2850
before; its result maps take 189), probably the cache passed to the voxel fit called as a function;
T2Decay's dataset fit 143 bytes a voxel (maps 21). crlb's `@_inlineifsmall` calls were checked:
their allocations (48 kB a call for DKI, 8 kB for DTI) come from building the result and checking
names, not from field reads. SMT, SMTFreeWater, SMTT2, DTI and DKI are in `CASES`; the review's weak
tests are fixed (the `:wmean` table's rows read; the four 20% spread checks as the ratio itself, the
three NODDIs' against each voxel's own prediction, pooled: ratios 0.93–1.03).

**The docs the outside review found wrong or missing, and the results that differ from `main`'s (the
outside review, step 4).** The owner: "Start step 4". `informationmatrix`'s docstring gave `vcov ≈
inv(I_obs) * I * inv(I_obs)` without its condition: it holds when the fit weights each observation
by the inverse of its noise variance (one σ, or `weights = 1 ./ σ.^2`; `:wmean`; `:ml` with nothing
fixed wrong), to 1e-15; otherwise the docstring now gives the sandwich and the gaps measured (an
unweighted fit with σ by image, 24%; Rician least squares and `:mean`, 0.01–5%; `:ml` with something
fixed wrong, 1–5%). ProtocolDesign's refusal of a truth on a bound is explained as a cautious rule:
with nothing wrong the noise-free fit is held there in every protocol, but something fixed wrong can
move it inside (T2DecayOffset with C fixed at 0 against a true 0.1: T2 from its bound at 0.05 to
0.083), and the search would choose by that bias. The guide's examples now run as written (the Monte
Carlo ratio's SE, `using Random`, the roles block's data, the rounded value 0.243304); it says that
converged is not determined (eight zeros converge at T2 = 1.97 s, SE 32 s); architecture.md lists
which MT models include the excitation's bound-pool saturation. Results against `main` (b5dcfd6),
from the review's same-input comparison (333 records, 37 configurations, both precisions, clean and
noisy): every status equal; five MT models differ in the last bits (relative signal at most 9.7e-14,
parameters 3.1e-12: the pulse rotation, γH and the pulse evaluation changed in the audit);
BinghamNODDI's tensor average in Float32 (noisy viso 0.1011638 to 0.1011631, 5 iterations to 8, both
ConvergedX); SMTT2 in Float32 (5e-7 relative: a reciprocal multiplied, not divided); the rest
identical, the 14 time and rate forms included. The seeded design's full-length optimum agrees to
2e-8 (0.2432551294 against 0.2432551251), its coordinates in another order. The Rician fits changed
after that comparison (2026-12-15 and the entry above). For the CHANGELOG (A5).

**RicianMean's whole start on the wrapped model (the outside review, step 3).** The owner: "Fix the
whole start". The scale start and BestOf's scoring had the floor problem the log start had
(2026-12-15, below): scored at a scale of 1, the Rician mean is nearly flat, so the scale's slope
came out about mean(y)/(σ·√(π/2)) and BestOf scored its values alike. Every step of a voxel's start
(`:data`, `:loglinear`, BestOf, the scale) is now found with `_startmodel(m)` (starts.jl: the
model, or a RicianMean's wrapped model), built once in `_fit_voxel`; LM fits the Rician mean. This
replaces the four `_logmodel` calls. Measured on RicianMean fits of T2Decay, T1IR and ADCDecay
(SNR 10–200, three seeds, both precisions): 6–33 iterations before, 2–13 after (median 18–20 to
3–7); the same optimum (Float64 within 3e-8, Float32 within 2e-4), except one T1IR fit at SNR 10
that ended at T1 = 0.0018, M0 620, "converged", and now gives T1 0.82, M0 954 (truth 0.9, 1000).
Every other model's fits: bit for bit (53 recorded). A test for that T1IR case.

## 2026-12-15

**`ricianvar` in Float64 at least, and RicianMean's log-linear start on the wrapped model (the
outside review, step 3).** The owner: "Make both fixes". (1) `ricianvar` lost digits by cancellation
in Float32 (A² + 2σ² − (E|y|)², two numbers near A²: relative error 1.6e-5 at A/σ = 10, 9e-4 at 100,
0.8% at 300, 19% at 977). It now computes in Float64 at least (`promote` with 1.0), so Float32
inputs give a Float64, as CONTRIBUTING's precision rule has it; a Float32 `:wmean` fit stores its
weights in Float32 as before. Float64 inputs: unchanged bit for bit. (2)
`fit(RicianMean(T2Decay(...); σ), y)` with its default starts did not fit, on `main` too: at the log
start's placeholder (S0 = 1) the Rician mean lies on the noise floor, nearly flat, so the passes
could not move T2 from its long start, and LM ran it to its lower bound (T2 = 1e-6, S0 8.2, status
ConvergedG, at every SNR). The log passes, the first pass made once per fit, the check for time
constants and `init`'s linearity warning now use the wrapped model's signal (`_logmodel`,
loglinear.jl; since 2026-12-17 `_startmodel`, above, for the whole start), as the Gaussian fit that
starts `likelihood = :rician` does. The fits now converge and agree with `likelihood = :rician,
method = :mean` to 7 digits (SNR 20–1000, Float32 too, 200 voxels of a dataset all converged). Every
other model's starts and fits, both precisions, and the three Rician methods: bit for bit (48
recorded). Found on the way, put to the owner: the scale start and BestOf's scoring have the same
floor problem (RicianMean(T2Decay) takes 17–31 iterations where 3–9 would do, and one
RicianMean(T1IR) fit at SNR 10 ends at T1 = 0.0018 "converged").

**The Rician mean's fits back to their speed (the outside review, step 3).** The review measured
fits of `RicianMean` 11–15% slower than on `main`; here, twice as slow (ADCDecay's, 19
iterations: 7.0–7.6 µs on `main`, 13.8–13.9 on the branch; T2Decay's, T2 started at 0.05: 29–30
against 66). Profiled, the time was in the Bessel functions' Chebyshev sums, whose code is the
same; the cause was the series for e^(−x)·I₁(x)/x near 0 that the Bessel fix (2026-12-13) wrote
into `_i01e`'s method for dual numbers. A branch taken only below x = 1e-3, but its code kept the
method from being inlined into the fit's loop: with `main`'s line put back the fits took `main`'s
time. The series is now its own function, never inlined (`_i1overxseries`), which keeps the fix
(the second derivative at 0) and `main`'s speed (7.1–7.3 and 29–31 µs); `@inline` on the method
did as well, but would copy the rare branch into every caller, crlb's nested derivatives
included. Values, first and second derivatives, fits and crlb results through it: bit for bit
the same (71 recorded).

**crlb's Rician ML steps recheck the bounds (the outside review, step 2).** With something fixed
wrong, `_mlpseudotruth` moves from the least-squares start θ0 to the likelihood's pseudo-truth.
It took over θ0's parameters on a bound and only ever added to them, so a bound that θ0 reached
and the likelihood's optimum does not held its parameter there with SD 0: T2DecayOffset with C
fixed at 0 (true 0.1), T2's upper bound 0.075 at σ 0.1 gave T2 0.075, SD 0, where the optimum is
0.0715, SD 0.0128 (the likelihood's slope at 0.075, −26.9, pulling it back in). Now a bound
holds a parameter only while that slope points out of the range or is flat, rechecked at every
step, and the steps stop where the next one would be below 1e-8 SD, so the sandwich uses the
derivatives at the point accepted (the last step's own were those of the point before). Over
168 placements of T2's upper and S0's lower bound around the optimum (σ 0.02–0.2), the old steps
held a parameter wrongly in 34 and the new ones in none: each answer settles, a held parameter's
slope points out, a free one's is zero to 1e-6, and with both bounds inactive the answer is the
unbounded one. Without a bound in play the results move by at most 3e-11 (the last step, below
1e-8 SD, no longer taken). Named in the function, as the owner decided for this fix alone: the
expected score, its Hessian and `_heldbybound`. The reviewer's cases are tests (rician.jl).

**An outside review of the branch; its small fixes.** A second session reviewed `audit-cleanup`
for accuracy, speed, overengineering, readability, edge cases and readiness to release (26
findings); each was reproduced here, and the owner approved a plan of six steps ("Go ahead with
plan"), with these decisions in it: voxels the data cannot inform documented, not changed; in
`_crlbresult`, only what the Newton step's fix touches renamed; the design's tuning options left
until release. Step 1, each fix with a test: `fit!(…; voxel)` checks the voxel against the
per-voxel maps, which `_pick` reads without bounds checks (`voxel = 0` read outside the map
without a word). The design objective: a scenario that scores Inf makes the protocol Inf
whatever the aggregate (a median passed over a parameter on its bound: 1.29 where `max` gave
Inf); a parameter of weight 0 adds nothing even where its truth is 0 (T2DecayOffset with C = 0
and C's weight 0 scored every protocol Inf, 0/0); every weight 0, an `x` of the wrong length and
negative `generations` refused (they gave "NaN% below" and "3.7422196e6% above" on the command
line). `snr` ≤ 0 and a negative or non-finite `σ` refused (σ = −0.1 gave the SD of 0.1), and
crlb of a Rician fit needs σ > 0 at every observation. `newmodel` refuses two called models whose
written functions share a name (`Atom` and `ATOM`, both `_atom`: the file called one twice, and
gave [0.02, 0.08, 0.18] where the model gives [0.11, 0.24, 0.39]). MRImages' `filestem` counts
characters, not bytes ("scan μ.nii.gz" raised a StringIndexError). The command line reads counts
and seeds from integer text only (a seed past 2^53 was rounded, and "1.00000000000000001" read
as 1), `equip models` refuses words after it, and the design comparison's wording is tested on
fixed values: the seeded test's short search ended better than the given protocol on Julia 1.11,
so CI failed there. Also: dispersion.jl's unused `_watsonseries` removed, and bench/speed.jl
calls `_start` (it called `_x`, removed in the design review). Nine of the findings came from
this branch's own changes (the Newton step's bounds, the median, the 1.11 test, `_x`, the name
collision, part of the design's refusals, two weak tests, the Rician mean's speed, the seeds).

**MRImages and the command line reviewed to src/'s standard.** The owner: "Review MRImages and
CLI", then "Make all changes". MRImages (one commit): comments above every function and
constant, chained ternaries in the units (`_spacescale`, `_timestep`) and the displays written
as early returns and `if` blocks, `_samegeometry`'s seven conditions named (`sizes`, `codes`,
`sform`, the qform), the .mat checks written once (`_varnames`, `_onlyvariable`), and
`readvalues` and `readbvec` sharing one line parser (`_numberlines`). Its results, displays and
error messages are the same (161 recorded, before and after; the command line's 145 calls too).
The load times moved out of its comments: MAT.jl, with the HDF5 it brings, takes about 0.4 s to
load, the reason it is an extension; without the extension's precompile workload, MAT.jl
compiled its reading code on its first use in each session (6.9 s, the first `matread` of a
v7.3 file), so a `.mat` command took 11 s against 1.2 s for NIfTI.
The command line (a second commit): its long commands split into named steps (`buildmodel`,
`cmd_fit`, `cmd_design`, `equip info`'s NIfTI and MATLAB listings), what was written twice made
helpers (`_savecommand`, `_roleflags`, `_paramname`, `_scalar`, `_ismapfile`), and every line
within 100 characters, so the design help's text is wrapped one topic per line. Two behaviour
changes, the owner's decisions: `equip crlb` and `equip montecarlo` refuse `--weights PSR=1`,
design's weights by parameter, which they used to ignore without a word; and `--n`, `--seed`,
`--starts` and `--generations` refuse anything but whole numbers, where `--n 20.5` ran 20 fits
and `--seed 1.5` became 2 (`--starts` and `--generations`, not in the proposal, by the same
rule). Every other output is the same (145 calls recorded before and after: maps, tables,
sidecars, displays, error messages). The precompile workload's reason, moved from its comment:
without it, a command spent 17 s compiling against 0.8 s to load. The eight internal names the
command line uses are left for registration (status.md, gate 3). Then, the owner: "Fix the
wording": `equip design` said "the rounded protocol's value is -1655.26% below the given
protocol's" when the search ended worse than the given protocol (a short search; also a
20-generation one against SIR_4POINT, 37.5% worse, which a test had passed on by its word
"below"). It now says "above" with a positive percentage, and for a given protocol that scores
Inf (a broken constraint, a parameter the data cannot determine), that there is no finite value
to compare with.

## 2026-12-14

**A4, the checks at the user's boundary: ten small changes, two rules.** The sweep found every
model's `signal!` and every reader of stored data inferred and allocation-free in Float64,
Float32 and dual numbers of each, except `saturationefficiency`, whose `_rfenergy` summed a
generator (64 bytes a call on its own; 0 inside QMTSIR's signal): now a loop, the same sum. Of
the 72 checks in the five boundary files, all but two hold under rule 1: crlb's refusal of
`fit`'s options repeated the next line's (removed), and `Scenario` copied `init`'s check of
the likelihood, method and weights word for word (one `_noisemodel`, beside `_LIKELIHOODS`;
its likelihood message now ends ":rician (magnitude data)" for both). The rest is naming:
mixed and long conditions, MRImages' "no scaling" test and its skip rule for blank and comment
lines each once, a ternary in a string. Kept, the owner deciding: `ProtocolDesign`'s messages
for a missing `acquisition` or `scantime` ("Keep the messages": they show the form, which
Julia's "keyword argument not assigned" does not), and two conditions in parentheses before a
guard, unnamed ("for B keep them"); both now in CONTRIBUTING. Measurements moved out of
comments: the misspecified ML's Newton step costs about 3 ms for 32 images (the moments by
quadrature); without EQUIPMATExt's workload the first .mat file of a session compiled for
2.3 s (7 ms without StaticArrays loaded).

**Magnus integrators for the MT pulses: measured, not adopted.** Asked whether 4th-order Magnus
(KomaMRI.jl's RF solvers; the owner pointed to Castillo-Passi et al.) would play shaped pulses with
fewer exponentials than QMTMAMT's segments (the owner: "I would prefer to keep the current
implementation intact ... unless we can demonstrate a meaningful improvement in the accuracy–runtime
trade-off"), the two were measured on the same equations (bench/magnetizationtransfer/magnus/). A
segment is exact for the pulse as its samples; for a smooth shape sampled at midpoints it is
2nd-order Magnus. Off resonance, where QMTMAMT spends its time, 4th-order Magnus needed as many
exponentials as the segments or more (a 25-ms Gaussian at 1-16 kHz, to 1e-4 and 1e-6 of M0f): its
commutator grows with the offset times the step, so its steps must stay under about 1/(2Δ), while a
segment takes the offset exactly and is limited only by the pulse's spectral copies near water; nor
can its mirror steps share an exponential. On resonance it needed 4-10× fewer (a 90° Gaussian, an HS
inversion), but there EQUIP plays only the excitation (about 6% of a signal's exponentials) and
computes Sf outside the fit. Its step costs what a segment's does (the commutator unmeasurable
beside the exponential); where it converges, its Jacobians' errors are 1-5× its values'. The
integrators' error at mamtsegments' tolerance is far below the rate model's own against generalized
Bloch (1e-3 in Mzm). mamtsegments' merge, which keeps each segment's area and so loses power, chose
the same counts at 1e-4 as a merge that samples each segment's middle, and fewer than one that keeps
the energy (59 against 105 with a 500-Hz offset, where the area matters): the spectral copies set
the count. The owner: "Record and resume A4". To revisit if frequency-modulated pulses are played
inside QMTMAMT; KomaMRI's docs page (read from its GitHub source) does not cite the paper, which was
not read.

**An example for each public name that had none.** The owner: "Add the 37 examples". The result
types (`FitResult`, `CRLBResult`, `Sweep`, ...), `FitStatus` and `LM`, the fit statistics, the
Rician functions, the tissue presets and the diffusion and error helpers each end with a short
example under CONTRIBUTING's rule (given the user's data, every other name defined); `sandwich`'s
and `biasedcrlb`'s reproduce crlb's SDs from their pieces, `relabel`'s defines a model of one's own.
`?aic`, `?aicc`, `?bic`, `?loglikelihood`, `?nobs`, `?dof`, `?dof_residual` and `?rss` now show
EQUIP's docstring: two constants, `_COUNTS_DOC` and `_CRITERIA_DOC`, attached to each method, as
`_COVARIANCE_DOC` is (before, only `loglikelihood` and `nobs` had it, the others StatsAPI's generic
text). MRImages' `readvalues` and `readbvec` follow MRImages' style, where they are exported: no
`using` line. Checked by running every public docstring's code blocks, those that use `data` with
stand-in data, and `sphericalmean`'s on files written for it.

**A2's rest: the refusals removed, `mamtsegments` tested against the continuous solution, the
docstring examples runnable given the user's data.** The owner: "remove the refusals, add the
mamtsegments test, docstrings runnable with own data". (1) `ProtocolDesign` no longer takes `noise`,
`averaging`, `vary` and `uncertain` only to refuse them (Julia's own error names the keyword), and
`_noise_refused` is gone: `fit`, `Scenario` and crlb's helpers (`_fitsettings`) now give their
general error for a name that is neither a parameter nor an option (`noise`, `averages`,
`averaging`, `fit`, `fits`, `starts` among them), without the teaching text. (2) `mamtsegments`
keeps the pulse as given (played segment by segment) as its reference; a unit test now checks that
the segments it chooses are within `tol` (1e-4 of M0f) of `rf = :continuous` too, on five random
tissues of the lab's protocol: 3.2–5.4e-5 measured, the reference itself 1.3–5.5e-7 from
continuous. (3) "Runs" in CONTRIBUTING's docstring rule now reads: given the user's own data, named
plainly (`data`, `mask`, `b1map`, `res = fit(...)`, a file), every other name defined. Five broken
examples fixed (crlb's `te`, nominal's `ti`, montecarlo's `MersenneTwister`, composite7tpulse's
`TI`/`TD`, `parameters` extending the built-in T1SR without importing it: now a model of one's
own, `MySR`); `?stderror` and `?cor` show the docstring `vcov` shares with them (one constant,
`_COVARIANCE_DOC`: copying `@doc vcov(::FitResult)` picked up StatsAPI's generic text, since
FitResult is a StatisticalModel); examples for the 18 exported names without one; the fragments'
undefined names defined; and, checked the same way, the public names' examples (the missing
`using EQUIP:` lines, an undefined `m`). Checked by running every exported and public docstring's
code blocks in a fresh module: what fails is the user's data and files, the equations and the
signature listings.

**src/io reviewed; `@_piece` renamed `@_inlineifsmall`.** The owner asked whether `@_piece` was a
good name ("is @_piece a good name?"), then approved the review's changes and the rename: "yes". The
macro marks a piece of crlb's kernel, inlined for up to `_CRLB_INLINE_MAXP` (8) free parameters and
called out of line above; `@_piece` said what it marks, not what it does. src/io's four files to the
standard, with the owner's three checks (comment length, blank lines between steps, no needless
nested maps or anonymous functions): `_writemaps`'s list of maps in `_maplist`; the nested ternaries
as `if` blocks (a sidecar's value in `_found`, 3×N against N×3 in `diffusionencoding`, the fit's
settings in `_provenance`, a fixed value in `_roledict`) or methods (`_jsonstart`, a free
parameter's start); the mixed conditions named (`beside`'s single NIfTI file, `readmap`'s MATLAB
shape, the direction frame); `cars` and `car` renamed `sidecars` and `record`; the roadmap pointer
out of maps.jl's comments, the history out of encoding.jl's. One behaviour change: a sidecar value
that is neither a number nor a list (`"EchoTime": "abc"`) was counted by its characters ("has 3
values for 8 images") and now says what it is ("is \"abc\": give a number, or one per image (8)").
Checked: 39 results recorded before and after (`readdata`'s arrays and `DataInfo`,
`diffusionencoding`, `readmap`, the maps `writemaps` writes, as bytes and sidecars, NIfTI and
MATLAB, `writetable`, 21 error messages), the same in value and type but for that message. Measured
earlier and now out of the comment: compiling `_writemaps` for each `FitResult` type cost 0.55 s a
command, the reason it is `@nospecialize`.

## 2026-12-13

**crlb's review, four fixes: the maximum-likelihood fit's pseudo-truth by Newton's steps; `:wmean`
with something fixed wrong not predicted; a protocol with a parameter on its bound scored `Inf`; the
docs on Rician noise and second-order bias.** The owner asked four questions of crlb ("assess these
issues before making changes. Preserve the performance and readability of the main CRLB kernel"),
then: "yes, make all four". (1) For `likelihood = :rician, method = :ml` with something fixed wrong,
the kernel's noise-free fit (the magnitudes fitted to the true ones, weighted by the Rician
information) is the likelihood's pseudo-truth only to first order in the misfit. Measured on T2
decay with an offset of 0.1 fitted as 0 (32 echoes; montecarlo 40,000 copies,
bench/crlb_review/ml_pseudotruth.jl): at SNR 10, T2 +53.3% from that fit against +43.0% at the
pseudo-truth, where the expected score is zero; with the second-order bias, +57.6% against +45.6%,
montecarlo +45.8 ± 0.13%; at SNR 20, +62.8% against +55.75%, montecarlo +55.8 ± 0.07%; at SNR 50,
64.8% against 63.85%, montecarlo 63.87 ± 0.03%. So the second-order expansion (Rilstone et al.'s,
about a point where the expected score is zero) was taken about the wrong point. `_mlpseudotruth`
(crlb.jl) now takes Newton's steps from that fit to the zero of the expected score (the moments by
quadrature, `_ricianmoments`), and the sandwich H⁻¹KH⁻¹ there: crlb now gives the numbers above, its
SD 13.9% against montecarlo's 13.95% at SNR 20 (25.5% against 26.9% at SNR 10). Only for :ml with a
residual: an exact fit (nothing wrong) is the truth already, and keeps the kernel's microseconds; a
misspecified one now takes about 20 ms for 32 images (three or four passes of the moments). `:mean`
was already right (its expected cost is least at the kernel's fit: within 0.3 Monte Carlo standard
errors). (2) `:wmean` takes its weights from its own previous fit, which with a residual is not the
truth, so the weights move its answer (T2 +54.0% after its two passes at SNR 20, montecarlo +54.8 ±
0.07%, against the weighted fit's +48.0%) and, moving with the noise, its SD (13.9% against 15.7%
with the weights held; montecarlo 14.06%). Predicting that means differentiating the passes;
refusing the call, as proposed, would stop montecarlo, which computes crlb alongside and is the
reference here, and end a sweep at its first misspecified setting. So crlb returns NaN for it (with
the truth shown and a line saying why) and montecarlo runs; the owner, told why: "keep NaN for
:wmean". (3) In a protocol design, a free parameter on its bound in a noise-free fit is held there
with SD 0, which the noisy fits are not: in Table 2's design with Sf bounded at −1.05 (truth −1.0),
84 of the 100 best of 20,000 random protocols put WM_I's Sf there, scoring on median 0.44 of the
same protocols with the bound at −1.5 (bench/crlb_review/design_onbound.jl; the search's optimum was
not among them, and is unchanged). Such a protocol now scores `Inf`, and a scenario whose truth is
on its fit's bound is refused (every protocol would be `Inf`). (4) crlb's docstring and the guide:
`noise`, `averaging` and `likelihood = :rician` described (crlb "takes no `averaging`" was wrong
since it took them); Box's bias as the special case of the general expansion (exact fit), Cox and
Snell's as that of Rilstone et al.'s (nothing wrong), and the two the same for least squares with
Gaussian noise and σ known; the derived quantities' second-order bias (said to be missing, though
`secondorder` adds it); a parameter on a bound. Tests: the expected score zero at crlb's fit,
montecarlo against it (rician.jl), :wmean's NaN, the pinned protocol's `Inf` and the refusal
(design.jl). Every other result the same bit for bit (82 crlb results recorded before and after, and
155 of the design) but the design's seeded searches cut short on purpose (40–50 generations), which
the `Inf` holes now trap (0.53–0.80 on 9 of 10 seeds, where they stopped at 0.29 before); searches
of the default length find Table 2's optimum, 0.24326, from all 10 seeds before and after, in the
same time (1.9 s with 2 starts, 8 s with 8). The tests pass: rician 83, design 77, crlb 238,
montecarlo_sweeps 125, scenarios_leakage 161, simulation 170, the unit group 2051.

**src/design's review: each objective's methods beside its type; `ProtocolDesign`'s constructor
in named steps.** The owner: "yes, make the src/design changes including all four". The three
files to the standard, with the owner's three checks: headers and long comments cut to their
reasons (the measurements they held are in design.md and the bench/design scripts: the bound
repair at random, local mating, the rearrangement step, Optim's Nelder–Mead against EQUIP's own,
one evaluation's time; the old names `optimize_protocol` and `ObjectiveDesign` and the dates
out); one-line section headings; blank lines between steps; four nested ternaries became `if`
blocks (`_repair`, `_roundsteps`' step, `_polish`'s objective, the result's confidence text);
named conditions (an acquisition field's bounds, `_tuning`'s `need`, the crossover,
`_rearrange`'s stop, the start given); `findfirst(isequal(k), …)`, `sum(_negpart, g)`, the
offsets by `cumsum`. (A) `_drawnot` for the three distinct draws of `_three_neighbors` and
`_three_others`: the same random numbers in the same order. (B) What the search asks of an
objective (`_rank`, `copy`, `_start`, `_points`, `_sortedprotocol`, `_defaultround`) listed in
search.jl's header, each objective's methods beside its type; `_x` folded into `_start`. (C)
`ProtocolDesign`'s constructor in three named steps: `_checkeddesign`, `_protocolspace`,
`_scenariogroups`. (D) `_perpoint`, one test for a field with one value per point, for
`_static`, `_sortedprotocol` and the `acquisition` check, which now also refuses a vector of
Bools (no built-in model has one; tested). Two docstring examples run as written (`using
Random`; `wm` and `lesion` said to be the tissues' parameters). Checked against the code before:
155 recorded results identical (the objective with every option at four protocols; the groups,
starts, points and sorted protocols; seeded searches, nine of `ProtocolDesign`s and eight of
objectives of one's own, every field of the result and its display; 48 error messages); the
design tests (74) and the unit group (2051) pass; one evaluation of the SIR objective 7.8 µs
against 9.6–10.2 µs before, a seeded search 0.32–0.34 s both (one thread, two rounds
alternating).

**src/errors' review: one Cholesky inverse, one helper for the derived quantities' errors.** The
owner: "yes, make the src/errors changes including both". The nine files to the standard, with
the owner's three checks: headers and long comments cut to their reasons, one-line section
headings, a comment above each function, blank lines between steps; nested ternaries became `if`
blocks (crlb's `b2` and `nb`, the kernel's H/G line, the displays' noise texts, `Sweep`'s kind, a
freed role in `_scenario`, `_check_set`); named steps where lambdas nested (leakage's tables and
joint roles, the uncertain inputs' draws, `_allnumbers`, `iscenter`, `_settingcells`,
`_notaparameter`). (A) `sandwich` and `biasgradient` use the fit's `_cholinverse`;
derivatives.jl's `_chol_inv`, the same algorithm, is gone. (B) `_quantityerrors` (crlb.jl): the
derived quantities' bias (with the noise's own), RMSE and relative errors, written once for
`_derivedcrlb` and `propagate`. One stale error message corrected: `vary` given a value that is
not a vector suggested the pairs form (`:kmf => 5:2.5:20`), refused since 2026-11-13; it now
suggests `(kmf = 5:2.5:20,)`. Checked against the code before: 109 recorded results (crlb in
every form, sweeps, scenarios, leakage, correlated uncertain inputs, propagate, compare, seeded
montecarlo, their displays, 36 error messages) identical but that message, a file path inside
one MethodError and an uninitialised buffer of the cache; `crlb!` timed old against new, within
the container's noise (T2Decay 1–2 µs a call, QMTSIR 7–26 µs, DTI 8–10 µs, either way). The
measurements taken out of the comments: a solver tolerance of 1e-13 took up to 2.6× the
iterations; the kernel 1–16 µs a call, `_crlb_varied!` 1.1–1.4 µs a setting; the unbiased
kernel's row copy 25–35% faster; the inlined pieces' compile time, 17 s at 10 parameters, 76 s
at 13, unfinished after 23 minutes at 22 (DKI), hence `_CRLB_INLINE_MAXP = 8`; a boxed variable
in the result, 12.1 µs and 18 kB against 4.6 µs and 4.2 kB; the check against a negative
variance found 2026-12-01 (biexponential T2 at three distinct echo times: pivot² 1.1e-11,
variances −1.8e12); sweeps' typed tables (60% slower otherwise) and `_settingrows`' barrier (the
truth resolved per row had been 61% of a crlb sweep); the Scenario constructor's barrier, 2.5×
faster; T1MFA's second-order bias, −0.0708 s predicted against montecarlo's −0.0713 ± 0.0012 (the
noise's part +0.0236 with the residual's term, +0.026 without); an uncertain input's slope taken
at the fit's value, not the truth's (T1MFA, a B1 map 5% high with a 3% SD, SNR 1000, 20,000
copies: SD 0.0572 s predicted at B1 = 1.05, 0.0576 measured, 0.0657 predicted at the truth's B1
= 1); leakage's curvature terms 21–26% of the answer away from the truth. Then (the owner: "yes,
use _print_table for the four"): crlb's, montecarlo's, propagate's, leakage's and the scenario
set's displays print their tables with sweep.jl's `_print_table`, which gained `at` and `note`
for the line before crlb's and montecarlo's derived quantities (five displays, not the four
proposed: crlb's had that break too); `compare`'s keeps its own (no `rstrip`, a blank line
first). The 109 recorded results and displays identical but the cache's uninitialised buffer.

**src/sim's review: `ricianbound` checks its averages; one draw of the noise.** The owner: "yes,
make the src/sim changes including both". The four files to the standard, with the owner's three
checks (comments cut to their reasons, blank lines between steps, no needless nested maps or
anonymous functions): `_fromderived` selects named tuples by name (`props[fromtissue]`, not
`NamedTuple{...}(map(n -> props[n], ...))`); five nested ternaries became `if` blocks; the noise
errors' messages unchanged word for word. (A) `_simulate!` draws each noisy observation with one
`_noisy(rng, s, σ, noise)`, in place of the same Gaussian or Rician draw written three times; the
draws in the same order, so the data are the same bit for bit, and the time the same within
noise (1 thread, 20,000 voxels, two runs: −2% to +3%, about 250–780 ns a voxel). (B)
`ricianbound` checks `averages` with `_check_averages` and `_averages`, as `simulate` and
`noisecovariance` do; it had its own conversion, which gave SDs of Inf for `[1, 2, 0, 1]` without
an error, and InexactError, DomainError or a weights error for 0.5, −1 or 0. Valid averages give
the same results bit for bit; a tuple of averages, which it took, is now refused, as `simulate`
refuses it.

**src/fit's review: one check of the roles, and the measurements moved out of the comments.**
The owner: "make the layout and comment changes, code changes 1–6, and A and B". The ten files
to CONTRIBUTING's standard (no dates, timings or history in comments; lines of at most 100
characters; named conditions, no nested ternaries; one-line section headings), results bit for
bit (every model's starts and fits in both precisions, the statistics, Rician fits, :loglinear
starts and warnings). `_spec` split into named steps (`_check_starts`, `_loglinear_long`); the
covariance's pieces written once for the Gaussian and Rician fits (`_held`, `_nanheld`,
`_cholinverse`, `_smatrix`); the data-length check shared by both `fit!` methods. (A) One
`_check_roles` (fit/setup.jl) for fits and scenarios: something free, ties to parameters, bounds
in order; a fit's bounds error now names the parameter, as a scenario's did ("`T1`: the lower
bound 3.0 exceeds the upper bound 2.0"), and NaN bounds are refused too (`!(lower <= upper)`).
(B) Two errors no longer say "on the roadmap" (more than one BestOf; the log-likelihood and
AIC/BIC of a Rician fit): "not yet" stays, the roadmap is in status.md. The measurements taken
out of the comments, recorded here: dataset chunks (4 threads, 200,000 voxels with a clustered
slow quarter: one chunk per thread 546 ms, 8 per thread 258 ms, 64 per thread 218 ms; 2,000
voxels at one voxel per chunk 2.4× slower than chunked); Float32's flush to zero (fit! per
voxel, Float64, Float32, Float32 flushing: 5-point SIR lesion with kmf free 8.27, 11.79, 7.40 µs;
16-point lesion 18.3, 22.8, 17.3 µs; switching the mode costs about 15 ns, but done around every
`fit!` it made a Float32 loop 9% slower, so it is set once per chunk); the `:loglinear`
warning's `_logmove` as a function, not a closure (a closure boxed the reassigned `s0`: 25 kB
and 11 µs for DTI's check, against 8 kB and 4.5 µs). Left for later, across folders: the
keywords that only refuse (`_noise_refused`) and the `starts`/`fits` errors in
errors/montecarlo.jl.

## 2026-12-12

**Versioning: three packages in one repository, each with its own version.** The owner asked to
look at KomaMRI.jl ("i like how this is organized into multiple packages. let's think about that
and how the code is versioned etc"). KomaMRI keeps five packages in one repository (KomaMRIBase,
the sequences and phantoms; KomaMRICore, the simulation; KomaMRIFiles; KomaMRIPlots; KomaMRI,
an umbrella that re-exports them and holds the UI), each with its own version and `[compat]` on
the others, tested one by one, registered from its folder and tagged `KomaMRIPlots-v0.14.1`.
EQUIP already has that shape where it pays: MRImages (files, useful without EQUIP) and EQUIPCLI
(the command line, its own dependencies) beside EQUIP. Adopted: KomaMRI's versioning rules,
written in CONTRIBUTING.md ("Versions and releases"). Not adopted now: splitting EQUIP's core
(design.md's reason holds: crlb, Monte Carlo and the design all need the model, its Jacobian and
the fitter, and several versions kept in step cost more than they give while the API changes;
the signs to split are another project wanting only the models, or the load time, which A5
measures), an umbrella package (useful only after a split), and Julia 1.12's `[workspace]` and
apps (EQUIP supports 1.11; the `[sources]` paths do the workspace's job until then). The owner:
"yes, write the versioning rules and record it - no change right now othwerise. will revisot
koma thing later after full audit".

**The time forms call their rate forms: a body may call another model.** The owner changed
their mind on two entries below ("Relaxometry with `@mrimodel`, each form its own equation",
2026-12-07, and "The time forms keep their division", 2026-12-11): "i think i have changed my
mind about the time constant forms of the relaxation models. I think we can write a one liner
with @mrimodel that calls the rate form ... that way we only have to maintain a single form and
we get a modest speed boost". A plain function per equation, both forms calling it, was the
simpler route; the owner chose to teach the macro instead ("go with B"): in an `@mrimodel` body,
a call to another model made with `@mrimodel` is that model's signal of the observation, its
acquisition and options before the `;` in its order, each of its parameters after it by name,
`T2Decay(TE; S0, T2) = R2Decay(TE; S0, R2 = 1 / T2)`. The equation is in the rate form; the
time form says in one line how it relates. The macro resolves the called model when the caller
is defined (so it comes first), checks the call (the acquisition and options in number, each
parameter once by name, a model made with `@mrimodel`, not the model itself), and writes
`_modelsignal(R2Decay, TE, S0, 1 / T2)`, which the compiler inlines: 1/T2 computed once before
the loop (plain arithmetic; seen in the compiled code, Float64, Float32 and dual numbers), no
allocation. `newmodel` writes each called model as a function of the file's own, so the file
stands alone. The seven time forms (T2Decay, T2DecayOffset, T2BiexpDecay, T1IR, T1IRTD, T1SR,
T1MFA) and R2DecayOffset call their rate forms. Results: the rate forms bit for bit; the time
forms by rounding, as `main` computed them before 2026-12-07 (Float64 fits at most 7.7e-8
relative, 3e-7 of the estimates' SD, the same iterations; Float32 at most 0.04 SD, in
T2BiexpDecay; every voxel's convergence as before); each time form's signal equals its rate
form's at R = 1/T exactly (a test). Speed against the time forms' division, one process,
interleaved, 1 thread, 4000 voxels: fits of T2Decay 10% faster in Float64 and 5% in Float32,
T1SR 5%, T1IRTD 9%. A called model's `@hoist` lines run at each call, once per observation.

**src/models' last pass: anonymous functions, headings, examples.** The owner: "i still think
there are some nested maps/ananyous functions in places. i think it's ok in places like
interface (but sparinlty)". Eight made plainer, each the same values bit for bit: a nested
`map(x -> partials(x, k), M)` a broadcast (`partials.(M, k)`, Bingham's eigenvalue on dual
numbers); dispersion.jl's tables' maps broadcasts; an error built by a closure a named local
(`notparameter`); `NamedTuple{K}(map(n -> p[n], K))` simply `NamedTuple{K}(p)`; a nested
map in the display and DKI's repeated `all(x -> ...)` named locals (`direction`, `flat`);
`_t1grid`'s ternary inside `minimum` a `filter` (`minimum(float, filter(>(0), t); init = Inf)`);
`open(io -> write(io, text), file, "w")` simply `write(file, text)`. Kept: one-line
predicates (`all(isfinite, ...)`, `x -> x isa Real ? ... : x` in the fill), `get!` with a do
block, the macro's expression walks. And, by the same pass: every section heading in src/models
one line, `# --- Title ---...` (CONTRIBUTING, section 4: three styles before); each docstring
example begins with the `using EQUIP: ...` line for the public names it uses (28 did not, since
the export split; run, each now fails only on its placeholder data, `dwi`, `b1map`), and
`datastart`'s example extends `EQUIP.datastart`, not a function of its own; builtin.jl's
reasons for a model by hand brought up to date since `@hoist` (parameters that depend on an
option, work reused between observations that depends on the acquisition, or a pair);
comments with plans or history (pulsedmt.jl's roadmap, dti.jl's "were slower") in the present
tense; the mixed conditions left in pulsedmt.jl and sledpike.jl named.

**Exported and public: 78 names exported, 81 public.** CONTRIBUTING's rule ("What users see")
applied: `using EQUIP` brings the names for ordinary work (the 34 models and their protocols,
`Free`, `Fixed`, `parameters`, `signal`, `@mrimodel`, `@hoist`, `fit` and what is read off a
fit, `simulate`, `nominal`, `crlb`, `montecarlo`, `design`, the MT pulses, MTR and MTsat, the
readers and writers); the tools needed now and then are `public` (Julia 1.11), called as
`EQUIP.name` or brought in by name, `using EQUIP: stick, zeppelin`: a model written by hand and
the other hooks, diffusion's compartments and views, the lineshapes and saturation, `γH` (now
documented), repeated fits and the solver, the fit's StatsAPI statistics but `stderror`, crlb's
pieces, the Rician functions, the result types. Why `public` rather than simply not exported
(the owner asked): it promises the name is supported (a change to it is a breaking change),
where every other name may change; and Julia's help warns for a name that is neither ("may be
internal; they may change or be removed"), which would be the wrong message for `stick`. The
owner moved four names back to export, used in ordinary work in the README and the examples:
`scenarios`, `uniformdirections`, `derived` (`derived(res)`: DTI's and DKI's maps) and `nobs`
(the examples' noise). The FitStatus values (`EQUIP.MaxIterations`) stay internal: public, each
would need its own docstring repeating FitStatus's table. The tests, examples, guide, command line,
extension and bench bring the public names they use in by name (one line each; the tests' in
test/setup.jl), found by parsing every file.

**One rule for the tables' ranges.** The five tables (the super-Lorentzian's G, the Watson
stick's kₗ and the Rician R, quintic; Graham's rate and Sled & Pike's Sf, Chebyshev) already fell
back to the function computed exactly outside their ranges, each with its own check. The rule
is now stated once, in src/numerics/tables.jl's header: check the plain value before reading,
send anything else (outside, NaN, Inf) to the exact function or an expansion, never extrapolate,
never raise an error. The quintic reader takes its cell from x without checking the index, so
its three users share `_intable(tab, x)` (the table's first point up to, not at, its last; false
for NaN; the last point stored in the table when it is made). The Rician R table was the one
that took NaN into the table (a meaningless cell index, NaN out only because t was NaN too); it
now sends NaN to its expansion, its 40 and expansion written once. Every value bit for bit (5236:
the three users at their edges, outside, NaN, Inf, on dual and nested dual numbers); fits that
read each table as fast as before (QMTYarnykh, QMTCW, WatsonNODDI, a Rician `:ml` fit: −3% to
+1%, one process; crlb with Rician noise the same in separate processes). Left as they are: the
two Chebyshev tables (already the rule; Sf's per-image check has its reason), the formula switches
(`_i01e`, `_besselratio`, `ricianmean`, `_meanexp`, `_watsoncos2`, Watson's series against its
quadrature, Bingham's q² < 1e-12: each picks the accurate formula for its range), and Watson's
and Bingham's κ ≤ 64 (documented, kept by NODDI's ODI bound; an error could trip at the bound by
rounding). The owner: "yes, make the three changes".

## 2026-12-11

**The Bessel functions keep their own Chebyshev code, in src/numerics/bessel.jl.** EQUIP had two
Chebyshev implementations: tables.jl's (nodes from FastGaussQuadrature, coefficients in any
number of variables, `_clenshaw` one series at a time; Graham's rate, Sled & Pike's Sf) and
rician.jl's for e^(−x)·I₀ and e^(−x)·I₁ (`_chebcoeffs`, `_clenshaw2`: the two series of one point
in one loop). Moving the Bessel functions onto tables.jl's code was measured in one process, the
versions taking turns, 1 thread: a call 47–51% slower (28 → 43 ns; a dual number 35 → 52 ns),
Rician fits of T2Decay 13% (`:mean`) and 18% (`:ml`) slower, BinghamNODDI fits 31–35% (its stick
and moments call them at 16 nodes); WatsonNODDI's unchanged (its series, at these b-values).
tables.jl's coefficients with rician.jl's loop cost nothing measurable but saved only 8 lines,
changed every value in the last bits (Rician fits by up to 2e-8, R(s) 2e-12) and were slightly
less accurate (5.5e-14 against `besselix`, rician.jl's 3.3e-14). So both stay, the reason in
tables.jl's header; the Bessel functions, used by the Rician code and by Bingham's and Watson's
quadratures, moved from rician.jl to src/numerics/bessel.jl unchanged (the values bit for bit;
`_besselratio`, the Rician moments' alone, stays). The owner: "yes, keep both and move them to
bessel.jl".

**The time forms keep their division.** T2Decay, T1SR and the other time forms compute
`exp(-TE / T2)`, a division at each observation; `main` converted once (R2 = 1/T2) and
multiplied. bench/speed.jl against `main` showed their fits 9–16% slower; measured again, the
current form against a copy with `@hoist R2 = 1 / T2` in one process, interleaved, 15 rounds
twice, on 2000 voxels at SNR 50 (32 echoes; 6 delays): Float64 fits 7–9% faster with `@hoist`
(T2Decay, about 0.25 µs a voxel) and 6–7% (T1SR), Float32 fits within the noise (−1% to +4%;
−4% to −6%), one signal 12–32% and 12–13%. The copies give `main`'s fits bit for bit in both
precisions; the current forms differ from them by rounding (Float64 3e-16 and 1e-13 relative,
Float32 at most 9e-5 and 2.4e-4, median 0; every voxel converged in each). For a whole brain
(128 × 128 × 60, 40% in the mask: 393,216 voxels) the gain is about 0.1 s on one core for
T2Decay in Float64, 0.03 s for T1SR, nothing in Float32: less than a run's own variation here.
The owner: "leave them as is", the bodies read as the paper's equations; on the roadmap, open
to future optimization (status.md, "Recorded, not ranked"). Reversed 2026-12-12 (above): the time
forms call their rate forms.

**NODDI: two models, WatsonNODDI and BinghamNODDI, each with `extraneurite`.** NODDI was four
models written by hand (NODDI, NODDIConvolved, BinghamNODDI, BinghamNODDIConvolved), each pair
differing only in the extra-neurite space: the zeppelin of the tensor averaged over the
distribution (Zhang 2012), or the zeppelin's signal averaged over it. That choice is now an
option that takes a function, as QMTCW's `lineshape`: `extraneurite = tensoraverage` (the
default, the paper's) or `zeppelin`. The distribution stays in the model's name, because Bingham
adds two parameters (betafraction, psi): one model would need its parameters to depend on an
option (as QMTSIR's on its pulse), written by hand, its full parameters listed only once a model
is made, and the command line would have to make the model before reading its flags. As two,
each is an `@mrimodel` of about ten lines, the distribution in an `@hoist` line, read against its
own paper. The owner: "i think noddi is too compliated - 4 models"; "should we call it
WatsonNODDI and BinghamNODDI then?" (NODDI alone is no longer a model; WatsonNODDI's docstring
opens with NODDI's name). `tensoraverage(b, D∥, D⊥, view)` (dispersion.jl) gives the averaged
tensor's signal for both views; over Bingham it projects g on the tensor's eigenvectors (three
dot products an image), not the 3×3 tensor rebuilt for every image, which the compiler did not
move out of the loop (fits +8% to +42%). Results: WatsonNODDI with either option and BinghamNODDI
with `zeppelin` bit for bit with the old models (signals in Float64 and Float32, Jacobians, crlb,
derived values, fits of 200 voxels in both precisions); BinghamNODDI's default to rounding (its
signals within 5e-16, relative, Jacobians 3e-13, crlb 1e-14; Float64 fits within 5e-8, the same
iterations; Float32 fits within 6e-4, betafraction and psi, median 1e-6). Speed, old against new in one process, 1 thread, two runs, on the committed code: as fast,
within the container's noise (fits: WatsonNODDI −11% to +8%, BinghamNODDI −5% to −1%, with
`zeppelin` −13% to +2%; one signal −9% to +3%). The command line takes the function by name (`--extraneurite zeppelin`, `_FUNCTIONS` in
cli/src/models.jl), and the results' record holds the name. dispersion.jl brought to the
standard at the same time: ordered by distribution (Watson, then Bingham, each followed by how
its stick is computed), the header an outline of the methods, dates, history and timings out of
the comments.

**`_meanexp`: its series below |a| = 0.005, not 0.05.** The spherical means' integral
∫₀¹ exp(−a·ξ²) dξ (the stick's and the zeppelin's `powder` view, the SMT models') switched from
erf (erfi) to its six-term Taylor series at |a| = 0.05, where the series' first term left out is
2e-12: short of Float64's rounding, the value off by up to 1.4e-12 and its derivative by 5.3e-10
(against a 256-bit reference over |a| ≤ 0.1). At 0.005 the term left out is 2e-18: the value
within 1.9e-15 and the derivative within 4.8e-13 (the closed form's derivative, a difference of
two terms of size 1/a, is the larger error there); Float32 within one unit of its rounding.
Results move only where 0.005 ≤ b·D < 0.05 (b from about 3 to 50 s/mm²), by at most 1.4e-12;
at b = 0 and on the usual shells, bit for bit. The owner: "go ahead with the 0.005 threshold".
The tests now ask for Float64's rounding at both sides of the switch, and at 0.04 (which the old
threshold fails).

**`@hoist` in `@mrimodel`; StickZeppelin, StickZeppelinBall and BallStick made with it.** An
`@mrimodel` body is the signal of one observation, and the compiler does not move a function's
call (`sin`, `cos`, `exp`) out of the loop over the observations, only arithmetic: a fiber's
direction from its angles, written in the body, was computed for every image, and the
multi-compartment models' fits took about twice as long (+110%, StickZeppelin), so the three were
written by hand. `@hoist name = expression`, or a `@hoist begin ... end` block, at the start of
the body marks values computed once for all observations: from the parameters, the options and
earlier `@hoist` names, not the acquisition, checked when the model is defined (an error names
the acquisition field used, a line that is not an assignment, a name already the model's, a
`@hoist` after the first per-observation line, one outside `@mrimodel`). The macro writes them
into a `_hoisted` method that `signal!` calls before the loop, their values passed to the body;
`newmodel` writes them at the top of `signal!`. Explicit rather than found by the macro, so the
reader sees which lines run once (the owner: "i would just want to maybe have it be more
explicit so user knows. maybe add an @hoist macro?"); one block, not a mark per line. The three
models, moved onto it: signals, Jacobians, crlb, derived values and fits of 300 voxels in Float64
and Float32 the same as by hand, bit for bit; fits of 2000 voxels old against new in one process,
one thread, two runs, −10% to +6%, within noise; the struct, the constructor and the hooks as
before. The owner: "All right, move forward with the hoist." Not for the T1 models (the entry
below): there the shared value uses the acquisition (TR, TD).

**T1MFA, R1MFA, T1IRTD and R1IRTD keep exp(−TR/T1) (exp(−TD/T1)) inside the per-image body.**
With one TR (TD), the usual protocol, the exponential is the same for every image, but the
constructor stores one number as a vector of equal values (`_fillacq`, so that a protocol design
can vary it), and the compiler cannot know they are equal; nor does it move a function call
(`exp`, `sin`/`cos`, a lineshape) out of a loop, only arithmetic (the compiled code checked).
Recomputed only where TR (TD) changes, as QMTYarnykh does, fits were 16–24% faster on one thread,
identical: 0.2–0.9 s per million voxels. The owner: "i think the t1 functions are fine as is -
we made the decision to fill vectors. and it does not save enough to warrant the added
complexity." On the roadmap to revisit (the owner: "put on roadmap for t1 in future - we will
revisit"; status.md, "Recorded, not ranked").

**QMTMAMT: the lineshape once per image, not once per pulse segment.** Asked where the models
leave work to the compiler to move out of a loop (the owner, 2026-12-11), QMTMAMT turned out to
evaluate the macromolecular pool's lineshape g(Δ) for every segment of the MT pulse, inside
`saturationrate`, though only ω1 changes from segment to segment; the compiler does not move a
function call out of a loop (`exp`, `sin`/`cos`, the lineshape stay where they are written). The
segments now share g through `_saturationrate(ω1, g)` (rf.jl), which keeps the guard against
0·∞ in one place. Results bit for bit (signals, Jacobians, and second derivatives in T2m and B0,
of every model that uses the rate). Old against new in one process, one thread, 11 images, three
runs: a signal in plain numbers 12–17% faster (71 to 1000 segments), the ODE path
(`rf = :continuous`, which evaluated g at every solver stage) 34–40% and its Jacobian 21–24%; a
fit's Jacobian 3–4% faster on the last run, within the ±5% noise of the first two (in dual
numbers the segments' exponentials dominate). So `simulate` and `mamtsegments` gain, fits
hardly. The owner: "Yes, do both" (with blank lines between the steps of mamt.jl,
blochmcconnell.jl and sledpike.jl).

**`cond(c)`: J₀'s columns scaled to unit length, not by the true values.** Asked whether EQUIP
could check a scheme's condition number (the owner, 2026-12-11: "i know we have scenarios where
we want to check the condition number"), `cond(crlb(...))` turned out to exist, its columns
scaled by the parameters' true values (1 where a value is 0). For the tensor models that number
measured the scaling, not the scheme: DTI with 30 directions at b = 1000, MD 0.8e-3, FA 0.7, gave
6527 for a fiber along z (off-diagonal elements 0), 14490 at 1° from z (near 0), 13.7 oblique and
8.8 near (1, 1, 1); an element's value depends on the axes, not the tissue, and angles near 0
(NODDI's φ) would do the same. A fix for 0 alone could not mend values near it. Columns scaled
to unit length take out units and values: 5.9 to 6.2 for the same four, and, by van der Sluis's
theorem, within √P of the best any scaling of the columns gives; it is Marquardt's scaling, the
solver's. Its meaning narrows to what the docstring promised, how hard the parameters are to
tell apart; how little one parameter moves the signal on its own shows in its SD instead.
QMTSIR's 4-point protocol: 23.5 → 5.5 (WM I), 23.7 → 7.0, 29.8 → 9.7, 45.7 → 14.2 (WM II, GM,
lesion), in the same order; 5 parameters from 4 points still `Inf`. The owner: "Yes, switch to
unit-length columns". The numbers in bench/qmtsir_equalr1/conditioning.jl's record (design.md,
item 6) used the old scaling. A B-matrix function for Skare's condition number (directions
alone) was considered and not added: crlb's SDs judge a DTI scheme better, `uniformdirections`
gives √2.5 ≈ 1.58 at every N (the uniform sphere's value), and the need has come up once.

**`directionset` renamed `uniformdirections`.** Asked whether `directionset` was a good name (the
owner, 2026-12-11): it said what it returns, a set of directions, which any `g` is, and not what
sets it apart (MRtrix's `dirgen`, FSL's `gps` and DIPY's `disperse_charges` name the method).
Proposed `gradientdirections`, which names the use; the owner chose the property: "I like
uniformdirections(30)". "Uniform" can be read as random sampling, so the docstring says "spread
evenly over the sphere, not at random", and the same `N` gives the same set. Renamed in the code,
tests, examples, bench scripts and current docs, without a deprecated alias (no earlier rename
had one); the dated records (decisions.md, history.md, design.md) keep the name they were
written with.

## 2026-12-10

**Gradient directions for several shells: each shell's own `directionset`, nothing new.** Asked
whether `directionset` should spread several shells' directions so that none overlap (the owner,
2026-12-10), sets made jointly (Caruyer et al., Magn Reson Med 2013;69:1534: each shell even and
their union even, by repulsion weighted more within a shell than across) were measured against
the same set on every shell; and, for unequal counts, as a protocol designer may choose them,
against each shell's own `directionset(N_s)` and nested sets (the smaller shell's inside the
larger's). crlb at SNR 30 over 300 fiber directions (DTI, DKI, NODDI, StickZeppelin) barely
moved: means within 1%, the worst cases highest interleaved (DKI's RK +25% and AK +19% at 15 + 15
directions, b = 1000 and 2000; AK +6% at 30 + 30). The spherical mean's sampling error, which
crlb does not see, moved a lot: SMT's `vax` off by 0.017 (RMS over the fibers, noise-free) with
the same 15 on both shells, 0.088 interleaved; with unequal counts (15/30, 30/60, 15/30/45) each
shell's own set gave 0.010, 0.002 and 0.006, nested or interleaved 0.012–0.053. An error that
every shell shares cancels in SMT's fit; interleaving makes the shells' errors opposite
(correlation −0.93 at 30 + 30), and nesting leaves the larger shell less even than its own set.
Directions that overlap on different shells cost nothing: they measure at different b. So each
shell takes `directionset(N_s)`, the same set where the counts are equal (its docstring says
so), and a designer choosing counts per shell builds each candidate that way, with no new API.
crlb does not see the sampling error, which at 15 directions per shell exceeds SMT's noise (`vax`'s
SD about 0.01 at SNR 30): an SMT design needs a minimum count per shell, or the archived
`orientationcovariance` (branch `nerve-smt`, design.md roadmap item 18) in its objective.

**DKI's truth from MK, AK and RK: AK and RK directly, and refused for an isotropic D.**
`fromderived` made W∥, W⊥ and W∥⊥ by solving the 3×3 map from them to MK, AK and RK in D's
eigenframe. For the axially symmetric pair, AK = W∥·MD²/AD² and RK = W⊥·MD²/RD², each one number
from one index, and W∥⊥ follows from MK, linear in W; the owner proposed it so that the mathematics
shows (2026-12-10). The two agree to rounding wherever D has a principal direction (FA from 1e-9 to
0.999, AD 2.9e-3 with RD 3e-6, eight directions, seven sets of indices: V within 8e-14 of its
largest element). For an isotropic D they did not: its AK and RK are along whichever axes the
eigensolver returns (the coordinate axes, for MD·I), not `direction`, and the solve built the truth
around that choice; along (1, 1, 1)/√3 the map was singular (its smallest singular value 1e-16),
giving a wrong truth without an error, and near it a W with elements around 1e5 that gave the
indices back but would overflow a signal. The owner: "I would rather have a physically meaningful
restriction than preserve behavior that depends on the eigensolver's arbitrary choice of direction."
So MK, AK and RK are refused where AD = RD to `_EIGTOL` (FA below about 6e-7), the test `derived`
makes to give AK and RK no derivatives; MKT or V's elements are taken there. DIPY has no such
construction (its simulations build W from Gaussian compartments, `multi_tensor_dki`). The `DKI_CSF`
preset, MK = AK = RK = 0 for an isotropic D, is now MKT = 0: the same truth, W = 0.

**DTI back by hand, a pair with DKI; DKI stays by hand.** Asked whether DKI could be written with
`@mrimodel` (the owner, 2026-12-10: "maybe we can write as @mrimodel?"), three forms were measured
against the hand-written DKI (64 images at b = 0, 1000, 2000; 10,000 voxels; best of 8, the forms in
turn): all identical, bit for bit (signals, fits in Float64 and Float32 with their iterations,
crlb), but the macro's 13–20% slower in Float64 fits (gᵀDg written out with the kurtosis by its
weights +16% on one thread, +20% on all; both terms written out +13%, +17%), its signal with
22-partial derivatives 45% slower: the same arithmetic, compiled less well with 22 parameters in
each image's function (DTI, with 7, showed no cost). DKI's gᵀDg written out by hand was free in
Float64 but 5–12% slower in Float32. So DKI stays as it was, both terms by their weights; and then,
the owner: "just seems odd to write these out and not use them in DTI": DTI goes back to the
hand-written form of roadmap item 30, the same `signal!` as DKI's without the kurtosis term, gᵀDg as
`inner(_tensorweights(g), _tensorvector(p))`, which the log-linear start's B-matrix shares. It
reverses the entry of 2026-12-09 below; the header, assumptions, citations and readability changes
made then stay. Checked: DTI's results identical to the code before 2026-12-09, bit for bit, and as
fast; DKI's (signals, fits, crlb, derived, `nominal` and its errors, Tabesh's and Carlson's
functions) identical to a record made before its readability changes.

## 2026-12-09

**DTI with `@mrimodel`, gᵀDg written out** (reversed the next day: 2026-12-10, above). DTI is one
equation per image, so it is written with the macro, which binds `g` to SVector{3}s and writes the
`checkencoding` constructor the hand-written struct had. Its body writes gᵀDg as the header and
Basser 1994 do, gx²·Dxx + … + 2gy·gz·Dyz, not as weights against the six elements (roadmap item 30's
form, chosen to match DKI's kurtosis terms); the owner, asked, judged that match not needed
(2026-12-09). DKI keeps its weights (its kurtosis term has 15), and `_tensorweights` and
`_tensorvector` stay in dti.jl for DKI and the log-linear start's B-matrix. Measured against the
hand-written DTI in one process: signals, fits (Float64 and Float32, iterations too), `derived`,
crlb and Rician fits identical, bit for bit; the speed the same within run-to-run noise (two runs,
−3% to +3%); `newmodel` writes it out, and the written model fits the same. CONTRIBUTING.md section
6 now says where each form of gᵀDg applies (`g' * D * g` for a matrix, as NODDI's; the six terms for
DTI's parameters, 2.8 times faster). The same pass made the header's assumptions explicit, completed
the citations (checked on PubMed) and named `_axialtensor`'s and `_upperhemisphere`'s mixed
conditions, with their results (values, error messages, derivatives, DKI's, NODDI's and
StickZeppelin's fits) identical to a record made before.

**One way to fill: an inner constructor with `_fillacq`, hand-written models too.** QMTSIR,
QMTSIREqualR1 and QMTCW let one number stand for every observation by a one-line method on one field
(`QMTCW(offset, B1cw::Real, lineshape)`), the convention before `@mrimodel` filled (2026-12-08) with
an inner constructor over every acquisition field. Now they do as the macro does (the owner,
2026-12-09: "why dont we use this internal constructor method for our own handwritten fills"; asked
whether the macro should write separate methods instead: no, one method per field is ambiguous when
two fields are numbers, and an inner constructor runs however the model is made). `_fillacq` moved
from macro.jl to interface.jl, beside `_with_precision`. Every field fills, so one TI with several
TDs, or one offset at several amplitudes, is a model now. Not the directional models (asked whether
every hand-written model should): their b and g come one per image from the .bval and .bvec, and one
b for every image cannot tell S0 from the diffusivities; the pulsed-MT models already fill every
field in their own constructor. The models built every way before (vectors, one number, integers,
ranges, Float32, a pulse, by position) are the same. The guide teaches the constructor `newmodel`
writes; the rule is in CONTRIBUTING.md.

**Two diffusivity bounds: `_DFREE` for intrinsic diffusivities, `_DMAX` for apparent ones.** Asked
whether Kaden's bound should be the global maximum (the owner, 2026-12-09: "Change bound to be
consistent with Kaden ...maybe make that the global max?", then "Yes to all" to the split). A
compartment's intrinsic diffusivity in tissue (the SMT models' and the stick–zeppelin models' D_ax,
NODDI's D∥ when estimated) cannot exceed free water's, so it is bounded by `_DFREE` = 3.05e-3 mm²/s
(Mills 1973, at 37 °C, as Kaden 2016 bound their D_ax). An apparent diffusivity (ADC, IVIM's D,
DTI's and DKI's diagonal elements, BallStick's d, an estimated Diso) can exceed it (perfusion, CSF
pulsation, motion, b-values slightly off, noise), so it keeps `_DMAX` = 4e-3, the guard against
runaway fits (2026-11-09: tissue fits unchanged by it, Rician DTI fits in CSF converging with it); a
3.05e-3 cap there would put much of CSF on the bound. Fits change only where they touch the bound:
in tissue, 7 of 2000 SMT fits (all on it) and no stick–zeppelin or NODDI fit (NODDI's D∥ is fixed by
default); with D_ax near the bound, the fits on it and those whose steps crossed it, at the same
residual but for 2 of 380 in SMTFreeWater, a poorly determined fit. Both bounds are explained in
builtin.jl.

**The SMT models with `@mrimodel`; their D_ax bound is Kaden's.** SMT, SMTFreeWater and SMTT2 are
diffusion models without directions, one equation per shell, so they are written with the macro, as
the rule says (CONTRIBUTING.md, section 1), the compartments' signals named alike in each body (the
owner, 2026-12-09: "Use Sax, Sex, and Siso across all three"). SMT's and SMTFreeWater's fits are the
same, bit for bit, at the same speed. SMTT2 now reads `exp(-TE / T2ax)`, as its equation does, where
it worked out 1/T2ax once per voxel: its signals agree within 5e-16 and its fits at the solver's
tolerance (of 2000 voxels at SNR 50, in Float64 37 differ by more than 1e-8, those far along a flat
valley, with residuals within 2e-6; in Float32 half differ by more than 1e-4, with residuals within
2e-3 either way), 2–4% slower. SMTT2 keeps the T2 form (asked R2 or T2: the rate is faster by those
few percent and was bit for bit with the old code; the T2 form reads as the equation and as the
relaxometry models). The D_ax bound is Kaden's, `_DFREE` (the entry above). SMTFreeWater's
free-water fraction is `viso`, no longer `fiso`, as NODDI's and the stick–zeppelin's (the owner:
"Maybe viso?"); `vax` stays the axons' fraction of the tissue, fitted directly, the nesting keeping
the three fractions' sum at 1 within box bounds, and the voxel's share, (1 − viso)·vax, is in the
docstring.

**The MT folder keeps its name, `magnetizationtransfer/`.** Asked whether it is too long (the owner,
2026-12-09: "ok - it stays"): it matches its siblings, `relaxometry/` and `diffusion/`, each the
field's full name; it is typed in few places (builtin.jl's includes, the docs' paths); and it
replaced `qmt/` on purpose (2026-11-29), since MTR and MTsat are not quantitative MT. The one short
alternative, `mt/`, was not taken.

**`iso` for the multi-compartment models only.** The compartment functions (`iso`, `stick`,
`zeppelin`) are kept for the multi-compartment models (NODDI, SMT, ball–stick, stick–zeppelin).
IVIM's signal is now written as its paper and its header write it, `f * exp(-b * Dstar) + (1 - f) *
exp(-b * D)`, as ADCDecay's and ADCKurtosis's already were, though each term is an `iso` (the owner,
2026-12-09: "maybe we reserve iso for multicompartment models even though it makes sense for single
compartment and IVIM"). The equation reads directly, and `iso`, Panagiotaki's ball, is not taken to
claim an isotropic compartment: ADCDecay along one direction is not one, and IVIM's D* is a
pseudo-diffusion. `iso(b, D)` is `exp(-b * D)` inlined, so the fits are the same, bit for bit. The
examples follow (compartments.jl's header shows a ball and stick; the guide's and
examples/compartments.jl's IVIM is written in exponentials, and named `MyIVIM`, no longer the
built-in's name); the rule is in CONTRIBUTING.md, section 2.

## 2026-12-08

**The diffusion models without directions with `@mrimodel`.** ADCDecay, ADCKurtosis and IVIM, one
equation per observation each, are written with `@mrimodel`, as the relaxometry models are (the
owner, 2026-12-08: "start with those three diffusion models with 1 eq per obs", diffusion before the
numerics). IVIM's `bsplit` is an option; its segmented start (`datastart`) and `relabel` are methods
after the definition, as before. Measured against the hand-written code: signals, fits (Float64 and
Float32, iterations too), the log-linear start, the Rician likelihood, crlb, IVIM's start and
`relabel`, all identical, bit for bit; the fits as fast, within run-to-run noise (two runs, at most
±3% on the second). Written out with `newmodel`, each loads in a bare module and fits the same (IVIM
given its starts: its `datastart` is a hook, not written).

**`@mrimodel` fills an acquisition field given as one number.** A macro model's constructor repeats
an acquisition field given as one number (one TR for all the flip angles, one TD for all the TIs)
once per observation, in place of the one-line fill method each model wrote. A model given one TR
fits either way, but only a vector can be designed: `ProtocolDesign` varies vector fields (`shared =
(:TR,)` keeps such a field one value), and VFA's precision per unit time, for one, depends on TR as
much as on the flip angles (the owner: "should the macro just auto fill"). It also takes away a line
that every model with two or more acquisition fields had to remember. Tried first on t1_mfa.jl (the
owner: "try it for one set of the relaxation files and see if it affects performance"): fits in both
precisions, crlb, the stored fields and two designs identical, bit for bit; the fits, the
constructor and the design objective as fast, within run-to-run noise. Kept for every macro model
(the owner, 2026-12-08: "keep for all"); a diffusion model's `b = 1000` fills to its directions, and
a model with one acquisition field is unchanged. `newmodel` writes the same constructor out, in
plain code. In macro.jl (`_fillacq`) and template.jl.

**Relaxometry with `@mrimodel`, each form its own equation.** The relaxometry models (t1_ir.jl,
t1_sr.jl, t1_mfa.jl, t2_decay.jl, t2_biexp_decay.jl) are written with `@mrimodel`: the signal of
one observation in its own quantity, `S0 * exp(-TE / T2)` and `S0 * exp(-R2 * TE)`. Until now
the equation was written once, in the rate form, and the time form converted (R1 = 1/T1) and
called it. The owner was torn between the built-ins' one style and the macro, which suits forms
that are the same model written twice. A trial on t1_sr.jl decided it (the owner, 2026-12-07:
"I really like these"). The rate forms' fits are the same, bit for bit. The time forms' fits
agree within the solver's tolerance: at most 9e-8 relative in Float64, and in Float32 0.004 CRLB
sd, the change one rounding of the data makes. They are 7–15% slower (a division at each
observation). The bounds stay as defaults in builtin.jl, each docstring saying how to widen them
(the owner: "it's fine to cap as a default. just make it clear it can be adjusted"). Two things
the hand-written models had are kept. First, an option whose default is `true` or `false`
(`magnitude`) is a `Bool` field: the macro now declares it so, and the command line reads such a
field as true or false (the owner: "Do we not have the same thing for the IR case? If not, we
should"). Second, one TR or TD filled into a vector: at first by a one-line method after the
macro, the same day by the macro itself (the entry above). Models whose signal shares work across observations
(QMTSIR, the other MT models) stay hand-written (CONTRIBUTING.md, section 1; builtin.jl's
header). The time forms' own equations reversed 2026-12-12: they call their rate forms.

## 2026-12-07

**Pulsed MT: two sequences, the files by approximation.** Pulsed MT comes in two sequences:
interleaved, an MT pulse before every excitation of a spoiled gradient echo, the steady state
over TRs (Yarnykh's, Ramani's and Sled & Pike's experiments, and what EQUIP's four pulsed models
compute: "SPGR" until now); and a train, N MT pulses, then the readout, then recovery (an MT
preparation; Portnoy & Stanisz's own experiment). EQUIP needs models for both (the owner). What
carries over between them is the approximation of one MT pulse (Yarnykh's rectangle, Ramani's
mean power, Sled & Pike's Sf and rectangle over the FWHM, MAMT's pulse played); the sequence does
not. So the files go by approximation: spgr.jl split into pulsedmt.jl (what the interleaved
models share: the acquisition from its keywords, the pulses' checks, B1e from a shape, a pulse's
net flip angle, the rule TR ≥ tm + ts), yarnykh.jl, ramani.jl and sledpike.jl, beside mamt.jl;
a train model will go in its approximation's file. The interleaved models keep their names; a
train model takes a `Train` suffix (`QMTMAMTTrain`, `QMTSledPikeTrain`, `QMTYarnykhTrain`),
built once the lab's train protocols are known (status.md, "Open: magnetization transfer", item
6). Until then a train is QMTRamani's, its TR the pulses' period (the owner: "we can us ramani
for now for train"): Ramani's approximation is the mean power either way, and its docstring says
how. The helpers named for what they build, as the owner asked ("It's hard to tell from
names"): `_pulsedspgr` is `_interleavedacquisition`; `_playedpulses` returns the pulses alone
(the MT pulse's shape, the excitation's Graham table), no longer calling the acquisition's
constructor itself; the TR rule written once, `_interleavedviolation`, each model's
`_acquisitionviolation` one line in its own file (a method can name only types already defined,
so a `Union` of the four cannot live in pulsedmt.jl). Otherwise the code moved unchanged; results
bit for bit.

## 2026-12-06

**`@kwdef` for a model's keyword constructor wherever the keywords are its fields.** The owner:
"I'd prefer to use @kwdef wherever the keyword arguments correspond directly to the stored
fields and no additional construction logic is needed. Custom keyword constructors make sense
for the pulsed MT models given the alternative acquisition inputs, validation, and
precomputation"; the goal, consistency with EQUIP's convention (builtin.jl's pattern: `@kwdef`
and a method that repeats one number for every image). QMTCW was the one model left with a
constructor of its own and no reason for it: written with Ramani's model (2026-11-27) in the
pulsed models' style, it once converted its acquisition to Float64, which the decision of
2026-12-05 removed; what remained repeated `nobs`'s length check and refused a negative B1cw,
whose signal is |B1cw|'s (saturation goes as ω1²). Now `@kwdef`: the same fields and signals
(vectors, one number, integers, ranges, a Float32 model); a length mismatch reported by `nobs`
at the first signal or fit, a negative B1cw no longer refused. The rule: CONTRIBUTING.md, "And
EQUIP".

**Code that reads as its mathematics, throughout EQUIP.** After rf.jl's section 4 (the
super-Lorentzian's G, Graham's rate) was rewritten with named intermediate quantities, explicit
loops and each step's comment before its code, the owner: "This is the level of readability I'd
like throughout EQUIP … More lines of code are fine if they make the underlying mathematics
easier to understand. Avoid optimizing for conciseness alone", with performance the same. The
rule, and how results and speed are checked, is CONTRIBUTING.md's "Code that reads as its
mathematics"; the plan, file by file within the review, is in docs/status.md.

**The free pool turns clockwise; the 7 T composite pulse is a stock pulse.** EQUIP rotated the
free pool counterclockwise about Ω = (ω1·cos φ, ω1·sin φ, 2πΔ), in `inversionefficiency` and in
the Bloch–McConnell equations; the Bloch equation dM/dt = γ·M × B turns protons clockwise, with
Δ the pool's resonance above the RF's frequency (a B0 map's sign). The two senses agree on
resonance and for every pulse of real amplitude (Mz and |Mxy| the same at ±Δ), so no result of
EQUIP's changed (176 MT results within 1e-13, before and after); for a pulse of complex
amplitude off resonance, the old Sf(Δ) is the new Sf(−Δ). The 7 T composite inversion pulse
(Dortch et al., NeuroImage 2013;64:640-649) is such a pulse. The owner chose the clockwise sense
("switch now"), to include the pulse ("its published") and, the group not having computed its Sf
off resonance with care, to "implement what is correct based on the physics":
`composite7tpulse(duration = 5.5e-3)`, its 64 flip angles and phases as calcSm_compPulse.m lists
them, played in that order, phase φ meaning B1 along (cos φ, sin φ) in the frame turning with
the spins. The group's matrix (RotationMf.m, Shen & Saunders') is the same clockwise rotation,
and applied in time order it gives EQUIP's Sf. The group's design script multiplied `R = R*Re`,
which plays the last segment first: its Sf(Δ) is EQUIP's Sf(−Δ), the old counterclockwise
result, and EQUIP's with the segments reversed (within 3e-15 over its grid, B1 0.3–1 and
±300 Hz; both tested, test/unit/models.jl). So if the scanner plays the list in order, with
EQUIP's signs of RF phase and B0, EQUIP's Sf holds and the paper's design maps were mirrored in
B0; if any one of the three is the other way (the order, the phase's sign, the B0 map's sign),
the maps held and EQUIP's Sf is mirrored (two the other way cancel). The owner: "ours was
mirrored then … scanner plays them in order"; so EQUIP's Sf stands and the paper's design maps
were mirrored in B0. The size: 5.5 ms, B1 = 0.5, Sf −0.853 at +200 Hz and −0.869 at −200 Hz (up
to 0.14 apart over B1 0.3–1 and ±300 Hz); none on resonance, and none in Sm, a product of each
segment's exp(−R_RF·τ), with R_RF even in Δ. The scanner's signs of RF phase and B0 are left
unchecked; the owner: "shouldnt matter for Sm. And that is what we care about". Sf reaches a fit
only where it is computed rather than fitted: QMTSIR fits Sf. Scanner pulses that are
proprietary stay out of EQUIP: a function from a waveform's samples to an `RFPulse` when one is
needed, the shapes kept by their users (docs/status.md).

## 2026-12-05

**Precision: the fit's, and its intermediates'.** The rule was "a fit computes in the precision
asked for"; the pulsed MT models broke it, an RF pulse's Float64 waveform (and Graham's table,
the super-Lorentzian's, the quadrature nodes) promoting what a Float32 fit computes from it to
Float64. Converting all of it would gain nothing measured: one segment exponential, most of
QMTMAMT's time, 123 ns in Float32 and 137 in Float64, 611 and 581 with five dual partials. The
owner: "I don't think strict Float32 computation is particularly important for EQUIP right now.
The primary benefit may come later if we pursue GPU fitting", keeping functions generic, with
"type stability, allocation-free evaluations, and compatibility with automatic differentiation"
first. So the requested precision is the solver's, the parameters' and the outputs'; stored data
is Float64 and the intermediates follow it (CONTRIBUTING.md, "Precision"). `RFPulse` keeps its
Float64 fields: one concrete type, which the models holding a pulse name without a type
parameter of their own; a parametric pulse would gain nothing while its tables stay Float64. A
one-voxel `derived(res)` returned Sm in Float64 beside Float32 parameters; it now comes back in
the fit's precision, as the dataset's maps did. Strict Float32 waits for a measured benefit or
GPU fitting.

**Lines of about 100 characters: a target, not a rule.** Nothing checks the limit (no test, no
formatter: projects that keep a hard limit have JuliaFormatter enforce it), so a hard rule meant
checking every line by hand, and src/ already had 344 lines over it (median 106), mostly in files
not yet reviewed. The owner: "should the 100 char thing not be a hard and fast rule?" A line may
go over when breaking it would read worse (CONTRIBUTING.md, "Layout and types"): QMTSIR's
one-TD constructor stays on one line at 101; QMTSIREqualR1's, at 115, is split.

**lineshapes.jl and rfpulses.jl are one file, rf.jl.** Both answered one question, what RF does
to each pool, and each mixed its physics with its numerical machinery (the super-Lorentzian's
quadrature and table; the power spectrum and Graham's rate table). The owner: "i wonder if
rfpulses and lineshapes should be a single file with sections". rf.jl has four: lineshapes; RF
pulses; saturation and inversion (`γH`, `saturationrate`, Sm, Sf); numerics. The pulses come
before saturation because Julia needs a type defined before a function names it
(`saturationefficiency(p::RFPulse, ...)`). The code moved unchanged: the new file's 41
top-level expressions, docstrings included, are the old files' (a parse-and-compare check).

**γH: the proton's γ, a constant like π, made by IrrationalConstants.** The models' `signal!`
methods made γ in the acquisition's precision, `oftype(B1cw[j], γ)`, so that a Float32 fit stays
in Float32. The owner: "want this to focus on physics". γ is now an irrational constant, as π
is: it takes the precision of the number it multiplies (Float32 stays Float32, integers give
Float64), and `signal!` reads `ω1 = γH * B1 * B1cw[j]`. Made by IrrationalConstants'
`@irrational`, which gives it its own type in EQUIP; Base's `@irrational`, tried first, is not
for packages (its documentation: its types, `Irrational{:sym}`, belong to Base and clash between
packages using one name; the owner found the warning). IrrationalConstants was already loaded,
by SpecialFunctions; it is now in Project.toml, `"0.2"` (0.2.0 tested). Both macros ask for γ
correctly rounded, one bit above the old `2π * 42.577478518`: the signals change by at most
2.3e-16, relative. The name is the owner's, "recognizable from the MRI literature", for
`_GAMMA_H`; CONTRIBUTING.md's rule that internal names start with `_` now has the exception,
physical constants keeping their names from the literature (the owner: "yes add the
exception"). γ alone would be Base's Euler constant. The pulsed SPGR models and QMTMAMT still
convert γ with `oftype`: plain `γH` when they are reviewed.

**A model keeps its acquisition as given; only a fit, crlb or design converts it.** QMTCW's
keyword constructor converted `offset` and `B1cw` to Float64, because its struct held both as
one type and `signal!`'s `oftype(B1cw[j], γ)` fails on integers. Most models (T1IR, QMTSIR) have
a type parameter per field and convert nothing, as CONTRIBUTING.md's rule on type promotion
asks; `_with_precision` converts every model to the fit's precision. The owner asked why QMTCW
alone converted ("does type inference not take care of it?"), then "yes use the alternative ...
we really need float here?". So QMTCW now has a type parameter per field and converts nothing
(with γH, above, nothing in its `signal!` converts either). Its signals are unchanged to the
last digit, Float32 and integer acquisitions included. The pulsed SPGR models and QMTMAMT,
which converted in `_pulsedspgr`'s `per`, had the same change at their review (2026-12-06;
status.md).

**QMTSIREqualR1 stays among the models.** The audit had proposed moving it to the `experiments`
branch, since QMTSIR with its default assumptions (R1m = R1f, both pools saturated by the
readout) fits the same model. The owner: "QMTSIREqualR1 stays in models. I like it and it's
faster": its signal is one line, three exponentials per observation (sir.jl).

**The MT models' derived quantities in one file, derived.jl.** mpf.jl renamed derived.jl, and
SIR's two `derived` methods (MPF and Sm, with the inversion pulse) moved there from sir.jl, so
that what every qMT model reports reads in one place (the owner: "call this derived instead of
mpf and move all the derived here so it's easier to understand"). Julia calls the most specific
method alone, so SIR's methods report MPF beside Sm; MPF's formula stays a helper, now beside
the three methods that use it (the owner: "the helper is fine bc repeated 3 times. it was just
confusing bc diff files"), and returns the number, `_mpf(p)`, so each method writes what it
reports, `(MPF = _mpf(p), Sm = ...)`, without 2026-12-03's `merge(_mpfderived(p), ...)`. The
name mpf.jl (2026-12-03, design.md item 6) no longer fits a file that holds Sm too. The
diffusion models' `derived` stay in their files, each made from its own model's internals
(DTI's FA from its tensor). Checked: every MT model's derived quantities identical before and
after (both precisions, a gradient through dual numbers, no allocation), and the unit tests.

**Unknown names given to `nominal` refused once, for every model.** The names a call gives that
are not parameters go to the model's `fromderived`; DTI (with DKI) and the MT models each
checked them against their own list, and a misspelled name beside MPF (`PRS`) would otherwise
be dropped without a word. Now `_fromderived` (src/sim/tissues.jl), which calls every model's
`fromderived`, refuses a name that is neither a parameter nor in `fromderived(M)`, the list each
model already gives; the MT method keeps only MPF's range check and the formula, DTI's lost its
name check. The owner, of the MT loop: "why are we looping across keys here- we only have
mpf", then "do it now". A test added: `nominal(m; MPF = 0.12, PRS = 0.1)` names `PRS`.

**design.md frozen; new decisions here.** design.md (10,767 lines: the decisions since 2026-10
and the roadmap, items 1–32) is kept as it is, an archive searched through its index; nothing
more is added to it. New decisions go on this page. The roadmap's items keep their numbers and
are not extended during the feature freeze (below); what comes next is in status.md. Why: a
decision log that students can read (the owner: "yes").

**The standards in CONTRIBUTING.md.** The rules for everyone who works on the code, agreed with
the owner section by section: the physics readable against the paper; helpers for shared
physics and for plumbing, not for one model's own equations; checks once, where the user passes
an input in, none in `signal!`, the solver or the crlb kernel; short conditions, no nested
ternaries (the owner: "ok with this if compact but nested becomes hard to read"); the math
written as the paper writes it; exports for ordinary work, `public` for occasional tools; the
test pitfalls met so far. CONTRIBUTING.md holds the rules; this entry only records that they
were decided. Approved by the owner on 2026-12-05 ("I approve CONTRIBUTING.md"); CLAUDE.md
points to it for style and tests.

## 2026-12-04

**The code cleaned up first, then validation.** The owner: "I really want to clean up code
first. Then work on validation. Once code is set." Why: "I really want to understand and defend
my code ... students will take over at some point." The plan, in steps: status.md, "The audit".

**Feature freeze.** No new models or options until the flagship models are validated; trimming
is welcome. The owner: "If anything maybe trim. Need testing before adding any more to see
issues and gaps."

**The flagship models, validated first.** Magnetization transfer first, `QMTSIR` first of all;
then pulsed qMT with `T1MFA`; diffusion, `SMT` and `DTI` (the lab has much data of both); `T1IR`,
`T1MFA` and `T2Decay` against the lab's NIST T1/T2 phantom. The stages: validation.md.

**SIR's comparison with other software: route (b).** EQUIP writes simulated datasets (.mat) and
a MATLAB script; the owner runs the lab's MATLAB fit and qMRLab's `qmt_sirfse` on them and
uploads the estimates; the comparison is made here, into validation.md. Why: MATLAB runs on the
owner's computer, not in the cloud sessions. Its design (datasets, matched settings, pass
criteria) is agreed in outline and waits for the cleanup.

**`mamtsegments` kept, and checked against the continuous solver.** The owner: "needed to
figure out how to break up pulses accurately. This is protocol dependent." It is to check the
segments against `rf = :continuous` (which then needs `using OrdinaryDiffEqTsit5`). Measured on
the lab's protocol, one signal: segments 1.8 ms (25-µs raster) and 8.9 ms (5 µs), continuous 35
and 80 ms; the full-sample segments within 1.8e-7 and 1.4e-7 of M0f of the continuous solution;
the check's 701 reference signals about 15–60 s on 4 threads, once per protocol.

**`rf = :continuous` stays an optional extension** (`using OrdinaryDiffEqTsit5`), not a
dependency of EQUIP, "for now" (the owner).

**`tuning` kept**, "for now" (the owner): the eight internal settings of `design`'s search
(jDE and Nelder–Mead), their defaults from bench/design.
