# Decisions

The decisions that shape EQUIP, newest first, one paragraph each: what was decided, why, and the
measurement behind it when there is one. Read it to learn why the code is as it is before
changing it. Earlier decisions, with their full measurements and what was tried and not
adopted, are in [design.md](design.md), an archive since 2026-12-05, searched through its index.

To add one: a dated heading, then what, why (the owner's words, where the owner decided), and
where it shows in the code or the docs. A paragraph, not a report: a long measurement goes in
the bench/ script that made it, and the entry points there.

## 2026-12-05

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
