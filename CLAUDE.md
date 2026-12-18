# EQUIP.jl: notes for Claude

EQUIP (Estimation of QUantitative Imaging Parameters) is a Julia package for voxel-wise MRI
fitting, an alternative to qMRLab: millions of small fits (fewer than 10 parameters, fewer than
100 observations each) with a custom Levenberg–Marquardt solver, ForwardDiff duals and
StaticArrays, and the errors of those fits predicted before scanning, for protocol design. The
owner is an MRI physicist learning Julia.

## Read first

- **CONTRIBUTING.md**: the standards for everyone who works on the code, sessions included
  (setup, tests, the physics readable against the paper, helper functions, error checks,
  comments, layout, numerical code, the test pitfalls met so far, where to record what).
  Approved by the owner, 2026-12-05. Follow it; a new rule or pitfall goes there, not here.
- **docs/status.md**: where the work stands: the branches (which one to start on), the work in
  progress and its next steps, what waits on the owner. Read it before anything else.
- **docs/architecture.md**: the code as it is: the layers and where each part lives, the model
  interface, the built-in models and their branches, the rules the code keeps, its numerical
  accuracy, its speed.
- **docs/decisions.md**: the decisions since the audit (2026-12-04), newest first, a paragraph
  each, with their reasons.
- **docs/design.md**: the archive before then (frozen 2026-12-05): the decision log and the
  roadmap (items 1–32). Too long to read whole: its index at the top gives each section's and
  item's status, what was tried and not adopted (read it before proposing one of those again),
  and the decisions that constrain new work.
- docs/guide.md: the user's guide (README.md is the front page); docs/history.md: what was
  merged when, and what each priority tier built; the `experiments` branch's README: the
  archived prototypes.

Where to record what: a decision, with its reasons and the measurement behind it, in
decisions.md (a paragraph; nothing more is added to design.md); the state of the work, next
steps and open questions in status.md; a change to the code's structure in architecture.md; what
users see in guide.md (and README.md only if the front page changes); a finished merge in
history.md. Say a thing in one place and point to it from the others.

## Commands

- Tests, in groups (test/runtests.jl; about 3810 tests in unit + integration at the last full
  run, 2026-12-04):
  - while developing, directly, without Pkg.test's setup: `julia -t auto --project=test
    test/runtests.jl unit` (about 5 minutes in a cloud container, 2026-11-28: the models file
    about 3 of them), or a file by name (`... runtests.jl crlb`), or `integration`,
    `validation`, `all`. The test environment builds EQUIP without its precompile workload
    (`[preferences.EQUIP]` in test/Project.toml), so a code change costs seconds, not a minute;
    nothing to set up. CI turns the workload back on (CI.yml writes a test/LocalPreferences.toml,
    which takes precedence), to test EQUIP as users install it
  - the full check (unit + integration, as CI runs on every push):
    `julia -t auto --project=. -e 'using Pkg; Pkg.test()'` (plus up to 8 minutes of setup after
    a change); a group: `Pkg.test(test_args = ["unit"])`
  - the command line's: `julia --project=cli -e 'using Pkg; Pkg.test()'`; MRImages':
    `julia --project=MRImages -e 'using Pkg; Pkg.test()'`
  - the validation group (expensive statistical checks, run apart; CI runs it nightly):
    `julia -t auto --project=test test/runtests.jl validation` (about 5 minutes), or a file:
    `agreement` (Monte Carlo against crlb, z in Monte Carlo standard errors), `rician_fits`,
    `secondorder`
- First setup: `julia --project=. -e 'using Pkg; Pkg.instantiate()'` (Manifest.toml is not
  committed), and for the direct test command `julia --project=test -e 'using Pkg;
  Pkg.instantiate()'`
- The first `using EQUIP` after a code change takes about two and a half minutes (the precompile
  workload, src/precompile.jl; about 150 s on 4 cores, 2026-12-18). While developing outside the
  tests, switch it off with a `LocalPreferences.toml` (not committed) containing `[EQUIP]` and
  `precompile_workload = false`; about 3 s per change then.
- Examples, one per part, each under a minute: examples/fit_maps.jl (files to maps), crlb.jl,
  montecarlo.jl, protocol_design.jl (Dortch 2018 Table 2), sir_4point_range.jl and
  sir_wm_4point.jl (4-point SIR, CSV output), one_free_parameter.jl, compartments.jl,
  directional_models.jl, dki.jl, mtr_design.jl, mtsat_design.jl: `julia -t auto --project=.
  examples/NAME.jl`
- Benchmarks (ask first: Working agreements, below): the main paths' speed,
  `julia -t auto --project=. bench/speed.jl` (about 1–2 minutes); against LsqFit, NonlinearSolve
  and FastLevenbergMarquardt, `julia -t auto --project=bench bench/solvers.jl` (its own
  environment: `julia --project=bench -e 'using Pkg; Pkg.instantiate()'` once); by area,
  bench/magnetizationtransfer/, bench/noddi/, ... (each file's header says how to run it and
  what it measured)

## Style and tests

CONTRIBUTING.md holds them (approved, 2026-12-05). The shared physics and tools it refers to, by
name (the Bloch–McConnell operators, the pulses, `saturationrate`, the tensor weights, the
hand-written numerical tools and the packages measured against them): docs/architecture.md.

## Working agreements

- Ask before starting a long run (benchmarks, large simulations).
- Keep it simple and tied to the goal (the owner, 2026-11-27: "i fear you are going into
  overengineering territory. remember goals and keep it simple"): the smallest change that serves
  the goal; no new framework or API until the same need has come up twice. Discuss the
  architecture of a larger piece before implementing it, and say why a technical choice is made
  (a numerical method, a data structure) before writing the code, not after.
- Prototypes go on their own branch (e.g. `varpro-proto`), not on `main`, until they are
  accepted. Merges only when the owner says (held since 2026-11-27).
- When refactoring, check that results are unchanged (starts and fits of every model, both
  precisions) and measure speed before and after (the standards: docs/architecture.md,
  "Numerical accuracy").
- No pull requests unless asked.
- CI is a safety net, not a gate (the owner, 2026-11-09: "do we have to wait for ci every time").
  Docs-only changes: commit and push; CI skips them (CI.yml's paths-ignore). Code changes: the
  file or group being changed while working, the full local suite (Pkg.test) once before merging
  into `main`, then merge and let CI run on `main` in the background, fixing at once if it fails.
  Wait for CI before merging only when a change touches what only CI checks: Julia 1.11 and
  version compatibility (Project.toml, [compat], newer language features), the precompile
  workload, the command line or MRImages, or CI.yml itself. Long local runs go in the background
  while the next item proceeds.
- When work ends or a session is about to be replaced, update docs/status.md (and the other
  documents, as "Read first" says where), so a new session can start from them alone.
