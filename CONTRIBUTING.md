# Contributing to EQUIP

This page is for the students and collaborators who will work on EQUIP. It covers how to set up
and test, the standards the code keeps, and where to write things down. One idea runs through
all of it: **someone who knows the physics should be able to read a model's code next to its
paper, check each line, and defend it.** Code that is clever, defensive or fast at the cost of
that is not finished.

AI coding sessions follow the same standards; CLAUDE.md adds what only they need.

## Getting started

Julia 1.11 or later. From a clone of the repository:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'         # EQUIP itself
julia --project=test -e 'using Pkg; Pkg.instantiate()'      # the test environment, once
```

Where things are (docs/architecture.md has the map and the reasons):

| folder | what it holds |
|---|---|
| src/models/ | the model interface and the built-in models: relaxometry/, diffusion/, magnetizationtransfer/ |
| src/fit/ | the Levenberg–Marquardt solver, starts, fitting a voxel and a dataset |
| src/sim/, src/errors/, src/design/ | simulation; predicted errors (crlb, montecarlo); protocol design |
| src/numerics/ | EQUIP's own numerical tools, only where a package was measured and fell short |
| src/io/ | data files in, maps out (NIfTI, MATLAB) |
| test/ | unit/, integration/ (run on every change) and validation/ (slow statistical checks) |
| examples/, bench/ | one example per part; speed measurements |
| cli/, MRImages/, matlab/ | the `equip` command; the image-file package; the MATLAB wrapper |

## Running the tests

| when | command |
|---|---|
| while working on a file or area | `julia -t auto --project=test test/runtests.jl unit` (about 5 min), or a file by name (`... runtests.jl crlb`), or `integration` |
| before asking for a merge | `julia -t auto --project=. -e 'using Pkg; Pkg.test()'` (unit + integration, as CI runs them) |
| when touching what they check | the command line: `julia --project=cli -e 'using Pkg; Pkg.test()'`; MRImages: `julia --project=MRImages -e 'using Pkg; Pkg.test()'`; the statistical checks: `julia -t auto --project=test test/runtests.jl validation` |

The test environment builds EQUIP without its precompile step, so a change costs seconds to
rebuild. CI runs on every push, on Julia 1.11 and the latest release.

## The standards

### 1. The physics, readable against the paper

- **A model's equations live in its own `signal!`** (or its `@mrimodel` body; and `derived`), in
  the paper's notation, with the citation (author, journal, year, equation or table) in the
  file's header. A reader should not have to chase helper functions to see the physics.
- **The relaxometry models are written with `@mrimodel`** (src/models/macro.jl), and so are the
  diffusion models without directions (ADCDecay, ADCKurtosis, IVIM, the SMT models) and the
  multi-compartment ones (StickZeppelin, StickZeppelinBall, BallStick): the signal of one
  observation, the equation written once, in the rate form, the time form calling it
  (`R2Decay(TE; S0, R2 = 1 / T2)`). Work the same for every observation that is a function's
  call (a fiber's direction: `sin`, `cos`) goes in `@hoist` lines at the start of the body,
  computed once; the compiler does not move a call out of the loop by itself, only plain
  arithmetic. A model whose signal shares work across observations
  (QMTSIR's exchange rates, once per voxel) is written by hand, and so are DTI and DKI, as a pair:
  DKI's signal is DTI's plus the kurtosis term, both on the shared tensor weights (with the macro,
  DKI's 22 parameters made its fits 13–20% slower). builtin.jl's header gives both ways.
- **Physics shared by several models is written once**, named for what it is: the two-pool
  Bloch–McConnell operators (magnetizationtransfer/blochmcconnell.jl), the saturation rate
  W = π·ω1²·g (`saturationrate`), the tensor weights (DTI's and DKI's gᵀDg, the log-linear start's
  B-matrix). Each model's own sequence (the order of the operators, its approximations, its steady
  state) stays in its `signal!`. QMTYarnykh's reads as the sequence:

  ```julia
  Wf = saturationrate(ω1, lorentzian, T2f, Δ)                # the free pool's direct saturation
  Wm = saturationrate(ω1, lineshape, T2m, Δ)                 # the bound pool's
  Em = _saturation(A, SMatrix{2,2}(Wf, 0, 0, Wm), r, tm[j])  # the MT pulse
  C = _instantpulse(cos(α), one(α))                          # the excitation: the free pool only
  z = _steadystate(Es * Em * Er * C)                         # one TR, played right to left
  ```

- **Units:** times in s, rates in 1/s, b-values in s/mm², diffusivities in mm²/s, flip angles in
  degrees, MT offsets and B0 in Hz, RF amplitudes in µT; B1 relative (1 nominal). **Fractions as
  fractions**, 0 to 1, never percent (MTR, PSR, MPF, volume fractions); percent only in printed
  summaries.
- **Names:** the *parameters* are the quantities in the signal equation (T1, PSR, M0, B1), fitted
  or fixed; the *acquisition* is the protocol (TI, TE, flip angles), never "parameters". Values
  by name are named tuples, `(B1 = 0.05,)`.
- **Code that reads as its mathematics**, throughout EQUIP (the owner, 2026-12-06: "This is the
  level of readability I'd like throughout EQUIP"; the example is rf.jl's section 4, the
  super-Lorentzian's G and Graham's rate). A reader goes through a function once, in order, and
  follows the algorithm without deciphering Julia or going back to the header:
  - A complicated expression is broken into intermediate quantities named for what they are
    (`scut`, `wspan`, `scaledgaussian`, `dxdu`, `gridintegral`); a symbol stays where it is the
    equation's (ω1, T2, Δ, S₀).
  - Integration limits, transformed coordinates and integrands have names: what is integrated,
    over what, in which variable.
  - Conventional multiline functions, explicit loops and assignments, and broadcasting where it
    reads as the mathematics; not a dense comprehension, a splat or a chain of ternaries where a
    few lines would say more.
  - A comment comes immediately before the step it explains: a numerical transformation (a
    change of variable, a scaling, a cut-off, a subtraction) is explained where it is done. The
    header keeps the equations and an outline.
  - More lines are fine when they make the mathematics easier to follow; conciseness alone is
    not a goal. No new helper or abstraction only for readability (section 2).
  - Results and speed stay the same. Bit for bit where it can be: keep the order of
    floating-point operations (`w * a / b`, not `w * (a / b)`) where a table or a derivative
    would magnify the last bit; otherwise to rounding, with the size stated. Speed is measured
    with the old and the new code in one process, timed in turn (separate runs in a cloud
    container vary by about 25%).
  - Measurements (accuracies against references, timings) live in the bench files and the
    tests; a comment may give an approximation's accuracy in a few words.

### 2. Helper functions: physics and plumbing are different

- **Physics** (above): no helper for one model's own equations; a shared one only when several
  models compute the same physics and it makes them easier to read.
- **Plumbing** (setup, checks, bookkeeping) is the opposite: a function longer than a screen that
  does several jobs is split into named steps, so that the main function reads as an outline. For
  example, the fit's setup, today 105 lines, would read:

  ```julia
  function _spec(model, roles, T, weights = nothing)
      F, X = _rolenames(roles)                          # the free and the fixed, in model order
      lower, upper = _bounds(roles, F, T)
      starts, reciprocal = _starts(model, roles, F, lower, upper, T)
      ...
  end
  ```

- A helper earns its place by making the caller easier to read, not by saving two lines.
- The diffusion compartments (`iso`, `stick`, `zeppelin`: compartments.jl) are for the
  multi-compartment models. A model of one or two exponentials writes them, `exp(-b * ADC)`,
  `f * exp(-b * Dstar) + (1 - f) * exp(-b * D)` (ADCDecay, IVIM), though each term is an `iso`.

### 3. Error checks: few, where they matter

Check an input **once, where the user passes it in**, and only when, without the check,

- the answer would be **silently wrong** (a parameter tied to a tie, a `:loglinear` start where
  the signal is not positive, a per-image vector of the wrong length), or
- the error would come from **deep inside, without saying what to fix** (a file's geometry, a
  missing parameter value).

Do not check what Julia already reports at the call: an unknown keyword, a wrong type (a
`MethodError`), mismatched sizes (`DimensionMismatch`), a matrix that is not positive definite.
Do not accept an option only to refuse it, and do not check the same input again further down.
One exception: a required keyword whose form is not obvious (`ProtocolDesign`'s `scantime`, a
function of the protocol) may default to `nothing` and, when missing, say what to give, with an
example; Julia's own error names the keyword but not its form.

**Where the checks go:** in the functions a user calls (a model's constructor, `fit`, `init`,
`simulate`, `crlb`, `design`, `readdata`). The functions they call trust their inputs. In
particular, `signal!`, the solver and the crlb kernel check nothing: they run millions of times
for one map, and every input that reaches them was checked on the way in. Where a model's signal
is undefined (`QMTSIR` at kmf = 0), its docstring says so and the signal is NaN there.

```julia
# kept: without it, a tie to itself would loop
v === n && throw(ArgumentError("`$n` cannot be tied to itself"))

# not done: taking `noise` only to refuse it (ProtocolDesign once did); without the keyword,
# Julia already says "unsupported keyword argument `noise`"
noise === nothing || throw(_noise_refused("ProtocolDesign"))
```

A check is one line, `ok || throw(ArgumentError("what: why"))`, and its message names the input,
the value and what was expected. It does not explain the method: that is the docstring's job.

**Calculations on images** (MTR, MTsat and their corrections) do not throw for a bad voxel: they
return NaN, as `oftype(result, NaN)` so that every voxel keeps one type, and otherwise rely on
Julia's own promotion, broadcasting and errors. The equations are written once, in the method for
numbers; the method for arrays broadcasts it:

```julia
function mtr(S::Real, Sref::Real)
    M = 1 - S / Sref
    return Sref > 0 && isfinite(M) ? M : oftype(M, NaN)
end
```

### 4. Comments and docstrings

- **The file's header** says what the file computes, gives the equations in the paper's notation
  and the citations, and states the model's assumptions (src/models/magnetizationtransfer/mtr.jl
  is the example to follow).
- **A docstring** is for a user: what the function does, the arguments with their units, what
  it returns, and one short example that runs. It does not repeat the header.
- **"Runs" means given the user's own data**, named plainly (`data`, `mask`, `b1map`, a fit's
  `res = fit(...)`, a file such as `"dwi.bval"`): every other name is defined in the example,
  and a name standing for the user's data says what it is when the name alone does not
  (`# mtrmap: your MTR map`). The example shows the real workflow; it does not simulate data
  only so that it runs.
- **Every function has a short comment above it** (a line or two: what it does), or a docstring
  if users call it. Methods of one function share it, unless a method does something the others
  don't. A line whose purpose isn't obvious gets a short comment.
- **A comment inside the code says why**, not what, and says it once. Explain a Julia idiom
  (dispatch, a type parameter, a closure) where it is not obvious.
- **Not in the code:** dates, history ("named X until ..."), timings and speed ratios, pointers
  to benchmark scripts, what was tried and not adopted. A decision and its reasons go in
  docs/decisions.md; the rest is deleted, since git keeps the history.
- **The exception:** one line that warns against a known trap, where the next reader would
  otherwise "simplify" the code back into the bug.
- **A section heading** is one line, `# --- Title ---...` dashed to 99 characters (numbered,
  `# --- 2a. Title ---...`, where the header refers to the numbers); what the section is about
  follows as an ordinary comment. A docstring's example begins with the `using EQUIP: ...` line
  for the public names it uses, so it runs as written.

### 5. Layout and types

- Lines of about 100 characters at most; go over when breaking a line would read worse (a
  one-line method a few characters over, an export list, a table). A long signature or call:
  one keyword per line.
- **Blank lines mark a function's steps.** One blank line between steps (the inputs checked, the
  computation, the result), none right after the signature or before `end`; the lines of one
  step stay together (mtsat.jl's three closed forms). A function short enough to read at a
  glance has none. A step whose purpose isn't obvious starts with a one-line comment.
- **Conditions.** A short guard on one line is fine (`ok || throw(...)`,
  `x === nothing && return y`), up to about three conditions joined by the same operator. Beyond
  that, or when `&&` and `||` are mixed (`a && b || c` means `(a && b) || c`), name the condition
  or use an `if` block:

  ```julia
  same_model = simulate_with === nothing && noise === :gaussian
  same_model || !c.biased || throw(ArgumentError("..."))
  ```

  Two conditions in parentheses before a guard read as one and need no name:
  `(isfinite(f) && f > 0) || return nothing`.

  A check used in several places, or one whose meaning its parts do not show, becomes a small
  function named for what it checks (`_isstep(s)`, in place of
  `s isa Real && isfinite(s) && s > 0`); a check used once is better as a named variable, which
  keeps it where it is read. No nested
  `a ? b : c ? d : e`: an `if`/`elseif` block.

  A one-line check states its whole condition: not nested inside an `if` whose condition it
  adds to. Not `if slope === nothing; mask === nothing && throw(...)`, where the rule (neither
  given) is split across two lines, but `if slope === nothing && mask === nothing; throw(...)`
  on its own, before the work.
- Named inner functions rather than long anonymous ones: not a `map(...) do` block of several
  lines, but a local function, then broadcast (`quartic.(g)`). `map` stays for a one-expression
  function and over a NamedTuple (broadcasting over one is an error; `map` keeps the names).
- **What users see.** A name is exported (`export`, usable after `using EQUIP` without a prefix)
  only if users call it in ordinary work: the models, `fit`, `simulate`, `crlb`, `design`, the
  readers and writers. A name users may need now and then (a tool for writing a model, a
  lineshape) is declared `public`: documented and supported, called as `EQUIP.name`; code outside
  the package (tests, examples, the guide, the command line, bench) brings it in by name, `using
  EQUIP: stick, zeppelin`. A name that starts with `_` is internal, free to change, and neither.
  The exception: a physical constant keeps its name from the literature, so the equations read
  as in the papers (`γH`, the proton's gyromagnetic ratio, public).
- **Precision.** A fit's requested precision (Float32 or Float64) is its solver's, its
  parameters' and its outputs': the solver writes `T(...)` where a value enters it, and every map
  and derived quantity comes back in `T`. Intermediate calculations take the precision their
  inputs promote to: stored data (an RF pulse's waveform, a lookup table, quadrature nodes) is
  Float64, and a Float32 fit computes with it in Float64; nothing converts it down. Code stays
  generic, with no hardcoded types or conversions (`Float64(x)`) but at that boundary, so types
  follow the inputs and a dual number passes through. Whatever the precision: type stability, no
  allocations in a voxel's evaluation, and automatic differentiation through every model. Strict
  Float32 throughout waits for a measured benefit or GPU fitting (docs/decisions.md).
- **A required argument is positional**, not a keyword that must always be given:
  `b1correctedmtsat(MTsat, B1, C)`, not `b1correctedmtsat(MTsat, B1; C)`. Keywords are for
  options with defaults, and for several required values that read better by name
  (`mtsat(S_MT, S_PD, S_T1; FA, TR)`).
- **Match the surrounding code**: its names, its layout, how it does the same thing nearby.

### 6. Numerical code and packages

- **Established packages first.** EQUIP has its own numerical code only where a package was
  measured and ours is meaningfully faster or does what the package cannot (dual numbers, no
  allocation, accuracy); each such file says which package was measured and where
  (docs/architecture.md, "Hand-written numerical tools").
- Before adding a package: its license (EQUIP is MIT: no GPL) and its speed in a fit.
- Write the math as the paper writes it: gᵀDg as `g' * D * g` (`g'` is g transposed) where D is
  a matrix (NODDI's extra-neurite tensor); where D's elements are the parameters (DTI, DKI), as the
  weights against the six elements, `inner(_tensorweights(g), _tensorvector(p))`, which the
  log-linear start's B-matrix shares (`g' * D * g` would build D for every image, 2.8 times
  slower); not `inner(g, D * g)`. The one exception, for speed: dot products as `inner(a, b)`
  (EQUIP's, src/numerics/inner.jl), not `⋅` or `dot`, which are slower on dual numbers.
- **`signal!` takes dual numbers.** The fit gets its derivatives by automatic differentiation
  (ForwardDiff): it calls `signal!` with dual numbers, which carry the derivatives along with the
  values. So a model's code works for any number type: no `Float64(x)`, and no array made with a
  fixed element type (`zeros(n)`); make them from the input's (`zero(x)`, `similar(out)`). A
  model that breaks this fails the tests' noise-free fits.
- The fitted paths do not allocate (`fit!`, `signal!`, the crlb kernel): the tests check it.
- **A call-site `@noinline` applies to every call in its expression**, the arguments' field
  reads (`c.buf`) and `view`s included. Made calls, they copy an immutable struct to the heap at
  every call: read the arguments into locals first (voxel.jl's log start).
- **A removable singularity on dual numbers** (I₁(x)/x at x = 0): near the point, its Taylor
  series, not a constant at the point and the quotient elsewhere. A constant drops the
  derivative there (a Hessian goes wrong), and the quotient's derivative loses digits just above
  (src/numerics/bessel.jl and dispersion.jl's Bingham moments: the series below x = 1e-3).

### 7. Tests

- **A bug fixed gets a regression test** that fails without the fix, saying what it guards.
- **Check against something independent** of the code: an analytic form or a limit, a published
  value, central differences, an invariance, another package's result. A number the code itself
  produced is a regression value, not a check: say so where it is used.
- One configuration per behavior: one representative model and precision, unless others take a
  different code path. Read the area's tests first and extend a test set rather than start a
  parallel one.
- A new built-in model goes in test/setup.jl's `CASES` (true values for every parameter): that
  gives it the noise-free fits in both precisions and the allocation and inference checks.
- Allocation checks are measured inside a function (`fitallocs` in test/setup.jl, or a local
  `allocs(...) = @allocated ...`). No timing assertions: speed is measured in bench/.
- Error messages: one test per error path, matching the name or value the message is about, not
  its wording.
- Loops over many random voxels: one dataset fit and a few assertions on it, not an assertion per
  voxel. Expensive statistical checks (Monte Carlo at large n, convergence studies) go in
  test/validation/, listed in test/runtests.jl's `GROUPS.validation`.

**Pitfalls met so far.** Julia and the tests:

- `@test a ≈ b rtol = x` takes one comparison: with `&&` it is a parse error. Split it, or write
  `@test isapprox(a, b; rtol = x) && ...`.
- `==` on a model or a result struct compares identity, not values: compare their fields. Arrays
  holding NaN compare with `isequal` (`NaN == NaN` is false).
- Allocation checks (`@test_noalloc`) are skipped when bounds checks are forced, as Julia 1.11's
  `Pkg.test` forces them, so CI's 1.11 job runs none. Put an `@inferred` beside one: it runs
  there too. Measure inside a function: from a test set's scope, Julia 1.11 also counts boxing
  the call's result.
- A function that calls itself with growing arguments (a recursion over a tuple) is not
  specialized by the compiler, and allocates: write the cases out.
- A closure that captures a type held in a local variable (`T = Float64`, then
  `p -> zero(T)`) holds it as a `DataType`: Julia 1.11 then infers nothing computed in it, and it
  allocates (1.13 is fine). Compute such values outside the closure
  (`ifelse.(pinned, zero(T), one(T))`).
- Central differences on a signal made by large matrix exponentials (QMTMAMT's) need steps of
  about 1e-4 of the value, not 1e-6: the exponential's rounding swamps a smaller step.
- PrecompileTools 1.2 (what Julia 1.11 installs) runs `@setup_workload`'s code at the module's
  top level: its variables become the package's globals. src/precompile.jl writes
  `@setup_workload let`, so they stay local whichever version is installed.
- A docstring documents the expression right after it. A blank line or a comment between them,
  and Julia drops the docstring without a word (the string becomes a statement of its own). For
  one docstring over several methods, each with its own comment: the docstring, then
  `function name end` (the function, no methods yet), then the methods (compartments.jl's
  `stick`).

And EQUIP:

- A test's probe inside a model's `signal!` must not yield (a lock, printing, logging): a
  Float32 dataset fit sets the thread's flush-to-zero mode per chunk, and a task that yields can
  resume on another thread and restore the wrong one's (fit/dataset.jl). Count with atomics.
- Every vector field of a model must have one value per image. A pulse shape is held as an
  `RFPulse` (as QMTSIR's `pulse`), not as a vector of samples.
- A model's keyword constructor is `@kwdef`'s, wherever the keywords are the stored fields and
  nothing else is built; the lengths are `nobs`'s to check. Where a protocol can give an
  acquisition field as one number (one TD for all the TIs, one amplitude for all the offsets),
  an inner constructor repeats it once per image: `_fillacq` on the acquisition fields
  (interface.jl), as QMTSIR's and QMTCW's; `@mrimodel` writes it itself. Not DTI and DKI: their b
  and g come one per image from the .bval and .bvec. A keyword constructor of its own only
  where the model takes inputs it does not store, checks a rule between fields or builds something
  (the pulsed MT models: `mtpulse` and `mtflip`, TR ≥ tm + ts, the Sf tables; `RicianMean`).
- A new qMT model joins the union `_MTMODELS` (derived.jl), which gives it MPF.
- A model whose keyword constructor checks a rule between acquisition fields (pulsed MT's
  TR ≥ tm + ts) adds an `_acquisitionviolation` method, so that the protocol search
  (design.jl) keeps to the rule too.
- After changing a model's code, run `starts_solver` with `models`
  (`julia -t auto --project=test test/runtests.jl starts_solver models`): `fit!`'s allocation
  and inference checks over `CASES` are in starts_solver.
- EQUIP does not export `sidecarpath`: it is `EQUIP.MRImages.sidecarpath`.

## Working on a change

- **The smallest change that serves the goal.** No new framework or option until the same need
  has come up twice. Discuss a larger piece, and why a method or data structure is chosen,
  before writing it.
- **New features are frozen** until the flagship models are validated (docs/validation.md);
  trimming is welcome.
- **Branches:** work on a branch of its own; the owner merges into `main`. A prototype stays on
  its branch until it is accepted.
- **Pull before a change, push after it.** The owner also edits in the browser (github.dev),
  committing to the working branch directly, so a clone can fall behind without knowing it:
  `git pull` before starting, and push when done. Edits to the same lines at once are the one
  thing git cannot merge on its own.
- **A refactor changes no result:** compare the starts and fits of every model in both
  precisions before and after, and measure the speed before and after (bench/speed.jl).
- **A model that passes a validation stage:** update its row in docs/validation.md.

## Versions and releases

The repository holds three packages, each with its own Project.toml and version: EQUIP (the
root), MRImages (MRImages/, the image files) and EQUIPCLI (cli/, the command line). CI tests each.

**Until EQUIP is public, prereleases.** Nothing is released yet: the lab installs snapshots
(docs/status.md, gate 1), each a prerelease of 0.1.0, `0.1.0-alpha.1`, then `alpha.2`, and so on.

- **One version for all three packages**, raised by one at each snapshot, whatever changed: a
  prerelease may change anything, so no rule says which number goes up.
- **A snapshot**: the version raised in the three Project.toml files, its entry in CHANGELOG.md
  (at the repository's root), then a tag on its commit in `main`, `v0.1.0-alpha.2`. The lab
  installs the tag (README.md, "Install"), and each map's sidecar names it ("EQUIP
  0.1.0-alpha.2").
- **Bounds**: EQUIPCLI's `EQUIP = "0.1"` accepts every 0.1.0 prerelease (a bound cannot name
  one: Julia refuses `"0.1.0-alpha"`).

**From the first release on** (0.1.0, when EQUIP is shared publicly: gate 3):

- **Each package's version moves with its own changes**, by semantic versioning as Julia reads it
  below 1.0: a change that breaks users' code (a name removed or renamed, a keyword's meaning
  changed, a result changed on purpose) raises the middle number (0.1.0 to 0.2.0); anything
  else raises the last (0.2.0 to 0.2.1). A package nothing changed in keeps its version.
- **A package that uses another states the versions it accepts** in its `[compat]` (EQUIPCLI:
  `EQUIP = "0.1"`). When the other's middle number goes up, raise the bound, and the using
  package's own version with it.
- **Tags**, on the commit in `main` that is the release: `v0.2.0` for EQUIP; the package's name
  first for the others, `MRImages-v0.1.1`, `EQUIPCLI-v0.2.0`.
- **A CHANGELOG.md per package**, at its root (EQUIP's at the repository's, after the
  prereleases' entries), newest version first: what breaks first, under its own heading, then
  what is new and what is fixed.
- **Registration**, when EQUIP is shared publicly (docs/status.md, gate 3): in Julia's General
  registry, MRImages first, then EQUIP, then EQUIPCLI, each from its own folder (the registry
  needs a package's dependencies registered before it; prereleases are not registered).

## Where to write things down

Each thing is said in one place; the others point to it.

| for | where |
|---|---|
| users: what EQUIP does, how to use it | README.md (the front page), docs/guide.md |
| users and reviewers: how far each model is validated | docs/validation.md |
| contributors: the standards, testing | this page |
| contributors: the code's structure | docs/architecture.md |
| why things are as they are: the decisions, their reasons and measurements | docs/decisions.md (since 2026-12-04); docs/design.md, the archive before then (its index at the top) |
| where the work stands, next steps, open questions | docs/status.md |
| what was merged when | docs/history.md |
