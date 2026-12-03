# =================================================================================================
# The protocol search: differential evolution, then Nelder–Mead, from several starts on threads
#
#   r = design(d; starts, rng)          (named `optimize_protocol` until 2026-11-09)
#       for each start (a task, with its own copy of the design and its own random stream):
#         1. differential evolution over the bounds (global: finds the right basin)
#         2. Nelder–Mead from its best point (local: the last digits; Optim.jl's)
#         3. the rearrangement step: one point moved onto another's settings and the protocol
#            polished again, kept when better (how many points sit on each setting, which steps
#            1 and 2 do not change once the population has settled)
#       the best start's protocol, sorted by TI; the same rounded to the ms, evaluated again
#
# Why these two (docs/design.md, "The plan: ProtocolDesign"): the variables are a handful of
# continuous acquisition values within bounds, the case differential evolution was made for
# (Storn & Price, J Glob Optim 1997;11:341): a population, each member challenged by a trial
# built from the scaled difference of two others, so the steps shrink as the population
# converges; the others drawn from its neighbors on a ring (local mating), so separate parts of it
# can settle into separate basins before the best wins. Optimal protocols repeat measurements
# (about one setting per free parameter, the rest replicates), and how many points sit on each
# setting is what the rearrangement step settles (below). The objective has corners (the maximum over scenarios: at a minimax optimum the
# worst ones tie) and no exact gradient with respect to the acquisition yet, so the polish
# compares values only (Nelder–Mead, Optim's). Points are compared by `_rank`: feasibility first,
# then the objective, so constraints need no penalty weight (the polish keeps that rule: `_polish`).
# =================================================================================================

"""
    DesignResult

What [`design`](@ref) returns:

- `protocol`: the best protocol found, a model, points sorted by the first varied field (for
  an objective of your own, `design(f, lower, upper)`: the values x), and `value`, the
  objective there
- `rounded` and `rounded_value`: the same rounded (to the ms by default for a fit's errors,
  `ProtocolDesign`; as `round` says for an objective of your own) and its objective: of the
  ways to round each value down or up, the best, since rounding each to the nearest step can
  raise one of the scenarios that tie at the optimum; and of the starts at the best (within
  0.01%), whose protocols differ in their last digits, the one whose rounding scores best
- `x`: the best values as the search saw them (the varied fields one after the other)
- `starts`: every start's best value, in order, and `startprotocols`, each start's protocol
  (sorted as `protocol`), so their spread shows how reliable the search is: the printed result
  counts the starts at the best and says how rare a better optimum would have to be
- `startincluded`: whether start 1's population included the protocol given (`includeprotocol =
  true`, or `start` for an objective of your own); then start 1 is not an independent random
  start, and the printout says so
- `evaluations` (all starts together) and `time` (s)
"""
struct DesignResult{M,D}
    protocol::M
    value::Float64
    rounded::M
    rounded_value::Float64
    x::Vector{Float64}
    starts::Vector{Float64}
    startprotocols::Vector{M}
    startincluded::Bool
    evaluations::Int
    time::Float64
    design::D
end

"""
    design(d::ProtocolDesign; starts = 8, rng, popsize, generations = 1000, polish = true,
           round = 0.001, includeprotocol = false, tuning) -> DesignResult
    design(m, scenarios; snr, acquisition, scantime, ..., starts, rng, ...) -> DesignResult

Search the protocol that minimizes the objective `d` ([`ProtocolDesign`](@ref)) within its
bounds and constraints: differential evolution, then Nelder–Mead from its best point, from
`starts` independent starts on Julia's threads (start Julia with `-t auto`), each from random
protocols within the bounds: the protocol given to `d` sets the number of points and the fields
not optimized, and its optimized values are not used (unless `includeprotocol`). In one call, `design(m, scenarios;
...)` makes the objective first: the keywords of [`ProtocolDesign`](@ref) and the search's
together, as `fit(m, data)` is `init` then `fit!`. (Named `optimize_protocol` until
2026-11-09: the main functions are short, `fit`, `crlb`, `montecarlo`, `design`, as the command
line's `equip design`.)

- `starts`: independent starts, run on Julia's threads (more threads: sooner, the same answer).
  If none of n starts found a better optimum than the best, a better one (if any) is one that
  fewer than 3 in n starts find (95% confidence, the rule of three): more starts, more certainty.
- `rng`: the random number generator; one number is drawn from it per start (that start's
  seed), so `MersenneTwister(1)` (from Random) repeats a search exactly, threads or not.
- `popsize`: the population of each start (default 10 per variable); `generations`: at most
  this many, fewer when the population has converged (its values within 1e-6 of each other).
- `polish`: Nelder–Mead after differential evolution, then the rearrangement step: one point
  moved onto another point's settings, the protocol polished again and kept when better.
  Optimal protocols repeat a few settings, and a search can end with the right settings but the
  wrong number of points on each (docs/design.md, "The plan: ProtocolDesign").
- `round`: the step the result is rounded to (s), or `nothing`.
- `includeprotocol`: `true` puts the protocol given to `d` into start 1's population, so the
  result is no worse than it; start 1 is then not an independent random start, and the printed
  confidence (the rule of three) is optimistic. `false` by default: a published protocol is
  optimal only for its own tissues, field and constraints (`SIR_4POINT`'s), and as a start it
  can hand the search its answer.
- `tuning`: the search's internals, by name, for a problem the defaults do not suit (rarely
  needed): `tuning = (outofbounds = :clamp,)`. `outofbounds`, a trial value past a bound put
  back at random inside (`:random`) or on the bound (`:clamp`); `neighbors` (8), how many of a
  member's neighbors on the population ring its trial is built from; `convergence` (1e-6), the
  relative spread at which a start's population counts as converged; `polishiterations` (200),
  Nelder–Mead's iterations per value searched; `rearrange` (true), the rearrangement step; its
  `shortpolish` (20), the quick polish of each one-point move, iterations per value searched;
  `movespolished` (5), how many of the moves, sorted after the quick polish, get the full one;
  `maxrounds` (10), the most rounds of the step (it stops as soon as a round finds nothing better).

```julia
r = design(d; starts = 24, rng = MersenneTwister(1))
r.protocol, r.value            # the best protocol and its Eq. 5
r.rounded, r.rounded_value     # rounded to the ms
```
"""
function design(d::Union{ProtocolDesign,VectorObjective}; starts::Integer = 8,
                rng::AbstractRNG = Random.default_rng(),
                popsize::Integer = 10 * length(d.lower), generations::Integer = 1000,
                polish::Bool = true, round = _defaultround(d), includeprotocol::Bool = false, tuning = (;))
    starts >= 1 || throw(ArgumentError("`starts` must be at least 1"))
    popsize >= 4 || throw(ArgumentError("`popsize` must be at least 4 (a trial uses three others)"))
    tn = _tuning(tuning)
    t0 = time()
    seeds = [rand(rng, UInt64) for _ in 1:starts]
    # the protocol given, in start 1 only when asked (an objective of your own: when `start` is given)
    x0 = d isa VectorObjective || includeprotocol ? _start(d) : nothing
    # One task per start, each with its own copy of the design (buffers) and random stream.
    tasks = [Threads.@spawn _onestart(copy(d), Xoshiro(seeds[i]), i == 1 ? x0 : nothing,
                                      popsize, generations, polish, tn) for i in 1:starts]
    results = fetch.(tasks)
    best = argmin(r -> r.score, results)
    x = best.x
    xr, sr, nr = round === nothing ? (copy(x), best.score, 0) :
                 _bestrounded(d, [[x]; [r.x for r in results if r !== best && _atbest(r.score, best.score)]], round)
    p, pr = _sortedprotocol(d, x), _sortedprotocol(d, xr)
    return DesignResult(p, _objective(best.score), pr, _objective(sr), x,
                        [_objective(r.score) for r in results], [_sortedprotocol(d, r.x) for r in results],
                        x0 !== nothing, sum(r.evaluations for r in results) + nr, time() - t0, d)
end

# In one call: the objective (ProtocolDesign's keywords), then the search (its own).
function design(m::MRIModel, scenarios; starts::Integer = 8,
                rng::AbstractRNG = Random.default_rng(), popsize = nothing,
                generations::Integer = 1000, polish::Bool = true, round = 0.001, includeprotocol::Bool = false,
                tuning = (;), kwargs...)
    d = ProtocolDesign(m, scenarios; kwargs...)
    return design(d; starts, rng, popsize = something(popsize, 10 * length(d.lower)),
                  generations, polish, round, includeprotocol, tuning)
end

# One start: differential evolution, then (optionally) Nelder–Mead from its best point and the
# rearrangement step.
function _onestart(d, rng, x0, popsize, generations, polish, tn = _TUNING)
    x, s, n = _differential_evolution(d, rng, x0, popsize, generations, tn)
    if polish
        x, s, m = _polish(d, x, s; iterations = tn.polishiterations * length(x))
        n += m
        if tn.rearrange
            x, s, m = _rearrange(d, x, s, tn)
            n += m
        end
    end
    return (x = x, score = s, evaluations = n)
end

# The search's internals, each default the measured one (the benchmark beside it), changed by name
# with `design(...; tuning = (name = value, ...))` for a problem none of them anticipated (the
# owner, 2026-12-02: "Problems come up that we can't anticipate, and being able to tweak some of
# those easily, is a nice feature"). jDE's own rules (F and CR renewed with probability 0.1, F
# from 0.1 to 1) are the published method's and stay fixed.
const _TUNING = (
    outofbounds = :random,   # a trial value past a bound: at random between the bound and the member's
                             # own value, or :clamp, on the bound (`_repair`; bench/design/why8.jl, repair12.jl)
    neighbors = 8,           # local mating: a trial from the member's 8 nearest on the ring (mating.jl, ablation2.jl)
    convergence = 1e-6,      # a start stops when its population's values agree to this, relative (`_converged`)
    polishiterations = 200,  # Nelder–Mead's iterations per value searched (`_polish`; polish8.jl)
    rearrange = true,        # the rearrangement step after the polish (`_rearrange`; rearrange.jl, ablation2.jl)
    shortpolish = 20,        # the step: iterations of each one-point move's quick polish, per value searched
    movespolished = 5,       # the step: how many of the moves, sorted after the quick polish, get the full one
    maxrounds = 10,          # the step: at most this many rounds (it stops when a round finds nothing better)
)

# `tuning` as given: names checked against `_TUNING`, the values checked, the rest the defaults.
function _tuning(tuning)
    t = _byname(tuning, "tuning", "(outofbounds = :clamp,)")
    for k in keys(t)
        k in keys(_TUNING) || throw(ArgumentError("`tuning`: no setting named `$k`; the settings are " *
                                                  join(("`$n`" for n in keys(_TUNING)), ", ")))
    end
    t = merge(_TUNING, t)
    bad(k, what) = throw(ArgumentError("`tuning`: `$k` must be $what, got $(repr(getfield(t, k)))"))
    t.outofbounds in (:random, :clamp) || bad(:outofbounds, ":random or :clamp")
    t.neighbors isa Integer && t.neighbors >= 4 && iseven(t.neighbors) || bad(:neighbors, "an even whole number ≥ 4")
    t.convergence isa Real && t.convergence >= 0 || bad(:convergence, "a number ≥ 0")
    t.rearrange isa Bool || bad(:rearrange, "true or false")
    for k in (:polishiterations, :shortpolish, :movespolished, :maxrounds)
        getfield(t, k) isa Integer && getfield(t, k) >= 1 || bad(k, "a whole number ≥ 1")
    end
    return t
end

# -------------------------------------------------------------------------------------------------
# Differential evolution, DE/rand/1/bin with self-adapting F and CR (jDE: Brest et al., IEEE
# Trans Evol Comput 2006;10:646)
# -------------------------------------------------------------------------------------------------

# For each member xᵢ of the population, a trial: xₐ + F(x_b − x_c) from three others (a, b, c),
# its neighbors (below), taken for each variable with probability CR (and for one at random, so the trial differs),
# the rest from xᵢ. The trial replaces xᵢ when it scores no worse. Each member has its own F and
# CR, renewed at random with probability 0.1 and kept when they gave a better trial: the search
# tunes itself. A trial value outside the bounds is put back inside (`_repair`, below).
function _differential_evolution(d, rng, x0, NP, generations, tn = _TUNING)
    lo, hi = d.lower, d.upper
    D = length(lo)
    random = tn.outofbounds === :random
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    x0 === nothing || (pop[1] = copy(x0))
    score = [_rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP)
    trial = zeros(D)
    n = NP
    for _ in 1:generations
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            a, b, c = _three_neighbors(rng, NP, i, tn.neighbors)
            jr = rand(rng, 1:D)
            @inbounds for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = random ? _repair(t, lo[j], hi[j], pop[i][j], rng) : clamp(t, lo[j], hi[j])
            end
            st = _rank(d, trial)
            n += 1
            if !isless(score[i], st)             # no worse: feasibility first, then the value
                pop[i] .= trial
                score[i], F[i], CR[i] = st, Fi, CRi
            end
        end
        _converged(score, tn.convergence) && break
    end
    i = argmin(score)
    return pop[i], score[i], n
end

# A trial value t past a bound, put back at random between that bound and the challenged member's
# own value (BlackBoxOptim's RandomBound), not on the bound. Placed on the bound, values that overshoot pile onto
# the bounds' values, and the population can settle where many points sit on bounds and on a
# constraint's edge: the 8-point SIR's runs reached its best in 22 of 50 that way, 50 of 50 at
# random (bench/design/why8.jl, which found it among BlackBoxOptim's differences). The optima that
# do sit on bounds (TI = 10 ms in the SIR schemes) are still reached: the population comes as
# close as it likes, and the polish, which scores a point past a bound at the bound, lands on it
# (bench/design/repair12.jl: every one of the twelve problems' best in 48-50 runs of 50).
_repair(t, l, u, ref, rng) = t < l ? l + rand(rng) * (ref - l) : t > u ? u + rand(rng) * (ref - u) : t

# Three distinct members among i's k neighbors on the population ring, by default 8, i − 4 … i + 4 (local mating,
# BlackBoxOptim's radius-limited sampling): mixing travels slowly round the ring, so the population
# keeps several basins longer. Measured (bench/design/mating.jl, six design problems, 50 runs each):
# the runs reaching each problem's best known value, 58% → 74% on average (pulsed MT 38% → 100%,
# T1 with TD at 6 points 12% → 42%, the others at 100% as before), the 8-point SIR's best of 50
# 3.4% → 1.9% above its best known, at the same speed; BlackBoxOptim's other change, a crossover
# rate from two peaks, adds nothing to it. A population of k + 1 or fewer has every member within
# reach: any three others.
function _three_neighbors(rng, NP, i, k = 8)
    NP <= k + 1 && return _three_others(rng, NP, i)
    h = k ÷ 2
    off() = (r = rand(rng, 1:k); r <= h ? r - h - 1 : r - h)  # −h … −1, 1 … h
    a = off(); b = off(); while b == a; b = off(); end
    c = off(); while c == a || c == b; c = off(); end
    return mod1(i + a, NP), mod1(i + b, NP), mod1(i + c, NP)
end

# Three distinct members other than i.
function _three_others(rng, NP, i)
    a = rand(rng, 1:NP); while a == i; a = rand(rng, 1:NP); end
    b = rand(rng, 1:NP); while b == i || b == a; b = rand(rng, 1:NP); end
    c = rand(rng, 1:NP); while c == i || c == a || c == b; c = rand(rng, 1:NP); end
    return a, b, c
end

# The points of a protocol, for the rearrangement step: their number N and the offsets of the
# fields that have one value per point (point i of a field at x[off + i]); a shared field (one
# value for every point) is not a point's own, and an objective of your own (`design(f, lower,
# upper)`) has no points. (Until 2026-12-02 the search also had a copy move, a trial's point made
# a replicate of another with a probability each member learned, bench/design/copystrategies.jl;
# with the rearrangement step it no longer helped and was removed: docs/design.md, the ablation.)
_points(d::ProtocolDesign{N}) where {N} = (N, [d.offsets[k] for k in eachindex(d.offsets) if !d.shared[k]])
_points(::VectorObjective) = (1, Int[])

# Converged: every member feasible and their values within `tol` of the best (relative; 1e-6).
function _converged(score, tol = 1e-6)
    all(s -> s[1] == 0 && isfinite(s[2]), score) || return false
    lo, hi = extrema(s -> s[2], score)
    return hi - lo <= tol * abs(lo)
end

# -------------------------------------------------------------------------------------------------
# The polish: Optim's Nelder–Mead
# -------------------------------------------------------------------------------------------------

# Optim.jl's Nelder–Mead (its defaults: adaptive coefficients, Gao & Han, Comput Optim Appl
# 2012;51:259) from the search's best point, at most 200·D iterations (20·D for the rearrangement
# step's short polish, below), stopping when the simplex's values agree to 1e-10 of the start's. An established implementation in place of EQUIP's own (the
# owner, 2026-12-01: "use an established Nelder Mead ... I dont want to maintain an algo if it
# doesnt have a real benefit"): measured as good (bench/design/polish8.jl). The bounds: a point
# past one is scored at the bound (clamped), and the answer clamped. The constraints without a
# weight, as `_rank` ranks: from a feasible start an infeasible point scores Inf, so the polish
# stays feasible; from an infeasible one (no feasible point found) it lowers the violation. The
# start is kept unless the polish ranks better.
function _polish(d, x, sx; iterations = 200 * length(x))
    lo, hi = d.lower, d.upper
    feasible = sx[1] == 0
    feasible && !isfinite(sx[2]) && return x, sx, 0       # nothing determined to improve on
    inbox(y) = clamp.(y, lo, hi)
    f(y) = (r = _rank(d, inbox(y)); feasible ? (r[1] > 0 ? Inf : Float64(r[2])) : Float64(r[1]))
    tol = 1e-10 * abs(feasible ? sx[2] : sx[1])
    o = Optim.optimize(f, collect(Float64, x), Optim.NelderMead(), Optim.Options(; iterations, g_tol = tol))
    xb = inbox(Optim.minimizer(o))
    sb = _rank(d, xb)
    n = Optim.f_calls(o) + 1
    return isless(sb, sx) ? (xb, sb, n) : (x, sx, n)
end

# -------------------------------------------------------------------------------------------------
# The rearrangement step: one point moved onto another's settings, the protocol polished again
# -------------------------------------------------------------------------------------------------

# A search can end with the right settings but the wrong number of points on each. The 8-point
# SIR's runs end in arrangements of the same settings (bench/design/sir8_families.jl): the best
# with 3 points at (TI 0.31, TD 1.0) and 2 at (1.01, 0.01), the next, 1.8% above, with 2 at
# (0.33, 1.1) and 3 at (0.76, 0.01). From the second, moving one point to the other setting is
# worse until the other settings shift (its 56 single-point copies: median 37% above, none
# better), so differential evolution, which keeps only a better trial, does not make the move once
# its population has settled, and Nelder–Mead cannot (it moves values, not points). The step makes
# it: every single-point copy (point k's settings onto point j, every field of the point), each given
# a short polish (20·D iterations, about 600 evaluations at D = 16) so the other settings can
# start to shift; the 5 best of them polished fully (200·D, about 5000); the best kept if it
# improves (relative 1e-9), and again from there, at most 10 rounds. Why the short polish first:
# ranked as copied, the copy that leads to the best was 8th-13th of 56 (three runs), after the
# short polish 1st-5th; polishing all 56 fully cost twice as much in all and, at 5000
# generations, reached the best in no more runs.
# Measured (bench/design/rearrange.jl, 12 problems × 50 runs, 5000 generations, values placed on
# the bounds): the 8-point SIR's runs reaching its best 1 → 15 of 50; the 6-point T1 with TD 90% →
# 98%; the others at 100%, the step adding at most 0.13 s a start. With the bound repair at random
# and 1000 generations, as now (bench/design/ablation2.jl): without the step the 8-point SIR 45 → 8
# runs of 50 and the 6-point T1 48 → 10; the step is what finishes those runs. A copy that makes the protocol singular scores Inf and
# is passed over at once (`_polish`: on the 4- and 5-point SIR every copy is), and an objective
# of your own (`design(f, lower, upper)`) has no points, and no step.
function _rearrange(d, x, s, tn = _TUNING)
    N, fields = _points(d)
    n = 0
    (N > 1 && !isempty(fields) && s[1] == 0) || return x, s, n
    D = length(x)
    for _ in 1:tn.maxrounds
        candidates = Tuple{Vector{Float64},typeof(s)}[]
        for k in 1:N, j in 1:N
            j == k && continue
            all(off -> x[off + j] == x[off + k], fields) && continue    # already a replicate
            y = copy(x)
            for off in fields                  # field blocks: point i of the field at x[off + i]
                y[off + j] = x[off + k]
            end
            y, sy, m = _polish(d, y, _rank(d, y); iterations = tn.shortpolish * D)
            n += m + 1
            push!(candidates, (y, sy))
        end
        sort!(candidates, by = last)           # feasibility first, then the value (`_rank`)
        xb, sb = x, s
        for (y, sy) in Iterators.take(candidates, tn.movespolished)
            yp, sp, m = _polish(d, y, sy; iterations = tn.polishiterations * D)
            n += m
            if isless(sp, sb)
                xb, sb = yp, sp
            end
        end
        sb[1] == 0 && sb[2] < s[2] * (1 - 1e-9) || break
        x, s = xb, sb
    end
    return x, s, n
end

# Starts at the best: their values within 0.01% of it (relative; the printout counts them the same
# way), or the best itself where nothing is feasible.
_atbest(s, b) = s == b || (s[1] == 0 && b[1] == 0 && s[2] - b[2] <= 1e-4 * abs(b[2]))

# The best rounding of several protocols (the starts at the best, the best start first): each
# rounded as `_rounded` rounds, the one that scores best kept, the first on a tie. Why: starts
# that reach the same optimum stop at protocols that differ in the last digits, and the grid point
# each rounds to can differ: the 4-point SIR with 8 starts rounded to 0.243311, with 50 to 0.243314,
# its best start's protocol a little off another's (2026-12-02). The cost: one rounding per such
# start, at most 2^D evaluations each (256 for the 4-point SIR), small beside the search.
function _bestrounded(d, xs, round)
    xr, sr, n = _rounded(d, xs[1], round)
    for x in xs[2:end]
        y, s, m = _rounded(d, x, round)
        n += m
        if isless(s, sr)                     # (not `cond && (xr, sr = y, s)`: a tuple, no assignment)
            xr, sr = y, s
        end
    end
    return xr, sr, n
end

# The values rounded to `step` (the ms): of the ways to round each one down or up, the one that
# scores best (all 2^D of them up to D = 12 variables), then single steps up or down while one
# improves. Why not the nearest step: at a minimax optimum the worst scenarios tie, and rounding
# each value to the nearest ms can raise one of them (4-point SIR: WM I and the lesion tie, and
# the nearest ms raised the maximum by 0.3%, past Table 2's own rounded scheme). The single steps
# only finish the rounding: a step counts when it improves by 1e-9 (relative) or more, and at most
# 100 passes are made. Without both, where a step is fine for its value (0.001 Hz on a pulsed-MT
# offset of kHz, the default step meant for times in s), the steps crawled: each "improved" by
# about 1e-12, and one start's rounding took 400 000 evaluations, from an unconverged protocol
# (5 generations) longer than ten minutes (2026-12-02).
function _rounded(d, x, round)
    lo, hi = d.lower, d.upper
    steps = _roundsteps(d, round)
    # each value as k-ths of its step (1000 for the ms); a variable without a step is kept
    k = [s === nothing ? 0.0 : inv(s) for s in steps]
    grid(v, j) = clamp(v / k[j], lo[j], hi[j])
    on(r, j) = steps[j] === nothing ? x[j] : grid(r(x[j] * k[j]), j)
    down = [on(floor, j) for j in eachindex(x)]
    up = [on(ceil, j) for j in eachindex(x)]
    best = [on(Base.round, j) for j in eachindex(x)]
    sbest = _rank(d, best)
    n, D = 1, length(x)
    if D <= 12
        y = similar(x)
        for bits in 0:(2^D - 1)
            for j in 1:D
                y[j] = isodd(bits >> (j - 1)) ? up[j] : down[j]
            end
            s = _rank(d, y); n += 1
            if isless(s, sbest)
                best .= y; sbest = s
            end
        end
    end
    improves(s, b) = s[1] < b[1] || (s[1] == b[1] && s[2] < b[2] - 1e-9 * abs(b[2]))
    improved, passes = true, 0
    while improved && passes < 100
        improved = false; passes += 1
        for j in 1:D, δ in (-1, 1)
            steps[j] === nothing && continue
            y = copy(best)
            y[j] = grid(Base.round(y[j] * k[j]) + δ, j)
            s = _rank(d, y); n += 1
            if improves(s, sbest)
                best = y; sbest = s; improved = true
            end
        end
    end
    return best, sbest, n
end

# Each value's rounding step from `round`: one number for all; for an objective of your own
# (`design(f, lower, upper)`) also one per value, `nothing` to keep that value as found
function _roundsteps(d, round)
    D = length(d.lower)
    step(s, j) = s === nothing ? nothing : s isa Real && isfinite(s) && s > 0 ? Float64(s) :
        throw(ArgumentError("`round`: value $j's step must be a number > 0 (or nothing), got $(repr(s))"))
    round isa Real && return Union{Nothing,Float64}[step(round, j) for j in 1:D]
    d isa VectorObjective && round isa AbstractVector && length(round) == D &&
        return Union{Nothing,Float64}[step(round[j], j) for j in 1:D]
    throw(ArgumentError("`round`: a step (one number for every value)" *
        (d isa VectorObjective ? ", one per value ($D)" : "") * ", or `nothing`; got $(repr(round))"))
end
_defaultround(::ProtocolDesign) = 0.001
_start(d::ProtocolDesign) = _x(d, d.model)          # the protocol given, as the search's values

# -------------------------------------------------------------------------------------------------
# The result: the protocol as a plain model, points sorted
# -------------------------------------------------------------------------------------------------

# The protocol at x, with plain vectors and its points in order of the first varied field (the
# CRLB does not depend on their order).
function _sortedprotocol(d::ProtocolDesign{N,V,W}, x) where {N,V,W}
    p = _protocol(d, x)
    o = sortperm(collect(getfield(p, V[1])))
    sorted(v) = v isa AbstractVector{<:Real} && length(v) == N && !(v isa AbstractVector{Bool}) ?
                Vector{Float64}(v[o]) : v
    return W(map(sorted, _fields(p))...)
end

# The printed result: the best and its rounding, then how many starts reached it (within 0.01%:
# the same optimum, not a neighboring one, 1% being wider than the 8-point SIR's other
# arrangements) and, by the rule of three, how rare a better optimum would have to be: none of n
# independent starts found one, so a start finds it with probability below 3/n (95%); stated from
# 4 starts on, below which the bound says nothing.
function Base.show(io::IO, ::MIME"text/plain", r::DesignResult)
    f(x) = string(round(x; sigdigits = 6))
    n = length(r.starts)
    atbest = count(v -> v - r.value <= 1e-4 * abs(r.value), r.starts)  # (a negative value too: a maximum, negated)
    model = r.protocol isa MRIModel
    print(io, "DesignResult for ", model ? "$(nameof(typeof(r.protocol))), $(nobs(r.protocol)) points" :
          "an objective of $(length(r.x)) values", ": value ", f(r.value), " (rounded: ", f(r.rounded_value), "); ",
          n, " starts, ", r.evaluations, " evaluations, ", string(round(r.time; sigdigits = 3)), " s")
    pct = 300 / n
    print(io, "\n  starts:   ", atbest, " of ", n, " at the best (within 0.01%)",
          n >= 4 ? "; a better optimum, if any, is found by fewer than " *
                   (pct >= 10 ? string(round(Int, pct)) : string(round(pct; digits = 1))) *
                   "% of starts (95% confidence)" : "",
          r.startincluded ? "; start 1 included the protocol given, not an independent random start" : "")
    if model
        names = [n for n in fieldnames(typeof(r.rounded)) if getfield(r.rounded, n) isa AbstractVector{<:Real}]
        print(io, "\n  rounded:  ", join(("$n = " * _acqvalue(getfield(r.rounded, n)) for n in names), ", "))
        print(io, "\n  found:    ", join(("$n = " * _acqvalue(getfield(r.protocol, n)) for n in names), ", "))
    else
        print(io, "\n  rounded:  x = ", _acqvalue(r.rounded), "\n  found:    x = ", _acqvalue(r.protocol))
    end
end
Base.show(io::IO, r::DesignResult) =
    print(io, "DesignResult(", r.protocol isa MRIModel ? nameof(typeof(r.protocol)) : "values", ", value ",
          round(r.value; sigdigits = 6), ")")
