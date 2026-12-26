# =================================================================================================
# The protocol search: differential evolution, then Nelder–Mead, from several starts on threads
#
#   r = design(d; starts, rng)
#       for each start (a task, with its own copy of the objective and its own random stream):
#         1. differential evolution over the bounds (global: finds the right basin)
#         2. Nelder–Mead from its best point (local: the last digits; Optim.jl's)
#         3. the rearrangement step: one point moved onto another's settings and the protocol
#            polished again, kept when better
#       the best start's protocol, sorted when interchangeable; the same rounded, evaluated
#
# Why these: the variables are a handful of continuous acquisition values within bounds, the case
# differential evolution was made for (Storn & Price, J Glob Optim 1997;11:341). Optimal
# protocols repeat a few settings, and how many points sit on each is what step 3 settles. The
# objective has corners (at a minimax optimum the worst scenarios tie) and no gradient in the
# acquisition, so the polish compares values only. Points are compared by `_rank`: feasibility
# first, then the objective, so constraints need no penalty weight. The measurements behind each
# choice: docs/design.md, "The plan: ProtocolDesign".
#
# What the search asks of an objective d (ProtocolDesign's methods in design.jl,
# VectorObjective's in objective.jl): its bounds `d.lower` and `d.upper`; `_rank(d, x)`;
# `copy(d)`, with buffers of its own for a task; `_start(d)`, a point start 1's population can
# include; `_points(d)`, the points the rearrangement step moves; `_sortedprotocol(d, x)`, the
# result's protocol; `_defaultround(d)`.
# =================================================================================================

"""
    DesignResult

What [`design`](@ref) returns:

- `protocol`: the best protocol found, a model, its points sorted by the first varied field
  (in the search's order where a point has something of its own: a gradient direction or a
  flag, a fit weight or a noise level, data from another model, a derived quantity weighted);
  for an objective of your own, `design(f, lower, upper)`, the values x. `value`: the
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
- `evaluations` (the search's, all starts together) and `time` (s, the check by fits included)
- `fits`: what simulated fits found (`nothing` with `crlbonly = true`). `fits.polished`: whether
  the protocol was polished by fits, crlb being wrong for its own. `fits.value` and
  `fits.crlb`: the rounded protocol's score by fits and by crlb, the design's objective over the
  tissues given or over the random ones, whichever is larger. `fits.errors` and
  `fits.crlberrors`: each estimated quantity's relative error (root mean square, by name) over
  the random tissues (the ones given, without ranges); `fits.tissues`, how many. `fits.worst`:
  the tissue with the highest sampled loss, its differing true values in `tissue`, and its
  `errors` and `crlberrors` rechecked with fresh noise. `fits.pick` holds `value` and `crlb`
  for crlb's original protocol and the check's `ratio`, the larger of the measured to predicted
  ratios for the supplied objective and the random mean. This can differ from `value / crlb`.
  `value` and `rounded_value` on the result itself are always the objective by crlb.

```julia
using Random                   # Xoshiro
m = QMTSIR(; SIR_4POINT..., magnitude = false)
ss = scenarios(QMTSIR, nominal(QMTSIR); vary = (PSR = [0.05, 0.2], R1f = [0.5, 1.5]),
               midpoint = true, kmf = 12.5)
d = ProtocolDesign(m, ss; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                   scantime = m -> sum(m.TI .+ m.TD .+ 0.3))
r = design(d; starts = 2, rng = Xoshiro(1))
r.rounded                      # the protocol, to the ms
r.fits.polished                # false: crlb's protocol, confirmed by fits
r.fits.errors.PSR              # PSR's relative error over 100 random tissues in the ranges
r.fits.worst                   # the worst tissue: its true values and its errors
```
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
    fits::Union{Nothing,NamedTuple}   # the check by fits (fitscheck.jl), or nothing
end

"""
    design(d::ProtocolDesign; crlbonly = false, starts = 8, rng, popsize, generations = 1000,
           polish = true, round = 0.001, includeprotocol = false, tuning) -> DesignResult
    design(m, scenarios; snr, acquisition, scantime, ..., starts, rng, ...) -> DesignResult

Find the best protocol for the objective `d` ([`ProtocolDesign`](@ref)) within its bounds and
constraints. In one call, `design(m, scenarios; ...)` makes the objective first: the keywords of
[`ProtocolDesign`](@ref) and the search's together, as `fit(m, data)` is `init` then `fit!`.

1. A search on crlb's errors, which take microseconds: differential evolution, then Nelder–Mead
   from its best point, from `starts` independent starts on Julia's threads (start Julia with
   `-t auto`), each from random protocols within the bounds. The protocol given to `d` sets the
   number of points and the fields not optimized; its optimized values are not used (unless
   `includeprotocol`).
2. Simulated fits check the protocol found, since crlb can be far too optimistic (a parameter
   the data barely determine, two solutions that fit alike): noisy data in the tissues given and
   in 100 random ones within their ranges, fitted as real data are. If the objective over the
   tissues given, and the mean over the random ones, are within 25% of what crlb predicts, or
   below it, that protocol is the result.
3. If not, protocols are polished by fits: Nelder–Mead on the same objective measured by
   simulated fits, from crlb's two best and four random protocols. The best of them (or crlb's
   own) by the objective, over the tissues given and new random ones, is the result.

The choice takes the larger of the two sets' scores by `aggregate` (default `maximum`).
An aggregate specific to the supplied tissues (a weight for each) scores those only.
The random mean still checks the prediction.

Give the tissues as ranges, `scenarios(...; vary = (PSR = [0.05, 0.2], ...), midpoint = true)`:
the search then runs over the ranges' corners and center, and the check over them and between
them. Without ranges only the tissues given are checked, and the printed result says so. It also
shows which of the two happened, every estimated parameter's error by fits, weighted or not, and
the worst tissue with its errors. A warning says where even the best protocol does not measure a
weighted parameter (error ≥ 100% or non-finite) overall, in the rechecked tissue or in
another supplied scenario.

- `crlbonly`: `true` stops after step 1: crlb's protocol, unchecked. Faster, for trying things
  out, and all that is needed where crlb is known to hold.
- `starts`: independent starts, run on Julia's threads (more threads: sooner, the same answer).
  If none of n starts found a better optimum than the best, a better one (if any) is one that
  fewer than 3 in n starts find (95% confidence, the rule of three): more starts, more certainty.
- `rng`: the random number generator; one number is drawn from it per start (that start's
  seed), then those of the check by fits, so `MersenneTwister(1)` (from Random) repeats a
  design exactly, threads or not.
- `popsize`: the population of each start (default 10 per variable); `generations`: at most
  this many, fewer when the population has converged (its values within 1e-6 of each other).
- `polish`: in step 1, Nelder–Mead after differential evolution, then the rearrangement step:
  one point moved onto another point's settings, the protocol polished again and kept when
  better.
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
using Random                   # MersenneTwister
ss = scenarios(QMTSIR, (:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion); kmf = 12.5)
m = QMTSIR(; SIR_4POINT..., magnitude = false)
d = ProtocolDesign(m, ss; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                   scantime = m -> sum(m.TI .+ m.TD .+ 0.3), constraints = m -> m.TI .+ m.TD .- 0.5)
r = design(d; starts = 24, rng = MersenneTwister(1), crlbonly = true)
r.protocol, r.value            # the best protocol and its Eq. 5
r.rounded, r.rounded_value     # rounded to the ms
```
"""
function design(d::ProtocolDesign; crlbonly::Bool = false,
                rng::AbstractRNG = Random.default_rng(), round = _defaultround(d), kwargs...)
    r = _search(d; rng, round, kwargs...)
    return crlbonly ? r : _checkbyfits(d, r, round, rng)
end

# An objective of your own (objective.jl): the search alone, no fits to check it by.
design(d::VectorObjective; kwargs...) = _search(d; kwargs...)

# The search itself (the docstring above): each start a task, the best start rounded.
function _search(d; starts::Integer = 8, rng::AbstractRNG = Random.default_rng(),
                 popsize::Integer = 10 * length(d.lower), generations::Integer = 1000,
                 polish::Bool = true, round = _defaultround(d), includeprotocol::Bool = false,
                 tuning = (;))
    starts >= 1 || throw(ArgumentError("`starts` must be at least 1"))
    generations >= 0 || throw(ArgumentError("`generations` must be ≥ 0 (0: the first " *
                                            "population only, then the polish), got $generations"))
    popsize >= 4 || throw(ArgumentError("`popsize` must be at least 4 (a trial uses three others)"))
    tn = _tuning(tuning)
    t0 = time()

    # One task per start, each with its own copy of the objective (buffers) and random stream;
    # start 1's population includes the protocol given when asked (an objective of your own: its
    # `start`, if given).
    seeds = [rand(rng, UInt64) for _ in 1:starts]
    givenstart = d isa VectorObjective || includeprotocol
    x0 = givenstart ? _start(d) : nothing
    tasks = [Threads.@spawn _onestart(copy(d), Xoshiro(seeds[i]), i == 1 ? x0 : nothing,
                                      popsize, generations, polish, tn) for i in 1:starts]
    results = fetch.(tasks)

    # The best start, and the best rounding of it and of the other starts at the best.
    best = argmin(r -> r.score, results)
    x = best.x
    if round === nothing
        xr, sr, nr = copy(x), best.score, 0
    else
        atbest = [r.x for r in results if r !== best && _atbest(r.score, best.score)]
        xr, sr, nr = _bestrounded(d, [[x]; atbest], round)
    end

    p, pr = _sortedprotocol(d, x), _sortedprotocol(d, xr)
    startvalues = [_objective(r.score) for r in results]
    startprotocols = [_sortedprotocol(d, r.x) for r in results]
    evaluations = sum(r.evaluations for r in results) + nr
    return DesignResult(p, _objective(best.score), pr, _objective(sr), x, startvalues,
                        startprotocols, x0 !== nothing, evaluations, time() - t0, d, nothing)
end

# In one call: the objective (ProtocolDesign's keywords), then the search (its own).
function design(m::MRIModel, scenarios; crlbonly::Bool = false, starts::Integer = 8,
                rng::AbstractRNG = Random.default_rng(), popsize = nothing,
                generations::Integer = 1000, polish::Bool = true, round = 0.001,
                includeprotocol::Bool = false, tuning = (;), kwargs...)
    d = ProtocolDesign(m, scenarios; kwargs...)
    return design(d; crlbonly, starts, rng, popsize = something(popsize, 10 * length(d.lower)),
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

# The search's internals, each default the measured one (docs/design.md), changed by name with
# `design(...; tuning = (name = value, ...))` for a problem the defaults do not suit. jDE's own
# rules (F and CR renewed with probability 0.1, F from 0.1 to 1) are the published method's and
# stay fixed.
const _TUNING = (
    outofbounds = :random,   # a trial value past a bound: at random between the bound and the
                             # member's own value, or :clamp, on the bound (`_repair`)
    neighbors = 8,           # local mating: a trial from the member's 8 nearest on the ring
    convergence = 1e-6,      # a start stops when its values agree to this, relative (`_converged`)
    polishiterations = 200,  # Nelder–Mead's iterations per value searched (`_polish`)
    rearrange = true,        # the rearrangement step after the polish (`_rearrange`)
    shortpolish = 20,        # the step: iterations of each move's quick polish, per value
    movespolished = 5,       # the step: how many moves, best after the quick polish, get the full
    maxrounds = 10,          # the step: at most this many rounds (it stops when one finds nothing)
)

# `tuning` as given: names checked against `_TUNING`, the values checked, the rest the defaults.
function _tuning(tuning)
    t = _byname(tuning, "tuning", "(outofbounds = :clamp,)")
    for k in keys(t)
        k in keys(_TUNING) || throw(ArgumentError("`tuning`: no setting named `$k`; the " *
            "settings are " * join(("`$n`" for n in keys(_TUNING)), ", ")))
    end
    t = merge(_TUNING, t)

    # each value: `need(k, ok, what)` refuses setting k unless ok
    function need(k, ok, what)
        ok || throw(ArgumentError("`tuning`: `$k` must be $what, got $(repr(getfield(t, k)))"))
    end
    need(:outofbounds, t.outofbounds in (:random, :clamp), ":random or :clamp")
    need(:neighbors, t.neighbors isa Integer && t.neighbors >= 4 && iseven(t.neighbors),
         "an even whole number ≥ 4")
    need(:convergence, t.convergence isa Real && t.convergence >= 0, "a number ≥ 0")
    need(:rearrange, t.rearrange isa Bool, "true or false")
    for k in (:polishiterations, :shortpolish, :movespolished, :maxrounds)
        need(k, getfield(t, k) isa Integer && getfield(t, k) >= 1, "a whole number ≥ 1")
    end
    return t
end

# --- Differential evolution: DE/rand/1/bin, F and CR self-adapting (jDE) -------------------------

# For each member xᵢ of the population, a trial: xₐ + F(x_b − x_c) from three others (a, b, c),
# its neighbors (below), taken for each variable with probability CR (and for one at random, so
# the trial differs), the rest from xᵢ. The trial replaces xᵢ when it scores no worse. Each member
# has its own F and CR, renewed at random with probability 0.1 and kept when they gave a better
# trial: the search tunes itself (jDE: Brest et al., IEEE Trans Evol Comput 2006;10:646). A trial
# value outside the bounds is put back inside (`_repair`, below).
function _differential_evolution(d, rng, x0, NP, generations, tn = _TUNING)
    lo, hi = d.lower, d.upper
    D = length(lo)
    random = tn.outofbounds === :random

    # the first population: at random within the bounds, member 1 the start if given
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    if x0 !== nothing
        pop[1] = copy(x0)
    end
    score = [_rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP)
    trial = zeros(D)
    n = NP

    for _ in 1:generations
        for i in 1:NP
            # this member's F and CR, renewed with probability 0.1; its three neighbors; the
            # variable the trial always takes
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            a, b, c = _three_neighbors(rng, NP, i, tn.neighbors)
            jr = rand(rng, 1:D)

            # the trial: each variable from the difference with probability CR, the rest xᵢ's
            @inbounds for j in 1:D
                crossover = rand(rng) < CRi || j == jr
                t = crossover ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = random ? _repair(t, lo[j], hi[j], pop[i][j], rng) :
                                    clamp(t, lo[j], hi[j])
            end

            # kept when no worse: feasibility first, then the value
            st = _rank(d, trial)
            n += 1
            if !isless(score[i], st)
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
# own value (BlackBoxOptim's RandomBound), not on the bound: placed on the bound, values that
# overshoot pile onto the bounds, and the population can settle where many points sit on bounds.
# Optima on a bound are still reached: the polish scores a point past a bound at the bound.
function _repair(t, l, u, ref, rng)
    if t < l
        return l + rand(rng) * (ref - l)
    elseif t > u
        return u + rand(rng) * (ref - u)
    end
    return t
end

# Three distinct members among i's k neighbors on the population ring, by default 8, i − 4 …
# i + 4 (local mating, BlackBoxOptim's radius-limited sampling): mixing travels slowly round the
# ring, so the population keeps several basins longer. A population of k + 1 or fewer has every
# member within reach: any three others.
function _three_neighbors(rng, NP, i, k = 8)
    NP <= k + 1 && return _three_others(rng, NP, i)
    h = k ÷ 2
    function offset()                                  # −h … −1, 1 … h
        r = rand(rng, 1:k)
        return r <= h ? r - h - 1 : r - h
    end
    a = _drawnot(offset, ())
    b = _drawnot(offset, (a,))
    c = _drawnot(offset, (a, b))
    return mod1(i + a, NP), mod1(i + b, NP), mod1(i + c, NP)
end

# Three distinct members other than i.
function _three_others(rng, NP, i)
    member() = rand(rng, 1:NP)
    a = _drawnot(member, (i,))
    b = _drawnot(member, (i, a))
    c = _drawnot(member, (i, a, b))
    return a, b, c
end

# A draw that is none of `taken`: drawn again until it is not.
function _drawnot(draw, taken)
    x = draw()
    while x in taken
        x = draw()
    end
    return x
end

# Converged: every member feasible and their values within `tol` of the best (relative; 1e-6).
function _converged(score, tol = 1e-6)
    all(s -> s[1] == 0 && isfinite(s[2]), score) || return false
    lo, hi = extrema(s -> s[2], score)
    return hi - lo <= tol * abs(lo)
end

# --- The polish: Optim's Nelder–Mead -------------------------------------------------------------

# Optim.jl's Nelder–Mead (its defaults: adaptive coefficients, Gao & Han, Comput Optim Appl
# 2012;51:259) from the search's best point, at most `iterations` (200·D; 20·D for the
# rearrangement step's short polish), stopping when the simplex's values agree to 1e-10 of the
# start's. The bounds: a point past one is scored at the bound, and the answer clamped. The
# constraints as `_rank` ranks them: from a feasible start an infeasible point scores Inf, so the
# polish stays feasible; from an infeasible one (no feasible point found) it lowers the
# violation. The start is kept unless the polish ranks better. `rtol`: a coarser stop, for an
# objective measured by fits (fitscheck.jl).
function _polish(d, x, sx; iterations = 200 * length(x), rtol = 1e-10)
    lo, hi = d.lower, d.upper
    feasible = sx[1] == 0
    feasible && !isfinite(sx[2]) && return x, sx, 0       # nothing determined to improve on

    # what Nelder–Mead minimizes: the objective (Inf where infeasible), or else the violation
    inbox(y) = clamp.(y, lo, hi)
    function f(y)
        r = _rank(d, inbox(y))
        if feasible
            return r[1] > 0 ? Inf : Float64(r[2])
        end
        return Float64(r[1])
    end
    tol = rtol * abs(feasible ? sx[2] : sx[1])
    o = Optim.optimize(f, collect(Float64, x), Optim.NelderMead(),
                       Optim.Options(; iterations, g_tol = tol))

    # the polished point, within the bounds, kept if it ranks better
    xb = inbox(Optim.minimizer(o))
    sb = _rank(d, xb)
    n = Optim.f_calls(o) + 1
    return isless(sb, sx) ? (xb, sb, n) : (x, sx, n)
end

# --- The rearrangement step: one point moved onto another's settings, the protocol polished ------

# A search can end with the right settings but the wrong number of points on each: from such an
# arrangement, moving one point to another setting is worse until the other settings shift, so
# differential evolution (which keeps only a better trial) does not make the move once its
# population has settled, and Nelder–Mead cannot (it moves values, not points). The step makes
# it: every single-point copy (point k's settings onto point j), each given a short polish so the
# other settings can start to shift; the best few polished fully; the best kept if it improves
# (relative 1e-9), and again from there. A copy that makes the protocol singular scores Inf and is
# passed over at once; an objective of your own has no points, and no step.
function _rearrange(d, x, s, tn = _TUNING)
    N, fields = _points(d)
    n = 0
    movable = N > 1 && !isempty(fields) && s[1] == 0
    movable || return x, s, n
    D = length(x)

    for _ in 1:tn.maxrounds
        # every single-point copy, each given the short polish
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

        # the best few polished fully; the best of them kept if it improves
        sort!(candidates, by = last)           # feasibility first, then the value (`_rank`)
        xb, sb = x, s
        for (y, sy) in Iterators.take(candidates, tn.movespolished)
            yp, sp, m = _polish(d, y, sy; iterations = tn.polishiterations * D)
            n += m
            if isless(sp, sb)
                xb, sb = yp, sp
            end
        end
        better = sb[1] == 0 && sb[2] < s[2] * (1 - 1e-9)
        better || break
        x, s = xb, sb
    end
    return x, s, n
end

# --- The rounding --------------------------------------------------------------------------------

# Starts at the best: their values within 0.01% of it (relative; the printout counts them the same
# way), or the best itself where nothing is feasible.
_atbest(s, b) = s == b || (s[1] == 0 && b[1] == 0 && s[2] - b[2] <= 1e-4 * abs(b[2]))

# The best rounding of several protocols (the starts at the best, the best start first): each
# rounded as `_rounded` rounds, the one that scores best kept, the first on a tie. Starts that
# reach the same optimum stop at protocols that differ in their last digits, and the grid point
# each rounds to can differ. One rounding per such start, at most 2^D evaluations each.
function _bestrounded(d, xs, round)
    xr, sr, n = _rounded(d, xs[1], round)
    for x in xs[2:end]
        y, s, m = _rounded(d, x, round)
        n += m
        if isless(s, sr)
            xr, sr = y, s
        end
    end
    return xr, sr, n
end

# The values rounded to `step` (the ms): of the ways to round each one down or up, the one that
# scores best (all 2^D of them up to D = 12 variables), then single steps up or down while one
# improves. Not the nearest step: at a minimax optimum the worst scenarios tie, and rounding each
# value to the nearest step can raise one of them. The single steps only finish the rounding: a
# step counts when it improves by 1e-9 (relative) or more, at most 100 passes, so that a step
# fine for its value (the default 0.001 on an offset in Hz) cannot crawl.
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

    # every way to round down or up (bit j of `bits` set: value j up)
    if D <= 12
        y = similar(x)
        for bits in 0:(2^D - 1)
            for j in 1:D
                y[j] = isodd(bits >> (j - 1)) ? up[j] : down[j]
            end
            s = _rank(d, y)
            n += 1
            if isless(s, sbest)
                best .= y
                sbest = s
            end
        end
    end

    # then single steps up or down, while one improves by 1e-9 or more
    improves(s, b) = s[1] < b[1] || (s[1] == b[1] && s[2] < b[2] - 1e-9 * abs(b[2]))
    improved, passes = true, 0
    while improved && passes < 100
        improved = false
        passes += 1
        for j in 1:D, δ in (-1, 1)
            steps[j] === nothing && continue
            y = copy(best)
            y[j] = grid(Base.round(y[j] * k[j]) + δ, j)
            s = _rank(d, y)
            n += 1
            if improves(s, sbest)
                best = y
                sbest = s
                improved = true
            end
        end
    end
    return best, sbest, n
end

# Each value's rounding step from `round`: one number for all; for an objective of your own
# (`design(f, lower, upper)`) also one per value, `nothing` to keep that value as found.
function _roundsteps(d, round)
    D = length(d.lower)
    function step(s, j)
        s === nothing && return nothing
        good = s isa Real && isfinite(s) && s > 0
        good || throw(ArgumentError("`round`: value $j's step must be a number > 0 (or " *
                                    "nothing), got $(repr(s))"))
        return Float64(s)
    end
    round isa Real && return Union{Nothing,Float64}[step(round, j) for j in 1:D]
    pervalue = d isa VectorObjective && round isa AbstractVector && length(round) == D
    pervalue && return Union{Nothing,Float64}[step(round[j], j) for j in 1:D]
    pervaluetext = d isa VectorObjective ? ", one per value ($D)" : ""
    throw(ArgumentError("`round`: a step (one number for every value)" * pervaluetext *
                        ", or `nothing`; got $(repr(round))"))
end

# --- Display -------------------------------------------------------------------------------------

# The printed result: the best and its rounding, then how many starts reached it (within 0.01%:
# the same optimum, not a neighboring one) and, by the rule of three, how rare a better optimum
# would have to be: none of n independent starts found one, so a start finds it with probability
# below 3/n (95%); stated from 4 starts on, below which the bound says nothing.
function Base.show(io::IO, ::MIME"text/plain", r::DesignResult)
    f(x) = string(round(x; sigdigits = 6))
    n = length(r.starts)
    model = r.protocol isa MRIModel
    what = model ? "$(nameof(typeof(r.protocol))), $(nobs(r.protocol)) points" :
                   "an objective of $(length(r.x)) values"
    polished = r.fits !== nothing && r.fits.polished
    how = polished ? ", polished by fits: crlb's value " : ": value "
    print(io, "DesignResult for ", what, how, f(r.value), " (rounded: ",
          f(r.rounded_value), "); ", n, " starts, ", r.evaluations, " evaluations, ",
          string(round(r.time; sigdigits = 3)), " s")
    _showfits(io, r)

    # the starts at their best (a negative value too: a maximum, negated), and the rule of three
    best = minimum(r.starts)
    atbest = count(v -> v - best <= 1e-4 * abs(best), r.starts)
    pct = 300 / n
    percent = pct >= 10 ? string(round(Int, pct)) : string(round(pct; digits = 1))
    confidence = n >= 4 ? "; a better optimum, if any, is found by fewer than " * percent *
                          "% of starts (95% confidence)" : ""
    included = r.startincluded ? "; start 1 included the protocol given, not an independent " *
                                 "random start" : ""
    print(io, "\n  starts:   ", atbest, " of ", n, " at the best (within 0.01%)", confidence,
          included)

    # the protocol, rounded and as found: its acquisition fields, or the values x
    if model
        names = [k for k in fieldnames(typeof(r.rounded))
                 if getfield(r.rounded, k) isa AbstractVector{<:Real}]
        listing(p) = join(("$k = " * _acqvalue(getfield(p, k)) for k in names), ", ")
        print(io, "\n  rounded:  ", listing(r.rounded))
        print(io, "\n  found:    ", listing(r.protocol))
    else
        print(io, "\n  rounded:  x = ", _acqvalue(r.rounded), "\n  found:    x = ",
              _acqvalue(r.protocol))
    end
end

# One line, inside other output: the kind of protocol and its value.
Base.show(io::IO, r::DesignResult) =
    print(io, "DesignResult(", r.protocol isa MRIModel ? nameof(typeof(r.protocol)) : "values",
          ", value ", round(r.value; sigdigits = 6), ")")
