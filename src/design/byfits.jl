# =================================================================================================
# design(d; by): crlb's search, and where crlb does not hold at its pick, protocols judged by fits
#
#   by = :crlb   crlb's search (search.jl)
#   by = :auto   the same, then its pick by fits (10 000 a scenario): where every weighted
#                quantity's verdict holds, that pick. Else
#                  1. crlb's search with the profile condition (profile = 0.5)
#                  2. its starts' protocols by fits: the best, auto's choice
#                  3. that one refined: Nelder–Mead on the objective measured by n fits a
#                     scenario, the same noise for every protocol (`_FitsObjective`); rounded by it
#                  4. the candidates (crlb's pick, auto's choice, the refined) checked on new
#                     noise, each by its worst: crlb finite; the timings moved; the fit's starts
#                     moved (`_checks`). The least wins.
#   by = :fits   as :auto, and differential evolution and Nelder–Mead on the objective by fits,
#                from the template, two starts; their protocols checked with the others
#
# Why: crlb is a fit's error only where the fit's cost is near its quadratic, and a search on it
# finds protocols where it is not (a valley along kmf in a lesion: crlb 0.7, the fits 51.7). The
# fits measure what crlb predicts, at milliseconds a protocol against microseconds, so crlb
# searches and the fits check it, and judge only where it fails. Searches by fits can find
# protocols that work only for the fit they searched with: a repeated point the data cannot
# resolve, a timing on the good side of a cliff, a start at the true value. The three checks
# caught each such protocol found, and passed the genuine ones (docs/decisions.md, 2026-12-24;
# bench/design/auto/).
# =================================================================================================

# The fits a scenario where a protocol is checked or chosen, and the factor its fit's starts are
# moved by in the check.
const _CHECKFITS = 10_000
const _STARTSMOVED = 1.3

"""
    design(d::ProtocolDesign; by = :auto, n = 1000, timelimit = 7200, starts = 8, rng,
           popsize, generations = 1000, polish = true, round = 0.001, includeprotocol = false,
           tuning) -> DesignResult
    design(m, scenarios; snr, acquisition, scantime, ..., by, starts, rng, ...) -> DesignResult

Search the protocol that minimizes the objective `d` ([`ProtocolDesign`](@ref)) within its
bounds and constraints: differential evolution, then Nelder–Mead from its best point, from
`starts` independent starts on Julia's threads (start Julia with `-t auto`), each from random
protocols within the bounds: the protocol given to `d` sets the number of points and the fields
not optimized, and its optimized values are not used (unless `includeprotocol`). In one call,
`design(m, scenarios; ...)` makes the objective first: the keywords of
[`ProtocolDesign`](@ref) and the search's together, as `fit(m, data)` is `init` then `fit!`.

crlb's errors are the fits' only where the fit's cost is near its quadratic, and a search on crlb
finds protocols where it is not: for SIR's PSR in a lesion with kmf free (5 points), crlb's
optimum scored 0.7 by crlb and 51.7 by fits (relative MSE × T). So by default the protocol found
is checked by fits, and where crlb does not hold there or the protocol fails a check, chosen and
refined by fits (`by`).

- `by`: how protocols are judged.
  - `:auto` (default): crlb's search, then its pick (rounded) by 10 000 fits a scenario, with
    `d`'s `noise`, and checked (below). Where crlb holds there (every weighted quantity's verdict
    `:holds` in every scenario, [`montecarlo`](@ref); a derived quantity's `:options` too, with
    Gaussian noise: the draws its score has) and the pick passes the checks, that pick, seconds
    later (about 10% more than the search, SIR's four tissues). Where not: crlb's search again
    with the profile condition (`profile = 0.5`, unless `d` has one or weights a derived
    quantity), its starts' protocols chosen by fits, the one chosen refined by Nelder–Mead on
    the objective measured by fits and rounded by it, and the candidates (crlb's pick, the one
    chosen, the refined) checked (below): minutes. In the lesion, 3.5 chosen, 1.4 refined.
  - `:crlb`: crlb's search alone (seconds), as before `by`; `montecarlo(r)` chooses among its
    starts by fits.
  - `:fits`: as `:auto`, and differential evolution and Nelder–Mead on the objective measured by
    fits, from the template, two starts (start 1's population includes the template), each
    rounded by fits and checked with the others: hours. Where crlb failed it found 1.33 (the
    lesion, against 1.4 by `:auto`) and 1.32 (four tissues, kmf free); where crlb held, nothing
    better (docs/decisions.md).
- The checks, on noise new to every search, 10 000 fits a scenario, the same for every
  candidate: crlb finite (the protocol can determine the parameters); every timing moved by up
  to half the rounding step (12 copies, those within the constraints; with `round = nothing`,
  by up to 0.05% of each value); the fit's starts moved, ×1.3, or ÷1.3 where that would leave
  the bounds (a start at the true value, which a real fit does not have, can hold a fit the data
  cannot). A candidate scores the worst of its value and these (`Inf` where not identifiable),
  and the least wins: a search by fits can find protocols that only work for the fit it
  searched with, and each check caught some. A candidate passes where none takes its value past
  twice; where the one returned does not, a warning says so (every one compared failed: the
  scenarios may not span the tissues, nor the fit's start differ from their truths).
- `n`: the fits a scenario per protocol in the refinement and the search by fits (1000: their
  noise moves a score by about 5%; the same noise for every protocol, so the comparison of two
  protocols is finer than that).
- `timelimit` (s): every search stops by then (counted from the call), with the best it has
  found; the checks then run, a fixed number of fits. A search it stopped depends on the
  machine's speed.
- `starts`: crlb's search's independent starts, run on Julia's threads (more threads: sooner,
  the same answer). If none of n starts found a better optimum than the best, a better one (if
  any) is one that fewer than 3 in n starts find (95% confidence, the rule of three): more
  starts, more certainty.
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
using Random                   # MersenneTwister
ss = scenarios(QMTSIR, (:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion); kmf = 12.5)
m = QMTSIR(; SIR_4POINT..., magnitude = false)
d = ProtocolDesign(m, ss; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                   scantime = m -> sum(m.TI .+ m.TD .+ 0.3), constraints = m -> m.TI .+ m.TD .- 0.5)
r = design(d; starts = 24, rng = MersenneTwister(1))
r.by                           # :crlb: crlb holds at its pick
r.protocol, r.value            # the best protocol and its Eq. 5
r.rounded, r.rounded_value     # rounded to the ms
r.fits.value                   # the same by fits
```
"""
function design(d::ProtocolDesign; by::Symbol = :auto, n::Integer = 1000,
                timelimit::Real = 7200, starts::Integer = 8,
                rng::AbstractRNG = Random.default_rng(),
                popsize::Integer = 10 * length(d.lower), generations::Integer = 1000,
                polish::Bool = true, round = _defaultround(d), includeprotocol::Bool = false,
                tuning = (;))
    by in (:auto, :crlb, :fits) || throw(ArgumentError("`by`: :auto (crlb's search, its pick " *
        "checked by fits), :crlb (crlb's search alone) or :fits (a search by fits too); got " *
        "$(repr(by))"))
    n >= 2 || throw(ArgumentError("`n`: the fits a scenario per protocol scored, at least 2; " *
                                  "got $n"))
    timelimit > 0 || throw(ArgumentError("`timelimit`: seconds, > 0; got $timelimit"))
    t0 = time()
    search = (; starts, popsize, generations, polish, round, includeprotocol, tuning,
              deadline = t0 + Float64(timelimit))
    r = _search(d; rng, search..., warn = by === :crlb)
    by === :crlb && return r
    return _byfits(d, r, by, n, rng, search, t0)
end

# After crlb's search r: its pick by fits and the checks, and where crlb does not hold there or
# the pick fails a check (or with `by = :fits`), the stages by fits (the header). One seed per
# stage from `rng`, drawn in a fixed order, so a call repeats exactly (unless `timelimit` stopped
# a search).
function _byfits(d, r, by, n, rng, search, t0)
    seed = (final = rand(rng, UInt64), profile = rand(rng, UInt64), choice = rand(rng, UInt64),
            search = rand(rng, UInt64), starts = rand(rng, UInt64), moved = rand(rng, UInt64))
    final(p) = montecarlo(d, p; n = _CHECKFITS, rng = Xoshiro(seed.final))

    # crlb's pick, rounded (as found where rounding leaves crlb nothing to score); nothing to
    # check where the search found no protocol within the constraints
    pick = isfinite(r.rounded_value) ? r.rounded : r.protocol
    isfinite(_objective(d, pick)) || return r
    check = final(pick)
    checks, m = _checks(d, pick, check, search.round, seed)
    candidates = Any[(stage = :crlb, protocol = pick, found = r.protocol, x = r.x, fits = check,
                      checks = checks)]
    scored = 1 + m
    holds = isempty(_notholding(d, check)) && _passes(candidates[1])
    holds && by === :auto && return _result(d, r, r, candidates, 1, scored, t0)

    o = _FitsObjective(d, n, seed.search)
    tn = _tuning(search.tuning)
    deadline = search.deadline
    # a candidate from the values x found by a stage: rounded by fits, as crlb's pick is by crlb;
    # and the protocols the rounding scored
    function candidate(stage, x)
        xr, _, m = search.round === nothing ? (x, nothing, 0) :
                                              _rounded(o, x, search.round, deadline)
        c = (stage = stage, protocol = _sortedprotocol(d, xr), found = _sortedprotocol(d, x),
             x = x, fits = nothing, checks = nothing)
        return c, m
    end

    # crlb does not hold at its pick, or the pick fails a check: crlb's search with the profile
    # condition, its starts chosen by fits on shared noise, the one chosen refined by fits
    rs = r
    if !holds
        if _canprofile(d)
            rs = _search(_withprofile(d, 0.5); rng = Xoshiro(seed.profile), search...,
                         warn = false)
        end
        values = [montecarlo(d, p; n = _CHECKFITS, rng = Xoshiro(seed.choice)).value
                  for p in rs.startprotocols]
        scored += length(values)
        if any(isfinite, values)
            x0 = _valuesof(d, rs.startprotocols[argmin(values)])
            x1, _, m = _polish(o, x0, _rank(o, x0); iterations = tn.polishiterations * length(x0),
                               deadline)
            scored += m + 1
            for (stage, x) in ((:auto, x0), (:refined, x1))
                c, m = candidate(stage, x)
                scored += m
                push!(candidates, c)
            end
        end
    end

    # The search by fits: two starts as tasks, from the template, no rearrangement step (it moves
    # points onto each other, and a repeated point is what gamed the fits in the measurements)
    if by === :fits
        D = length(d.lower)
        seeds = rand(Xoshiro(seed.starts), UInt64, 2)
        tnf = merge(tn, (rearrange = false,))
        tasks = [Threads.@spawn _onestart(o, Xoshiro(seeds[i]), i == 1 ? _start(d) : nothing,
                                          10 * D, 1000, true, tnf, deadline) for i in 1:2]
        for t in fetch.(tasks)
            c, m = candidate(:fits, t.x)
            scored += t.evaluations + m
            push!(candidates, c)
        end
    end

    # Every candidate checked on the same new noise as crlb's pick above; the least worst
    # chosen, then the least value, then the first
    checked = Any[candidates[1]]
    for c in candidates[2:end]
        fits = final(c.protocol)
        checks, m = _checks(d, c.protocol, fits, search.round, seed)
        scored += 1 + m
        push!(checked, merge(c, (fits = fits, checks = checks)))
    end
    i = argmin([(c.checks.worst, c.fits.value) for c in checked])
    _checkchosen(checked[i])
    return _result(d, r, rs, checked, i, scored, t0)
end

# A value as the printout and the warnings give it: three digits.
_short(x) = string(round(x; sigdigits = 3))

# A candidate passes the checks where none takes its value past twice: a 40% larger error (the
# value a relative MSE), far beyond the scores' noise between seeds (±8%).
_passes(c) = c.checks.worst <= 2 * c.fits.value

# The least worst can still fail the checks: say so, as it does not show in the value.
function _checkchosen(c)
    ch = c.checks
    _passes(c) && return nothing
    why = !ch.identifiable ? "crlb cannot identify the model from it" :
          ch.moved[2] > 2 * c.fits.value ?
          "with every timing moved within half the rounding step its value reaches " *
          "$(_short(ch.moved[2]))" :
          "with the fit's starts moved ×$(_STARTSMOVED) its value reaches " *
          "$(_short(ch.startsmoved)): the fits find another solution unless they start near " *
          "the truth, as they will in tissues outside the scenarios"
    @warn "design: every protocol compared fails a check, the one returned too (by fits " *
          "$(_short(c.fits.value))): $why. Add scenarios spanning the tissues expected, or " *
          "check the protocol with `montecarlo` on tissues and starts of your own."
    return nothing
end

# The result: candidate i chosen, `by` its stage; the starts of the crlb search it came from (rs,
# the one the fits chose among, for :auto and :refined); every search's evaluations and the
# protocols scored by fits.
function _result(d, r, rs, candidates, i, scored, t0)
    c = candidates[i]
    from = c.stage in (:auto, :refined) ? rs : r
    evaluations = r.evaluations + (rs === r ? 0 : rs.evaluations) + scored
    shown = Any[(; c.stage, c.protocol, c.fits, c.checks) for c in candidates]
    return DesignResult(c.found, _objective(d, c.found), c.protocol, _objective(d, c.protocol),
                        c.x, from.starts, from.startprotocols, from.startincluded, evaluations,
                        time() - t0, d, c.stage, c.fits, c.checks, shown)
end

# --- crlb's verdict at its pick ------------------------------------------------------------------

# The weighted quantities whose crlb does not hold by the fits mc (`montecarlo(d, p)`), each
# (scenario, name, verdict): crlb holds where there are none. A free parameter's verdict must be
# :holds; a derived quantity's :options counts too with Gaussian noise (the draws its score has).
function _notholding(d::ProtocolDesign, mc)
    out = Tuple{Int,Symbol,Symbol}[]
    for g in d.groups, k in g.index
        res = mc.results[k]
        quantities = g.derived === nothing ? () : keys(g.derived.weights)
        for (q, w) in pairs(_namedweights(g))
            iszero(w) && continue
            v = res.verdict[q]
            drawn = v === :options && q in quantities && res.noise === :gaussian
            v === :holds || drawn || push!(out, (k, q, v))
        end
    end
    return out
end

# --- The objective by fits, for the search (search.jl's methods for it) --------------------------

# The design's objective at the values x measured by n fits a scenario, on the same noise for
# every protocol (`seed`): the search compares protocols, not noise draws. Feasibility first, as
# crlb's (`_rank`); a protocol that breaks a constraint is not fitted.
struct _FitsObjective{D<:ProtocolDesign}
    design::D
    lower::Vector{Float64}
    upper::Vector{Float64}
    n::Int
    seed::UInt64
end
# From the design: its bounds, n fits a scenario, the noise's seed.
_FitsObjective(d::ProtocolDesign, n, seed) = _FitsObjective(d, d.lower, d.upper, Int(n), seed)

# (how much the constraints are broken, the objective by fits), NaN read as Inf. The protocol
# with plain vectors, as `montecarlo` fits it; only read from d, so tasks can share it.
function _rank(o::_FitsObjective, x::AbstractVector{<:Real})
    d = o.design
    p = _sortedprotocol(d, x)
    v = _constraintviolation(d, p)
    v > 0 && return (v, Inf)
    y = _montecarlo(d, p, d.scenarios; noise = d.noise, n = o.n, rng = Xoshiro(o.seed)).value
    return (0.0, isnan(y) ? Inf : y)
end

# --- The checks ----------------------------------------------------------------------------------

# Protocol p's checks, on the final noise (`fits` its value there): crlb finite, the value with
# the timings moved and with the fit's starts moved, and the worst of these; and the protocols
# scored by fits for them.
function _checks(d, p, fits, round, seed)
    identifiable = _identifiable(d, p)
    moved = _movedvalues(d, p, round, seed)
    ss = [_startsmoved(s) for s in d.scenarios]
    startsmoved = _montecarlo(d, p, ss; noise = d.noise, n = _CHECKFITS,
                              rng = Xoshiro(seed.final)).value
    worst = identifiable ? max(fits.value, maximum(moved; init = -Inf), startsmoved) : Inf
    checks = (; identifiable, moved = isempty(moved) ? (NaN, NaN) : extrema(moved),
              startsmoved, worst)
    return checks, length(moved) + 1
end

# Whether crlb is finite in every scenario under p: the data determine the parameters (two
# points the same, or three echo times for four parameters, do not). Within the constraints
# only (else crlb is not computed). The scenarios' values come before the profile condition is
# asked, so it does not count here.
function _identifiable(d::ProtocolDesign, p)
    _constraintviolation(d, p) > 0 && return false
    _rank(d, p)
    return all(isfinite, d.values)
end

# p's value by fits with every timing moved by up to half the rounding step (`round`; without
# one, 0.05% of each value), 12 copies, the same moves for every candidate (`seed.moved`); the
# copies that break a constraint are left out. A protocol on the good side of a cliff in its
# timings (a start grid that moves with them, a point at the edge of a fit's reach) scores far
# worse a fraction of a step away, as the scanner's timings will be.
function _movedvalues(d, p, round, seed)
    x = _valuesof(d, p)
    step = round === nothing ? 1e-3 .* abs.(x) : fill(Float64(round), length(x))
    rng = Xoshiro(seed.moved)
    values = Float64[]
    for _ in 1:12
        y = clamp.(x .+ step .* (rand(rng, length(x)) .- 0.5), d.lower, d.upper)
        q = _sortedprotocol(d, y)
        _constraintviolation(d, q) > 0 && continue
        push!(values, montecarlo(d, q; n = _CHECKFITS, rng = Xoshiro(seed.final)).value)
    end
    return values
end

# Scenario s with its fit's starts moved, ×1.3: a number, a BestOf's values and a start computed
# from the acquisition; ÷1.3 where ×1.3 would leave the parameter's bounds (Sf's −0.95 ×1.3 is past
# −1.2: a start on a bound is one no fit makes, and its failures are not the protocol's); a start
# from the data (`:scale`, `:data`, `:loglinear`) stays. The starts taken from the truth become
# numbers like the others (no `attruth`), so they move too: a fit started at the true value is
# held there where the data cannot, which a real fit's start is not.
function _startsmoved(s::Scenario)
    roles = map(r -> _movedrole(r, _STARTSMOVED), s.roles)
    return Scenario(s.model, s.truth, roles, s.starts, s.wrong, (), s.weights, s.given,
                    s.likelihood, s.method)
end
# A role with its start moved by f: a Fixed held; a Free's start moved within its bounds.
_movedrole(r, f) = r
function _movedrole(r::Free, f)
    lo, hi = something(r.lower, -Inf), something(r.upper, Inf)
    return Free(start = _movedstart(r.start, f, lo, hi), lower = r.lower, upper = r.upper)
end
# A start moved: a number ×f, or ÷f where ×f is outside [lo, hi]; each of a BestOf's values so;
# a computed start once computed; one from the data as it is.
_movedstart(s::Real, f, lo, hi) = lo <= f * s <= hi ? f * s : clamp(s / f, lo, hi)
_movedstart(s::BestOf, f, lo, hi) = BestOf([_movedstart(v, f, lo, hi) for v in s.values])
_movedstart(s::Function, f, lo, hi) = m -> _movedstart(s(m), f, lo, hi)
_movedstart(s, f, lo, hi) = s

# --- Display -------------------------------------------------------------------------------------

# What the fits said, in `show` of a DesignResult (search.jl): crlb's verdict at its pick and,
# where the fits chose, every candidate's value and worst under the checks, then the chosen one's
# checks.
function _showfits(io::IO, r::DesignResult)
    r.fits === nothing && return nothing
    f = _short
    crlbpick = r.candidates[1].fits
    off = _notholding(r.design, crlbpick)
    several = length(r.design.scenarios) > 1
    what(k, q, v) = "$q $v" * (several ? " (scenario $k)" : "")
    verdict = !isempty(off) ?
              "does not hold at its pick: " * join((what(o...) for o in first(off, 3)), ", ") *
              (length(off) > 3 ? ", ..." : "") :
              _passes(r.candidates[1]) ? "holds at its pick" :
              "holds at its pick, which fails a check"
    print(io, "\n  crlb:     ", verdict, "; by fits ", f(crlbpick.value), " (", _CHECKFITS,
          " a scenario)")
    names = (crlb = "crlb's pick", auto = "auto's choice", refined = "refined",
             fits = "search by fits")
    function entry(c)
        worst = c.checks.identifiable ? "worst " * f(c.checks.worst) : "not identifiable"
        chosen = c.protocol === r.rounded ? ", chosen" : ""
        return names[c.stage] * " " * f(c.fits.value) * " (" * worst * chosen * ")"
    end
    length(r.candidates) > 1 &&
        print(io, "\n  compared: ", join((entry(c) for c in r.candidates), ", "))
    c = r.checks
    lo, hi = c.moved
    moved = isnan(lo) ? "no copy within the constraints" : f(lo) * "–" * f(hi)
    print(io, "\n  checks:   ", c.identifiable ? "identifiable" : "not identifiable",
          "; timings moved ", moved, "; starts moved ×", _STARTSMOVED, " ", f(c.startsmoved))
end
