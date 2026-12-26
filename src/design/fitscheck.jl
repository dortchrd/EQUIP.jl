# =================================================================================================
# design's check by fits: crlb's protocol tried on random tissues, and polished by fits where crlb
# is wrong
#
#   1. crlb's search finds a protocol (search.jl): seconds, thousands of protocols tried
#   2. simulated fits score it on 100 random tissues within the ranges given (`_overtissues`)
#        about what crlb predicts (within 25%): crlb's protocol, confirmed
#   3. otherwise Nelder–Mead on the design's objective measured by fits (`_FitsObjective`), from
#      crlb's two best starts and four random protocols (`_polishbyfits`)
#   4. crlb's protocol and the six polished, scored on new random tissues: the best is the result
#
# Why: crlb's error is the fits' only where the fit's cost is near its quadratic, and a search on
# crlb finds protocols where it is not (a valley along kmf in a lesion; two T1s that fit a
# magnitude signal alike), because there crlb looks best. The fits measure the error itself, so
# they need not know what went wrong; but they take milliseconds a protocol where crlb takes
# microseconds, so crlb searches and the fits check.
#
# Why random tissues: the failures lie between the tissues a design is made for (T1's second
# solution shows at 0.8 s and not at 0.6, 1.3 or 2.0), and a protocol polished on some tissues
# must be judged on others. Every fit starts as `fit` starts it (`_fitstarts`).
#
# Why random protocols beside crlb's: where crlb is wrong its best protocols can be far from the
# fits' best, and Nelder–Mead finds the nearest optimum only.
# =================================================================================================

# The check: how many random tissues, the noisy copies fitted in each (more where fewer tissues
# are given, 10 000 fits in all), and how far the fits' score may pass crlb's.
const _NTISSUES = 100
const _NCOPIES = 100
const _HOLDSWITHIN = 1.25

# The polish: the fits per protocol (over all scenarios; at least 20 in each), the random
# protocols tried and how many of the best are polished, Nelder–Mead's iterations per value
# searched, and the relative spread of its scores where it stops (finer is the noise's).
const _POLISHFITS = 1000
const _NRANDOM = 300
const _NPOLISHED = 4
const _POLISHITERATIONS = 60
const _POLISHRTOL = 1e-3

# --- The check and the choice --------------------------------------------------------------------

# The result r of crlb's search, checked by fits; polished by fits where crlb does not hold. One
# seed per stage, drawn from `rng` after the search's own, so a call repeats exactly. Nothing to
# check where no protocol meets the constraints or determines the parameters.
function _checkbyfits(d::ProtocolDesign, r::DesignResult, round, rng)
    t0 = time()
    isfinite(min(r.value, r.rounded_value)) || return r
    pick = isfinite(r.rounded_value) ? r.rounded : r.protocol
    seeds = rand(rng, UInt64, 7)

    check = _overtissues(_tissues(d, Xoshiro(seeds[1])), pick, seeds[2])
    _holds(check) && return _checked(d, r, check, check, nothing, round, t0)

    # polished from several protocols; crlb's and these compared on tissues none has seen; the
    # best one's errors measured on new ones again, not those that chose it
    xs = _polishbyfits(d, r, round, Xoshiro(seeds[3]))
    protocols = [[pick]; [_sortedprotocol(d, _onstep(d, x, round)) for x in xs]]
    new = _tissues(d, Xoshiro(seeds[4]))
    scores = [_overtissues(new, p, seeds[5]) for p in protocols]
    best = argmin(eachindex(scores)) do i
        i > 1 && _toogood(scores[i].value, scores[i].crlb) ? Inf : scores[i].value
    end
    final = _overtissues(_tissues(d, Xoshiro(seeds[6])), protocols[best], seeds[7])
    return _checked(d, r, check, final, best == 1 ? nothing : xs[best - 1], round, t0)
end

# crlb holds: the fits' score at most 25% above its prediction. Its own failures are far past it.
_holds(s) = isfinite(s.crlb) && s.value <= _HOLDSWITHIN * s.crlb

# A score by fits far below crlb's (errors less than a third of its; crlb's infinite where the
# data do not determine the parameters): the data say so little that the fits stay near their
# start, which scores well where the start is near the truth. Not a better protocol.
_toogood(value, crlb) = !(value >= crlb / 10)

# The result with the fits' findings: crlb's protocol (x nothing), or the one polished to x.
function _checked(d, r, check, final, x, round, t0)
    fits = (; polished = x !== nothing, final..., pick = (value = check.value, crlb = check.crlb))
    _warnunmeasured(d, final)
    seconds = r.time + time() - t0
    if x === nothing
        return DesignResult(r.protocol, r.value, r.rounded, r.rounded_value, r.x, r.starts,
                            r.startprotocols, r.startincluded, r.evaluations, seconds, d, fits)
    end
    p, pr = _sortedprotocol(d, x), _sortedprotocol(d, _onstep(d, x, round))
    return DesignResult(p, _objective(d, p), pr, _objective(d, pr), x, r.starts,
                        r.startprotocols, r.startincluded, r.evaluations, seconds, d, fits)
end

# A weighted quantity with an error of 100% or more, by the fits or by crlb: an estimate no
# better than reporting 0 everywhere, whatever the protocol's score says.
function _warnunmeasured(d, s)
    percent(e) = isfinite(e) ? "$(_percent(e))%" : "not finite"
    weights = _weightsbyname(d)
    for (q, w) in pairs(weights)
        worst = max(s.errors[q], s.crlberrors[q])
        (iszero(w) || worst < 1) && continue
        @warn "design: the best protocol found does not measure `$q` over these tissues: its " *
              "error is $(percent(s.errors[q])) by fits and $(percent(s.crlberrors[q])) by " *
              "crlb (100% is what reporting 0 would give). It needs more points, a higher SNR " *
              "or another parameter fixed; or give `$q` the weight 0."
    end
    return nothing
end

# Every scenario's weights by name, free parameters and derived quantities.
_weightsbyname(d::ProtocolDesign) = merge(map(_namedweights, d.groups)...)

# --- Random tissues, and a protocol's score over them --------------------------------------------

# The tissues a protocol is scored on, each a design of one scenario: `_NTISSUES` at random within
# the ranges given (each one of the scenarios, its varied values drawn anew, uniformly), or
# without ranges the scenarios themselves.
function _tissues(d::ProtocolDesign, rng)
    isempty(d.ranges) && return [_onetissue(d, i, s) for (i, s) in enumerate(d.scenarios)]
    held = _following(d)
    return map(1:_NTISSUES) do _
        i = rand(rng, eachindex(d.scenarios))
        θ = map(((lo, hi),) -> lo + rand(rng) * (hi - lo), d.ranges)
        _onetissue(d, i, _moved(d.scenarios[i], θ, held))
    end
end

# The design for one tissue s, scored as d scores its scenario i.
function _onetissue(d, i, s)
    data = d.given.simulate_with
    simulate_with = data isa AbstractVector ? data[i] : data
    return ProtocolDesign(d.model, s; d.given..., simulate_with, aggregate = only)
end

# The ranges' parameters the fits hold at each tissue's own true value (B1 from a map): fixed at
# the truth in every scenario. One fixed at the same value throughout is an assumption instead,
# wrong in most tissues, and stays.
function _following(d)
    atruth(n) = s -> s.roles[n] isa Fixed && s.roles[n].value == s.truth[n]
    return filter(n -> all(atruth(n), d.scenarios), keys(d.ranges))
end

# Scenario s with other true values θ, its fit unchanged but for the parameters `held` at them.
function _moved(s::Scenario, θ, held)
    truth = merge(s.truth, θ)
    roles = merge(s.roles, map(Fixed, NamedTuple{held}(θ)))
    return _checked_scenario(s.model, truth, _resolve_ties(map(_tie, truth)), roles, s.starts,
                             keys(s.roles), s.weights, truth, s.likelihood, s.method)
end

# Protocol p over the tissues: its mean score by fits and by crlb (as `d(p)`, × the scan time),
# and each estimated quantity's relative error by both (root mean square over the tissues). The
# same seed gives every protocol the same noise.
function _overtissues(tissues, p, seed)
    n = max(_NCOPIES, cld(_NTISSUES * _NCOPIES, length(tissues)))
    seeds = rand(Xoshiro(seed), UInt64, length(tissues))
    mcs = [montecarlo(t, p; n, rng = Xoshiro(s)) for (t, s) in zip(tissues, seeds)]
    value = mean(mc.value for mc in mcs)
    crlb = mean(t(p) for t in tissues)

    names = union((keys(_weightsbyname(t)) for t in tissues)...)
    results = [only(mc.results) for mc in mcs]
    rms(errors, q) = sqrt(mean(abs2, (e[q] for e in errors if haskey(e, q))))
    byname(errors) = NamedTuple(q => rms(errors, q) for q in names)
    return (; value = isnan(value) ? Inf : value, crlb,
            errors = byname([res.relrmse for res in results]),
            crlberrors = byname([res.crlb.relrmse for res in results]), tissues = length(tissues))
end

# --- The polish by fits --------------------------------------------------------------------------

# The design's objective at the values x measured by n fits a scenario, for the search's
# Nelder–Mead: x on the rounding step, so that what is scored is what the scanner plays, and the
# same noise for every protocol, so that the polish compares protocols and not noise. Not
# thread-safe, as the design (its crlb's buffers): each task has a copy.
struct _FitsObjective{D<:ProtocolDesign,R}
    design::D
    lower::Vector{Float64}
    upper::Vector{Float64}
    round::R                       # the rounding step, or nothing
    n::Int
    seed::UInt64
end

# For the design d: `_POLISHFITS` fits a protocol, shared among its scenarios
_FitsObjective(d::ProtocolDesign, round, seed) =
    _FitsObjective(d, d.lower, d.upper, round, max(20, cld(_POLISHFITS, length(d.scenarios))), seed)

# (how much the constraints are broken, the score by fits), as the search compares protocols;
# one that breaks a constraint, or determines nothing by crlb, is not fitted; and one that scores
# too well for what crlb says it measures (`_toogood`) is refused, or the polish would seek them.
function _rank(o::_FitsObjective, x::AbstractVector{<:Real})
    d = o.design
    p = _sortedprotocol(d, _onstep(d, x, o.round))
    v = _constraintviolation(d, p)
    v > 0 && return (v, Inf)
    crlb = d(p)
    isfinite(crlb) || return (0.0, Inf)
    y = montecarlo(d, p; n = o.n, rng = Xoshiro(o.seed)).value
    return (0.0, _toogood(y, crlb) ? Inf : y)
end

# With a copy of the design: a task's own
Base.copy(o::_FitsObjective) =
    _FitsObjective(copy(o.design), o.lower, o.upper, o.round, o.n, o.seed)

# x with each value at the nearest rounding step, within the bounds.
_onstep(d, x, ::Nothing) = clamp.(x, d.lower, d.upper)
_onstep(d, x, step::Real) = clamp.(round.(x .* inv(step)) ./ inv(step), d.lower, d.upper)

# The protocols polished by fits, as values x: from crlb's two best starts, and from the best by
# fits of `_NRANDOM` random protocols. Each a task.
function _polishbyfits(d::ProtocolDesign, r::DesignResult, round, rng)
    o = _FitsObjective(d, round, rand(rng, UInt64))
    rankof(xs) = fetch.([Threads.@spawn _rank(copy(o), x) for x in xs])
    random = _randomvalues(d, rng)
    best = partialsortperm(rankof(random), 1:min(_NPOLISHED, length(random)))
    xs = [_twostarts(d, r); random[best]]

    iterations = _POLISHITERATIONS * length(d.lower)
    polish(o, x) = first(_polish(o, x, _rank(o, x); iterations, rtol = _POLISHRTOL))
    return fetch.([Threads.@spawn polish(copy(o), x) for x in xs])
end

# crlb's best start, and the best of the others that found another protocol (within 0.01% of its
# value they found the same); the best alone where none did.
function _twostarts(d, r)
    order = sortperm(r.starts)
    best = r.starts[order[1]]
    second = findfirst(i -> r.starts[i] - best > 1e-4 * abs(best) && isfinite(r.starts[i]), order)
    kept = second === nothing ? order[1:1] : order[[1, second]]
    return [_valuesof(d, r.startprotocols[i]) for i in kept]
end

# Random protocols that meet the constraints, up to `_NRANDOM`: each value uniform in its log
# where its bounds allow (a TI of 0.01 to 10 s: as many below 0.3 s as above), else uniform. At
# most 100 times as many are drawn, where the constraints refuse most.
function _randomvalues(d, rng)
    function value(lo, hi)
        u = rand(rng)
        return lo > 0 ? lo * (hi / lo)^u : lo + u * (hi - lo)
    end
    xs = Vector{Float64}[]
    for _ in 1:(100 * _NRANDOM)
        length(xs) == _NRANDOM && break
        x = map(value, d.lower, d.upper)
        _constraintviolation(d, _sortedprotocol(d, x)) > 0 || push!(xs, x)
    end
    return xs
end

# --- Display -------------------------------------------------------------------------------------

# What the fits said, in `show` of a DesignResult (search.jl): whether crlb's protocol was
# confirmed or polished, the scores, every estimated quantity's error, and the tissues.
_showfits(io::IO, r::DesignResult{<:Any,<:VectorObjective}) = nothing
function _showfits(io::IO, r::DesignResult)
    f = r.fits
    f === nothing && return nothing
    short(x) = string(round(x; sigdigits = 3))
    off = short(f.pick.value / f.pick.crlb)
    wrong = "crlb's protocol scored $(short(f.pick.value)), $off times what crlb predicts; "
    verdict = f.polished ? wrong * "polished by fits: $(short(f.value))" :
              _holds(f.pick) ? "crlb's protocol, confirmed: score $(short(f.value)) (crlb " *
                               "predicts $(short(f.crlb)))" :
              wrong * "polishing by fits found none better"
    errors = join(("$q $(_percent(e))%" for (q, e) in pairs(f.errors) if isfinite(e)), ", ")
    ranges = join(("$n $(short(lo)) to $(short(hi))" for (n, (lo, hi)) in pairs(r.design.ranges)),
                  ", ")
    given = f.tissues == 1 ? "the one given" : "the $(f.tissues) given"
    hint = r.design.given.simulate_with === nothing ?
           " (give ranges, `vary` in `scenarios`, to check the tissues between)" : ""
    tissues = isempty(ranges) ? given * hint : "$(f.tissues) at random, $ranges"
    print(io, "\n  by fits:  ", verdict, "\n  errors:   ", errors, "\n  tissues:  ", tissues)
end

# A relative error as a percentage: whole from 10% up, two digits below.
_percent(e) = e >= 0.1 ? string(round(Int, 100e)) : string(round(100e; sigdigits = 2))
