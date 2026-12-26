# =================================================================================================
# design's check by fits: crlb's protocol tried on the tissues given and on random ones between
# them, and polished by fits where crlb is wrong
#
#   1. crlb's search finds a protocol (search.jl): seconds, thousands of protocols tried
#   2. simulated fits score it (`_scorebyfits`) as the design's objective does (its aggregate,
#      the worst tissue by default): on the tissues given, and on 100 random ones within their
#      ranges
#        about what crlb predicts (within 25%): crlb's protocol, confirmed
#   3. otherwise Nelder–Mead on the design's objective measured by fits (`_FitsObjective`), from
#      crlb's two best starts and four random protocols (`_polishbyfits`)
#   4. crlb's protocol and the six polished, scored again on new random tissues: the lowest score
#      is the result, its worst tissue shown
#
# Why: crlb's error is the fits' only where the fit's cost is near its quadratic, and a search on
# crlb finds protocols where it is not (a valley along kmf in a lesion; two T1s that fit a
# magnitude signal alike), because there crlb looks best. The fits measure the error itself, so
# they need not know what went wrong; but they take milliseconds a protocol where crlb takes
# microseconds, so crlb searches and the fits check.
#
# Why both sets of tissues: a lesion at a corner of the ranges can fail alone, and random tissues
# hardly ever fall on a corner; and T1's second solution shows between the tissues given (at
# 0.8 s, not at 0.6, 1.3 or 2.0). Why the design's own aggregate: a mean over the range hides
# both, and trades the tissue the search protected for a better average.
#
# Why 25%: crlb's protocol is the best there is by crlb, and fits seldom do better than crlb, so
# how far the fits' score passes crlb's is about the most that polishing could gain.
#
# Why random protocols beside crlb's: where crlb is wrong its best protocols can be far from the
# fits' best, and Nelder–Mead finds the nearest optimum only. Every fit starts as `fit` starts it
# (`_fitstarts`).
# =================================================================================================

# The check: how many random tissues, the noisy copies fitted in each, the fits shared among the
# tissues given (at least as many copies in each), and how far the fits' score may pass crlb's.
const _NTISSUES = 100
const _NCOPIES = 100
const _GIVENFITS = 10_000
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
    seeds = rand(rng, UInt64, 8)

    between = _randomtissues(d, Xoshiro(seeds[1]))
    check = _scorebyfits(d, between, pick, seeds[2])
    if _holds(check)
        worst = _worsttissue(d, between, check, pick, seeds[8])
        return _checked(d, r, check, check, worst, nothing, round, t0)
    end

    # polished from several protocols; crlb's and these compared on tissues none has seen; the
    # best one's errors measured on new ones again, not those that chose it
    xs = _polishbyfits(d, r, round, Xoshiro(seeds[3]))
    protocols = [[pick]; [_sortedprotocol(d, _onstep(d, x, round)) for x in xs]]
    between = _randomtissues(d, Xoshiro(seeds[4]))
    best = _best([_scorebyfits(d, between, p, seeds[5]) for p in protocols])
    between = _randomtissues(d, Xoshiro(seeds[6]))
    final = _scorebyfits(d, between, protocols[best], seeds[7])
    worst = _worsttissue(d, between, final, protocols[best], seeds[8])
    return _checked(d, r, check, final, worst, best == 1 ? nothing : xs[best - 1], round, t0)
end

# crlb holds: the fits' score at most 25% above its prediction. Its own failures are far past it.
_holds(s) = s.ratio <= _HOLDSWITHIN

# The protocol with the lowest score: crlb's (the first), or one polished, if not `_toogood`.
_best(scores) = argmin(eachindex(scores)) do i
    s = scores[i]
    i > 1 && _toogood(s.value, s.crlb) ? Inf : s.value
end

# A score by fits far below crlb's (errors less than a third of its; crlb's infinite where the
# data do not determine the parameters): the data say so little that the fits stay near their
# start, which scores well where the start is near the truth. Not a better protocol.
_toogood(value, crlb) = !(value >= crlb / 10)

# The result with the fits' findings: crlb's protocol (x nothing), or the one polished to x.
function _checked(d, r, check, final, worst, x, round, t0)
    fits = (; polished = x !== nothing, final.value, final.crlb, final.errors, final.crlberrors,
            final.tissues, worst, pick = (; check.value, check.crlb, check.ratio))
    _warnunmeasured(d, fits, final.given, argmax(final.values))
    seconds = r.time + time() - t0
    if x === nothing
        return DesignResult(r.protocol, r.value, r.rounded, r.rounded_value, r.x, r.starts,
                            r.startprotocols, r.startincluded, r.evaluations, seconds, d, fits)
    end
    p, pr = _sortedprotocol(d, x), _sortedprotocol(d, _onstep(d, x, round))
    return DesignResult(p, _objective(d, p), pr, _objective(d, pr), x, r.starts,
                        r.startprotocols, r.startincluded, r.evaluations, seconds, d, fits)
end

# The worst total score need not contain the largest error of each weighted quantity.
# Check the individual tissues supplied as well, using the fits already made.
function _warnunmeasured(d, f, given, rechecked)
    for (q, w) in pairs(_weightsbyname(d))
        iszero(w) && continue
        # A non-finite error also fails the check.
        unmeasured(s) = haskey(s.errors, q) && !(max(s.errors[q], s.crlberrors[q]) < 1)
        if unmeasured(f)
            s, tissues = f, "over these tissues"
        elseif unmeasured(f.worst)
            s, tissues = f.worst, "in the worst tissue" * _at(f.worst.tissue)
        else
            # For the selected tissue use only the fresh, more precise measurement above.
            i = findfirst(j -> j != rechecked && unmeasured(given[j]), eachindex(given))
            i === nothing && continue
            s, tissues = given[i], "in supplied scenario $i"
        end
        @warn "design: the best protocol found does not measure `$q` $tissues: its error is " *
              "$(_errorpercent(s.errors[q])) by fits and $(_errorpercent(s.crlberrors[q])) by " *
              "crlb (100% is what reporting 0 would give). It needs more points, a higher " *
              "SNR or another parameter fixed; or give `$q` the weight 0."
    end
    return nothing
end

# Every scenario's weights by name, free parameters and derived quantities.
_weightsbyname(d::ProtocolDesign) = merge(map(_namedweights, d.groups)...)

# --- A protocol's score by fits ------------------------------------------------------------------

# Protocol p by fits, over the design's own tissues and the random ones `between` them (a design
# too, or nothing). The same seed gives every protocol the same noise.
#   value, crlb          the design's objective by fits and by crlb: the larger of its two sets'
#   ratio                the fits' score over crlb's, the larger of the objective's over the
#                        tissues given and of the random ones' mean (the largest of 100 tissues
#                        with 100 copies each is mostly their noise, too rough to compare)
#   errors, crlberrors   each estimated quantity's relative error, root mean square over the
#                        random tissues (the ones given, without ranges); `tissues`, how many
#   values               every tissue's value by fits, the ones given first
#   given                errors in each supplied scenario, for warnings
function _scorebyfits(d, between, p, seed)
    rng = Xoshiro(seed)
    given = _overtissues(d, p, max(_NCOPIES, cld(_GIVENFITS, length(d.scenarios))), rng)
    errors = [(errors = mc.relrmse, crlberrors = mc.crlb.relrmse) for mc in given.results]
    ratio = _ratio(given.value, given.crlb)
    if between === nothing
        return (; given.value, given.crlb, ratio, _errors(given)..., given.values, given = errors)
    end

    random = _overtissues(between, p, _NCOPIES, rng)
    value, crlb = given.value, given.crlb
    if _foranytissues(d.aggregate, length(d.scenarios))
        value, crlb = max(value, random.value), max(crlb, random.crlb)
    end
    ratio = max(ratio, _ratio(mean(random.values), mean(random.crlbs)))
    return (; value, crlb, ratio, _errors(random)..., given = errors,
            values = [given.values; random.values])
end

# How far the fits' score is above crlb's; infinitely where crlb has none.
function _ratio(value, crlb)
    isfinite(crlb) || return Inf
    # A loss with a tolerance can be zero both ways. It agrees exactly.
    iszero(value) && iszero(crlb) && return 1.0
    return value / crlb
end

# Protocol p over the tissues of the design d, n fits in each: the objective and every tissue's
# value, by fits and by crlb (a tissue whose fits give no number: infinite).
function _overtissues(d, p, n, rng)
    mc = montecarlo(d, p; n, rng)
    crlb = d(p)
    number(v) = isnan(v) ? Inf : v
    return (; value = number(mc.value), crlb, values = number.(mc.values), crlbs = copy(d.values),
            mc.results, names = keys(_weightsbyname(d)))
end

# Each estimated quantity's relative error over the tissues of a set (`_overtissues`), root mean
# square, by fits and by crlb.
function _errors(set)
    fits = [r.relrmse for r in set.results]
    crlb = [r.crlb.relrmse for r in set.results]
    rms(errors, q) = sqrt(mean(abs2, (e[q] for e in errors if haskey(e, q))))
    byname(errors) = NamedTuple{set.names}(map(q -> rms(errors, q), set.names))
    return (; errors = byname(fits), crlberrors = byname(crlb), tissues = length(fits))
end

# Whether an aggregate written for K tissues can score others too: any number of them, in any
# order, on the same scale (`maximum`, `mean`, a quantile). A weight per tissue, or a sum, cannot;
# such a design is scored on its own tissues alone.
function _foranytissues(aggregate, K)
    # A function of the first K entries can pass every test on exactly K values.
    # Check the order at the random set's size, protecting the probe from an in-place sort.
    v = collect(1.0:_NTISSUES)
    try
        a = aggregate(copy(v))
        # Move both extremes off the ends so a loss on the two endpoints is caught too.
        return a ≈ aggregate(reverse(v)) && a ≈ aggregate(circshift(v, _NTISSUES ÷ 3)) &&
               aggregate(ones(K)) ≈ aggregate(ones(_NTISSUES))
    catch                          # it takes K values only
        return false
    end
end

# The tissue with the highest value by fits in the score s (`_scorebyfits`), and each estimated
# quantity's relative error there by fits and by crlb, on noise of its own: the noise that made
# it the worst would exaggerate it.
function _worsttissue(d, between, s, p, seed)
    i, K = argmax(s.values), length(d.scenarios)
    set, k = i <= K ? (d, i) : (between, i - K)

    # its own data and weights: another scenario's fit can free (and weight) what its own fixes
    data = set.given.simulate_with
    simulate_with = data isa AbstractVector ? data[k] : data
    weights = _namedweights(only(g for g in set.groups if k in g.index))
    one = ProtocolDesign(d.model, set.scenarios[k]; set.given..., simulate_with, weights,
                         aggregate = only)
    (; errors, crlberrors) = _errors(_overtissues(one, p, _GIVENFITS, Xoshiro(seed)))
    return (; tissue = NamedTuple{_differing(d)}(set.scenarios[k].truth), errors, crlberrors)
end

# The true values, by name, that differ between the design's tissues: what tells them apart.
function _differing(d)
    truths = [s.truth for s in d.scenarios]
    differs(n) = first(truths)[n] isa Real && !allequal(t[n] for t in truths)
    return Tuple(filter(differs, keys(first(truths))))
end

# --- Random tissues ------------------------------------------------------------------------------

# The design d for `_NTISSUES` random tissues within the ranges given (each one of its scenarios,
# its varied values drawn anew, uniformly); nothing without ranges. An aggregate that cannot
# score them (`_foranytissues`) is replaced by the mean.
function _randomtissues(d::ProtocolDesign, rng)
    isempty(d.ranges) && return nothing
    held = _following(d)
    scenarios = map(1:_NTISSUES) do _
        i = rand(rng, eachindex(d.scenarios))
        θ = map(((lo, hi),) -> lo + rand(rng) * (hi - lo), d.ranges)
        _moved(d.scenarios[i], θ, held)
    end
    aggregate = _foranytissues(d.aggregate, length(d.scenarios)) ? d.aggregate : mean
    return ProtocolDesign(d.model, scenarios; d.given..., aggregate)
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
# confirmed or polished, the scores, every estimated quantity's error, the worst tissue's, and
# the tissues.
_showfits(io::IO, r::DesignResult{<:Any,<:VectorObjective}) = nothing
function _showfits(io::IO, r::DesignResult)
    f, d = r.fits, r.design
    f === nothing && return nothing
    off = "check ratio $(_short(f.pick.ratio))"
    if f.polished
        verdict = "crlb's protocol: $off, score $(_short(f.pick.value)); " *
                  "polished by fits: $(_short(f.value))"
    elseif _holds(f.pick)
        verdict = "crlb's protocol, confirmed: $off"
    else
        verdict = "crlb's protocol: $off; polishing by fits found none better"
    end
    errors(s) = join(("$q $(_errorpercent(e))" for (q, e) in pairs(s.errors)), ", ")
    print(io, "\n  by fits:  ", verdict, "\n  errors:   ", errors(f))
    if f.tissues > 1
        print(io, "\n  worst:    ", errors(f.worst), _at(f.worst.tissue), " (rechecked)")
    end
    print(io, "\n  tissues:  ", _tissuesscored(d))
end

# The tissues of the check, in words.
function _tissuesscored(d)
    K = length(d.scenarios)
    given = K == 1 ? "the one given" : "the $K given"
    if isempty(d.ranges)
        d.given.simulate_with === nothing || return given
        return given * " (give ranges, `vary` in `scenarios`, to check the tissues between)"
    end
    ranges = join(("$n $(_short(lo)) to $(_short(hi))" for (n, (lo, hi)) in pairs(d.ranges)), ", ")
    alone = _foranytissues(d.aggregate, K) ? "" :
            "; scored on the $K alone (`aggregate` takes no others)"
    return "$given and $_NTISSUES at random, $ranges$alone"
end

# Where a tissue is, by its true values: " at PSR 0.05, kmf 20.0"; nothing where the design's
# scenarios differ only in what the fit assumes.
_at(tissue) = isempty(tissue) ? "" :
              " at " * join(("$n $(_short(v))" for (n, v) in pairs(tissue)), ", ")

# A number to three digits.
_short(x) = string(round(x; sigdigits = 3))

# The same error in a warning and in the table, including an undefined estimate.
_errorpercent(e) = isfinite(e) ? "$(_percent(e))%" : "not finite"

# A relative error as a percentage: whole from 10% up, two digits below.
_percent(e) = e >= 0.1 ? string(round(Int, 100e)) : string(round(100e; sigdigits = 2))
