# =================================================================================================
# How many protocols should design's polish by fits start from (src/design/fitscheck.jl)? Now crlb's
# two best and the 4 best by fits of 300 random ones.
#
#   julia -t 1 --project=test bench/design/auto/polishstarts.jl SEED CASE...   (default.jl's cases)
#
# For each case: crlb's search (4 starts), then the polish from crlb's two and the 16 best random
# protocols, best first. The 4 and the 8 are the first of the 16, so one run gives what `design`
# would return from 4, 8 and 16: the choice among those polished and crlb's own, as `design` makes
# it, then the worst tissue's score of the one chosen, on tissues and noise that chose nothing
# (default.jl's `worst`). Also from crlb's two alone (0).
#
# 2026-12-26 (four runs at once, one thread each), seeds 11, 12 and 13: the worst tissue's score
# (relative MSE x T) of the protocol returned
#
#   case             from 4 (now)             from 8                   from 16
#   sir5_kmf         15      13.1    16.9     15      13.1    16.9     15      13.1    16.9
#   lesion5_kmf      9.97    9.79    8.94     9.97    9.79    8.94     9.97    9.79    8.94
#   t1_4             0.00291 0.00209 0.00216  0.00291 0.00209 0.00216  0.025   0.00209 0.00204
#   t2two            197     224     286      197     224     286      175     224     238
#   sir5_kmf_snr300  0.986   0.977   0.997    0.986   0.977   0.997    0.986   0.977   0.997
#   ivim             24.7    25.8    29.2     23.2    22.4    29.2     23.2    21.3    20.7
#   both5_kmf_snr800 0.539   0.471   0.504    0.539   0.471   0.504    0.539   0.471   0.504
#   ivim_snr1000     0.0033  0.00327 0.00322  0.00326 0.00327 0.00322  0.00326 0.00327 0.00322
#   t2two_snr3000    0.562   0.382   0.502    0.495   0.382   0.502    0.495   0.382   0.432
#   four5_kmf        5.39    1.46    3.51     1.57    1.33    3.51     1.57    1.33    3.51
#   four5_kmf_snr300 0.207   0.195   0.151    0.207   0.146   0.151    0.207   0.146   0.151
#
# From 8, against 4: 27 of 33 the same (within 5%), 6 better, 2 of them by more than 25% (four
# tissues given one by one, kmf free: x3.4 and x1.3), none worse; 1.34 times the polish's time (the
# median 22 s to 34 s). From 16: 11 better, twice the time, and one 9 times worse (t1_4, seed 11):
# its fits fail once in about 1500, in one tissue at a corner, and the 2000 fits the choice makes
# there missed it. The more protocols compared, the likelier such luck.
#
# More starts do not make the seeds agree: the worst of three seeds is 1.36 times the best
# (geometric mean over the cases) from 4, 1.33 from 8. crlb's two alone fail for T1 (7-9) and lose
# up to 2.7 times elsewhere; in ranges of brain and lesion the winner mostly comes from them.
# =================================================================================================

# default.jl's cases and its `worst`, without its run
const SHARED = read(joinpath(@__DIR__, "default.jl"), String)
include_string(Main, first(split(SHARED, "seed = parse(Int")))

# One case: the scores by the number of random starts, the polish's time for each, and which start
# the choice among all took (0: crlb's own protocol; c: polished from crlb's; 1-16: from random)
function starts(name, d, seed)
    round = EQUIP._defaultround(d)
    r = design(d; crlbonly = true, starts = 4, rng = Xoshiro(seed))
    pick = isfinite(r.rounded_value) ? r.rounded : r.protocol

    # the polish, as `_polishbyfits`, from more random protocols and timed one by one
    rng = Xoshiro(seed + 20)
    o = EQUIP._FitsObjective(d, round, rand(rng, UInt64))
    random = EQUIP._randomvalues(d, rng)
    tscore = @elapsed ranks = [EQUIP._rank(o, x) for x in random]
    fromcrlb = EQUIP._twostarts(d, r)
    xs = [fromcrlb; random[partialsortperm(ranks, 1:16)]]
    iterations = EQUIP._POLISHITERATIONS * length(d.lower)
    polished = map(xs) do x
        t = @elapsed y = first(EQUIP._polish(o, x, EQUIP._rank(o, x); iterations,
                                             rtol = EQUIP._POLISHRTOL))
        (; p = EQUIP._sortedprotocol(d, EQUIP._onstep(d, y, round)), t)
    end

    new = EQUIP._randomtissues(d, Xoshiro(seed + 30))
    protocols = [[pick]; [q.p for q in polished]]
    scores = [EQUIP._scorebyfits(d, new, p, UInt64(seed + 40)) for p in protocols]
    c = length(fromcrlb)
    counts = (0, 4, 8, 16)
    chosen = [EQUIP._best(scores[1:(1 + c + k)]) for k in counts]
    truth = Dict(i => worst(d, protocols[i], seed + 50) for i in unique([1; chosen]))
    times = [tscore * (k > 0) + sum(q.t for q in polished[1:(c + k)]) for k in counts]
    i = last(chosen)
    from = i == 1 ? "0" : i <= 1 + c ? "c" : string(i - 1 - c)
    @printf("%-17s %d  crlb's %-9.3g", name, seed, truth[1])
    for (k, j, t) in zip(counts, chosen, times)
        @printf(" | %2d: %-9.3g %4.0f s", k, truth[j], t)
    end
    println(" | from ", from)
    flush(stdout)
end

seed = parse(Int, ARGS[1])
for (name, make) in CASES
    name in ARGS && starts(name, make(), seed)
end
