# =================================================================================================
# The bound repair on the twelve problems: on the bound (design's), at random (BlackBoxOptim's),
# or either at random, with design's polish and rearrangement step
#
#     julia -t 4 --project=bench bench/design/repair12.jl        (about 20 minutes on 4 threads;
#                                                               RUNS=, OUT= for the results file)
#
# The question (the owner, 2026-12-02: "yes run it"): in design's search, BlackBoxOptim's random
# bound repair alone takes the 8-point SIR to its best in 50 of 50 runs against 22 (why8.jl), but
# before the step and the 5000 generations it lost the 4-point SIR's best in 22-44% of runs
# (popbound.jl), where optima sit on bounds and placing on the bound wins. With the polish and
# the step now able to move values back onto a bound, on the twelve problems, 50 runs each, design's
# search (src/design/search.jl as built: population 10·D, local mating, jDE, up to 5000
# generations), then `_polish` and `_rearrange`, a value past a bound placed:
#   1. at random between the bound and the challenged member's own value (BlackBoxOptim's
#      RandomBound);
#   2. on the bound or at random, each with probability 1/2 (popbound.jl's middle way).
# Design's own (on the bound) from ablation.jl's configuration 2, the search as built now (its
# values identical run for run, checked 2026-12-02): printed alongside.
#
# Measured 2026-12-02 (1200 runs, 15 minutes on 4 threads; recorded in docs/design.md). Runs
# reaching the best known after the step, of 50 (mean evaluations), a value past a bound placed:
#                                  on it (design)     at random        either, 1/2 each
#     SIR 4-point (Table 2)        50  (143k)         49  (212k)       50  (177k)
#     SIR 8-point                  22 (1213k)         50 (1380k)       29 (1298k)
#     T1 IR with TD, 6-point       45  (501k)         48  (685k)       42  (590k)
#     the other nine               50 each            50 each          50 each
# At random: every problem's best in 48-50 runs of 50 (the 4-point SIR's one miss the local
# minimum 20% above, 0.292, that a GA's starts found a third of the time; the 6-point T1's two
# misses 0.1% above, an arrangement one point away); at 1.1-2.3 times design's evaluations (the
# populations converge more slowly: pulsed MT 272k → 482k, IVIM 86k → 198k, CW qMT 240k → 425k;
# VFA T1 and T2 about the same). What lost the problems with optima on bounds before (popbound.jl,
# 500 generations, no step: the 4-point SIR 56-78% of runs) is gone: the longer search and the
# polish, which places a value past a bound on it, reach the bound. The middle way does not fix
# the 8-point SIR (29 of 50): a population half pinned to the bounds still settles on the edge.
# =================================================================================================
using EQUIP, Random, Printf, Statistics, Serialization
include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))
const ALL = [PROBLEMS; HELDOUT]
const BEST = [0.24325512, 0.25759837, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435,
              1.6020247, 0.76131628, 0.01962597, 0.10666917, 0.029002479, 0.0003317915]
# design as built (on the bound): runs reaching the best of 50, mean evaluations (ablation.jl, 2.)
const DESIGN = [(50, 143), (22, 1213), (50, 98), (45, 501), (50, 116), (50, 272), (50, 178),
                (50, 86), (50, 19), (50, 10), (50, 240), (50, 62)]
const RUNS = parse(Int, get(ENV, "RUNS", "50"))
const GENS = 5000
value(s) = s[1] > 0 ? Inf : Float64(s[2])

# design's differential evolution, the bound repair switchable
function search(d, rng, NP; repair = :clamp)
    lo, hi = d.lower, d.upper; D = length(lo)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP)
    trial = zeros(D); n = NP
    inside(t, l, u, ref) = t < l ? l + rand(rng) * (ref - l) : t > u ? u + rand(rng) * (ref - u) : t
    for _ in 1:GENS
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            a, b, c = EQUIP._three_neighbors(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = repair === :clamp || (lo[j] <= t <= hi[j]) ? clamp(t, lo[j], hi[j]) :
                           repair === :random || rand(rng) < 0.5 ? inside(t, lo[j], hi[j], pop[i][j]) :
                           clamp(t, lo[j], hi[j])
            end
            st = EQUIP._rank(d, trial); n += 1
            if !isless(score[i], st)
                pop[i] .= trial; score[i], F[i], CR[i] = st, Fi, CRi
            end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score)
    return copy(pop[i]), score[i], n
end

# check: on the bound, design's own search, draw for draw
let (name, d) = ALL[4], D = length(ALL[4][2].lower)
    x1, s1, _ = search(copy(d), Xoshiro(7), 10D)
    x2, s2, _ = EQUIP._differential_evolution(copy(d), Xoshiro(7), nothing, 10D, GENS)
    @assert x1 == x2 && s1 == s2 "the search on the bound differs from design's"
    println("check: the search placing on the bound is design's own, draw for draw")
end

const CONFIGS = ["1. at random", "2. either, 1/2 each"]
function job(c, k, r)
    d = copy(ALL[k][2]); D = length(d.lower)
    x, s, n = search(d, Xoshiro(r), 10D; repair = c == 1 ? :random : :mix)
    xp, sp, m = EQUIP._polish(d, x, s)
    xr, sr, q = EQUIP._rearrange(d, xp, sp)
    return (c, k, r, value(sp), value(sr), n + m + q)
end
jobs = [(c, k, r) for c in 1:2 for k in eachindex(ALL) for r in 1:RUNS]
sort!(jobs, by = j -> (j[2] != 2, j[2] != 1, j[2] != 4))     # the longest first
t0 = time()
out = fetch.([Threads.@spawn job(j...) for j in jobs])
@printf("%d runs in %.0f s\n\n", length(out), time() - t0)
serialize(get(ENV, "OUT", joinpath(@__DIR__, "repair12.jls")), out)

best = [min(BEST[k], minimum(o[5] for o in out if o[2] == k)) for k in eachindex(ALL)]
hit(v, k) = v <= best[k] * (1 + 1e-4)
println("runs reaching the best known after the step (of $RUNS), mean evaluations; a value past a bound placed:")
@printf("  %-32s %20s %20s %20s\n", "", "on it (design)", "at random", "either, 1/2 each")
for k in eachindex(ALL)
    @printf("  %-32s %8d (%6.0fk)", first(ALL[k][1], 31), DESIGN[k]...)
    for c in 1:2
        v = [o for o in out if o[1] == c && o[2] == k]
        @printf("    %8d (%6.0fk)", count(o -> hit(o[5], k), v), mean(o[6] for o in v) / 1000)
    end
    println()
end
@printf("\nbest known values used: %s\n", join([@sprintf("%.8g", b) for b in best], ", "))
