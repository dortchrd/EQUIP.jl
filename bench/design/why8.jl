# =================================================================================================
# Why design's search falls into the 8-point SIR's other arrangement: BlackBoxOptim's ways, one at
# a time, in design's search
#
#     julia -t 4 --project=bench bench/design/why8.jl        (about 30 minutes on 4 threads;
#                                                            RUNS=, OUT= for the results file)
#
# The question (the owner, 2026-12-02: "how would we find out why blackboxoptim does better for
# the 8 point", "yes run step 2"): with design's polish and step after it, BlackBoxOptim's search
# reaches the 8-point SIR's best in 49-50 runs of 50 whatever its population, budget or F and CR
# adaptation, and 42-43 without its window; design's 22, the others mostly settling into another
# arrangement of the same settings, four of its points on the constraint TI + TD = 0.5 s
# (bbo_knobs.jl). What no BlackBoxOptim option switches, each put into design's search alone
# (src/design/search.jl as built: population 10·D, local mating, jDE, up to 5000 generations),
# then all together, 50 runs each, then design's `_polish` and `_rearrange`:
#   1. design's search;
#   2. its bound repair (RandomBound: a value past a bound placed at random between the bound and
#      the challenged member's own value; design's: on the bound);
#   3. its constraint handling (a penalty, the objective seen as 1e3 + the violation where a
#      constraint is broken and 1e6 where it is infinite, as suite.jl called it; design's: every
#      infeasible protocol ranked below every feasible one);
#   4. its choice of trials (RadiusLimitedSelector: a random window of 8 on the population ring,
#      the three donors and the member challenged all drawn from it; design's: every member
#      challenged in turn, its donors from its ±4 neighbors);
#   5. its fixed F and CR (0.6 and 0.7, de_rand_1_bin_radiuslimited, which reaches the best in 50
#      of 50; design's: jDE, F and CR per member from 0.5 and 0.9, renewed at random);
#   6. all four.
# A run: up to 5000 generations of 10·D trials, fewer once converged (design's test).
#
# Measured 2026-12-02 (300 runs, 26 minutes on 4 threads; recorded in docs/design.md), of 50 runs:
#                                          at the best    other         within 2%    generations
#                                          after step     arrangement   (polished)   (mean)
#     1. design's search                       22            26             22         5001
#     2. + its bound repair (random)           50             0             50         5001
#     3. + its constraint penalty              20            30             20         5001
#     4. + its trials (random window of 8)     24            26             24         4486
#     5. + its fixed F and CR (0.6, 0.7)       37            13             37         4927
#     6. all four                              50             0             31         4703
# The bound repair is the cause: alone it takes every run to the best (all within 2% already
# after the polish, before the step). Placing a value past a bound on the bound piles points onto
# the bounds' values, and the population settles into the arrangement on the constraint's edge;
# placed at random inside, they keep their spread. The fixed F and CR help a part; the penalty and
# the choice of trials nothing. But placing on the bound is what wins the problems whose optima
# sit on bounds (walk.jl, popbound.jl: random repair alone lost them, the 4-point SIR 56-78% of
# runs; BlackBoxOptim with the step 17 of 50, bbostep.jl). Not run here: the twelve problems with
# random repair, or with each repair at random half the time, both with the step.
# =================================================================================================
using EQUIP, Random, Printf, Statistics, Serialization
include(joinpath(@__DIR__, "problems.jl"))
const NAME, D0 = PROBLEMS[2]                       # the 8-point SIR
const BEST = 0.25759837
const RUNS = parse(Int, get(ENV, "RUNS", "50"))
const GENS = 5000
value(s) = s[1] > 0 ? Inf : Float64(s[2])

# design's differential evolution with BlackBoxOptim's ways as switches
function search(d, rng, NP; repair = :clamp, cons = :rank, trials = :sweep, fcr = :jde)
    lo, hi = d.lower, d.upper; D = length(lo)
    score(x) = cons === :rank ? EQUIP._rank(d, x) :
               (s = EQUIP._rank(d, x); (0.0, s[1] > 0 ? 1e3 + s[1] : (isfinite(s[2]) ? Float64(s[2]) : 1e6)))
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    sc = [score(x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP)
    trial = zeros(D); n = NP
    for _ in 1:GENS
        for k in 1:NP
            if trials === :sweep                   # design: member k challenged, donors its neighbors
                i = k
                Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
                CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
                a, b, c = EQUIP._three_neighbors(rng, NP, i)
            else                                   # BlackBoxOptim: 4 distinct from a random window of 8
                start = rand(rng, 1:NP)
                w = randperm(rng, 8)
                a, b, c, i = (mod1(start + w[q] - 1, NP) for q in 1:4)
                Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
                CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            end
            if fcr === :fixed
                Fi, CRi = 0.6, 0.7
            end
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = repair === :clamp ? clamp(t, lo[j], hi[j]) :
                           t < lo[j] ? lo[j] + rand(rng) * (pop[i][j] - lo[j]) :
                           t > hi[j] ? hi[j] + rand(rng) * (pop[i][j] - hi[j]) : t
            end
            st = score(trial); n += 1
            if !isless(sc[i], st)
                pop[i] .= trial; sc[i], F[i], CR[i] = st, Fi, CRi
            end
        end
        EQUIP._converged(sc) && break
    end
    i = argmin(sc)
    return copy(pop[i]), EQUIP._rank(d, pop[i]), n
end

# check: with design's ways, design's own search, draw for draw
let d = copy(D0), D = length(D0.lower)
    x1, s1, _ = search(d, Xoshiro(7), 10D)
    x2, s2, _ = EQUIP._differential_evolution(d, Xoshiro(7), nothing, 10D, GENS)
    @assert x1 == x2 && s1 == s2 "the search with design's ways differs from design's"
    println("check: the search with design's ways is design's own, draw for draw")
end

const CONFIGS = [
    ("1. design's search", (;)),
    ("2. + its bound repair (random)", (repair = :random,)),
    ("3. + its constraint penalty", (cons = :penalty,)),
    ("4. + its trials (random window of 8)", (trials = :window,)),
    ("5. + its fixed F and CR (0.6, 0.7)", (fcr = :fixed,)),
    ("6. all four", (repair = :random, cons = :penalty, trials = :window, fcr = :fixed)),
]
function job(c, r)
    d = copy(D0); D = length(d.lower)
    x, s, n = search(d, Xoshiro(r), 10D; CONFIGS[c][2]...)
    xp, sp, m = EQUIP._polish(d, x, s)
    xr, sr, q = EQUIP._rearrange(d, xp, sp)
    return (c, r, value(s), value(sp), value(sr), n, n + m + q)
end
jobs = [(c, r) for c in eachindex(CONFIGS) for r in 1:RUNS]
t0 = time()
out = fetch.([Threads.@spawn job(j...) for j in jobs])
@printf("%d runs in %.0f s\n\n", length(out), time() - t0)
serialize(get(ENV, "OUT", joinpath(@__DIR__, "why8.jls")), out)

best = min(BEST, minimum(o[5] for o in out))
gap(v) = 100 * (v / best - 1)
@printf("%s, %d runs each, then design's polish and step:\n", NAME, RUNS)
@printf("  %-40s %12s %13s %13s %12s\n", "", "at the best", "other", "within 2%", "generations")
@printf("  %-40s %12s %13s %13s %12s\n", "", "after step", "arrangement", "(polished)", "(mean)")
for c in eachindex(CONFIGS)
    v = [o for o in out if o[1] == c]
    @printf("  %-40s %12d %13d %13d %12.0f\n", CONFIGS[c][1], count(o -> gap(o[5]) <= 0.01, v),
            count(o -> 3.1 <= gap(o[5]) <= 3.2, v), count(o -> gap(o[4]) <= 2, v),
            mean(o[6] for o in v) / (10 * length(D0.lower)))
end
@printf("\nbest known value used: %.8g\n", best)
