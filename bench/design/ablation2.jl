# =================================================================================================
# The ablation again, with random bound repair: which of the search's features are still needed
#
#     julia -t 4 --project=bench bench/design/ablation2.jl        (about 40 minutes on 4 threads;
#                                                                RUNS=, OUT= for the results file)
#
# The question (the owner, 2026-12-02: "can we redo the ablation test again with all the feature
# we added just to make sure. like to we still need 5000 gens and the sorting and everyhign else"):
# with a value past a bound placed at random (BlackBoxOptim's RandomBound: every problem's best in
# 48-50 runs of 50, repair12.jl), each of the search's other features removed alone, on the twelve
# problems, 50 runs each:
#   1. everything: random bound repair, local mating, jDE's F and CR, up to 5000 generations,
#      Optim's Nelder–Mead, the rearrangement step (`_rearrange`);
#   2. up to 1000 generations;
#   3. without the rearrangement step;
#   4. without local mating (a trial's three others from the whole population);
#   5. without jDE (F and CR fixed at its starting values, 0.5 and 0.9);
#   6. without the polish (the step still runs, its own polishes included).
# Population 10·D throughout.
#
# Measured 2026-12-02 (3600 runs, 37 minutes on 4 threads; recorded in docs/design.md). Runs
# reaching the best known, of 50 (mean evaluations), random bound repair throughout:
#                          1. all      2. 1000 gen.  3. no step   4. no mating  5. no jDE    6. no polish
#     SIR 4-point          49 (212k)   47  (81k)     49 (212k)    48 (123k)     20  (43k)    49 (211k)
#     SIR 8-point          50 (1380k)  45 (715k)      8 (814k)    24 (1297k)    50 (749k)    50 (1349k)
#     T1 IR with TD, 6     48 (685k)   48 (231k)     10 (601k)    41 (544k)     46 (229k)    47 (691k)
#     pulsed MT            50 (482k)   50 (120k)     50 (482k)    50 (562k)     45  (71k)    50 (482k)
#     SIR 5-point          50 (315k)   50 (101k)     50 (315k)    50 (418k)     27  (45k)    50 (314k)
#     the other seven      50 each     50 each       50 each      50 each       50 each      50 each
# Best of 8 starts, the worst problem: all 100%; 1000 generations 100% (the 8-point SIR, 45 of
# 50 a run); no step 75%; no local mating 99.5%; no jDE 98.3% (the 4-point SIR); no polish 100%.
# Still needed: the rearrangement step (the 8-point SIR 50 → 8, the 6-point T1 48 → 10), local
# mating (50 → 24, 48 → 41), jDE (the 4-point SIR 49 → 20, the 5-point 50 → 27, MT 50 → 45).
# No longer needed: 5000 generations (with random repair 1000 do nearly as well a run, every
# problem's best of 8 at 100%, at a third to a half of the evaluations: the 8-point SIR 1380k →
# 715k, pulsed MT 482k → 120k). The polish adds nothing here with the step after it, but it is
# the only local search for an objective of your own (no points, no step) and costs about 5k.
# =================================================================================================
using EQUIP, Random, Printf, Statistics, Serialization
include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))
const ALL = [PROBLEMS; HELDOUT]
const BEST = [0.24325512, 0.25759837, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435,
              1.6020247, 0.76131628, 0.01962597, 0.10666917, 0.029002479, 0.0003317915]
const RUNS = parse(Int, get(ENV, "RUNS", "50"))
value(s) = s[1] > 0 ? Inf : Float64(s[2])

# design's differential evolution, each feature switchable
function search(d, rng, NP; repair = :random, mating = true, jde = true, gens = 5000)
    lo, hi = d.lower, d.upper; D = length(lo)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP)
    trial = zeros(D); n = NP
    for _ in 1:gens
        for i in 1:NP
            Fi = jde && rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = jde && rand(rng) < 0.1 ? rand(rng) : CR[i]
            a, b, c = mating ? EQUIP._three_neighbors(rng, NP, i) : EQUIP._three_others(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = repair === :clamp ? clamp(t, lo[j], hi[j]) :          # design's: on the bound
                           t < lo[j] ? lo[j] + rand(rng) * (pop[i][j] - lo[j]) :  # at random between the
                           t > hi[j] ? hi[j] + rand(rng) * (pop[i][j] - hi[j]) : t  # bound and the member's own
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

# check: with design's repair (on the bound) and every feature, design's own search, draw for draw
let (name, d) = ALL[4], D = length(ALL[4][2].lower)
    x1, s1, _ = search(copy(d), Xoshiro(7), 10D; repair = :clamp)
    x2, s2, _ = EQUIP._differential_evolution(copy(d), Xoshiro(7), nothing, 10D, 5000)
    @assert x1 == x2 && s1 == s2 "the search with design's repair differs from design's"
    println("check: the search with design's repair is design's own, draw for draw")
end

const CONFIGS = [("1. everything", (;), true, true),
                 ("2. 1000 generations", (gens = 1000,), true, true),
                 ("3. no rearrangement step", (;), true, false),
                 ("4. no local mating", (mating = false,), true, true),
                 ("5. no jDE (F 0.5, CR 0.9)", (jde = false,), true, true),
                 ("6. no polish (step still)", (;), false, true)]
function job(c, k, r)
    _, opts, polish, step = CONFIGS[c]
    d = copy(ALL[k][2]); D = length(d.lower)
    x, s, n = search(d, Xoshiro(r), 10D; opts...)
    if polish
        x, s, m = EQUIP._polish(d, x, s); n += m
    end
    if step
        x, s, m = EQUIP._rearrange(d, x, s); n += m
    end
    return (c, k, r, value(s), n)
end
jobs = [(c, k, r) for c in eachindex(CONFIGS) for k in eachindex(ALL) for r in 1:RUNS]
sort!(jobs, by = j -> (j[2] != 2, j[2] != 4, j[2] != 1))     # the longest first
t0 = time()
out = fetch.([Threads.@spawn job(j...) for j in jobs])
@printf("%d runs in %.0f s\n\n", length(out), time() - t0)
serialize(get(ENV, "OUT", joinpath(@__DIR__, "ablation2.jls")), out)

best = [min(BEST[k], minimum(o[4] for o in out if o[2] == k)) for k in eachindex(ALL)]
hit(v, k) = v <= best[k] * (1 + 1e-4)
println("runs reaching the best known (of $RUNS), mean evaluations (k); random bound repair throughout:")
@printf("  %-30s", ""); foreach(c -> @printf("%18s", first(CONFIGS[c][1], 16)), eachindex(CONFIGS)); println()
for k in eachindex(ALL)
    @printf("  %-30s", first(ALL[k][1], 29))
    for c in eachindex(CONFIGS)
        v = [o for o in out if o[1] == c && o[2] == k]
        @printf("%10d (%5.0f)", count(o -> hit(o[4], k), v), mean(o[5] for o in v) / 1000)
    end
    println()
end
println("\nbest of 8 starts, the worst problem (1 − (1 − p)^8):")
for c in eachindex(CONFIGS)
    p8 = [1 - (1 - mean(hit(o[4], k) for o in out if o[1] == c && o[2] == k))^8 for k in eachindex(ALL)]
    w = argmin(p8)
    @printf("  %-30s %6.2f%% (%s)\n", CONFIGS[c][1], 100 * p8[w], first(ALL[w][1], 24))
end
@printf("\nbest known values used: %s\n", join([@sprintf("%.8g", b) for b in best], ", "))
