# =================================================================================================
# Which of the search's features are still needed, with 5000 generations and the rearrangement step
#
#     julia -t 4 --project=bench bench/design/ablation.jl        (about 30 minutes on 4 threads;
#                                                                 RUNS=, OUT= for the results file)
#
# The question (the owner, 2026-12-02: "are we convinced all were needed or did we just need to
# increase generations", "was it the bounds and not the other features we added for black box",
# "keep 5000 and run the ablation test"): local mating (mating.jl) and the learned copy move
# (copystrategies.jl) were measured at 500-1000 generations, before the rearrangement step
# (rearrange.jl), which makes the copy move's kind of change after the polish. Here, on the twelve
# problems, 50 runs each, every run up to 5000 generations, Optim's Nelder–Mead and the screened
# step (src/design/search.jl as built):
#   1. design as built: local mating and the copy move;
#   2. without the copy move;
#   3. without local mating (a trial's three others drawn from the whole population);
# and on the 8-point SIR, BlackBoxOptim's default (adaptive DE, radius-limited) in place of
# design's differential evolution, then the same polish and step:
#   4. at its benchmark budget (10·D·500 = 80 000 evaluations, suite.jl), where its runs came
#      within 2% of the best six times as often as design's (sir8.jl);
#   5. at design's (800 000, about what 5000 generations use there).
# A hit: within 1e-4 of the best known value (the best of these runs if lower).
#
# Measured 2026-12-02 (1900 runs, 23 minutes on 4 threads; recorded in docs/design.md). Runs
# reaching the best known, of 50 (mean evaluations a run):
#                                      1. as built     2. no copy move   3. no local mating
#     SIR 8-point                      15  (1218k)     22  (1213k)        0  (1228k)
#     T1 IR with TD, 6-point           49   (474k)     45   (501k)       48   (467k)
#     the other ten                    50 each         50 each           50 each
# Local mating is still needed: without it every 8-point SIR run ends in C (47 of 50; with it 35).
# The copy move, with the step: the 8-point SIR 15 → 22 runs without it (best of 8 94% → 99%),
# the 6-point T1 49 → 45 (best of 8 above 99.9% either way), neither difference beyond chance
# (z 1.45 and 1.8: different random streams, not paired); without it most problems take fewer
# evaluations. The 8-point SIR's runs by family, polished → after the step:
#     1. as built                      A 1  B 13  C 33  other 3   →  A 15  C 35
#     2. without the copy move         A 0  B 22  C 26  other 2   →  A 22  C 26  other 2
#     3. without local mating          A 0  B 0   C 14  other 36  →  C 47  other 3
#     4. BlackBoxOptim, 80k            A 1  B 14  C 0   other 35  →  A 49  C 1     (618k)
#     5. BlackBoxOptim, 800k           A 1  B 14  C 0   other 35  →  A 49  C 1
# BlackBoxOptim's runs are not settled at 80k (best 8-10% above, 80 002 calls) but none is in C,
# and the step takes 49 of 50 to the best, at half design's evaluations; at 800k it stops when
# converged (440-660k calls in two checked runs, so 5's count, 1342k, is an upper bound) with the
# same outcome. Not run here: BlackBoxOptim with the step on the other eleven problems (alone, at
# 80k, it reached the 4-point SIR's best in 36% of runs, the 6-point T1's 4%, suite.jl).
# =================================================================================================
using EQUIP, Random, Printf, Statistics, Serialization
import BlackBoxOptim
include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))
include(joinpath(@__DIR__, "copymove_fns.jl"))     # the copy move, removed from design 2026-12-02
const ALL = [PROBLEMS; HELDOUT]
const BEST = [0.24325512, 0.25759837, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435,
              1.6020247, 0.76131628, 0.01962597, 0.10666917, 0.029002479, 0.0003317915]
const RUNS = parse(Int, get(ENV, "RUNS", "50"))
const GENS = 5000

# design's differential evolution (src/design/search.jl, as built), each feature switchable
function search(d, rng, NP; copies = true, mating = true)
    lo, hi = d.lower, d.upper; D = length(lo)
    N, fields = EQUIP._points(d)
    copies = copies && N > 1 && !isempty(fields)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP)
    PC = [copies ? drawpc(rng) : 0.0 for _ in 1:NP]
    trial = zeros(D); n = NP
    for _ in 1:GENS
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            PCi = copies && rand(rng) < 0.1 ? drawpc(rng) : PC[i]
            a, b, c = mating ? EQUIP._three_neighbors(rng, NP, i) : EQUIP._three_others(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = clamp(t, lo[j], hi[j])
            end
            copies && rand(rng) < PCi && copypoint!(trial, rng, N, fields)
            st = EQUIP._rank(d, trial); n += 1
            if !isless(score[i], st)
                pop[i] .= trial; score[i], F[i], CR[i], PC[i] = st, Fi, CRi, PCi
            end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score)
    return copy(pop[i]), score[i], n
end

# BlackBoxOptim's default method in place of the differential evolution, called as suite.jl did
# (the objective: feasibility first, as a penalty; seeded through Random.seed!)
function bbo(d, seed, budget)
    lo, hi = d.lower, d.upper
    f(x) = (r = EQUIP._rank(d, x); r[1] > 0 ? 1e3 + r[1] : (isfinite(r[2]) ? r[2] : 1e6))
    Random.seed!(seed)
    r = BlackBoxOptim.bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = length(lo),
                                 MaxFuncEvals = budget, TraceMode = :silent)
    x = clamp.(BlackBoxOptim.best_candidate(r), lo, hi)
    return x, EQUIP._rank(d, x), budget
end

value(s) = s[1] > 0 ? Inf : Float64(s[2])

# the rest of a start, as design's: Nelder–Mead, then the screened step; the value after each
function finish(d, (x, s, n))
    xp, sp, m = EQUIP._polish(d, x, s)
    xr, sr, k = EQUIP._rearrange(d, xp, sp)
    return (value(sp), value(sr), n + m + k)
end

# check: the version without the copy move is design's own search, draw for draw (when run,
# 2026-12-02, the version with every feature was; the copy move has since been removed)
let (name, d) = ALL[4], D = length(d.lower)
    x1, s1, _ = search(copy(d), Xoshiro(7), 10D; copies = false)
    x2, s2, _ = EQUIP._differential_evolution(copy(d), Xoshiro(7), nothing, 10D, GENS)
    @assert x1 == x2 && s1 == s2 "the search without the copy move differs from design's"
    println("check: the search without the copy move is design's own, draw for draw")
end

const CONFIGS = ["1. design as built", "2. without the copy move", "3. without local mating",
                 "4. BlackBoxOptim, 80k", "5. BlackBoxOptim, 800k"]
function job(c, k, r)
    d = copy(ALL[k][2]); D = length(d.lower)
    start = c == 1 ? search(d, Xoshiro(r), 10D) :
            c == 2 ? search(d, Xoshiro(r), 10D; copies = false) :
            c == 3 ? search(d, Xoshiro(r), 10D; mating = false) :
            c == 4 ? bbo(d, r, 10D * 500) : bbo(d, r, 800_000)
    return (c, k, r, finish(d, start))
end
# every job a task, the 8-point SIR's first (the longest), so the threads stay busy to the end
jobs = [(c, k, r) for c in 1:5 for k in eachindex(ALL) for r in 1:RUNS if c <= 3 || k == 2]
sort!(jobs, by = j -> (j[2] != 2, j[2] != 1))
t0 = time()
tasks = [Threads.@spawn job(j...) for j in jobs]
out = fetch.(tasks)
@printf("%d runs in %.0f s\n\n", length(out), time() - t0)
serialize(get(ENV, "OUT", joinpath(@__DIR__, "ablation.jls")), out)

# summary: hit rate per run (mean evaluations) by problem; the 8-point SIR's runs by family
best = [min(BEST[k], minimum(o[4][2] for o in out if o[2] == k)) for k in eachindex(ALL)]
hit(v, k) = v <= best[k] * (1 + 1e-4)
runs(c, k) = [o[4] for o in out if o[1] == c && o[2] == k]
println("hit rate per run (mean evaluations) by problem, after the step; configurations 1-3:")
for k in eachindex(ALL)
    @printf("%-32s", first(ALL[k][1], 31))
    for c in 1:3
        v = runs(c, k)
        @printf("  %4.0f%% (%5.0fk)", 100 * mean(hit(x[2], k) for x in v), mean(x[3] for x in v) / 1000)
    end
    println()
end
println("\nthe 8-point SIR, of $RUNS runs: A (≤ 0.1% above the best), B (1.7-1.85%), C (3.1-3.2%), other;")
println("before the step (polished) → after; best of 8 starts after; mean evaluations")
fam(g) = g <= 0.1 ? 1 : 1.7 <= g <= 1.85 ? 2 : 3.1 <= g <= 3.2 ? 3 : 4
for c in 1:5
    v = runs(c, 2)
    cnt(i) = [count(x -> fam(100 * (x[i] / best[2] - 1)) == f, v) for f in 1:4]
    p = mean(hit(x[2], 2) for x in v)
    @printf("  %-26s before A %2d B %2d C %2d other %2d → after A %2d B %2d C %2d other %2d; best of 8 %3.0f%%; %5.0fk\n",
            CONFIGS[c], cnt(1)..., cnt(2)..., 100 * (1 - (1 - p)^8), mean(x[3] for x in v) / 1000)
end
@printf("\nbest known values used: %s\n", join([@sprintf("%.8g", b) for b in best], ", "))
