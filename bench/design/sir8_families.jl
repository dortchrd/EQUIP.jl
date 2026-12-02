# =================================================================================================
# The 8-point SIR: why no search reaches its best (0.2576): its local optima, replicate arrangements
#
#     julia -t 4 --project=bench bench/design/sir8_families.jl        (about 5 minutes)
#
# The owner (2026-12-01): "what is it about this solution or the cost function landscape that's
# causing this issue ... there may be some just minor flaw with our approach". design's search (the
# learned copy move, as src/design/search.jl), 12 starts at 1000 and 5000 generations; the protocols
# as distinct settings (points within 1% or 2 ms merged); then from each family every single-point
# copy, polished.
#
# Measured 2026-12-01: three families (TI, TD in s; n× replicates):
#   A, best:  (0.01, 2.0), (0.01, 4.7), (0.23, 3.7), 3×(0.31, 1.0), 2×(1.01, 0.01)       0%
#   B:        (0.01, 1.9), (0.01, 4.8), (0.24, 3.6), 2×(0.33, 1.1), 3×(0.76, 0.01)       1.8% above
#   C:        3×(0.01, 0.49), (0.49, 0.01), (0.01, 4.4), 2×(0.30, 2.4), (1.27, 0.01)    3.2% above
# (C: four points on TI + TD = 0.5, the shortest TR: a shorter scan, larger errors.) Runs ending in
# B: 3 of 12 at 1000 generations, 6 of 12 at 5000; in C the rest (one at 1000 unfinished); in A
# none. At 1000 generations no population has converged (values spread 18-35%; 5-15% at 5000):
# the cap stops every start. A and B differ by one point moved between two settings, and every such
# move is worse unpolished (from B, the 56 copies: best 1.78%, median 37% above), so greedy
# selection rejects it; polished, 11 of the 56 beat B and the best is A. From C no copy, polished,
# leaves C. So: B -> A needs a move and its re-optimization together; C -> B a different start or
# a longer run.
# =================================================================================================
using EQUIP, Random, Printf, Statistics
include(joinpath(@__DIR__, "problems.jl"))
include(joinpath(@__DIR__, "copymove_fns.jl"))     # the copy move, removed from design 2026-12-02
const BEST8 = 0.25759856
name, d0 = PROBLEMS[2]
D = length(d0.lower); N = 8
# the search as built (learned copy move), returning the final population too; mode :copy25 as the bench's
function search(d, rng, NP, generations; mode = :learned)
    lo, hi = d.lower, d.upper
    fields = [0, 8]
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP); trial = zeros(D)
    PC = mode === :learned ? [drawpc(rng) for _ in 1:NP] : fill(0.25, NP)
    g = 0
    for gen in 1:generations
        g = gen
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            PCi = mode === :learned && rand(rng) < 0.1 ? drawpc(rng) : PC[i]
            a, b, c = EQUIP._three_neighbors(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = clamp(t, lo[j], hi[j])
            end
            rand(rng) < PCi && copypoint!(trial, rng, N, fields)
            st = EQUIP._rank(d, trial)
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i], PC[i] = st, Fi, CRi, PCi; end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score)
    x, s, _ = EQUIP._polish(d, pop[i], score[i])
    vals = [s[2] for s in score if s[1] == 0]
    return (x = x, value = s[1] > 0 ? Inf : s[2], spread = (maximum(vals) - minimum(vals)) / minimum(vals), gens = g, pop = pop)
end
# a protocol as its distinct settings: points sorted by TI, those within 1% (or 2 ms) in TI and TD merged
function settings(x)
    p = sort([(x[i], x[8 + i]) for i in 1:8])
    groups = Vector{Vector{Tuple{Float64,Float64}}}()
    for q in p
        g = findfirst(G -> all(abs(q[k] - G[1][k]) <= max(0.002, 0.01 * G[1][k]) for k in 1:2), groups)
        g === nothing ? push!(groups, [q]) : push!(groups[g], q)
    end
    join([@sprintf("%d×(TI %.3f, TD %.3f)", length(G), mean(first.(G)), mean(last.(G))) for G in groups], "  ")
end
gap(v) = 100 * (v / BEST8 - 1)
# 1. Where the search ends: 12 starts at 1000 generations (design's default) and the same at 5000
runs = Dict{Int,Vector{Any}}()
for G in (1000, 5000)
    r = Vector{Any}(undef, 12)
    Threads.@threads :dynamic for s in 1:12; r[s] = search(copy(d0), Xoshiro(s), 10D, G); end
    runs[G] = r
    for s in 1:12
        @printf("%5d generations, seed %2d: population spread %.1e, %.3f%% above  %s\n", G, s, r[s].spread, gap(r[s].value), settings(r[s].x))
    end
end
# 2. The best known (A): the copy move at 0.25, 500 generations, seed 49 (copystrategies.jl's one hit)
A = search(copy(d0), Xoshiro(49), 10D, 500; mode = :copy25)
@printf("A: %.4f%% above  %s\n", gap(A.value), settings(A.x))
# 3. From each family: every single-point copy (56), each polished (design's _polish); then repeated
# from the best until no copy improves it
function hops(d, x)
    out = Tuple{Float64,Float64,Vector{Float64}}[]
    for k in 1:8, j in 1:8
        j == k && continue
        y = copy(x); y[j] = x[k]; y[8 + j] = x[8 + k]
        raw = EQUIP._rank(d, y)
        yp, sp, _ = EQUIP._polish(d, y, raw)
        push!(out, (raw[1] > 0 ? Inf : raw[2], sp[1] > 0 ? Inf : sp[2], yp))
    end
    return out
end
for (nm, x) in [("A (best known)", A.x), ("B (seed 2)", runs[5000][2].x), ("C (seed 1)", runs[5000][1].x), ("C (seed 5)", runs[5000][5].x)]
    v0 = EQUIP._rank(d0, x)[2]
    h = hops(d0, x)
    @printf("%-16s %.4f%% above; its 56 copies raw: best %.2f%%, median %.1f%% above; polished: %d better, best %.4f%% above\n",
            nm, gap(v0), gap(minimum(first.(h))), gap(median(first.(h))), count(t -> t[2] < v0 * (1 - 1e-6), h), gap(minimum(t -> t[2], h)))
    xc, vc, rounds = x, v0, 0
    while true
        h = hops(d0, xc); b = argmin(t -> t[2], h)
        b[2] < vc * (1 - 1e-6) || break
        xc, vc, rounds = b[3], b[2], rounds + 1
    end
    @printf("%-16s repeated: %d rounds, ends %.4f%% above\n", "", rounds, gap(vc))
end
