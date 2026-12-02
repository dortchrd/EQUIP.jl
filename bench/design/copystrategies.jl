# =================================================================================================
# The copy move: a probability each member learns, or half the starts copying
#
#     julia -t 4 --project=bench bench/design/copystrategies.jl        (about 3 minutes)
#
# The question (the owner, 2026-12-01: "test both"): copymove.jl found no fixed copy probability
# right for every problem. Four strategies, 50 runs on the twelve problems: none; 25%; learned per
# member (0 or 25%, re-drawn with probability 0.1 and kept with a better trial, as jDE keeps F and
# CR); half the starts at each (from the first two's runs). What design delivers: the chance the
# best of 8 starts reaches each problem's best known value (and the per-run rate), and the 8-point
# SIR's best of 8 (resampled 2000 times from the 50 runs).
#
# Measured 2026-12-01, per-run hit rates where they differ (SIR 4 | T1 6 | MT; the other nine
# problems 100% for all but the 8-point SIR, 0% for all); best of 8: 100% everywhere but the
# 8-point SIR (and T1 6 with no copying, 99%):
#   none      100% | 48% | 100%    8-point SIR best of 8: median 2.2% above, within 1% 0%
#   25%        96% | 82% |  70%                          3.2%, 16% (one run at 0.01%)
#   learned   100% | 76% |  96%                          3.2%, 0%
#   split      98% | 65% |  85%  (per run: the mean)     2.3%, 8%
# The learned probability takes most of copying's gain on the 6-point T1 and almost none of its
# loss on MT (48 of 50); with 8 starts the strategies tie on 11 of 12 problems; the 8-point SIR
# unsolved by any. Built into design's search (2026-12-01, the owner's word): src/design/search.jl,
# `_copypoint!`; its `_differential_evolution` is :learned here, draw for draw. Removed
# 2026-12-02 (ablation.jl: with the rearrangement step it no longer helped).
# =================================================================================================
using EQUIP, Random, Printf, Statistics
include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))   # bench/design/
const ALL = [PROBLEMS; HELDOUT]
const BEST = [0.24325512, 0.25759856, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435,
              1.602025, 0.7613163, 0.01962597, 0.1066692, 0.02900248, 0.0003317915]
npoints(::ProtocolDesign{N}) where {N} = N
function search(d, rng, NP, generations, mode)
    lo, hi = d.lower, d.upper; D = length(lo); N = npoints(d)
    blocks = [d.offsets[k] for k in eachindex(d.offsets) if !d.shared[k]]
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP); trial = zeros(D)
    drawpc() = rand(rng) < 0.5 ? 0.0 : 0.25
    PC = mode === :learned ? [drawpc() for _ in 1:NP] : fill(mode === :none ? 0.0 : 0.25, NP)
    for _ in 1:generations
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            pci = mode === :learned && rand(rng) < 0.1 ? drawpc() : PC[i]
            a, b, c = EQUIP._three_neighbors(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = clamp(t, lo[j], hi[j])
            end
            if N > 1 && !isempty(blocks) && rand(rng) < pci
                k = rand(rng, 1:N); j = rand(rng, 1:N); while j == k; j = rand(rng, 1:N); end
                for off in blocks; trial[off+j] = trial[off+k]; end
            end
            st = EQUIP._rank(d, trial)
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i], PC[i] = st, Fi, CRi, pci; end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score); x, s, _ = EQUIP._polish(d, pop[i], score[i]); return s[1] > 0 ? Inf : s[2]
end
V = Dict{Tuple{Symbol,Int},Vector{Float64}}()
for mode in (:none, :copy25, :learned), (k, (name, d0)) in enumerate(ALL)
    D = length(d0.lower); v = fill(NaN, 50)
    Threads.@threads :dynamic for s in 1:50; v[s] = search(copy(d0), Xoshiro(s), 10D, 500, mode); end
    V[(mode, k)] = v
end
hit(v, k) = count(x -> x <= BEST[k] * (1 + 1e-4), v) / length(v)
rng = Xoshiro(99)
best8(k, mode) = mode === :split ? minimum([rand(rng, V[(:none, k)], 4); rand(rng, V[(:copy25, k)], 4)]) : minimum(rand(rng, V[(mode, k)], 8))
println("chance the best of 8 starts reaches the best known value (per-run hit rate)")
println(rpad("", 12), join([rpad(first(p[1], 12), 13) for p in ALL]))
for mode in (:none, :copy25, :learned, :split)
    cells = String[]
    for k in eachindex(ALL)
        p0, p25 = hit(V[(:none, k)], k), hit(V[(:copy25, k)], k)
        p = mode === :split ? (p0 + p25) / 2 : hit(V[(mode, k)], k)
        P8 = mode === :split ? 1 - (1 - p0)^4 * (1 - p25)^4 : 1 - (1 - p)^8
        push!(cells, rpad(@sprintf("%3.0f%% (%2.0f%%)", 100P8, 100p), 13))
    end
    gaps = [100 * (best8(2, mode) / BEST[2] - 1) for _ in 1:2000]
    @printf("%-12s%s  8-point SIR best of 8: median gap %.2f%%, within 1%% in %.0f%%\n", mode, join(cells), median(gaps), 100 * mean(gaps .<= 1))
end
