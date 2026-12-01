# =================================================================================================
# A copy move for replicated measurements in design's search
#
#     julia -t 4 --project=bench bench/design/copymove.jl        (about 3 minutes)
#
# The question (the owner, 2026-12-01: "for many cases you see repeated optimal solutions within
# the bound", then "Test the copy move in our differential evolution"): optimal protocols put their
# points on a few settings, replicates carrying the rest, and a search over independent points
# must make them coincide by chance. design's search (local mating, Optim's polish) with a copy
# move: after crossover, with probability pc, one of the trial's points copied onto another (every
# varied field not shared), so a replicate is one step away. pc 0, 10% and 25%; 50 runs on the six
# tuning (problems.jl) and six held-out (heldout.jl) problems.
#
# Measured 2026-12-01: runs within 1e-4 of the best known (the 8-point SIR: the best of 50's gap);
# SIR 4 | SIR 8 | T1 4 | T1 6 | T2 | MT; the held-out six:
#   copy  0%   100% | +1.83% | 100% | 48% | 100% | 100%   held-out 100% everywhere
#   copy 10%   100% | +3.16% | 100% | 74% | 100% |  94%   held-out 100%
#   copy 25%    96% | +0.01% | 100% | 82% | 100% |  70%   held-out 100%
# The 6-point T1 (its optimum repeats measurements) gains well beyond the noise (95% intervals
# 35-61, 60-84, 69-90%); MT (its optimum's offsets and powers all distinct) loses (70% at 25%,
# clearly); the 8-point SIR's best within 0.01% in one run at 25%, our search's first. No single pc
# for all: to try, a pc each member learns (jDE's way) or half the starts copying.
# =================================================================================================
using EQUIP, Random, Printf, Statistics
include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))   # bench/design/
const ALL = [PROBLEMS; HELDOUT]
const BEST = [0.24325512, 0.25759856, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435,
              1.602025, 0.7613163, 0.01962597, 0.1066692, 0.02900248, 0.0003317915]
npoints(::ProtocolDesign{N}) where {N} = N
function search(d, rng, NP, generations, pc)
    lo, hi = d.lower, d.upper; D = length(lo); N = npoints(d)
    blocks = [d.offsets[k] for k in eachindex(d.offsets) if !d.shared[k]]
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP); trial = zeros(D); n = NP
    for _ in 1:generations
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            a, b, c = EQUIP._three_neighbors(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = clamp(t, lo[j], hi[j])
            end
            if N > 1 && !isempty(blocks) && rand(rng) < pc           # the copy move
                k = rand(rng, 1:N); j = rand(rng, 1:N); while j == k; j = rand(rng, 1:N); end
                for off in blocks; trial[off+j] = trial[off+k]; end
            end
            st = EQUIP._rank(d, trial); n += 1
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i] = st, Fi, CRi; end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score); x, s, _ = EQUIP._polish(d, pop[i], score[i]); return s[1] > 0 ? Inf : s[2]
end
println("runs within 1e-4 of the best known (or the best of 50's gap); the 8-point SIR also runs within 2%")
println(join([first(p[1], 12) for p in ALL], " | "))
for pc in (0.0, 0.1, 0.25)
    cells = String[]; rates = Float64[]; near = 0
    t = @elapsed for (k, (name, d0)) in enumerate(ALL)
        D = length(d0.lower); v = fill(NaN, 50)
        Threads.@threads :dynamic for s in 1:50; v[s] = search(copy(d0), Xoshiro(s), 10D, 500, pc); end
        hit = count(x -> x <= BEST[k] * (1 + 1e-4), v) / 50; push!(rates, hit)
        k == 2 && (near = count(x -> x <= BEST[k] * 1.02, v))
        push!(cells, hit > 0 ? @sprintf("%4.0f%%", 100hit) : @sprintf("%+.2f%%", 100 * (minimum(v) / BEST[k] - 1)))
    end
    @printf("copy %4.0f%%: %s\n   mean: tuning six %3.0f%%, held-out six %3.0f%%; 8-point SIR within 2%%: %d of 50  (%.0f s)\n", 100pc,
            join(cells, " | "), 100 * mean(rates[1:6]), 100 * mean(rates[7:12]), near, t); flush(stdout)
end
