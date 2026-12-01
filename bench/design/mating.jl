# =================================================================================================
# design's differential evolution with local mating, and with a two-peaked crossover too
#
#     julia -t 4 --project=bench bench/design/mating.jl        (about 3 minutes)
#
# The question (the owner, 2026-12-01: "then add local mating"): bench/design/suite.jl found only
# BlackBoxOptim's radius-limited DEs reaching all six problems' bests, and a variant of design's
# search with their two ideas (local mating; a crossover rate from two peaks, 0.1 or 0.95) the
# most reliable. Which of the two does it? design's jDE as it was, with local mating alone (the
# three members of a trial from the 8 neighbors on the population ring), and with both; its early
# stop and its own Nelder–Mead kept; 50 runs on each problem.
#
# Measured 2026-12-01: runs within 1e-4 of each problem's best known value, or the gap of the best
# of 50; SIR 4 | SIR 8 | T1 4 | T1 6 | T2 | MT:
#   as it was                       100% | +3.36% | 100% | 12% | 100% |  38%   mean 58%  (55 s)
#   local mating                    100% | +1.85% | 100% | 42% | 100% | 100%   mean 74%  (46 s)
#   local mating + two-peaked CR    100% | +1.95% | 100% | 46% | 100% | 100%   mean 74%  (47 s)
# So local mating, alone, now design's (search.jl, `_three_neighbors`); the 8-point SIR's best
# (0.2576, reached by BlackBoxOptim's radius-limited DEs in 1 of 50 runs) still out of reach.
# =================================================================================================
using EQUIP, Random, Printf, Statistics
include(joinpath(@__DIR__, "problems.jl"))      # bench/design/problems.jl
const BEST = Dict(1 => 0.24325512, 2 => 0.25759856, 3 => 0.0013202085, 4 => 0.0012618875, 5 => 1.2052904, 6 => 4.7343435)
function neighbors(rng, NP, i)
    off() = (k = rand(rng, 1:8); k <= 4 ? k - 5 : k - 4)
    a = off(); b = off(); while b == a; b = off(); end; c = off(); while c == a || c == b; c = off(); end
    return mod1(i + a, NP), mod1(i + b, NP), mod1(i + c, NP)
end
function search(d, rng, NP, generations, local_mating, twopeak)
    lo, hi = d.lower, d.upper; D = length(lo)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    peak() = rand(rng) < 0.5 ? 0.1 : 0.95
    F = fill(0.5, NP); CR = twopeak ? [peak() for _ in 1:NP] : fill(0.9, NP); trial = zeros(D)
    for _ in 1:generations
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? (twopeak ? clamp(peak() + 0.1 * randn(rng), 0, 1) : rand(rng)) : CR[i]
            a, b, c = local_mating ? neighbors(rng, NP, i) : EQUIP._three_others(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = clamp(t, lo[j], hi[j])
            end
            st = EQUIP._rank(d, trial)
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i] = st, Fi, CRi; end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score); x, s, _ = EQUIP._nelder_mead(d, pop[i], score[i]); return s[1] > 0 ? Inf : s[2]
end
@printf("%-42s %s\n", "hit rate (runs within 1e-4 of the best known) / gap of the best of 50", join([first(p[1], 14) for p in PROBLEMS], " | "))
for (label, lm, tp) in (("as now", false, false), ("local mating", true, false), ("local mating + two-peaked CR", true, true))
    cells = String[]; rates = Float64[]
    t = @elapsed for (k, (name, d0)) in enumerate(PROBLEMS)
        D = length(d0.lower); v = fill(NaN, 50)
        Threads.@threads :dynamic for s in 1:50; v[s] = search(copy(d0), Xoshiro(s), 10D, 500, lm, tp); end
        hit = count(x -> x <= BEST[k] * (1 + 1e-4), v) / 50; gap = 100 * (minimum(v) / BEST[k] - 1)
        push!(cells, hit > 0 ? @sprintf("%3.0f%%", 100hit) : @sprintf("%+.2f%%", gap)); push!(rates, hit)
    end
    @printf("%-42s %s   mean %.0f%%  (%.0f s)\n", label, join(cells, " | "), 100 * mean(rates), t)
end
