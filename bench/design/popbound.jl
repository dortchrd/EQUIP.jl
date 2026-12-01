# =================================================================================================
# design's search with local mating, its population and bound repair varied
#
#     julia -t 4 --project=bench bench/design/popbound.jl        (about 6 minutes)
#
# The question (the owner, 2026-12-01: "yes try population size and bound repair"): the 8-point
# SIR's best (0.2576) is reached only by BlackBoxOptim's radius-limited DEs (bench/design/suite.jl),
# whose other differences from design's search, now with local mating (mating.jl), are a population
# of 50 whatever the dimension and a random bound repair (a value past a bound becomes a random one
# between the bound and the parent's). Each, and a 50/50 mix of the repairs, at the same budget
# (10·D·500 evaluations; a population of 50 gets more generations), early stop and Nelder–Mead
# kept, 50 runs on each of the six problems.
#
# Measured 2026-12-01: runs within 1e-4 of each problem's best known value, or the gap of the best
# of 50; SIR 4 | SIR 8 | T1 4 | T1 6 | T2 | MT:
#   10·D, onto the bound (design's)   100% | +1.85% | 100% | 42% | 100% | 100%   mean 74%
#   50, onto the bound                 100% | +1.79% | 100% | 28% | 100% | 100%   mean 71%
#   10·D, random repair                 56% | +1.60% | 100% | 12% | 100% |  96%   mean 61%
#   50, random repair                   78% | +1.08% | 100% |  6% | 100% |  98%   mean 64%
#   10·D, either at random             100% | +1.85% | 100% | 22% | 100% |  98%   mean 70%
#   50, either at random               100% | +1.87% | 100% | 32% | 100% |  98%   mean 72%
# So design's search stays as it is: the random repair costs the optima on bounds (SIR 4-point
# 56-78%) and gets no nearer than 1.1% to the 8-point best, and a population of 50 helps nothing.
# =================================================================================================
using EQUIP, Random, Printf, Statistics
include(joinpath(@__DIR__, "problems.jl"))      # bench/design/problems.jl
const BEST = [0.24325512, 0.25759856, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435]
function search(d, rng, NP, generations, repair)
    lo, hi = d.lower, d.upper; D = length(lo)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP); trial = zeros(D)
    for _ in 1:generations
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            a, b, c = EQUIP._three_neighbors(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                if t < lo[j] || t > hi[j]
                    bnd = t < lo[j] ? lo[j] : hi[j]
                    mode = repair === :mix ? (rand(rng) < 0.5 ? :clamp : :random) : repair
                    t = mode === :clamp ? bnd : bnd + rand(rng) * (pop[i][j] - bnd)
                end
                trial[j] = t
            end
            st = EQUIP._rank(d, trial)
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i] = st, Fi, CRi; end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score); x, s, _ = EQUIP._nelder_mead(d, pop[i], score[i]); return s[1] > 0 ? Inf : s[2]
end
println("runs within 1e-4 of the best known (or the best of 50's gap): SIR 4 | SIR 8 | T1 4 | T1 6 | T2 | MT")
for (label, popsize, repair) in (("10·D, clamp (now)", :tenD, :clamp), ("50, clamp", 50, :clamp),
                                 ("10·D, random repair", :tenD, :random), ("50, random repair", 50, :random),
                                 ("10·D, mixed repair", :tenD, :mix), ("50, mixed repair", 50, :mix))
    cells = String[]; rates = Float64[]
    t = @elapsed for (k, (name, d0)) in enumerate(PROBLEMS)
        D = length(d0.lower); NP = popsize === :tenD ? 10D : popsize; gens = (10D * 500) ÷ NP
        v = fill(NaN, 50)
        Threads.@threads :dynamic for s in 1:50; v[s] = search(copy(d0), Xoshiro(s), NP, gens, repair); end
        hit = count(x -> x <= BEST[k] * (1 + 1e-4), v) / 50
        push!(cells, hit > 0 ? @sprintf("%4.0f%%", 100hit) : @sprintf("%+.2f%%", 100 * (minimum(v) / BEST[k] - 1))); push!(rates, hit)
    end
    @printf("%-22s %s   mean %3.0f%%  (%.0f s)\n", label, join(cells, " | "), 100 * mean(rates), t); flush(stdout)
end
