# =================================================================================================
# What makes design's search more reliable than BlackBoxOptim's default: a walk-through
#
#     julia -t 4 --project=bench bench/design/walk.jl        (about 10 minutes)
#
# The question (the owner, 2026-12-01: "what is ours doing that is special and different", then
# "yes run the walk-through", and "i think bounds handling is probably a big factor"): design's
# search (local mating, as built) and a version of it set up as BlackBoxOptim's default (population
# 50, random bound repair, crossover rate and F from two peaks, constraints as a penalty), each
# feature switched alone in each direction; local mating, acceptance of ties and design's Nelder–Mead
# the same in all; the same budget; 50 runs on each of bench/design/problems.jl's six problems.
# (BlackBoxOptim's choice of target, a random member of a random window rather than each member in
# turn, is not imitated.)
#
# Measured 2026-12-01: runs within 1e-4 of each problem's best known value (the 8-point SIR: the
# gap of the best of 50); SIR 4 | SIR 8 | T1 4 | T1 6 | T2 | MT; mean; best of 8 (1 − (1 − p)^8):
#   ours                                    100% | +1.85% | 100% | 42% | 100% | 100%   74%  83%
#   BlackBoxOptim-like                       84% | +0.38% |  98% |  8% | 100% |  88%   63%  75%
#   BBO-like, but ours: bound repair        100% | +3.18% | 100% | 50% | 100% | 100%   75%  83%
#   BBO-like, but ours: population           62% | +2.52% | 100% |  2% | 100% |  36%   50%  69%
#   BBO-like, but ours: crossover rate       72% | +1.99% | 100% | 12% | 100% |  88%   62%  77%
#   BBO-like, but ours: F                    64% | +1.81% | 100% |  6% | 100% | 100%   62%  73%
#   BBO-like, but ours: constraints          86% | +2.01% |  98% |  8% | 100% |  90%   64%  75%
#   ours, but BBO's: bound repair            56% | +1.60% | 100% | 12% | 100% |  96%   61%  77%
#   ours, but BBO's: population             100% | +1.79% | 100% | 28% | 100% | 100%   71%  82%
#   ours, but BBO's: crossover rate         100% | +2.09% | 100% | 52% | 100% |  96%   75%  83%
#   ours, but BBO's: F                      100% | +3.21% | 100% | 44% | 100% |  94%   73%  83%
#   ours, but BBO's: constraints            100% | +1.90% | 100% | 42% | 100% | 100%   74%  83%
# So the bound repair is the whole difference in reliability, either way: our placing a value past
# a bound on it, against a random value between the bound and the parent's. Crossover rate, F and
# constraint handling (ranking or penalty) change nothing beyond the noise (a hit rate of 50 runs:
# ±7 points near 40%); the population only matters with the random repair. The 8-point SIR's
# column is a best of 50, an extreme value: sir8.jl counts runs near it instead.
# =================================================================================================
using EQUIP, Random, Printf, Statistics
include(joinpath(@__DIR__, "problems.jl"))      # bench/design/problems.jl
const BEST = [0.24325512, 0.25759856, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435]
cauchy(rng) = tan(π * (rand(rng) - 0.5))
function search(d, rng, budget; repair = :clamp, popsize = :tenD, cr = :jde, fd = :jde, cons = :rank)
    lo, hi = d.lower, d.upper; D = length(lo)
    NP = popsize === :tenD ? 10D : 50; gens = budget ÷ NP
    rank(x) = cons === :rank ? EQUIP._rank(d, x) : (r = EQUIP._rank(d, x); (0.0, r[1] > 0 ? 1e3 + r[1] : (isfinite(r[2]) ? r[2] : 1e6)))
    newF() = fd === :jde ? 0.1 + 0.9 * rand(rng) : clamp((rand(rng) < 0.5 ? 0.65 : 1.0) + 0.1 * cauchy(rng), 0.1, 1.0)
    newCR() = cr === :jde ? rand(rng) : clamp((rand(rng) < 0.5 ? 0.1 : 0.95) + 0.1 * cauchy(rng), 0.0, 1.0)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [rank(x) for x in pop]
    F = fd === :jde ? fill(0.5, NP) : [newF() for _ in 1:NP]
    CR = cr === :jde ? fill(0.9, NP) : [newCR() for _ in 1:NP]
    trial = zeros(D)
    for _ in 1:gens
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? newF() : F[i]
            CRi = rand(rng) < 0.1 ? newCR() : CR[i]
            a, b, c = EQUIP._three_neighbors(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                if t < lo[j] || t > hi[j]
                    bnd = t < lo[j] ? lo[j] : hi[j]
                    t = repair === :clamp ? bnd : bnd + rand(rng) * (pop[i][j] - bnd)
                end
                trial[j] = t
            end
            st = rank(trial)
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i] = st, Fi, CRi; end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score); s0 = EQUIP._rank(d, pop[i])
    x, s, _ = EQUIP._nelder_mead(d, pop[i], s0); return s[1] > 0 ? Inf : s[2]
end
const OURS = (repair = :clamp, popsize = :tenD, cr = :jde, fd = :jde, cons = :rank)
const BBO = (repair = :random, popsize = 50, cr = :two, fd = :two, cons = :penalty)
const NAMES = (repair = "bound repair", popsize = "population", cr = "crossover rate", fd = "F", cons = "constraints")
configs = [("ours", OURS), ("BlackBoxOptim-like", BBO)]
for k in keys(OURS); push!(configs, ("BBO-like, but ours: " * NAMES[k], merge(BBO, NamedTuple{(k,)}((OURS[k],))))); end
for k in keys(OURS); push!(configs, ("ours, but BBO's: " * NAMES[k], merge(OURS, NamedTuple{(k,)}((BBO[k],))))); end
println("runs within 1e-4 of the best known (or the best of 50's gap): SIR 4 | SIR 8 | T1 4 | T1 6 | T2 | MT")
for (label, opt) in configs
    cells = String[]; rates = Float64[]
    t = @elapsed for (k, (name, d0)) in enumerate(PROBLEMS)
        D = length(d0.lower); v = fill(NaN, 50)
        Threads.@threads :dynamic for s in 1:50; v[s] = search(copy(d0), Xoshiro(s), 10D * 500; opt...); end
        hit = count(x -> x <= BEST[k] * (1 + 1e-4), v) / 50
        push!(cells, hit > 0 ? @sprintf("%4.0f%%", 100hit) : @sprintf("%+.2f%%", 100 * (minimum(v) / BEST[k] - 1))); push!(rates, hit)
    end
    @printf("%-44s %s   mean %3.0f%%  best of 8: %3.0f%%  (%.0f s)\n", label, join(cells, " | "), 100 * mean(rates),
            100 * mean(1 .- (1 .- rates) .^ 8), t); flush(stdout)
end
