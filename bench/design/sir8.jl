# =================================================================================================
# The 8-point SIR's best (0.2576): how often each strategy gets near it, 100 runs
#
#     julia -t 4 --project=bench bench/design/sir8.jl        (about 4 minutes)
#
# walk.jl's 8-point column is a best of 50, an extreme value; here the runs within 0.1, 0.5, 1 and
# 2% of the best known. BlackBoxOptim's own runs from bench/design/suite.csv (50, Optim's Nelder–Mead).
#
# Measured 2026-12-01, runs within 0.5% / 1% / 2% (median gap):
#   ours                                        0 / 0 / 5 of 100 (4.1%)
#   BlackBoxOptim-like (walk.jl's imitation)    2 / 2 / 3 of 100 (4.8%)
#   ours + random repair                        0 / 0 / 2 of 100 (5.7%)
#   ours + random repair + population 50        0 / 0 / 11 of 100 (4.5%)
#   BlackBoxOptim's default (its own code)      1 / 1 / 15 of 50
#   BlackBoxOptim's DE rand/1/bin radius-lim.   1 / 1 / 8 of 50
# Near-optimal runs are rare for every strategy; BlackBoxOptim's own code gets within 2% six times
# as often as ours (30% against 5%), which the imitation does not reproduce: what does it is in what
# the imitation leaves out (its target chosen at random within a random window, its exact F and CR
# adaptation) or in the polish (its runs Optim's Nelder–Mead, ours design's).
# =================================================================================================
using EQUIP, Random, Printf, Statistics
include(joinpath(@__DIR__, "problems.jl"))      # bench/design/problems.jl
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
d0 = PROBLEMS[2][2]; D = length(d0.lower); best = 0.25759856
out = Dict{String,Vector{Float64}}()
for (label, opt) in (("ours", OURS), ("BlackBoxOptim-like", BBO), ("ours + random repair", merge(OURS, (repair = :random,))),
                     ("ours + random repair + population 50", merge(OURS, (repair = :random, popsize = 50))))
    v = fill(NaN, 100)
    Threads.@threads :dynamic for s in 1:100; v[s] = search(copy(d0), Xoshiro(s), 10D * 500; opt...); end
    out[label] = v
    g = 100 .* (v ./ best .- 1)
    @printf("%-40s of 100 runs: within 0.1%% %3d, 0.5%% %3d, 1%% %3d, 2%% %3d; median gap %.2f%%, best %.2f%%\n", label,
            count(<=(0.1), g), count(<=(0.5), g), count(<=(1), g), count(<=(2), g), median(g), minimum(g))
    flush(stdout)
end
