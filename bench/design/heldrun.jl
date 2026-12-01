# =================================================================================================
# design's search against the best package configurations on the held-out problems
#
#     julia -t 4 --project=bench bench/design/heldrun.jl        (about 10 minutes)
#
# bench/design/heldout.jl's six problems, 50 runs each from random points, the packages polished by
# Optim's Nelder–Mead.
#
# Measured 2026-12-01: runs within 1e-4 of the best found; SIR 5 | IVIM | kurtosis | VFA | CW qMT |
# T2; mean; best of 8:
#   design's search                          100% | 100% | 100% | 100% | 100% | 100%   100%  100%
#   BBO radius-limited DE, population 10·D    96% |  90% | 100% | 100% | 100% | 100%    98%  100%
#   BBO radius-limited DE (default)           86% |  90% | 100% | 100% |  96% | 100%    95%  100%
#   Metaheuristics DE                         88% |  84% | 100% | 100% |  78% | 100%    92%  100%
#   Metaheuristics SA                         90% |  92% | 100% | 100% |  58% | 100%    90%  100%
#   BBO DE rand/1/bin radius-limited          70% |  42% | 100% | 100% |  98% | 100%    85%  100%
#   Optim particle swarm                      30% |  68% | 100% | 100% |  62% | 100%    77%   99%
# design's search the only one at 100% of runs everywhere; but these are easier than the tuning
# problems (with 8 starts every method finds every optimum), and none has an interior optimum like
# the 8-point SIR's.
# =================================================================================================
using EQUIP, Random, Printf, Statistics
using BlackBoxOptim, Metaheuristics
import Optim
include(joinpath(@__DIR__, "heldout.jl"))      # bench/design/heldout.jl
objective(d) = x -> (r = EQUIP._rank(d, x); r[1] > 0 ? 1e3 + r[1] : (isfinite(r[2]) ? r[2] : 1e6))
polish(f, x, lo, hi) = (fc(y) = f(clamp.(y, lo, hi)); o = Optim.optimize(fc, collect(float.(x)), Optim.NelderMead(), Optim.Options(iterations = 200 * length(x))); fc(Optim.minimizer(o)))
bbo(method; kw...) = (f, d, s, lo, hi, b) -> (Random.seed!(s); r = bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = length(lo), Method = method, MaxFuncEvals = b, TraceMode = :silent, kw...); (best_fitness(r), best_candidate(r)))
function ours(f, d, s, lo, hi, b)
    r = EQUIP._onestart(d, Xoshiro(s), nothing, 10length(lo), b ÷ (10length(lo)), true); return (r.score[1] > 0 ? Inf : r.score[2]), nothing
end
function pswarm(f, d, s, lo, hi, b)
    Random.seed!(s); D = length(lo)
    o = Optim.optimize(f, lo .+ rand(Xoshiro(s), D) .* (hi .- lo), Optim.ParticleSwarm(lower = lo, upper = hi, n_particles = 10D), Optim.Options(iterations = b ÷ (10D)))
    return Optim.minimum(o), Optim.minimizer(o)
end
mh(alg) = (f, d, s, lo, hi, b) -> (r = Metaheuristics.optimize(f, boxconstraints(lb = lo, ub = hi), alg(s, length(lo), b)); (minimum(r), minimizer(r)))
const M = [("EQUIP design's search", :own, ours),
           ("BBO adaptive DE radius-limited (default)", :polish, bbo(:adaptive_de_rand_1_bin_radiuslimited)),
           ("BBO the same, population 10·D", :polish, (f, d, s, lo, hi, b) -> bbo(:adaptive_de_rand_1_bin_radiuslimited; PopulationSize = 10length(lo))(f, d, s, lo, hi, b)),
           ("BBO DE rand/1/bin radius-limited", :polish, bbo(:de_rand_1_bin_radiuslimited)),
           ("Metaheuristics DE", :polish, mh((s, D, b) -> DE(N = 10D, options = Options(f_calls_limit = b, seed = s)))),
           ("Metaheuristics SA", :polish, mh((s, D, b) -> SA(options = Options(f_calls_limit = b, seed = s)))),
           ("Optim particle swarm", :polish, pswarm)]
res = Dict{Tuple{Int,Int},Vector{Float64}}()
for (k, (pname, d0)) in enumerate(HELDOUT)
    lo, hi = d0.lower, d0.upper; D = length(lo); budget = 10D * 500
    for (j, (label, kind, run)) in enumerate(M)
        v = fill(NaN, 50)
        Threads.@threads :dynamic for s in 1:50
            d = copy(d0); f = objective(d)
            v[s] = try
                y, x = run(f, d, s, lo, hi, budget); y = kind === :own ? y : polish(f, x, lo, hi); y < 0 ? Inf : y
            catch e
                e isa InterruptException && rethrow(); NaN
            end
        end
        res[(k, j)] = v
    end
    @printf("done: %s\n", pname); flush(stdout)
end
best = [minimum(minimum(filter(isfinite, res[(k, j)]); init = Inf) for j in eachindex(M)) for k in eachindex(HELDOUT)]
@printf("\n%-42s %s   mean  best of 8\n", "runs within 1e-4 of the best found", join([first(p[1], 10) for p in HELDOUT], " | "))
for (j, (label, _, _)) in enumerate(M)
    rates = [count(x -> x <= best[k] * (1 + 1e-4), filter(!isnan, res[(k, j)])) / 50 for k in eachindex(HELDOUT)]
    cells = [rates[k] > 0 ? @sprintf("%9.0f%%", 100rates[k]) : @sprintf("%+9.2f%%", 100 * (minimum(filter(!isnan, res[(k, j)]); init = Inf) / best[k] - 1)) for k in eachindex(HELDOUT)]
    @printf("%-42s %s   %3.0f%%  %3.0f%%\n", label, join(cells, " | "), 100 * mean(rates), 100 * mean(1 .- (1 .- rates) .^ 8))
end
@printf("best found: %s\n", string(round.(best; sigdigits = 7)))
