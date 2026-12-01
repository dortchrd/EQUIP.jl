# =================================================================================================
# design's search against the global optimizers of Julia's main packages, 50 runs each
#
#     julia -t 4 --project=bench bench/design/optimizers.jl        (about 15 minutes)
#
# The question (the owner, 2026-12-01): "in our past we ran 50 times and picked best. the goal is
# to just find the optimal solution. do each 50 times and look across more optimizations and
# benchmark". 17 methods, each 50 times from random points (design's search through its
# one-start function, without the design's own protocol: no head start), each run polished by
# Optim's Nelder–Mead (design's search also with its own), at the same budget: Dortch 2018 Table
# 2's 4-point SIR (D = 8, 40 000 evaluations a run) and an 8-point SIR (D = 16, 80 000). The
# packages see the objective with a penalty for the constraint (1e3 + the violation) and the
# undetermined protocols' Inf as 1e6.
#
# Measured 2026-12-01 (4 threads; BlackBoxOptim 0.6.13 unseeded then: its RngSeed is ignored,
# seeded here now through Random.seed!; Metaheuristics 3.6.1, CMAEvolutionStrategy 0.2.6, Optim
# 2.3.2, NLopt 1.2.1). Best of 50 / runs within 1e-4 of the best any method found / median; each
# method's 50 runs took 30-46 s of one thread (D = 8) and 78-160 s (D = 16), the objective
# being nearly all of it:
#                                 4-point (optimum 0.243255)       8-point (best found 0.257599)
#   EQUIP jDE + own NM            0.243255  50/50  0.243255         0.266242  0/50  0.268900
#   EQUIP jDE + Optim NM          0.243255  47/50  0.243255         0.265730  0/50  0.268165
#   BBO adaptive DE               0.243255  15/50  0.292021         0.257599  2/50  0.277769
#   BBO xNES                      0.243255   2/50  0.292021         0.272076  0/50  0.339165
#   BBO generating set search     0.243255  20/50  0.275898         0.262192  0/50  0.274962
#   Metaheuristics DE             0.243255  23/50  0.292021         0.257634  0/50  0.268124
#   Metaheuristics PSO            0.243255   9/50  0.321269         0.262205  0/50  0.319562
#   Metaheuristics ABC            0.292021   0/50  0.562410         0.300353  0/50  0.577466
#   Metaheuristics ECA            0.292021   0/50  0.292021         0.278084  0/50  0.348199
#   Metaheuristics SA             0.243255  42/50  0.243256         0.262251  0/50  0.268052
#   CMA-ES                        0.292021   0/50  0.292021         0.277427  0/50  0.281375
#   Optim particle swarm          0.243255  39/50  0.243256         0.262186  0/50  0.268006
#   Optim SAMIN                   0.243255   2/50  0.292021         0.257601  1/50  0.277800
#   NLopt CRS2                    0.243255  13/50  0.292021         0.262186  0/50  0.307301
#   NLopt ISRES                   0.292021   0/50  0.292021         0.277953  0/50  0.296712
#   NLopt ESCH                    0.243255  15/50  0.259773         0.257629  0/50  0.266527
#   NLopt DIRECT-L (one run)      never left the Inf region
# Read: as best of 50, the 4-point optimum is found by 11 of the 17, design's search in every run
# (one start would do). At D = 16, design's search never finds the best basin: its best of 50 is
# 3.3% above the 0.2576 that four methods reach (BlackBoxOptim's adaptive DE, Optim's SAMIN,
# Metaheuristics' DE, NLopt's ESCH; each in only a few of 50 runs), though its median is among the
# best. Checked (bench/design/jde_variants.jl): not its budget (2× and 4× the generations, best
# 0.2659); not only its clamping onto bounds (repaired halfway to the bound instead: 34/50 on the
# 4-point design and no better at D = 16; either at random: 50/50 and 0.2629, still 0/50). The
# best 8-point protocol repeats a measurement, three points at TI ≈ 0.31 s, TD ≈ 1.0 s, and puts
# two TIs and two TDs on the 10-ms bounds; design's puts three and three: 15.8 s of scan against
# 19.1, each tissue's error term larger (0.0169 against 0.0135 for the worst).
# =================================================================================================
using EQUIP, Random, Printf, Statistics
using BlackBoxOptim, Metaheuristics, CMAEvolutionStrategy, NLopt
import Optim
const RUNS = 50
tissues = [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]
ss = scenarios(QMTSIR, tissues; kmf = 12.5)
sir(m) = ProtocolDesign(m, ss; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                        constraints = m -> m.TI .+ m.TD .- 0.5, scantime = m -> sum(m.TI .+ m.TD .+ 0.3))
problems = [("SIR 4-point (D = 8, Table 2)", sir(QMTSIR(; SIR_4POINT..., magnitude = false)), 40_000),
            ("SIR 8-point (D = 16)", sir(QMTSIR(TI = collect(range(0.02, 2.0, 8)), TD = fill(1.0, 8), magnitude = false)), 80_000)]
objective(d) = x -> (r = EQUIP._rank(d, x); r[1] > 0 ? 1e3 + r[1] : (isfinite(r[2]) ? r[2] : 1e6))
function polish(f, x, lo, hi)
    fc(y) = f(clamp.(y, lo, hi))
    o = Optim.optimize(fc, x, Optim.NelderMead(), Optim.Options(iterations = 200 * length(x)))
    return fc(Optim.minimizer(o))
end
function nlopt(alg, f, lo, hi, budget, s)
    D = length(lo)
    opt = NLopt.Opt(alg, D)
    opt.lower_bounds, opt.upper_bounds, opt.maxeval = lo, hi, budget
    opt.min_objective = (x, g) -> f(x)
    NLopt.srand(s)
    minf, minx, _ = NLopt.optimize(opt, lo .+ rand(Xoshiro(s), D) .* (hi .- lo))
    return minf, minx
end
# each method: s -> (value, x) for one run, given its own objective f; :own marks design's own polish
methods(lo, hi, budget, D, NP) = [
    ("EQUIP jDE + own NM", :own, (f, d, s) -> (r = EQUIP._onestart(d, Xoshiro(s), nothing, NP, budget ÷ NP, true); (f(r.x), r.x))),
    ("EQUIP jDE + Optim NM", :polish, (f, d, s) -> (r = EQUIP._onestart(d, Xoshiro(s), nothing, NP, budget ÷ NP, false); (f(r.x), r.x))),
    ("BBO adaptive DE", :polish, (f, d, s) -> (Random.seed!(s); r = bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = D, MaxFuncEvals = budget,
        Method = :adaptive_de_rand_1_bin_radiuslimited, TraceMode = :silent); (best_fitness(r), best_candidate(r)))),
    ("BBO xNES", :polish, (f, d, s) -> (Random.seed!(s); r = bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = D, MaxFuncEvals = budget,
        Method = :xnes, TraceMode = :silent); (best_fitness(r), best_candidate(r)))),
    ("BBO generating set search", :polish, (f, d, s) -> (Random.seed!(s); r = bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = D, MaxFuncEvals = budget,
        Method = :generating_set_search, TraceMode = :silent); (best_fitness(r), best_candidate(r)))),
    ("Metaheuristics DE", :polish, (f, d, s) -> (r = Metaheuristics.optimize(f, boxconstraints(lb = lo, ub = hi), DE(N = NP, options = Options(f_calls_limit = budget, seed = s))); (minimum(r), minimizer(r)))),
    ("Metaheuristics PSO", :polish, (f, d, s) -> (r = Metaheuristics.optimize(f, boxconstraints(lb = lo, ub = hi), PSO(N = NP, options = Options(f_calls_limit = budget, seed = s))); (minimum(r), minimizer(r)))),
    ("Metaheuristics ABC", :polish, (f, d, s) -> (r = Metaheuristics.optimize(f, boxconstraints(lb = lo, ub = hi), ABC(N = NP, options = Options(f_calls_limit = budget, seed = s))); (minimum(r), minimizer(r)))),
    ("Metaheuristics ECA", :polish, (f, d, s) -> (r = Metaheuristics.optimize(f, boxconstraints(lb = lo, ub = hi), ECA(options = Options(f_calls_limit = budget, seed = s))); (minimum(r), minimizer(r)))),
    ("Metaheuristics SA", :polish, (f, d, s) -> (r = Metaheuristics.optimize(f, boxconstraints(lb = lo, ub = hi), SA(options = Options(f_calls_limit = budget, seed = s))); (minimum(r), minimizer(r)))),
    ("CMA-ES", :polish, (f, d, s) -> (r = CMAEvolutionStrategy.minimize(f, lo .+ rand(Xoshiro(s), D) .* (hi .- lo), 0.25 * minimum(hi .- lo);
        lower = lo, upper = hi, maxfevals = budget, verbosity = 0, seed = s); (fbest(r), xbest(r)))),
    ("Optim particle swarm", :polish, (f, d, s) -> (Random.seed!(s); o = Optim.optimize(f, lo .+ rand(Xoshiro(s), D) .* (hi .- lo),
        Optim.ParticleSwarm(lower = lo, upper = hi, n_particles = NP), Optim.Options(iterations = budget ÷ NP)); (Optim.minimum(o), Optim.minimizer(o)))),
    ("Optim SAMIN", :polish, (f, d, s) -> (Random.seed!(s); o = Optim.optimize(f, lo, hi, lo .+ rand(Xoshiro(s), D) .* (hi .- lo),
        Optim.SAMIN(verbosity = 0), Optim.Options(iterations = budget)); (Optim.minimum(o), Optim.minimizer(o)))),
    ("NLopt CRS2", :polish, (f, d, s) -> nlopt(:GN_CRS2_LM, f, lo, hi, budget, s)),
    ("NLopt ISRES", :polish, (f, d, s) -> nlopt(:GN_ISRES, f, lo, hi, budget, s)),
    ("NLopt ESCH", :polish, (f, d, s) -> nlopt(:GN_ESCH, f, lo, hi, budget, s)),
    ("NLopt DIRECT-L (deterministic: once)", :polish, (f, d, s) -> nlopt(:GN_DIRECT_L, f, lo, hi, budget, s)),
]
for (pname, d0, budget) in problems
    lo, hi = d0.lower, d0.upper
    D, NP = length(lo), 10 * length(lo)
    println("\n== ", pname, ": ", RUNS, " runs a method, ", budget, " evaluations a run (+ the polish), ", Threads.nthreads(), " threads")
    rows = []
    for (label, kind, run) in methods(lo, hi, budget, D, NP)
        n = occursin("deterministic", label) ? 1 : RUNS
        vals, ts = fill(NaN, n), fill(NaN, n)
        wall = @elapsed Threads.@threads :dynamic for s in 1:n
            d = copy(d0); f = objective(d)
            t = @elapsed begin
                v = try
                    y, x = run(f, d, s)
                    kind === :own ? y : polish(f, x, lo, hi)
                catch e
                    e isa InterruptException && rethrow(); NaN
                end
            end
            vals[s], ts[s] = v, t
        end
        push!(rows, (label, vals, ts, wall))
        @printf("  %-38s done (%.0f s)\n", label, wall); flush(stdout)
    end
    best = minimum(minimum(filter(!isnan, r[2]); init = Inf) for r in rows)
    @printf("  best found by any method: %.6f\n", best)
    @printf("  %-38s %10s %8s %10s %10s %10s\n", "method", "best", "reach it", "median", "s a run", "50 runs, s")
    for (label, vals, ts, wall) in rows
        ok = filter(!isnan, vals)
        isempty(ok) && (@printf("  %-38s failed\n", label); continue)
        @printf("  %-38s %10.6f %5d/%-3d %10.6f %10.2f %10.0f\n", label, minimum(ok), count(v -> v <= best * (1 + 1e-4), ok), length(vals),
                median(ok), median(ts), sum(ts))
    end
    flush(stdout)
end
