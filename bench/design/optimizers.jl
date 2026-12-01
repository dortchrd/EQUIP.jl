# =================================================================================================
# design's search (jDE + Nelder–Mead, src/design/search.jl) against package optimizers
#
#     julia -t 1 --project=bench bench/design/optimizers.jl        (about 3 minutes)
#
# The question (the owner, 2026-12-01, on hand-written code against tested packages): could an
# established optimizer replace design's own differential evolution and Nelder–Mead (about 100
# lines)? Three problems, the same evaluation budget for every method, one thread, 8 seeds; each
# run's best value (lower is better): Dortch 2018 Table 2's 4-point SIR (D = 8, the constraint
# TI + TD ≥ 0.5 s; the paper's optimum 0.2433), an 8-point SIR (D = 16), and MTR's CNR efficiency
# (examples/mtr_design.jl, D = 4, SAR and TR constraints). design ranks feasibility first (no
# penalty weight); the packages get the objective with a penalty, 1e3 + the violation (Metaheuristics'
# own constraint handling, f returning (fx, gx, hx), returned infeasible points as set up here).
#
# Measured 2026-12-01 (BlackBoxOptim 0.6.13, Metaheuristics 3.6.1, CMAEvolutionStrategy 0.2.6), best /
# median / worst of 8 runs, every method from random points (design's search without the design's
# own protocol in its population; with it, as `design` runs, the same results), and the time a run:
#   4-point SIR, 40 000 evaluations   EQUIP          0.243255 / 0.243255 / 0.243255   0.64 s
#                                     BlackBoxOptim  0.243255 / 0.267638 / 0.292021   0.62 s
#                                     Metaheur. DE   0.243260 / 0.243310 / 0.292124   0.56 s
#                                     Metaheur. ECA  3.14 / 751 / 4e7 (feasible, not converged)
#                                     CMA-ES         0.292021 in all 8
#   8-point SIR, 80 000 evaluations   EQUIP          0.268407 / 0.269054 / 0.269866   1.71 s
#                                     BlackBoxOptim  0.257599 / 0.269809 / 0.281377   2.27 s (its
#                                                    runs vary between invocations, seed or not)
#                                     Metaheur. DE   0.284121 / 0.289989 / 0.328040   1.69 s
#                                     CMA-ES         0.277768 / 0.281375 / 0.295655   2.16 s
#   MTR, 8 000 evaluations            all within 1e-4 of −31.0339 (EQUIP and ECA in every run)
# Why the packages fall short on the 4-point design (the owner: "that seems odd and concerning";
# checked, not assumed): not the constraint (0.4% of random protocols break it), not a head start
# (the results above have none), not the objective's infinite region (91% of random protocols:
# the parameters undetermined; every method left it in every run). It is a second optimum of
# another structure, 0.292021: TI 0.01, 0.28, 0.75, 2.91 s, TD 4.35, 2.67, 0.01, 0.01 s, against
# the optimum's TI 0.01, 0.01, 0.28, 1.01 s, TD 4.19, 0.71, 2.72, 0.01 s: each tissue's error
# term the same to 0.0002, but 20% more scan time (12.2 against 10.1 s), from which values sit on
# the 10-ms bounds. Leaving it moves several values at once through worse protocols. design's
# search is built for that (search.jl): a trial past a bound lands on it, so the population tries
# which values sit on bounds; its crossover (CR about 0.9) moves many values at once; a trial no
# worse is accepted. CMA-ES, one adapting Gaussian, stays in the basin it starts converging in.
# At D = 16 neither wins outright: one BlackBoxOptim run found 0.2576, 4% below design's best,
# its median the same as design's; more starts (design runs 2 per thread, these runs one)
# would help. Kept; any optimizer can still be used on `design(f, lower, upper)`'s objective.
# Not tried: a gradient method (no exact gradient of the objective with respect to the
# acquisition yet, and a minimax objective has corners where its worst scenarios tie).
# =================================================================================================
using EQUIP, Random, Printf, Statistics
using BlackBoxOptim, Metaheuristics, CMAEvolutionStrategy
const NSEED = 8
# the problems: (name, rank function x -> (violation, value), lower, upper, start, budget)
tissues = [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]
ss = scenarios(QMTSIR, tissues; kmf = 12.5)
sir(m) = ProtocolDesign(m, ss; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                        constraints = m -> m.TI .+ m.TD .- 0.5, scantime = m -> sum(m.TI .+ m.TD .+ 0.3))
d4 = sir(QMTSIR(; SIR_4POINT..., magnitude = false))                                    # Dortch 2018 Table 2
d8 = sir(QMTSIR(TI = collect(range(0.02, 2.0, 8)), TD = fill(1.0, 8), magnitude = false))  # 8 points
# MTR's CNR efficiency (examples/mtr_design.jl), negated
wm = (PSR = 0.15, kmf = 20.0, T2f = 0.040, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
lesion = merge(wm, (PSR = 0.08, T2f = 0.070, R1f = 0.9, R1obs = 0.85))
protocol(x) = QMTYarnykh(offset = [x[1], 0.0], B1e = [x[2], 0.0], tm = 0.012, ts = 0.002, TR = x[3], FA = x[4])
function negcnr(x)
    p = protocol(x); g(y) = mtr(y[1], y[2])
    a, b = propagate(p, wm, g; snr = 800), propagate(p, lesion, g; snr = 800)
    return -abs(a.truth - b.truth) / sqrt(a.sd^2 + b.sd^2) / sqrt(2 * x[3])
end
mtrrank(x) = (v = max(0, -(25.6 - x[2]^2 * 0.012 / x[3])) + max(0, -(x[3] - 0.014)); v > 0 ? (v, Inf) : (0.0, negcnr(x)))
problems = [("SIR 4-point (D = 8, Table 2)", x -> EQUIP._rank(d4, x), d4.lower, d4.upper, d4, 40_000),
            ("SIR 8-point (D = 16)", x -> EQUIP._rank(d8, x), d8.lower, d8.upper, d8, 80_000),
            ("MTR CNR efficiency (D = 4)", mtrrank, [2e3, 1.0, 0.02, 3.0], [20e3, 12.0, 0.1, 30.0], nothing, 8_000)]
pen(rank) = x -> (r = rank(x); r[1] > 0 ? 1e3 + r[1] : r[2])           # penalty for packages without constraints
for (name, rank, lo, hi, d, budget) in problems
    D = length(lo)
    println("\n== ", name, ": budget ", budget, " evaluations a run")
    f = pen(rank)
    results = Dict{String,Vector{Tuple{Float64,Float64}}}()
    function run!(label, g)
        v = Tuple{Float64,Float64}[]
        for s in 1:NSEED
            t = @elapsed y = g(s)
            push!(v, (y, t))
        end
        vals = first.(v)
        @printf("  %-34s best %.6f  median %.6f  worst %.6f   %.2f s a run\n", label, minimum(vals), median(vals), maximum(vals), median(last.(v)))
    end
    # design's search: jDE (popsize 10·D) for budget/popsize generations, then Nelder–Mead
    NP = 10D
    if d === nothing
        run!("EQUIP jDE + Nelder–Mead", s -> design(negcnr, lo, hi; start = [2e3, 6.0, 0.030, 10.0], constraints = x -> [25.6 - x[2]^2 * 0.012 / x[3], x[3] - 0.014],
                                                     starts = 1, rng = Xoshiro(s), generations = budget ÷ NP, round = nothing).value)
    else
        # its one-start function without the design's own protocol: from random points, as the packages
        run!("EQUIP jDE + Nelder–Mead", s -> (r = EQUIP._onestart(copy(d), Xoshiro(s), nothing, NP, budget ÷ NP, true);
                                             r.score[1] > 0 ? Inf : r.score[2]))
    end
    run!("BlackBoxOptim adaptive DE", s -> best_fitness(bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = D,
                                         Method = :adaptive_de_rand_1_bin_radiuslimited, MaxFuncEvals = budget,
                                         TraceMode = :silent, RandomizeRngSeed = false, RngSeed = s)))
    # (its own constraint handling, f returning (fx, gx, hx), returned infeasible points here: the penalty instead)
    mh(alg) = s -> minimum(Metaheuristics.optimize(f, boxconstraints(lb = lo, ub = hi), alg(s)))
    run!("Metaheuristics DE", mh(s -> DE(N = NP, options = Options(f_calls_limit = budget, seed = s))))
    run!("Metaheuristics ECA", mh(s -> ECA(options = Options(f_calls_limit = budget, seed = s))))
    run!("CMA-ES", s -> (Random.seed!(s); x0 = lo .+ rand(Xoshiro(s), D) .* (hi .- lo);
                         fbest(CMAEvolutionStrategy.minimize(f, x0, 0.25 * minimum(hi .- lo); lower = lo, upper = hi, maxfevals = budget, verbosity = 0, seed = s))))
end
