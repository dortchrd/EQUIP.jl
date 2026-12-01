# =================================================================================================
# design's search against 22 package configurations, 50 runs each, on six design problems
#
#     julia -t 4 --project=bench bench/design/suite.jl        (about 40 minutes; RUNS=, ONLY=1,3)
#     julia bench/design/summary.jl                           (the table below, from suite.csv)
#
# The question (the owner, 2026-12-01: "the goal is to just find the optimal solution", "You can't
# test on a single model", "A black box optim has a ton of options"): bench/design/problems.jl's
# six problems; 24 configurations, each 50 times from random points at the same budget (10·D·500
# evaluations), polished by Optim's Nelder–Mead (design's search by its own): design's search and
# a variant with BlackBoxOptim's ideas (local mating: donors from the 8 nearest on the population
# ring; crossover from two peaks, 0.1 or 0.95), BlackBoxOptim's 15 methods and options,
# Metaheuristics' DE and SA, NLopt's ESCH, Optim's SAMIN and particle swarm, a TikTak multistart
# (MultistartOptimization, BOBYQA) and QuadDIRECT (timholy/QuadDIRECT.jl, not in the General
# registry), the last two deterministic, run once.
#
# Measured 2026-12-01 (BlackBoxOptim 0.6.13 seeded through Random.seed!, its RngSeed ignored;
# Metaheuristics 3.6.1, NLopt 1.2.1, Optim 2.3.2, MultistartOptimization 0.3.1, QuadDIRECT 0.1.2):
# each method's best of 50 against the best any method found, its gap (%), or 0 and its hit rate
# (runs within 1e-4 of that best); problems reached, and the mean hit rate. Runs take about the
# same time for every method, the objective being nearly all of it.
#   gap of the best of 50 to the best found (%)      SIR 4-point   SIR 8-point T1 IR with TD T1 IR with TD biexponential     pulsed MT  reached  hit rate
#   EQUIP jDE + own NM                                  0 (100%)          3.36      0 (100%)       0 (12%)      0 (100%)       0 (38%)     5/6       58%
#   EQUIP jDE, local mating + 2-peak CR                 0 (100%)          2.16      0 (100%)       0 (38%)      0 (100%)      0 (100%)     5/6       73%
#   BBO adaptive DE radius-limited (default)             0 (36%)        0 (2%)      0 (100%)        0 (4%)      0 (100%)       0 (66%)     6/6       51%
#   BBO the same, population 10·D                        0 (62%)          0.01      0 (100%)        0 (2%)      0 (100%)       0 (84%)     5/6       58%
#   BBO adaptive DE                                      0 (82%)          1.78      0 (100%)          0.10      0 (100%)       0 (52%)     4/6       56%
#   BBO DE rand/1/bin                                    0 (28%)          1.04      0 (100%)          0.10      0 (100%)       0 (38%)     4/6       44%
#   BBO DE rand/1/bin radius-limited                     0 (26%)        0 (2%)      0 (100%)        0 (4%)      0 (100%)       0 (60%)     6/6       49%
#   BBO DE rand/2/bin                                    0 (28%)          0.94       0 (78%)          0.04       0 (98%)        0 (6%)     4/6       35%
#   BBO DE rand/2/bin radius-limited                     0 (42%)          1.84      0 (100%)       0 (10%)       0 (96%)       0 (32%)     5/6       47%
#   BBO xNES                                              0 (4%)          4.66       0 (88%)          0.02       0 (66%)         12.03     3/6       26%
#   BBO dxNES                                             0 (2%)          8.25       0 (28%)          0.01       0 (80%)         12.14     3/6       18%
#   BBO separable NES                                      20.05          0.66       0 (28%)          0.04       0 (96%)        0 (2%)     3/6       21%
#   BBO generating set search                            0 (38%)          0.02       0 (14%)          0.05      0 (100%)       0 (32%)     4/6       31%
#   BBO probabilistic descent                             0 (6%)         12.61       0 (36%)          0.11       0 (96%)        0 (2%)     4/6       23%
#   BBO resampling memetic                               0 (26%)          1.79       0 (56%)          0.06      0 (100%)        0 (2%)     4/6       31%
#   BBO resampling inheritance memetic                   0 (26%)          0.07       0 (42%)          0.01      0 (100%)       0 (14%)     4/6       30%
#   BBO random search (baseline)                            9.26         18.52       0 (20%)          0.11       0 (36%)          0.01     2/6        9%
#   Metaheuristics DE                                    0 (46%)          0.01      0 (100%)          0.02      0 (100%)       0 (18%)     4/6       44%
#   Metaheuristics SA                                    0 (84%)          1.81       0 (98%)       0 (12%)       0 (98%)       0 (74%)     5/6       61%
#   NLopt ESCH                                           0 (30%)          0.01       0 (40%)          0.03      0 (100%)       0 (10%)     4/6       30%
#   Optim SAMIN                                           0 (8%)        0 (2%)       0 (90%)          0.02      0 (100%)       0 (22%)     5/6       37%
#   Optim particle swarm                                 0 (78%)          1.78       0 (92%)       0 (14%)       0 (98%)       0 (64%)     5/6       58%
#   TikTak multistart + BOBYQA (deterministic: onc         20.05         13.47      0 (100%)          3.59         34.44          0.82     1/6       17%
#   QuadDIRECT (deterministic: once)                411090930.86  388200822.06         12.11         18.37           Inf      21022.25     0/6        0%
# Read: only BlackBoxOptim's radius-limited DEs (its default, adaptive, and plain rand/1/bin)
# reach every problem's best, the 8-point SIR's in 1 of 50 runs; local mating is what they share.
# design's search reaches 5 of 6 (not the 8-point SIR: 3.4% above), with a 58% mean hit rate; the
# variant with local mating and the two-peaked crossover has the best mean hit rate, 73% (the MT
# problem's best in 50 of 50 runs, against 19), and comes closer on the 8-point SIR (2.2% above).
# The DIRECT kind (QuadDIRECT; NLopt's DIRECT-L, bench/design/optimizers.jl) and the multistart
# fail where most of the space is infinite. Two runs on the T2 problem returned negative values
# (Metaheuristics' SA once, QuadDIRECT), counted as failures: protocols with three distinct echo
# times for four parameters, whose information matrix is singular but for rounding, which EQUIP's
# crlb inverts into a negative variance (design.md: a bug to fix).
# =================================================================================================
using EQUIP, Random, Printf, Statistics
using BlackBoxOptim, Metaheuristics, NLopt, MultistartOptimization, QuadDIRECT
import Optim
include(joinpath(@__DIR__, "problems.jl"))      # bench/design/problems.jl
const RUNS = parse(Int, get(ENV, "RUNS", "50"))
objective(d) = x -> (r = EQUIP._rank(d, x); r[1] > 0 ? 1e3 + r[1] : (isfinite(r[2]) ? r[2] : 1e6))
function polish(f, x, lo, hi)
    fc(y) = f(clamp.(y, lo, hi))
    o = Optim.optimize(fc, collect(float.(x)), Optim.NelderMead(), Optim.Options(iterations = 200 * length(x)))
    return fc(Optim.minimizer(o))
end
# design's jDE with BBO's two ideas: donors from the 8 nearest members on the population ring
# (local mating), CR from two peaks (0.1 or 0.95, ± 0.1), kept when they succeed; then design's NM
function jde_local(d, rng, NP, generations)
    lo, hi = d.lower, d.upper; D = length(lo)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), [rand(rng) < 0.5 ? 0.1 : 0.95 for _ in 1:NP]; trial = zeros(D)
    for _ in 1:generations
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? clamp((rand(rng) < 0.5 ? 0.1 : 0.95) + 0.1 * randn(rng), 0, 1) : CR[i]
            w = [mod1(i + k, NP) for k in -4:4 if k != 0]
            a, b, c = w[randperm(rng, 8)[1:3]]
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = clamp(t, lo[j], hi[j])
            end
            st = EQUIP._rank(d, trial)
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i] = st, Fi, CRi; end
        end
    end
    i = argmin(score); x, s, _ = EQUIP._nelder_mead(d, pop[i], score[i]); return s[1] > 0 ? Inf : s[2]
end
bbo(method; kw...) = (f, d, s, lo, hi, budget) -> (Random.seed!(s); r = bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = length(lo),
        Method = method, MaxFuncEvals = budget, TraceMode = :silent, kw...); (best_fitness(r), best_candidate(r)))
mh(alg) = (f, d, s, lo, hi, budget) -> (r = Metaheuristics.optimize(f, boxconstraints(lb = lo, ub = hi), alg(s, length(lo), budget)); (minimum(r), minimizer(r)))
function nlopt(alg, f, lo, hi, budget, s)
    opt = NLopt.Opt(alg, length(lo)); opt.lower_bounds, opt.upper_bounds, opt.maxeval = lo, hi, budget
    opt.min_objective = (x, g) -> f(x); NLopt.srand(s)
    minf, minx, _ = NLopt.optimize(opt, lo .+ rand(Xoshiro(s), length(lo)) .* (hi .- lo)); return minf, minx
end
function tiktak(f, d, s, lo, hi, b)
    p = MinimizationProblem(f, lo, hi)
    r = multistart_minimization(TikTak(1000), NLopt_local_method(NLopt.LN_BOBYQA; maxeval = (b - 1000) ÷ 100), p)
    return r.value, r.location
end
function quaddirect(f, d, s, lo, hi, b)
    sp = [[l + 0.25(h - l), l + 0.5(h - l), l + 0.75(h - l)] for (l, h) in zip(lo, hi)]
    root, x0 = analyze(f, sp, lo, hi; maxevals = b, print_interval = typemax(Int))
    bx = minimum(root)
    return value(bx), position(bx, x0)
end
function samin(f, d, s, lo, hi, b)
    o = Optim.optimize(f, lo, hi, lo .+ rand(Xoshiro(s), length(lo)) .* (hi .- lo), Optim.SAMIN(verbosity = 0), Optim.Options(iterations = b))
    return Optim.minimum(o), Optim.minimizer(o)
end
function pswarm(f, d, s, lo, hi, b)
    Random.seed!(s); D = length(lo)
    o = Optim.optimize(f, lo .+ rand(Xoshiro(s), D) .* (hi .- lo), Optim.ParticleSwarm(lower = lo, upper = hi, n_particles = 10D), Optim.Options(iterations = b ÷ (10D)))
    return Optim.minimum(o), Optim.minimizer(o)
end
function ours(f, d, s, lo, hi, b)
    r = EQUIP._onestart(d, Xoshiro(s), nothing, 10length(lo), b ÷ (10length(lo)), true)
    return (r.score[1] > 0 ? Inf : r.score[2]), nothing
end
const CONFIGS = [
    ("EQUIP jDE + own NM", 0, :own, ours),
    ("EQUIP jDE, local mating + 2-peak CR", 0, :own, (f, d, s, lo, hi, budget) -> (jde_local(d, Xoshiro(s), 10length(lo), budget ÷ (10length(lo))), nothing)),
    ("BBO adaptive DE radius-limited (default)", 0, :polish, bbo(:adaptive_de_rand_1_bin_radiuslimited)),
    ("BBO the same, population 10·D", 0, :polish, (f, d, s, lo, hi, b) -> bbo(:adaptive_de_rand_1_bin_radiuslimited; PopulationSize = 10length(lo))(f, d, s, lo, hi, b)),
    ("BBO adaptive DE", 0, :polish, bbo(:adaptive_de_rand_1_bin)),
    ("BBO DE rand/1/bin", 0, :polish, bbo(:de_rand_1_bin)),
    ("BBO DE rand/1/bin radius-limited", 0, :polish, bbo(:de_rand_1_bin_radiuslimited)),
    ("BBO DE rand/2/bin", 0, :polish, bbo(:de_rand_2_bin)),
    ("BBO DE rand/2/bin radius-limited", 0, :polish, bbo(:de_rand_2_bin_radiuslimited)),
    ("BBO xNES", 0, :polish, bbo(:xnes)),
    ("BBO dxNES", 0, :polish, bbo(:dxnes)),
    ("BBO separable NES", 0, :polish, bbo(:separable_nes)),
    ("BBO generating set search", 0, :polish, bbo(:generating_set_search)),
    ("BBO probabilistic descent", 0, :polish, bbo(:probabilistic_descent)),
    ("BBO resampling memetic", 0, :polish, bbo(:resampling_memetic_search)),
    ("BBO resampling inheritance memetic", 0, :polish, bbo(:resampling_inheritance_memetic_search)),
    ("BBO random search (baseline)", 0, :polish, bbo(:random_search)),
    ("Metaheuristics DE", 0, :polish, mh((s, D, b) -> DE(N = 10D, options = Options(f_calls_limit = b, seed = s)))),
    ("Metaheuristics SA", 0, :polish, mh((s, D, b) -> SA(options = Options(f_calls_limit = b, seed = s)))),
    ("NLopt ESCH", 0, :polish, (f, d, s, lo, hi, b) -> nlopt(:GN_ESCH, f, lo, hi, b, s)),
    ("Optim SAMIN", 0, :polish, samin),
    ("Optim particle swarm", 0, :polish, pswarm),
    ("TikTak multistart + BOBYQA (deterministic: once)", 1, :polish, tiktak),
    ("QuadDIRECT (deterministic: once)", 1, :polish, quaddirect),
]
csv = open(joinpath(@__DIR__, get(ENV, "CSV", "suite.csv")), "w"); println(csv, "problem,method,run,value,seconds")
for (pname, d0) in (haskey(ENV, "ONLY") ? PROBLEMS[parse.(Int, split(ENV["ONLY"], ","))] : PROBLEMS)
    lo, hi = d0.lower, d0.upper; D = length(lo); budget = 10D * 500
    println("\n== ", pname, ": ", budget, " evaluations a run (+ the polish), ", RUNS, " runs, ", Threads.nthreads(), " threads"); flush(stdout)
    rows = []
    for (label, once, kind, run) in CONFIGS
        n = once == 1 ? 1 : RUNS
        vals, ts = fill(NaN, n), fill(NaN, n)
        wall = @elapsed Threads.@threads :dynamic for s in 1:n
            d = copy(d0); f = objective(d)
            t = @elapsed v = try
                y, x = run(f, d, s, lo, hi, budget)
                kind === :own ? y : polish(f, x, lo, hi)
            catch e
                e isa InterruptException && rethrow(); NaN
            end
            vals[s], ts[s] = v, t
        end
        for s in 1:n; println(csv, "\"$pname\",\"$label\",$s,$(vals[s]),$(ts[s])"); end; flush(csv)
        push!(rows, (label, vals, ts))
        @printf("  %-48s done (%.0f s)\n", label, wall); flush(stdout)
    end
    best = minimum(minimum(filter(isfinite, r[2]); init = Inf) for r in rows)
    @printf("  best found by any method: %.8g\n  %-48s %12s %8s %12s %8s\n", best, "method", "best", "reach", "median", "s a run")
    for (label, vals, ts) in rows
        ok = filter(!isnan, vals)
        isempty(ok) && (@printf("  %-48s failed\n", label); continue)
        @printf("  %-48s %12.8g %4d/%-3d %12.8g %8.2f\n", label, minimum(ok), count(v -> v <= best * (1 + 1e-4), ok), length(vals), median(ok), median(ts))
    end
    flush(stdout)
end
close(csv)
