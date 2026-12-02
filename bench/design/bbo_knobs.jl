# =================================================================================================
# Why BlackBoxOptim's search avoids the 8-point SIR's wrong arrangement: its own knobs, one at a time
#
#     julia -t 4 --project=bench bench/design/bbo_knobs.jl        (about 15 minutes on 4 threads;
#                                                                  RUNS=, OUT= for the results file)
#
# The question (the owner, 2026-12-02: "how would we find out why blackboxoptim does better for
# the 8 point", "yes run step 1"): followed by design's polish and rearrangement step,
# BlackBoxOptim's default reaches the 8-point SIR's best in 49 of 50 runs, design's search in 22
# (ablation.jl, bbostep.jl): about half of design's runs settle into another arrangement of the
# same settings (3.2% above the best), BlackBoxOptim's almost none. The polish and its random
# bound repair are not the reason (polish8.jl, sir8.jl). Its default, from its source (0.6.13:
# adaptive_differential_evolution.jl, differential_evolution.jl, selector/radius_limited.jl):
# a population of 50; each trial from a random window of 8 neighbors on the population ring,
# from which the three donors and the member challenged are all drawn (design: every member
# challenged in turn, its donors from its ±4 neighbors); F and CR per member drawn from bimodal
# Cauchy distributions (F around 0.65 or 1.0, CR around 0.1 or 0.95). Here its own options
# changed one at a time, 50 runs each, 10·D·500 evaluations (80 000; suite.jl's budget) unless
# said, each run then given design's `_polish` and `_rearrange`:
#   1. its default;
#   2. a population of 160 (design's 10·D);
#   3. the same at 800 000 evaluations (500 generations of 160 are fewer than 50's 1600);
#   4. the window the whole population (SamplerRadius = PopulationSize: no neighborhoods);
#   5. its method without the window (adaptive_de_rand_1_bin: donors and target anywhere);
#   6. its windowed method with fixed F and CR (de_rand_1_bin_radiuslimited: 0.6 and 0.7).
# Counted: runs reaching the best known after the step, runs in the other arrangement (3.1-3.2%
# above), and before the step (polished) the runs within 2%.
#
# Measured 2026-12-02 (300 runs, 17 minutes on 4 threads; recorded in docs/design.md), of 50 runs:
#                                                within 2%    after the step:    other        its
#                                               (polished)    at the best      arrangement   calls
#     1. its default                                 15             49               1         80k
#     2. population 160                               5             50               0         80k
#     3. population 160, 800k                        34             50               0        576k
#     4. window = the whole population               12             43               6         80k
#     5. no window (adaptive_de_rand_1_bin)          12             42               7         80k
#     6. window, fixed F and CR                       8             50               0         80k
# Not the population size, not its F and CR adaptation, and not that its runs are unsettled at
# 80k (with 160 members run to convergence, 576k calls, all 50 reach the best). Its window helps a
# little (49-50 → 42-43 without it), but without it BlackBoxOptim still avoids the other
# arrangement far more often than design (42 against 22; design without its local mating 0). So
# the cause is in what no option switches: its bound repair (random), its constraint handling (a
# penalty, here 1e3 + the violation), its choice of the member challenged (at random, design's
# every member in turn), its F and CR values. The other arrangement puts four points on the
# constraint TI + TD = 0.5 s, where design ranks every infeasible trial below every feasible one.
# Within 2% before the step says little about the outcome after it (configuration 2: 5 and 50).
# =================================================================================================
using EQUIP, Random, Printf, Statistics, Serialization
import BlackBoxOptim
include(joinpath(@__DIR__, "problems.jl"))
const NAME, D0 = PROBLEMS[2]                       # the 8-point SIR
const BEST = 0.25759837
const RUNS = parse(Int, get(ENV, "RUNS", "50"))
value(s) = s[1] > 0 ? Inf : Float64(s[2])

const CONFIGS = [
    ("1. its default (population 50, window 8, adaptive F and CR)", 80_000, (;)),
    ("2. population 160", 80_000, (PopulationSize = 160,)),
    ("3. population 160, 800k evaluations", 800_000, (PopulationSize = 160,)),
    ("4. window = the whole population", 80_000, (SamplerRadius = 50,)),
    ("5. no window (adaptive_de_rand_1_bin)", 80_000, (Method = :adaptive_de_rand_1_bin,)),
    ("6. window, fixed F and CR (de_rand_1_bin_radiuslimited)", 80_000, (Method = :de_rand_1_bin_radiuslimited,)),
]

function job(c, r)
    _, budget, opts = CONFIGS[c]
    d = copy(D0); lo, hi = d.lower, d.upper; D = length(lo)
    calls = Ref(0)
    f(x) = (calls[] += 1; s = EQUIP._rank(d, x); s[1] > 0 ? 1e3 + s[1] : (isfinite(s[2]) ? s[2] : 1e6))
    Random.seed!(r)
    o = BlackBoxOptim.bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = D,
                                 MaxFuncEvals = budget, TraceMode = :silent, opts...)
    x = clamp.(BlackBoxOptim.best_candidate(o), lo, hi); s = EQUIP._rank(d, x)
    xp, sp, m = EQUIP._polish(d, x, s)
    xr, sr, q = EQUIP._rearrange(d, xp, sp)
    return (c, r, value(s), value(sp), value(sr), calls[], calls[] + 1 + m + q)
end
jobs = [(c, r) for c in eachindex(CONFIGS) for r in 1:RUNS]
sort!(jobs, by = j -> j[1] != 3)                   # the longest first
t0 = time()
out = fetch.([Threads.@spawn job(j...) for j in jobs])
@printf("%d runs in %.0f s\n\n", length(out), time() - t0)
serialize(get(ENV, "OUT", joinpath(@__DIR__, "bbo_knobs.jls")), out)

best = min(BEST, minimum(o[5] for o in out))
gap(v) = 100 * (v / best - 1)
@printf("%s, %d runs each: its own evaluations, then design's polish and step\n", NAME, RUNS)
@printf("  %-58s %13s %16s %14s %10s\n", "", "within 2%", "after the step:", "other", "its calls")
@printf("  %-58s %13s %16s %14s %10s\n", "", "(polished)", "at the best", "arrangement", "(mean)")
for c in eachindex(CONFIGS)
    v = [o for o in out if o[1] == c]
    @printf("  %-58s %10d %15d %14d %11.0fk\n", CONFIGS[c][1], count(o -> gap(o[4]) <= 2, v),
            count(o -> gap(o[5]) <= 0.01, v), count(o -> 3.1 <= gap(o[5]) <= 3.2, v), mean(o[6] for o in v) / 1000)
end
@printf("\nbest known value used: %.8g\n", best)
