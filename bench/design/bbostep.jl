# =================================================================================================
# BlackBoxOptim in place of design's differential evolution, on the twelve problems, with
# design's polish and rearrangement step
#
#     julia -t 4 --project=bench bench/design/bbostep.jl        (about 15 minutes on 4 threads;
#                                                               RUNS=, OUT= for the results file)
#
# The question (the owner, 2026-12-02: "I'd rather either use ours or blackbox not both"): on the
# 8-point SIR, BlackBoxOptim's default (adaptive DE, radius-limited) followed by design's polish
# and step reached the best in 49 of 50 runs against design's 15 (ablation.jl). Alone it was
# weaker where optima sit on bounds (suite.jl: the 4-point SIR's best in 36% of runs, the 6-point
# T1's 4%, pulsed MT 66%). Here every problem, 50 runs, its default method seeded through
# Random.seed! (as suite.jl), then `_polish` and `_rearrange` as `design` runs them:
#   1. at its benchmark budget, 10·D·500 evaluations (suite.jl);
#   2. at design's cap, 10·D·5000 (it stops sooner when it has converged, as design's does).
# Evaluations counted as calls (BlackBoxOptim's, the polish's, the step's). design's own (as
# built, ablation.jl's configuration 1, the same twelve problems and 50 runs) for comparison.
#
# Measured 2026-12-02 (1200 runs, 12 minutes on 4 threads; recorded in docs/design.md). Runs
# reaching the best known, of 50, after the polish and the step (mean evaluations a run), against
# design's own as built (ablation.jl, configuration 1):
#                                  BlackBoxOptim 10·D·500   BlackBoxOptim 10·D·5000   design
#     SIR 4-point (Table 2)          17   (41k)                17  (334k)              50  (164k)
#     SIR 8-point                    49  (618k)                49 (1051k)              15 (1218k)
#     T1 IR with TD, 6-point         44  (151k)                39  (680k)              49  (474k)
#     pulsed MT (Yarnykh)            33   (60k)                33  (592k)              50  (339k)
#     SIR 5-point (Table 2)          43   (51k)                43  (501k)              50  (204k)
#     the other seven                50 each (23-70k)          50 each                 50 each
# BlackBoxOptim misses where optima sit on bounds (its random bound repair, walk.jl), and ten
# times the budget does not help (it converges to the same protocols; it seldom stops before
# the budget). Best of 8 starts: design's worst 94% (the 8-point SIR), BlackBoxOptim's 96% (the
# 4-point SIR: a start reaches Table 2's optimum one time in three). The step helps
# BlackBoxOptim's runs too (the 6-point T1 2 → 44, IVIM 45 → 50, CW qMT 48 → 50).
# =================================================================================================
using EQUIP, Random, Printf, Statistics, Serialization
import BlackBoxOptim
include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))
const ALL = [PROBLEMS; HELDOUT]
const BEST = [0.24325512, 0.25759837, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435,
              1.6020247, 0.76131628, 0.01962597, 0.10666917, 0.029002479, 0.0003317915]
const RUNS = parse(Int, get(ENV, "RUNS", "50"))
value(s) = s[1] > 0 ? Inf : Float64(s[2])

function job(c, k, r)
    d = copy(ALL[k][2]); lo, hi = d.lower, d.upper; D = length(lo)
    calls = Ref(0)
    f(x) = (calls[] += 1; s = EQUIP._rank(d, x); s[1] > 0 ? 1e3 + s[1] : (isfinite(s[2]) ? s[2] : 1e6))
    t = @elapsed begin
        Random.seed!(r)
        o = BlackBoxOptim.bboptimize(f; SearchRange = collect(zip(lo, hi)), NumDimensions = D,
                                     MaxFuncEvals = 10D * (c == 1 ? 500 : 5000), TraceMode = :silent)
        x = clamp.(BlackBoxOptim.best_candidate(o), lo, hi); s = EQUIP._rank(d, x)
        xp, sp, m = EQUIP._polish(d, x, s)
        xr, sr, q = EQUIP._rearrange(d, xp, sp)
    end
    return (c, k, r, value(sp), value(sr), calls[] + 1 + m + q, t)
end
jobs = [(c, k, r) for c in 1:2 for k in eachindex(ALL) for r in 1:RUNS]
sort!(jobs, by = j -> (j[2] != 2, j[2] != 1, -j[1]))        # the longest first
t0 = time()
out = fetch.([Threads.@spawn job(j...) for j in jobs])
@printf("%d runs in %.0f s\n\n", length(out), time() - t0)
serialize(get(ENV, "OUT", joinpath(@__DIR__, "bbostep.jls")), out)

best = [min(BEST[k], minimum(o[5] for o in out if o[2] == k)) for k in eachindex(ALL)]
hit(v, k) = v <= best[k] * (1 + 1e-4)
println("runs reaching the best known (of $RUNS), polished → after the step; mean evaluations; mean s a run:")
for k in eachindex(ALL)
    @printf("%-32s", first(ALL[k][1], 31))
    for c in 1:2
        v = [o for o in out if o[1] == c && o[2] == k]
        @printf("   %2d → %2d (%5.0fk, %5.1f s)", count(o -> hit(o[4], k), v), count(o -> hit(o[5], k), v),
                mean(o[6] for o in v) / 1000, mean(o[7] for o in v))
    end
    println()
end
@printf("\nbest known values used: %s\n", join([@sprintf("%.8g", b) for b in best], ", "))
