# =================================================================================================
# The 8-point SIR: is BlackBoxOptim's edge its polish or its global step? And which Nelder–Mead?
#
#     julia -t 4 --project=bench bench/design/polish8.jl        (about 5 minutes)
#
# The question (the owner, 2026-12-01: "yes do option 2, test the polish"): sir8.jl found
# BlackBoxOptim's own code within 2% of the 8-point SIR's best in 30% of runs against design's 5%,
# its runs polished by Optim's Nelder–Mead and design's by its own. The global step (design's DE with
# local mating; BlackBoxOptim's radius-limited adaptive DE) crossed with the polish (none, design's
# Nelder–Mead, Optim's with the objective clamped), 100 runs each.
#
# Measured 2026-12-01, runs within 0.5% / 1% / 2% of the best known (0.25759856), median gap:
#   design's DE         no polish              0 / 0 /  0    4.58%
#                       design's Nelder–Mead   0 / 0 /  5    4.09%
#                       Optim's Nelder–Mead    0 / 0 /  8    4.06%
#   BlackBoxOptim's DE  no polish              4 / 4 / 35    7.83%  (best 0.0%)
#                       either Nelder–Mead     the same: its runs end converged
# So the global step, not the polish: BlackBoxOptim's runs spread wider (median 7.8% against 4.1%)
# and more of them land in the best basin. The two Nelder–Meads within the noise (5 against 8 of
# 100); the polish then Optim's (the owner: "use an established Nelder Mead"), EQUIP's own deleted
# (its rows here are now the same as Optim's: `_onestart` calls Optim's).
# =================================================================================================
using EQUIP, Random, Printf, Statistics, BlackBoxOptim
import Optim
include(joinpath(@__DIR__, "problems.jl"))      # bench/design/problems.jl
d0 = PROBLEMS[2][2]; lo, hi = d0.lower, d0.upper; D = length(lo); budget = 10D * 500; best = 0.25759856
pen(d) = x -> (r = EQUIP._rank(d, x); r[1] > 0 ? 1e3 + r[1] : (isfinite(r[2]) ? r[2] : 1e6))
function ownNM(d, x)
    _, s, _ = EQUIP._nelder_mead(d, collect(float.(x)), EQUIP._rank(d, x))
    return s[1] > 0 ? Inf : s[2]
end
function optimNM(d, x)
    f = pen(d); fc(y) = f(clamp.(y, lo, hi))
    o = Optim.optimize(fc, collect(float.(x)), Optim.NelderMead(), Optim.Options(iterations = 200D)); fc(Optim.minimizer(o))
end
oursDE(d, s) = EQUIP._onestart(d, Xoshiro(s), nothing, 10D, budget ÷ (10D), false).x
bboDE(d, s) = (Random.seed!(s); best_candidate(bboptimize(pen(d); SearchRange = collect(zip(lo, hi)), NumDimensions = D,
              Method = :adaptive_de_rand_1_bin_radiuslimited, MaxFuncEvals = budget, TraceMode = :silent)))
for (gname, g) in (("design's DE", oursDE), ("BlackBoxOptim's DE", bboDE))
    xs = Vector{Vector{Float64}}(undef, 100)
    Threads.@threads :dynamic for s in 1:100; xs[s] = collect(float.(g(copy(d0), s))); end
    raw = [pen(copy(d0))(x) for x in xs]
    for (pname, p) in (("no polish", (d, x) -> pen(d)(x)), ("design's Nelder–Mead", ownNM), ("Optim's Nelder–Mead", optimNM))
        v = fill(NaN, 100)
        Threads.@threads :dynamic for s in 1:100; v[s] = p(copy(d0), xs[s]); end
        gap = 100 .* (v ./ best .- 1)
        @printf("%-20s + %-22s within 0.5%% %3d, 1%% %3d, 2%% %3d of 100; median %.2f%%, best %.2f%%\n", gname, pname,
                count(<=(0.5), gap), count(<=(1), gap), count(<=(2), gap), median(gap), minimum(gap)); flush(stdout)
    end
end
