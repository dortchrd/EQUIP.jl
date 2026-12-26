# =================================================================================================
# The owner's question (2026-12-25): switch to fits for the Nelder–Mead polish, where crlb fails?
# In measure.jl's SIR cases, Nelder–Mead (the search's polish, `EQUIP._polish`, at most 200
# iterations per value) on the design's objective by fits (1000 fits a tissue, the noise fixed,
# kmf from the grid where free), from crlb's pick (the crlb search, 4 starts) and from auto's
# (measure.jl's); each result on fitsonly.jl's yardstick (three seeds, 10,000 fits), as found
# and rounded to the ms, beside the full search by fits (fitsonly.jl).
#
# 2026-12-25 (2–4 threads; each score by fits on the yardstick, mean of three seeds; the polish's
# time and number of scores; robustness.jl's checks on each result):
#
#                   crlb's pick → polished          auto's pick → polished       full search
#   lesion5         134 → 6.93 (6 min) gamed        3.58 → 2.81 (2 min)          1.33 (27 min)
#   four5           27.6 → 2.26 (4 min)             3.59 → 3.03 (8 min)          1.32 (97 min)
#   wm5             5.63 → 0.257 (2 min) gamed      0.423 → 0.396 (5 s)          0.18 gamed
#   four4fixed      0.232 → 0.232 (18 s)            0.232 → 0.232 (16 s)         0.288
#
# The same from fitsonly_suite.jl (polish:NAME): T1 IR, crlb's 0.00237 → 0.00137 gamed (a cliff
# in its timings), auto's 0.00158 → 0.00134; T2, crlb's 183 → 62.6, auto's 103 → 51 (T2's score
# is set by the fshort = 0.05 tissue, whose parameters no protocol estimates at SNR 200). Polished
# from auto's pick, every result is genuine (robustness.jl), 6–22% better than auto's, in seconds
# to minutes; from crlb's pick, larger when genuine (four5, 37%) but gamed in three of five (a
# point repeated, the model then unidentifiable, or a cliff); where crlb holds, no change.
#
# Run from the repository folder (4 threads; a case by name, about a minute or two each):
#   julia -t auto --project=test bench/design/auto/fitspolish.jl lesion5 four5 wm5 four4fixed
#
# Runs with EQUIP at 0e5108e: it uses options removed since (docs/decisions.md, 2026-12-26).
# =================================================================================================

cases = Symbol.(ARGS); empty!(ARGS)             # so fitsonly.jl runs no search of its own
include(joinpath(@__DIR__, "fitsonly.jl"))

# A protocol's timings rounded to the ms, as ProtocolDesign's result rounds them
rounded(p) = sir(round.(p.TI; digits = 3), round.(p.TD; digits = 3))

function polishcase(name)
    c = CASES[name]
    dg = designfor(c, c.free ? Free(start = BestOf(GRID)) : 12.5)
    N = c.n
    lo, hi = fill(0.01, 2N), fill(10.0, 2N)
    protocol(x) = sir(x[1:N], x[N+1:2N])
    calls = Ref(0)
    score(x) = (calls[] += 1; montecarlo(dg, protocol(x); noise = :gaussian, n = 1000,
                                         rng = Xoshiro(SEARCHNOISE)).value)
    obj = EQUIP.VectorObjective(score, lo, hi, nothing, x -> x[1:N] .+ x[N+1:2N] .- 0.5)
    crlbpick = design(dg; starts = 4, rng = Xoshiro(1)).protocol
    println("== ", name, ": ", join(c.tissues, ", "), "; ", N, " points, SNR ", c.snr,
            c.free ? ", kmf free" : ", kmf fixed")
    for (label, p0) in (("from crlb's pick", crlbpick), ("from auto's pick", c.auto))
        x0 = [p0.TI; p0.TD]
        calls[] = 0
        t = @elapsed (x, _, _) = EQUIP._polish(obj, x0, EQUIP._rank(obj, x0);
                                               iterations = 200 * length(x0))
        p = protocol(x)
        @printf("  %s: %.0f s, %d scores; before %s  after %s  rounded %s\n", label, t,
                calls[], summary(yardstick(dg, p0)), summary(yardstick(dg, p)),
                summary(yardstick(dg, rounded(p))))
        println("      TI ", round.(p.TI; digits = 3), " TD ", round.(p.TD; digits = 3))
        flush(stdout)
    end
end

for name in cases
    polishcase(name)
end
