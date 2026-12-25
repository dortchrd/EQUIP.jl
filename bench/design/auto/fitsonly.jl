# =================================================================================================
# A protocol search judged by fits alone, without crlb (SIR, measure.jl's cases): the search of
# design(f, lower, upper), f a protocol's objective by fits (montecarlo(d, p): 1000 fits a
# tissue, kmf started from the grid where it is free, the noise the same for every protocol the
# search tries, so f is a function of the protocol alone). Its start is the template, as
# ProtocolDesign's; no crlb anywhere. Each start's winner, and auto's protocol from measure.jl,
# then measured on measure.jl's yardstick (three seeds, 10,000 fits): with today's fit (kmf from
# one start), the grid's, and the grid shifted off every tissue's true kmf ("shifted").
#
# 2026-12-25 (4 threads, 2 starts; the mean of the three seeds; auto's from measure.jl):
#
#   case         search   fits only: today   grid   shifted    auto: today   grid
#   lesion5      27 min              1.33    1.33   1.33              —      3.61
#   wm5          22 min   start 1    95.8    0.199  1.9               0.423  0.423
#                         start 2    19.4    0.174  0.18
#   four5        97 min              1.32    1.32   —                 4.12   3.59
#   four4fixed   39 min              0.288   —      —                 0.232  —
#
# Where crlb does not hold (kmf free), the search by fits finds protocols 2.3–2.7× better than
# auto's, robust to the fit's starts in the lesion and the four tissues (today's fit as good as
# the grid's). In the lesion every parameter's error is smaller (seed 101: PSR 27.5% against
# 41.8%, R1f 5.2 against 10.1, Sf 3.7 against 6.0, M0f 4.1 against 8.4, kmf 48 against 105) and
# crlb rates the protocol twice as bad as auto's, which the profile condition rejects; in the
# four tissues PSR's error is smaller in each (WM_I 26% against 35%, lesion 28% against 47%).
# The two starts agree in both (the same protocol, its points in another order). Where crlb
# holds (kmf fixed), the search by fits is 24% worse than crlb's and 100 times slower: a score
# from 1000 fits cannot refine a protocol as crlb's smooth objective does.
#
# It optimizes the protocol for the fit, and can exploit the fit. In white matter, start 1's
# winner leaves kmf unidentifiable (crlb 2e8, kmf's error 619%), and the grid's start at 5, WM_I's
# true kmf, holds the fit there: shifted off the truth it scores 1.9, 4.5× worse than auto's.
# Start 2's is genuine for a fit with several kmf starts (0.18 shifted), not for today's one start
# (19.4: kmf on its bound in 21% of copies, PSR biased +81%). The search's own noise flattered
# its winners by 7–18% against fresh noise, below the gains.
#
#   lesion5  TI [0.027, 0.01, 1.481, 0.151, 0.546]  TD [0.833, 6.135, 0.01, 4.153, 3.239]  18.1 s
#   four5    TI [0.155, 1.324, 0.01, 0.569, 0.034]  TD [4.418, 0.01, 5.542, 2.92, 0.524]   17.0 s
#
# Run from the repository folder (4 threads; a case by name; 20 minutes to 2 hours each; the
# shifted column was measured after the runs above, on the printed protocols):
#   julia -t auto --project=test bench/design/auto/fitsonly.jl lesion5|wm5|four5|four4fixed
# =================================================================================================

using EQUIP, Random, Printf, Statistics
using EQUIP: BestOf

const SEARCHNOISE = 2024                       # the noise of every protocol the search tries
const GRID = [2.0, 5.0, 12.0, 30.0, 80.0]
const SHIFTED = [2.5, 7.0, 13.0, 33.0, 90.0]   # the grid off every tissue's true kmf
const FOUR = [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]
const PSR = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0)
const DORTCH = (PSR = 1, R1f = 1, Sf = 0, M0f = 0)
# Scan time (s): each point's TI and TD, and 0.3 s of readout
st(m) = sum(m.TI .+ m.TD .+ 0.3)
sir(TI, TD) = QMTSIR(TI = TI, TD = TD, magnitude = false)

# measure.jl's cases, with auto's protocol there (kmf from the grid where it is free)
const CASES = Dict(
    :lesion5 => (tissues = [:SIR_lesion], n = 5, snr = 100, w = PSR, free = true,
                 auto = sir([0.01, 0.033, 0.116, 0.43, 1.329], [4.545, 5.229, 3.161, 3.352, 0.01])),
    :wm5 => (tissues = [:SIR_WM_I], n = 5, snr = 100, w = PSR, free = true,
             auto = sir([0.01, 0.047, 0.203, 0.528, 0.684], [0.496, 2.707, 0.854, 1.623, 0.01])),
    :four5 => (tissues = FOUR, n = 5, snr = 100, w = PSR, free = true,
               auto = sir([0.01, 0.033, 0.131, 0.538, 0.836], [2.155, 4.431, 2.145, 4.853, 0.01])),
    :four4fixed => (tissues = FOUR, n = 4, snr = 200, w = DORTCH, free = false,
                    auto = sir([0.01, 0.01, 0.277, 0.89], [4.075, 0.596, 2.723, 0.01])))

# The case's design, kmf as given (a value fixes it), fits starting as `fit` starts them
function designfor(c, kmf)
    template = sir(collect(range(0.02, 2.0, c.n)), fill(1.0, c.n))
    ss = scenarios(QMTSIR, c.tissues; starts = :model, kmf)
    return ProtocolDesign(template, ss; snr = c.snr, weights = c.w, scantime = st,
                          acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                          constraints = m -> m.TI .+ m.TD .- 0.5)
end

# A protocol on the yardstick: its score by fits on each of measure.jl's seeds
yardstick(d, p) = [montecarlo(d, p; noise = :gaussian, rng = Xoshiro(s)).value
                   for s in (101, 102, 103)]
# The yardstick's scores as "mean [min–max]"
summary(v) = @sprintf("%.3g [%.3g–%.3g]", mean(v), minimum(v), maximum(v))

# Each tissue's errors at seed 101: PSR's (and kmf's where free), and the share of far fits
function errors(d, p, c)
    mc = montecarlo(d, p; noise = :gaussian, rng = Xoshiro(101))
    return join((@sprintf("%s PSR %.1f%%%s far %.1f%%", t, 100 * q.relrmse.PSR,
                          c.free ? @sprintf(" kmf %.0f%%", 100 * q.relrmse.kmf) : "",
                          100 * q.far.PSR) for (t, q) in zip(c.tissues, mc.results)),
                "; ")
end

# One case: the search by fits, then its winners and auto's protocol on the yardstick
function measure(name)
    c = CASES[name]
    dg = designfor(c, c.free ? Free(start = BestOf(GRID)) : 12.5)    # the search's fits
    dp = designfor(c, c.free ? Free() : 12.5)                          # today's fit
    ds = designfor(c, c.free ? Free(start = BestOf(SHIFTED)) : 12.5)   # the shifted grid's
    N = c.n
    protocol(x) = sir(x[1:N], x[N+1:2N])
    score(x) = montecarlo(dg, protocol(x); noise = :gaussian, n = 1000,
                          rng = Xoshiro(SEARCHNOISE)).value
    x0 = [collect(range(0.02, 2.0, N)); fill(1.0, N)]
    score(x0)                                                       # compiled first
    t = @elapsed r = design(score, fill(0.01, 2N), fill(10.0, 2N); start = x0, starts = 2,
                            rng = Xoshiro(21), constraints = x -> x[1:N] .+ x[N+1:2N] .- 0.5)
    println("== ", name, ": ", join(c.tissues, ", "), "; ", N, " points, SNR ", c.snr,
            c.free ? ", kmf free" : ", kmf fixed")
    @printf("  fits-only search: %.0f min, %d protocols scored, best %.3g on its own noise\n",
            t / 60, r.evaluations, r.value)
    rows = [("start $i", protocol(x)) for (i, x) in enumerate(r.startprotocols)]
    push!(rows, ("auto", c.auto))
    for (label, p) in rows
        @printf("  %-8s T %5.1f s  today %s  grid %s  shifted %s  crlb %.3g\n", label, st(p),
                summary(yardstick(dp, p)), c.free ? summary(yardstick(dg, p)) : "—",
                c.free ? summary(yardstick(ds, p)) : "—", dp(p))
        println("      ", errors(dg, p, c))
        println("      TI ", round.(p.TI; digits = 3), " TD ", round.(p.TD; digits = 3))
    end
    flush(stdout)
end

for name in Symbol.(ARGS)
    measure(name)
end
