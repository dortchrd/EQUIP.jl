# =================================================================================================
# A protocol search judged by fits alone, without crlb (SIR in a lesion, kmf free, SNR 100, 5
# points, PSR weighted): the search of design(f, lower, upper), f a protocol's objective by fits
# (montecarlo(d, p): 1000 fits, kmf started from the grid, the noise the same for every protocol
# the search tries, so f is a function of the protocol alone). Its start is the template, as
# ProtocolDesign's; no crlb anywhere. Each start's winner then measured on measure.jl's yardstick
# (three seeds, 10,000 fits, today's fit and the grid's), beside measure.jl's results there.
#
# 2026-12-25 (4 threads): 27 minutes, 215,011 protocols scored. Both starts found the same
# protocol (its points in another order), 1.09–1.11 on the search's own noise, 1.33–1.34 on the
# yardstick under either fit: 2.7× better than auto's 3.61 (measure.jl), 3.1× the hand recipe's
# 4.08, 5.5× the published 5-point scheme's 7.37. Every parameter's error is smaller than under
# auto's protocol (seed 101: PSR 27.5% against 41.8%, R1f 5.2 against 10.1, Sf 3.7 against 6.0,
# M0f 4.1 against 8.4, kmf 48 against 105); every copy fitted and converged, 0.3% far from the
# truth against auto's 2.2%. crlb rates it 2.6, twice auto's 1.21, and the profile condition
# rejects it: a crlb search cannot reach it, nor Monte Carlo's choice among its starts. The
# search's own noise flattered its winner by 18% (1.10 against 1.33), below the gain.
#
#   TI [0.027, 0.01, 1.481, 0.151, 0.546]  TD [0.833, 6.135, 0.01, 4.153, 3.239]   T 18.1 s
#
# Run from the repository folder (4 threads; 2 starts, about 30 minutes):
#   julia -t auto --project=test bench/design/auto/fitsonly.jl
# =================================================================================================

using EQUIP, Random, Printf, Statistics
using EQUIP: BestOf

const N = 5
const SEARCHNOISE = 2024                       # the noise of every protocol the search tries
# Scan time (s): each point's TI and TD, and 0.3 s of readout
st(m) = sum(m.TI .+ m.TD .+ 0.3)
const KW = (snr = 100, weights = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0),
            acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)), scantime = st,
            constraints = m -> m.TI .+ m.TD .- 0.5)
template = QMTSIR(TI = collect(range(0.02, 2.0, N)), TD = fill(1.0, N), magnitude = false)
dfor(kmf) = ProtocolDesign(template, scenarios(QMTSIR, [:SIR_lesion]; starts = :model, kmf); KW...)
const DG = dfor(Free(start = BestOf([2.0, 5, 12, 30, 80])))   # the grid's fit
const DP = dfor(Free())                                         # today's fit

# The protocol at x: the TIs, then the TDs, as ProtocolDesign orders them
protocol(x) = QMTSIR(TI = x[1:N], TD = x[N+1:2N], magnitude = false)
# The search's objective: the protocol's score by 1000 fits, on the search's noise
score(x) = montecarlo(DG, protocol(x); noise = :gaussian, n = 1000,
                      rng = Xoshiro(SEARCHNOISE)).value

# A protocol on the yardstick: its score by fits on each of measure.jl's seeds
yardstick(d, p) = [montecarlo(d, p; noise = :gaussian, rng = Xoshiro(s)).value
                   for s in (101, 102, 103)]

lower, upper = fill(0.01, 2N), fill(10.0, 2N)
x0 = [template.TI; template.TD]
score(x0)                                                       # compiled first
t = @elapsed r = design(score, lower, upper; start = x0, starts = 2, rng = Xoshiro(21),
                        constraints = x -> x[1:N] .+ x[N+1:2N] .- 0.5)
@printf("fits-only search: %.0f min, %d protocols evaluated, best %.2f on its own noise\n",
        t / 60, r.evaluations, r.value)
for (i, x) in enumerate(r.startprotocols)               # each start's best x
    p = protocol(x)
    a, b = yardstick(DP, p), yardstick(DG, p)
    @printf("  start %d: own noise %.2f; T %.1f s; today %.2f [%.2f–%.2f]  grid %.2f [%.2f–%.2f]\n",
            i, score(x), st(p), mean(a), minimum(a), maximum(a), mean(b), minimum(b),
            maximum(b))
    println("      TI ", round.(p.TI; digits = 3), " TD ", round.(p.TD; digits = 3))
end
println("measure.jl's, the same yardstick: auto, grid 3.61 (grid 3.59); hand recipe 4.08; ",
        "published 7.37; crlb only 51.7")
