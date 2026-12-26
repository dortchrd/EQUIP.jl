# =================================================================================================
# What the weights choose (SIR in a lesion, kmf free, SNR 100, 5 points): the design weighted on
# PSR alone against every free parameter weighted 1 (the default), with and without the profile
# condition. Each search's starts' protocols chosen by montecarlo(r), fits starting as `fit`
# starts them; every protocol chosen then measured on one yardstick (the same noise): each
# parameter's relative RMSE, the scan time, PSR's score (relative MSE × T).
#
# 2026-12-24: a weight of 0 keeps the parameter in the fit and out of the score, so the two
# designs trade PSR against the rest at the same scan time:
#
#                      search   T (s)  PSR score   PSR    R1f    Sf    M0f    kmf
#   PSR only, profile 22–23 s    21.8     4.22     44%   10.7%  6.6%  8.5%   108%
#   all 1, profile    76–91 s    22.1     5.44     50%    6.3%  3.3%  3.0%    68%
#   all 1, no profile     2 s    15.1     6.97     68%    6.1%  6.4%  5.7%   175%
#
# PSR's 30% between the first two is near the scores' noise here (25% between seeds); the others'
# 1.7–2.8× is not. The profile helps either way (all 1: PSR 6.97 → 5.44, kmf 175% → 68%), its
# cost growing with the parameters weighted (76–91 s against 22–23 s).
#
# Run from the repository folder (about two minutes on 4 threads):
#   julia -t auto --project=test bench/design/weights.jl
#
# Runs with EQUIP at 6affc6e: it uses `profile`, removed since (docs/decisions.md, 2026-12-26).
# =================================================================================================

using EQUIP, Random, Printf
θ = nominal(QMTSIR, :SIR_lesion)
s = Scenario(QMTSIR, θ; kmf = Free(start = EQUIP.BestOf([2, 5, 12, 30, 80])), starts = :model)
m5 = QMTSIR(TI = collect(range(0.02, 2.0, 5)), TD = fill(1.0, 5), magnitude = false)
# Scan time (s): each point's TI and TD, and 0.3 s of readout
st(m) = sum(m.TI .+ m.TD .+ 0.3)
kw = (snr = 100, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)), scantime = st,
      constraints = m -> m.TI .+ m.TD .- 0.5)
psr = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0)
dA = ProtocolDesign(m5, s; kw..., weights = psr, profile = 0.5)
cases = [("PSR only, profile", dA),
         ("all 1, profile", ProtocolDesign(m5, s; kw..., profile = 0.5)),
         ("all 1, no profile", ProtocolDesign(m5, s; kw...))]
for (name, d) in cases
    t = @elapsed r = design(d; starts = 4, rng = Xoshiro(5))
    c = montecarlo(r; noise = :gaussian, rng = Xoshiro(1))
    y = montecarlo(dA, c.protocol; noise = :gaussian, rng = Xoshiro(2))
    q = y.results[1]
    errors = join(("$k $(round(100 * q.relrmse[k]; digits = 1))%"
                   for k in (:PSR, :R1f, :Sf, :M0f, :kmf)), ", ")
    @printf("%-18s design %3.0f s, crlb %.3g; chosen: T %.1f s, PSR score %.2f\n", name, t,
            r.value, st(c.protocol), y.value)
    println("    relative RMSE: ", errors, "; verdicts PSR ", q.verdict.PSR, ", kmf ",
            q.verdict.kmf)
    println("    TI ", round.(c.protocol.TI; digits = 3), " TD ", round.(c.protocol.TD; digits = 3))
end
