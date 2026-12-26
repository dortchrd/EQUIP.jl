# =================================================================================================
# The profile of PSR past 3 SDs (SIR in a lesion, kmf free, SNR 100): D = Δ/σ² on the high side
# at 3 to 20 of crlb's SDs (the quadratic: z²), for protocols whose Monte Carlo score is known
# (relative MSE of PSR × T): the 5-point starts of bench/design/profilecondition.jl (unrounded),
# the prototype's searched at a half and at a quarter (design-profile-proto,
# bench/design/profile/), and the published schemes.
#
# 2026-12-23: every protocol the condition admits is flat from 3 to 10 SDs (D 4.5–5.5); those
# Monte Carlo scores well (3.7–5.1) rise again by 15–20 SDs (D 8.8–20.7 at 20), those it scores
# badly stay flat (5.3 at 20: 9.9) or dip (4.2 at 15: 19.5). The quarter's are flat at 2.3–2.8
# (16.6–29.5). The check at ±3 SDs cannot tell them apart.
#
#                 MC     3 SD   4 SD   5 SD   6 SD   8 SD  10 SD  15 SD  20 SD
#   new start 1   19.5   4.50   4.75   4.89   5.00   5.24   5.51   4.24   4.25
#   new start 2    9.9   4.51   4.73   4.87   4.98   5.17   5.26   5.30   5.31
#   new start 3    7.1   4.50   4.78   4.94   5.06   5.22   5.50   5.61   6.13
#   new start 4    4.1   4.69   4.90   5.05   5.16   5.30   5.71   7.71  14.24
#   half 5p s1     5.1   4.51   4.74   4.89   5.00   5.15   5.36   6.20  10.54
#   half 5p s2     7.6   4.57   5.32   5.48   5.59   5.84   5.92   6.01   6.05
#   half 5p s3     4.0   4.55   4.90   5.06   5.17   5.33   5.39   9.30  20.72
#   half 5p s4     4.3   4.60   4.84   5.01   5.13   5.29   5.49   7.56  13.67
#   half 6p s1     3.9   4.54   4.96   5.23   5.43   5.70   5.88   6.74  10.57
#   half 6p s4     3.7   4.52   5.39   5.62   5.79   6.01   6.16   8.61  14.85
#   half 8p s1     3.8   4.52   5.41   5.99   6.41   7.01   7.41   8.00   8.83
#   quarter 5p s1 29.5   2.26   2.45   2.58   2.61   2.63   2.64   2.65   2.77
#   quarter 5p s2 16.6   2.25   2.31   2.34   2.36   2.38   2.80   3.03   4.54
#   quarter 6p s1 20.1   2.27   2.52   2.60   2.64   2.69   2.73   3.47   3.61
#   16-point       7.3   4.84   6.38   7.58   8.55  10.00  11.05  14.37  16.83
#   5-point        7.2   2.45   2.47   2.49   2.49   2.78   5.19  10.46  19.66
#
# Run from the repository folder (about a minute):
#   julia --project=test bench/design/profilefar.jl
#
# Runs with EQUIP at 6affc6e: it uses `profile`, removed since (docs/decisions.md, 2026-12-26).
# =================================================================================================

using EQUIP, Printf
using EQUIP: BestOf, _kernelat, _profilesse
const θ = nominal(QMTSIR, :SIR_lesion)
KS = [2.0, 5.0, 12.0, 30.0, 80.0]
σ = θ.M0f / 100
# A signed SIR protocol from (TI, TD) pairs, as the prototype printed them, or from TI and TD
P(pairs) = QMTSIR(TI = collect(first.(pairs)), TD = collect(last.(pairs)), magnitude = false)
S(TI, TD) = QMTSIR(TI = TI, TD = TD, magnitude = false)
cases = [
 ("new start 1", 19.5, S([0.01, 0.0361, 0.1165, 0.3545, 1.0069],
                         [4.2875, 4.3839, 3.5528, 3.0203, 0.0105])),
 ("new start 2", 9.95, S([0.01, 0.0366, 0.1117, 0.3573, 1.3768],
                         [4.5467, 4.6729, 3.6653, 3.1078, 0.0102])),
 ("new start 3", 7.07, S([0.01, 0.0374, 0.1194, 0.352, 1.4373],
                         [4.5482, 4.7433, 3.5885, 3.1914, 0.0103])),
 ("new start 4", 4.08, S([0.01, 0.0373, 0.107, 0.3555, 1.412],
                         [5.1025, 5.7069, 3.644, 3.9445, 0.01])),
 ("half 5p s1", 5.13, P([(0.01, 5.36), (0.04, 5.67), (0.13, 3.72), (0.35, 3.7), (1.93, 0.02)])),
 ("half 5p s2", 7.61, P([(0.01, 4.87), (0.03, 5.21), (0.11, 3.92), (0.43, 3.08), (1.5, 0.01)])),
 ("half 5p s3", 3.99, P([(0.01, 4.89), (0.04, 5.76), (0.12, 3.25), (0.34, 4.31), (1.33, 0.01)])),
 ("half 5p s4", 4.35, P([(0.01, 5.67), (0.04, 6.26), (0.11, 3.99), (0.33, 4.51), (1.5, 0.02)])),
 ("half 6p s1", 3.88, P([(0.01, 2.83), (0.01, 5.48), (0.03, 4.31), (0.1, 3.42), (0.29, 3.24),
                         (1.24, 0.01)])),
 ("half 6p s4", 3.68, P([(0.01, 1.43), (0.01, 5.16), (0.03, 4.98), (0.1, 3.42), (0.31, 3.01),
                         (1.65, 0.01)])),
 ("half 8p s1", 3.78, P([(0.01, 4.01), (0.01, 4.09), (0.03, 4.26), (0.07, 3.24), (0.13, 2.5),
                         (0.13, 3.85), (0.3, 2.96), (1.88, 0.01)])),
 ("quarter 5p s1", 29.5, P([(0.01, 3.89), (0.05, 3.88), (0.13, 3.09), (0.2, 3.19),
                            (1.05, 0.01)])),
 ("quarter 5p s2", 16.6, P([(0.01, 2.78), (0.01, 5.12), (0.05, 3.63), (0.21, 3.19),
                            (1.09, 0.01)])),
 ("quarter 6p s1", 20.1, P([(0.01, 3.19), (0.01, 4.69), (0.05, 3.46), (0.14, 3.52),
                            (0.21, 2.88), (1.32, 0.01)])),
 ("16-point", 7.32, QMTSIR(; SIR_16POINT..., magnitude = false)),
 ("5-point", 7.23, QMTSIR(; SIR_5POINT..., magnitude = false)),
]
zs = [3, 4, 5, 6, 8, 10, 15, 20]
println(rpad("", 14), "MC     ", join((lpad("$(z) SD", 7) for z in zs)))
for (name, mc, m) in cases
    d = ProtocolDesign(m, Scenario(QMTSIR, θ; kmf = Free(start = BestOf(KS))); snr = 100,
                       acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)), scantime = m -> 1.0,
                       weights = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0))
    p = EQUIP._with_precision(m, Float64)
    g = d.groups[1]
    k = _kernelat(g, 1, p, g.σ2[1])
    pr = EQUIP._Profile(g.cache, d.scenarios, g.index, g.weights, 0.5)
    sd = sqrt(k.cov[1, 1])
    Δ(ψ) = _profilesse(pr, g.cache, 1, p, k.fit, 1, ψ) - k.sse
    D = [k.fit[1] + z * sd <= 1 ? Δ(k.fit[1] + z * sd) / σ^2 : NaN for z in zs]
    @printf("%-14s%5.1f  %s\n", name, mc, join((lpad(@sprintf("%.2f", x), 7) for x in D)))
end
