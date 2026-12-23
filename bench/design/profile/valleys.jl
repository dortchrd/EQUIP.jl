# =================================================================================================
# Why D at 3 SDs is not the whole story: the profile far beyond 3 SDs for lesion protocols from
# the constrained search at a quarter, a half and the full quadratic (constrained.jl's output,
# copied here), and for the 5-point scheme. A long flat valley lets a noisy fit wander far at
# little cost, whatever its height at 3 SDs.
#
#   julia -t 1 --project=test bench/design/profile/valleys.jl           (about 30 seconds)
#
# Measured 2026-12-23 on design-profile-proto (the package code of main, 75b2c0c). D at 3, 4,
# 5, 6, 8, 10, 15 and 20 SDs: the quarter's 5 points (start 4) 2.26 2.32 2.36 2.37 2.39 2.90 3.04
# 4.52, flat to 15 SDs (Monte Carlo 16.2); the 5-point scheme 2.45 2.47 2.49 2.49 2.78 5.19 10.46
# 19.66, rising from 8 SDs (Monte Carlo 7.2); the half's 6 points (start 4) 4.52 5.39 5.62 5.79
# 6.01 6.16 8.61 14.85 (Monte Carlo 3.7); the full quadratic's 5 points (start 3), SD 0.044
# against 0.011–0.015, 9.09 12.96 17.69 23.29 37.02 54.00 109.47 180.79 (Monte Carlo 7.7).
# =================================================================================================
include("common.jl")

# A protocol from its (TI, TD) pairs
fromsettings(pairs...) = QMTSIR(TI = collect(first.(pairs)), TD = collect(last.(pairs)),
                                magnitude = false)

cases = [("quarter, 5 points, start 4", fromsettings((0.01, 2.58), (0.01, 5.36), (0.05, 3.68),
                                                    (0.21, 3.61), (1.0, 0.01))),
         ("half, 6 points, start 4", fromsettings((0.01, 1.43), (0.01, 5.16), (0.03, 4.98),
                                                 (0.1, 3.42), (0.31, 3.01), (1.65, 0.01))),
         ("full, 5 points, start 3", fromsettings((0.01, 1.95), (0.04, 1.49), (0.09, 3.58),
                                                 (0.43, 1.97), (3.75, 0.04))),
         REFERENCES[2]]
zs = [3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0]
@printf("%-28s %6s  %s\n", "D at z =", "SD", join((@sprintf("%7.0f", z) for z in zs), ""))
for (label, m) in cases
    _, sd = crlbscore(m)
    D = profileD(m, sd, zs, KSTARTS_FULL)
    @printf("%-28s %6.4f  %s\n", label, sd, join((@sprintf("%7.2f", d) for d in D), ""))
end
