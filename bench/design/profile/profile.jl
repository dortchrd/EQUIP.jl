# =================================================================================================
# The noise-free profile of PSR for the 16-point scheme in a lesion (kmf free, SNR 100), against
# crlb's quadratic: D(z) at PSR = the truth + z crlb SDs, the best fit over 13 kmf starts, and
# the best over the slow (kmf start ≤ 5) and fast (≥ 50) starts apart; then Monte Carlo's share
# of fits beyond each PSR, the tail the profile explains.
#
#   julia -t 4 --project=test bench/design/profile/profile.jl          (about 1 minute)
#
# Measured 2026-12-23 on design-profile-proto (the package code of main, 75b2c0c), 4 threads, 20 s:
# crlb's SD of PSR 0.0104. Below the truth D follows z² (-4 SDs: 18.05 against 16). Above it D
# flattens along the fast-exchange branch (kmf starts ≥ 50): 4.84 at +3 SDs against 9, 7.58 at +5
# against 25, 11.05 at +10 against 100; the slow branch is higher (9.40 at +3, 13.46 at +10). Monte
# Carlo's fits above PSR 0.07, 0.08, 0.10 and 0.12 (1.9 to 6.7 SDs): 10.38%, 3.83%, 1.66%, 0.98%,
# where a Gaussian of crlb's SD would put 2.9%, 0.19%, and under 0.0001% beyond.
# =================================================================================================
include("common.jl")

m = REFERENCES[1][2]
c = crlb(m, θ; snr = SNR, kmf = Free())
c.σ[1] ≈ σ || error("σ is $(c.σ[1]), common.jl has $σ")
sd = c.sd.PSR
zs = collect(-4:0.5:10)
t = @elapsed D = profileD(m, sd, zs, KSTARTS_FULL)
slow = profileD(m, sd, zs, filter(<=(5), KSTARTS_FULL))
fast = profileD(m, sd, zs, filter(>=(50), KSTARTS_FULL))
@printf("crlb's SD of PSR %.4f; %d points × %d starts in %.0f ms\n", sd, length(zs),
        length(KSTARTS_FULL), 1e3 * t)
@printf("%8s %6s %8s %8s %8s %8s\n", "PSR", "z", "D", "z²", "slow", "fast")
for (i, z) in enumerate(zs)
    @printf("%8.4f %6.1f %8.2f %8.2f %8.2f %8.2f\n", θ.PSR + z * sd, z, D[i], z^2, slow[i],
            fast[i])
end
mc = montecarlo(m, θ; noise = :gaussian, snr = SNR, n = 10_000, kmf = Free(), starts = :model,
                rng = MersenneTwister(1))
P = Float64.(mc.result.params.PSR)
for cut in (0.07, 0.08, 0.10, 0.12)
    @printf("Monte Carlo: fits with PSR above %.2f (%.1f SDs): %.2f%%\n", cut,
            (cut - θ.PSR) / sd, 100 * count(>(cut), P) / length(P))
end
