# =================================================================================================
# bench/magnetizationtransfer/brain_pulsed.jl: the lab's pulsed-MT protocol, a whole brain fitted by each model
#
#     julia -t 4 --project=bench bench/magnetizationtransfer/brain_pulsed.jl          (about five minutes)
#
# The protocol (the owner, 2026-11-29): MT offsets 1, 2, 4, 8, 16 kHz at nominal MT flip angles
# 500° and 1000°, and a reference at 0° (11 images); EQUIP's stock Gaussian MT pulse, 25 ms (5 µs
# raster, 5000 samples; B1e 1.9 and 3.8 µT); 3 ms after it for a crusher (ts); a 1-ms sinc
# excitation (tbw 4, Hann), 10°; TR 50 ms. R1obs from a VFA map (the R1f tie), B1 and B0 measured
# maps, all fixed in the fits.
#
# The brain: 128 × 128 × 40 = 655,360 voxels, an ellipsoidal mask of 40% (262,144 voxels); the
# tissue varied voxel to voxel (PSR 0.05-0.25, kmf 10-40 /s, T2f 20-80 ms, T2m 8-16 µs, R1obs
# 0.6-1.4 /s, B1 0.8-1.2, B0 ±100 Hz); SNR 800 against M0f (about 100 in the reference image),
# Rician noise, as bench/magnetizationtransfer/speed.jl. Each model fits data it made (its speed, not its bias:
# bench/magnetizationtransfer/pulsed_fits.jl has that), 5 free parameters (PSR, kmf, T2f, T2m, M0f), from the
# default start. The fast models fit the whole brain; the slow ones a subset, their time per voxel
# scaled to 262,144 voxels (the voxels are independent: time ∝ voxels / threads).
#
# Measured 2026-11-29 (4 threads, a cloud container; 262,104 voxels in the mask; 7-11 iterations a
# fit): CPU a voxel, the brain on 4 threads, on 32 (scaled):
#   QMTYarnykh 62 µs, 4.0 s, 0.5 s; QMTRamani 23 µs, 1.5 s, 0.2 s
#   QMTSledPike 849 µs, 56 s, 7 s; then 370 µs, 24 s, 3 s with its tables' sums reordered (B1 and
#     B0, plain numbers in a fit, innermost); its model built in 20 s, then 4 s with its ten tables
#     on the threads
#   QMTMAMT, the MT pulse at 25 µs (1000 samples): instant + Sm 0.41 s, 7.5 h, 57 min; played
#     0.51 s, 9.3 h, 70 min
#   QMTMAMT, the MT pulse at 5 µs (5000 samples): instant + Sm and played 8.0 s, 6.1 days, 18 h;
#     the ODE solver 7.6 s, 5.8 days, 17 h (stepping on the 5000 samples)
# The same container ran bench/magnetizationtransfer/speed.jl (the earlier session's) 30% slower than its record,
# main's code as fast as this branch's: the machine, not the code
# =================================================================================================

using EQUIP, Printf, Random, Statistics
using OrdinaryDiffEqTsit5: Tsit5

const NX, NY, NZ = 128, 128, 40
off = [1e3, 2e3, 4e3, 8e3, 16e3]
lab(τ) = (offset = [off; off; 0.0], mtpulse = gaussianpulse(500, 25e-3; raster = τ), mtflip = [fill(500, 5); fill(1000, 5); 0],
          ts = 0.003, TR = 0.050, FA = 10)

# the mask: an ellipsoid holding 40% of the volume (4π/3·a·b·c over the box, semi-axes a fraction r of each half-side)
r = cbrt(0.40 * 6 / π)
mask = [((i - (NX + 1) / 2) / (r * NX / 2))^2 + ((j - (NY + 1) / 2) / (r * NY / 2))^2 + ((k - (NZ + 1) / 2) / (r * NZ / 2))^2 <= 1
        for i in 1:NX, j in 1:NY, k in 1:NZ]
NM = count(mask)
rng = MersenneTwister(1)
u(a, b) = a .+ (b - a) .* rand(rng, NM)
tissue = (PSR = u(0.05, 0.25), kmf = u(10, 40), T2f = u(0.02, 0.08), T2m = 1e-6 .* u(8, 16), M0f = fill(1000.0, NM),
          R1obs = u(0.6, 1.4), B1 = u(0.8, 1.2), B0 = u(-100, 100))
@printf("== the lab's protocol, a brain of %d × %d × %d, %d voxels in the mask (%.1f%%), %d threads\n", NX, NY, NZ, NM,
        100NM / (NX * NY * NZ), Threads.nthreads())

# one model: its data on n voxels (all: the brain as a 4-D array with its mask), fitted with the maps
function brainfit(m, n)
    sel = 1:n
    tt = merge(map(x -> x isa Real ? fill(x, n) : x, nominal(m)), map(x -> x[sel], tissue))
    Y = simulate(m, tt; snr = 800, noise = :rician, rng = MersenneTwister(2))
    maps = (R1obs = tissue.R1obs[sel], B1 = tissue.B1[sel], B0 = tissue.B0[sel])
    fit(m, Y[1:min(n, 8), :]; map(x -> x[1:min(n, 8)], maps)...)                          # compile
    if n == NM                                                                             # the brain, 4-D
        D = zeros(NX, NY, NZ, nobs(m))
        for c in 1:nobs(m)
            v = view(D, :, :, :, c)
            v[mask] .= Y[:, c]
        end
        full(x) = (a = zeros(NX, NY, NZ); a[mask] .= x; a)
        t = @elapsed (res = fit(m, D; mask, map(full, maps)...))
        it = mean(res.iterations[mask])
    else
        t = @elapsed (res = fit(m, Y; maps...))
        it = mean(res.iterations)
    end
    return t, it
end
span(s) = s < 120 ? @sprintf("%6.1f s  ", s) : s < 7200 ? @sprintf("%6.1f min", s / 60) : s < 172800 ? @sprintf("%6.1f h  ", s / 3600) :
          @sprintf("%6.1f d  ", s / 86400)

println("   model                                   voxels fitted   iterations   µs a voxel (CPU)   the brain: 4 threads    32 threads")
cases = (("QMTYarnykh", () -> QMTYarnykh(; lab(5e-6)...), NM),
         ("QMTRamani", () -> QMTRamani(; lab(5e-6)...), NM),
         ("QMTSledPike (instant + Sm; Sf's tables)", () -> QMTSledPike(; lab(5e-6)...), NM),
         ("QMTMAMT, instant + Sm, MT pulse at 25 µs", () -> QMTMAMT(; lab(25e-6)..., instant = true), 64),
         ("QMTMAMT, played, MT pulse at 25 µs", () -> QMTMAMT(; lab(25e-6)...), 64),
         ("QMTMAMT, instant + Sm, MT pulse at 5 µs", () -> QMTMAMT(; lab(5e-6)..., instant = true), 16),
         ("QMTMAMT, played, MT pulse at 5 µs", () -> QMTMAMT(; lab(5e-6)...), 16),
         ("QMTMAMT, played, the ODE solver", () -> QMTMAMT(; lab(5e-6)..., rf = :continuous), 4))
for (name, mk, n) in cases
    tb = @elapsed (m = mk())
    t, it = brainfit(m, n)
    perv = t * Threads.nthreads() / n                              # CPU seconds a voxel
    brain4 = t * NM / n                                            # this run's threads
    @printf("   %-40s %8d        %6.1f        %10.1f        %s           %s%s\n", name, n, it, 1e6perv, span(brain4),
            span(brain4 * Threads.nthreads() / 32), tb > 1 ? @sprintf("   (model built in %.1f s)", tb) : "")
    flush(stdout)
end
