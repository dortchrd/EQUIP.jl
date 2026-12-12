# =================================================================================================
# bench/magnetizationtransfer/pulsed_fits.jl: pulsed qMT fits, how long a voxel takes and how far the approximate
# models are from the played one: is a whole brain practical, and what would make it faster
#
#     julia -t 4 --project=bench bench/magnetizationtransfer/pulsed_fits.jl          (about ten minutes)
#
#   A. a fit's time per voxel, by model and RF method: one thread (a voxel at a time, `fit!` on a
#      cache) and every thread (`fit` on a dataset, EQUIP's threaded chunks), and 4 million voxels
#      at 1, 4 and 32 threads (linear in threads: the voxels are independent). An 11-image protocol
#      (1-20 kHz at 3 and 6 µT, and without the MT pulse; TR 30 ms, 10°, ts 2 ms), a 12-ms MT
#      pulse, a block or a Gaussian (5 µs, 2400 samples; and at 25 µs, 480); white-matter voxels
#      (PSR 0.08-0.2, kmf 15-25 /s, T2f 30-60 ms, T2m 10-14 µs, R1f 1.0-1.3 /s as a map), SNR 100
#      against M0f (too low: about 12 in the images, 27-35 iterations a fit, three times a
#      realistic SNR's; bench/magnetizationtransfer/brain_pulsed.jl, at SNR 800, has the realistic times);
#      5 free parameters (PSR, kmf, T2f, T2m, M0f)
#   B. where the approximations break down: QMTYarnykh, QMTRamani, QMTMAMT with the excitation
#      instant (free pool alone) and instant with its saturation of the macromolecular pool
#      (`instant = true`), each fitted to QMTMAMT's played signals (noise-free, R1f fixed at its
#      value): PSR's bias over the flip angle (5-30°), TR (20-50 ms) and the excitation's duration
#      (a Hann sinc, tbw 4, 0.5-2 ms)
#   C. where the played model's time goes, and what a speed-up would buy: Graham's rate, the
#      excitation's segments, a table for Graham's rate (a prototype), a coarser excitation
#   D. Sled & Pike's model (QMTSledPike) where it is meant for, a shaped MT pulse (the 12-ms
#      Gaussian at 25 µs): its PSR bias against QMTMAMT played, beside Yarnykh's and QMTMAMT's
#      instant + Sm, over the flip angle and TR (its tables built once: they depend on the offsets,
#      B1e and tm alone); its fit time is in A, its tables' build time here
#
# Measured 2026-11-29 (4 threads, a cloud container; QMTMAMT's segments; about 30 iterations a
# fit at SNR 100 from the default start):
#   A. one thread a voxel, and 4 million voxels at 1 / 4 / 32 threads: QMTYarnykh 0.12 ms (8 /
#      2 / 0.2 min); QMTRamani 0.015 ms (1 min); QMTMAMT instant, free pool alone, 2.3 ms (2.6 h /
#      39 / 5 min); instant + Sm 7.5 ms (8.4 h / 2.1 h / 16 min); played 25 ms (27 h / 6.8 h /
#      51 min); played by the ODE solver 4.2 s (195 / 49 / 6 days); a shaped MT pulse, the 12-ms
#      Gaussian at 25 µs (480 segments), 0.54-0.59 s (25-27 / 6.3-6.8 days / 19-20 h); at 5 µs
#      2.6 s (119 / 30 / 3.7 days). All threads against one: 3.2-3.4× on 4 (the ODE 1.1×: its
#      solver allocates). A whole brain is practical for the block MT pulse with the played or
#      instant + Sm excitation on a few dozen cores; not for shaped MT pulses as segments, nor the
#      ODE solver (a reference)
#   B. PSR's bias fitting each to the played signals, offsets 1-20 kHz: Yarnykh −16 to −49%
#      (kmf +26 to +660%), Ramani −27 to −92%, instant −0.07 to −27% (−0.1 to −1.7 at 5°, −0.8
#      to −5.6 at 10°, −2.9 to −15 at 20°, −5.6 to −27 at 30°; worse at short TR and short
#      excitations, the power higher), instant + Sm +0.05 to +1.26% (within 0.4% to 10°; kmf
#      within 2.2%). Offsets 2.5-40 kHz: Yarnykh −4 to −31% (its MT pulse's rates about −4%, the
#      rest the excitation's, as the instant model's −0.2 to −28%), Ramani −8 to −88% (it leaves
#      the excitation out), instant + Sm +0.02 to +0.45%
#   C. with dual numbers (5 partials): Graham's rate 127 µs; the excitation's map, 200 segments
#      393 µs, 50 (20 µs) 102 µs; a block MT pulse's map 6.3 µs. A table for Graham's rate
#      (Chebyshev, degree 16, T2m 5-25 µs): within 4e-10, 84 ns. The excitation propagated at
#      20 µs with Graham's rate from the 5-µs samples: within 1e-6 of 5 µs throughout
# Then built (the owner: "1 and 2 yes"): Graham's rate from its table, the excitation merged to
# 20 µs for the segments. A again, 2026-11-29: instant + Sm 2.4 ms a voxel (from 7.5; the free
# pool's instant 2.3), played 7.2 ms (from 25); 4 million voxels on 32 threads, 5 and 15 min
# Then QMTSledPike (2026-11-29): A, a block 3.6 ms a voxel (Sf directly, one exponential an image),
# the Gaussian at 25 µs and at 5 µs 2.3 ms (its tables; built in 4-8 s with the model), against
# QMTMAMT played with the Gaussian's 0.59 s: 4 million voxels on 32 threads in 5 min, not 20 h.
# B, its PSR −0.18 to +0.92% (1-20 kHz) and +0.13 to +0.52% (2.5-40 kHz), kmf −0.2 to −1.7%, beside
# instant + Sm's +0.02 to +1.26%. D, the Gaussian (1-20 kHz): Sled & Pike −0.06 to −0.28% (kmf
# +0.6 to +1.6%), instant + Sm +0.04 to +0.21%, Yarnykh −17 to +3%
# =================================================================================================

using EQUIP, BenchmarkTools, Printf, Random, Statistics, StaticArrays
using EQUIP: fit!, init, superlorentzian
using OrdinaryDiffEqTsit5: Tsit5
using ForwardDiff: Dual
using EQUIP: _grahamrate, _playedpulse, _PowerSpectrum

const NBRAIN = 4_000_000
off = [1e3, 2e3, 5e3, 10e3, 20e3]
base = (offset = [off; off; 0.0], ts = 0.002, TR = 0.030, FA = 10)
block = (B1e = [fill(3.0, 5); fill(6.0, 5); 0.0], tm = 0.012)
gauss(τ) = (mtpulse = gaussianpulse(500, 12e-3; raster = τ), mtflip = [fill(500, 5); fill(1000, 5); 0])

# ---- A. a fit's time per voxel -----------------------------------------------------------------
function voxels(m, n; rng = MersenneTwister(1), snr = 100)
    θs = [(PSR = 0.08 + 0.12rand(rng), kmf = 15 + 10rand(rng), T2f = 0.03 + 0.03rand(rng), T2m = (10 + 4rand(rng)) * 1e-6,
           M0f = 1000.0, R1f = 1.0 + 0.3rand(rng), R1m = 1.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0) for _ in 1:n]
    Y = reduce(vcat, (signal(m, θ) .+ (1000 / snr) .* randn(rng, nobs(m)))' for θ in θs)
    return Y, [θ.R1f for θ in θs]
end
function timefits(m, n)
    Y, r1f = voxels(m, n)
    c = init(m; R1f = r1f)
    fit!(c, Y[1, :]; voxel = 1)                                     # compile
    t1 = @elapsed for i in 1:n
        fit!(c, Y[i, :]; voxel = i)
    end
    fit(m, Y[1:min(n, 8), :]; R1f = r1f[1:min(n, 8)])               # compile
    tn = @elapsed (res = fit(m, Y; R1f = r1f))
    return 1e3 * t1 / n, 1e3 * tn / n, mean(res.iterations)
end
hours(s) = s < 3600 ? @sprintf("%5.1f min", s / 60) : s < 86400 * 2 ? @sprintf("%5.1f h  ", s / 3600) : @sprintf("%5.1f d  ", s / 86400)
println("== A. a fit's time per voxel (11 images, 5 free parameters; ", Threads.nthreads(), " threads)")
println("   model                                   1 thread   iterations   all threads   4M voxels: 1 thread   4 threads   32 threads")
cases = (("QMTYarnykh", QMTYarnykh(; base..., block...), 400),
         ("QMTRamani", QMTRamani(; base..., block...), 400),
         ("QMTMAMT, instant (free pool)", QMTMAMT(; base..., block..., excitation = nothing), 400),
         ("QMTMAMT, instant + Sm", QMTMAMT(; base..., block..., instant = true), 400),
         ("QMTMAMT, played (segments)", QMTMAMT(; base..., block...), 200),
         ("QMTMAMT, played (ODE, 1e-10)", QMTMAMT(; base..., block..., rf = :continuous), 8),
         ("QMTMAMT, instant + Sm, Gaussian 25 µs", QMTMAMT(; base..., gauss(25e-6)..., instant = true), 40),
         ("QMTMAMT, played, Gaussian 25 µs", QMTMAMT(; base..., gauss(25e-6)...), 40),
         ("QMTMAMT, played, Gaussian 5 µs", QMTMAMT(; base..., gauss(5e-6)...), 12),
         ("QMTSledPike, block", QMTSledPike(; base..., block...), 400),
         ("QMTSledPike, Gaussian 25 µs", QMTSledPike(; base..., gauss(25e-6)...), 400),
         ("QMTSledPike, Gaussian 5 µs", QMTSledPike(; base..., gauss(5e-6)...), 400))
for (lab, m, n) in cases
    t1, tn, it = timefits(m, n)
    @printf("   %-38s %8.3f ms   %6.1f      %8.3f ms     %s       %s   %s\n", lab, t1, it, tn, hours(t1 * NBRAIN / 1e3),
            hours(t1 * NBRAIN / 4e3), hours(t1 * NBRAIN / 32e3))
end

# ---- B. where the approximations break down ----------------------------------------------------
# on the protocol of A (1-20 kHz), and on one far from resonance (2.5-40 kHz, beyond Portnoy &
# Stanisz's 2.5-kHz cutoff for Yarnykh's model), so that the MT pulse's approximation (Yarnykh's,
# Ramani's) and the excitation's (instant) come apart
function partB(offs)
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
    println("   FA   TR (ms)  Te (ms)   Yarnykh   Ramani   instant   instant+Sm   Sled&Pike     (kmf's bias: Yarnykh, instant, instant+Sm, Sled&Pike)")
    for fa in (5, 10, 20, 30), tr in (0.020, 0.030, 0.050), te in (0.5e-3, 1e-3, 2e-3)
        acq = (offset = [offs; offs; 0.0], ts = 0.002, block..., FA = fa, TR = tr)
        ex = sincpulse(1, te; tbw = 4, hann = true)
        y = signal(QMTMAMT(; acq..., excitation = ex), θ)
        pb(m) = (p = fit(m, y; R1f = 1.2).params; (100 * (p.PSR / 0.15 - 1), 100 * (p.kmf / 20 - 1)))
        (py, ky), (pr, _), (pi, ki), (ps, ks), (pp, kp) = pb(QMTYarnykh(; acq...)), pb(QMTRamani(; acq...)),
            pb(QMTMAMT(; acq..., excitation = nothing)), pb(QMTMAMT(; acq..., excitation = ex, instant = true)), pb(QMTSledPike(; acq..., excitation = ex))
        @printf("   %2d   %5.0f   %5.1f      %+6.2f   %+6.2f    %+6.2f      %+6.3f      %+6.3f       (%+5.1f, %+5.2f, %+6.3f, %+6.3f)\n",
                fa, 1e3tr, 1e3te, py, pr, pi, ps, pp, ky, ki, ks, kp)
    end
end
println("== B. PSR's bias (%) fitting each model to QMTMAMT's played signals (white matter, PSR 0.15; R1f fixed); offsets 1-20 kHz")
partB(off)
println("== B. the same, offsets 2.5-40 kHz")
partB([2.5e3, 5e3, 10e3, 20e3, 40e3])

# ---- C. where the played model's time goes, and what would make it faster ----------------------
println("== C. the played model's parts, with dual numbers (5 partials, a fit's Jacobian)")
function partsC()
    d(x, i) = Dual{Nothing}(x, ntuple(k -> Float64(k == i), 5))
    sp = _PowerSpectrum(sincpulse(1, 1e-3; tbw = 4, hann = true))
    T2d = d(12e-6, 4)
    bg = @benchmark _grahamrate($sp, superlorentzian, $T2d, 0.0)
    rates = (R2f = 1 / d(0.04, 3), R1f = 1.2, kfm = d(20.0, 2) * d(0.15, 1), kmf = d(20.0, 2), R1m = 1.0, PSR = d(0.15, 1))
    ex = sincpulse(1, 1e-3; tbw = 4, hann = true)
    W0 = 100 * _grahamrate(sp, superlorentzian, T2d, 0.0)
    f = k -> 0.1 * deg2rad(ex.flip[k]) / 5e-6 * 10
    bx = @benchmark _playedpulse(Val(:piecewise), 0.0, $f, _ -> $W0, 200, 5e-6, 0.0, $rates)
    ex20 = sincpulse(1, 1e-3; tbw = 4, hann = true, raster = 20e-6)
    f20 = k -> 0.1 * deg2rad(ex20.flip[k]) / 20e-6 * 10
    bx20 = @benchmark _playedpulse(Val(:piecewise), 0.0, $f20, _ -> $W0, 50, 20e-6, 0.0, $rates)
    ω1e, gm = 2π * 42.577478518 * 6.0, superlorentzian(12e-6, 5e3)
    bm = @benchmark _playedpulse(Val(:piecewise), 0.0, k -> $ω1e, w -> π * w^2 * $gm, 1, 0.012, 2π * 5e3, $rates)
    @printf("   Graham's rate %.1f µs; the excitation's map: 200 segments %.1f µs, 50 (20 µs) %.1f µs; a block MT pulse's map %.2f µs\n",
            minimum(bg).time / 1e3, minimum(bx).time / 1e3, minimum(bx20).time / 1e3, minimum(bm).time / 1e3)
    # a table for Graham's rate (a prototype, not in EQUIP): W̄ as a polynomial in T2m over 5-25 µs
    # (Chebyshev, degree 16, at B0 = 0), by Clenshaw's recurrence: its accuracy and cost
    a, b, n = 5e-6, 25e-6, 16
    xs = [cos(π * (k + 0.5) / (n + 1)) for k in 0:n]
    ws = [_grahamrate(sp, superlorentzian, (a + b) / 2 + (b - a) / 2 * x, 0.0) for x in xs]
    cs = [2 / (n + 1) * sum(ws[k+1] * cos(j * π * (k + 0.5) / (n + 1)) for k in 0:n) for j in 0:n]
    function cheb(T2)
        x = (2T2 - a - b) / (b - a)
        b1, b2 = zero(x), zero(x)
        for j in n:-1:1
            b1, b2 = 2x * b1 - b2 + cs[j+1], b1
        end
        return x * b1 - b2 + cs[1] / 2
    end
    err = maximum(abs(cheb(t) / _grahamrate(sp, superlorentzian, t, 0.0) - 1) for t in range(5.5e-6, 24.5e-6; length = 23))
    bt = @benchmark $cheb($T2d)
    @printf("   Graham's rate from a table (Chebyshev, degree 16, T2m 5-25 µs): within %.0e, %.0f ns (against %.1f µs)\n",
            err, minimum(bt).time, minimum(bg).time / 1e3)
    # the excitation at 20 µs (50 segments): how far from 5 µs, Graham's rate from the 5-µs samples
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
    m5 = QMTMAMT(; base..., block...)
    m20 = QMTMAMT(; base..., block..., excitation = ex20)
    m20s = QMTMAMT(m20.offset, m20.B1e, m20.tm, m20.ts, m20.TR, m20.FA, m20.mtpulse, m20.lineshape, m20.excitation, m5.graham, Val(:piecewise), 1e-10)
    @printf("   the excitation propagated at 20 µs, Graham's rate from the 5-µs samples: %.0e from 5 µs throughout\n",
            maximum(abs, signal(m20s, θ) ./ signal(m5, θ) .- 1))
end
partsC()

# ---- D. Sled & Pike's model with a shaped MT pulse ---------------------------------------------
function partD()
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
    g = gauss(25e-6)
    tb = @elapsed (sp0 = QMTSledPike(; base..., g...))
    @printf("== D. a shaped MT pulse (the Gaussian, 480 samples): Sled & Pike's tables built in %.1f s (10 images)\n", tb)
    println("   PSR's bias (%) fitting each to QMTMAMT's played signals (R1f fixed)")
    println("   FA   TR (ms)   Yarnykh   instant+Sm   Sled&Pike     (kmf's bias: Yarnykh, instant+Sm, Sled&Pike)")
    for fa in (5, 10, 20, 30), tr in (0.020, 0.030, 0.050)
        acq = (base..., g..., FA = fa, TR = tr)
        y = signal(QMTMAMT(; acq...), θ)
        pb(m) = (p = fit(m, y; R1f = 1.2).params; (100 * (p.PSR / 0.15 - 1), 100 * (p.kmf / 20 - 1)))
        n = length(sp0.offset)
        sp = QMTSledPike(sp0.offset, sp0.B1e, sp0.tm, sp0.ts, fill(tr, n), fill(Float64(fa), n), sp0.mtpulse, sp0.lineshape,
                         sp0.excitation, sp0.graham, sp0.τfrac, sp0.sf)               # the same tables
        (py, ky), (ps, ks), (pp, kp) = pb(QMTYarnykh(; acq...)), pb(QMTMAMT(; acq..., instant = true)), pb(sp)
        @printf("   %2d   %5.0f      %+6.2f      %+6.3f      %+6.3f       (%+5.1f, %+6.3f, %+6.3f)\n", fa, 1e3tr, py, ps, pp, ky, ks, kp)
    end
end
partD()
