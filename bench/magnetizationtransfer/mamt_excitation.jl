# =================================================================================================
# bench/magnetizationtransfer/mamt_excitation.jl: QMTMAMT's excitation played and its two RF solvers, the pulses'
# constant-amplitude segments (exact 5×5 exponentials, the default) and an ODE solver (SciML's
# Tsit5): speed against the instant excitation and QMTYarnykh, where the time goes, what the
# excitation changes, how fine its segments must be, and the steady state
#
#     julia -t 1 --project=bench bench/magnetizationtransfer/mamt_excitation.jl          (about two minutes)
#
#   1. speed: one signal and one fit's Jacobian (5 free parameters), 4 images (1, 2, 5 kHz at
#      6 µT and one without the MT pulse; a 12-ms MT pulse, a block and a 2400-sample Gaussian;
#      ts 2 ms, TR 30 ms, 10°; the default excitation, a 1-ms Hann sinc, tbw 4, 200 segments),
#      white matter, B1 0.95, B0 30 Hz
#   2. the parts: the excitation's power spectrum, Graham's rate (and its grid's convergence, the
#      singularity subtracted against the plain sum), one pulse's map by each solver, a free
#      recovery
#   3. the excitation's effect: QMTMAMT, played, against the instant excitation on an 11-image
#      protocol (1-20 kHz at 3 and 6 µT, and without the MT pulse; the default excitation at
#      10°), decomposed by switching off the bound pool's saturation by the excitation (its
#      spectrum set to zero); the MTRs; QMTMAMT, instant, fitted to the played signals (R1f fixed
#      at its value); the two RF solvers against each other
#   4. segments: the excitation sampled at 2.5-50 µs against 1 µs (Graham's rate and the free
#      pool's part apart); the MT pulse (a 12-ms Gaussian) at 5-50 µs (Portnoy & Stanisz's 50 µs)
#   5. the steady state: the TRs it takes played TR by TR (P's largest eigenvalue), against the
#      fixed point the model solves for
#
# Measured 2026-11-29, as built now (QMTMAMT one model, `solver` its RF solver; one thread;
# timings vary by about 30% between runs in the container):
#   1. 4 images, a block MT pulse: QMTYarnykh 1-2 µs a signal, 28 µs a Jacobian; QMTMAMT instant
#      4 µs and 50 µs; played, segments, 0.18 ms and 0.63 ms; played, ODE at 1e-10, 4.1 ms and
#      14 ms. A 2400-sample Gaussian MT pulse: instant 3.9 ms and 25 ms (2400 exponentials an
#      image); played, segments, 4.1 ms and 25 ms; ODE 7.5 ms and 22 ms. Before (QMTODE, a model of
#      its own: every part of the TR by the solver, free recoveries too, three passes a TR;
#      commit 8bded12): 7.6 ms and 14 ms, and 12.6 ms and 20 ms: the ODE's signals 1.7-1.9×
#      faster now, its Jacobians unchanged (one solve of 12 states with dual numbers costs about
#      three of 4)
#   2. the spectrum 2.5 ms as the model is made, 1336 points; Graham's rate 0.10 ms a signal,
#      about half the played signal's time; its grid, against 1/(256·T): the singularity
#      subtracted, 1/(8·T) 3e-6, 1/(16·T) 4e-7 to 7e-7, 1/(32·T) 5e-8 to 7e-8 (about h³); the plain
#      midpoint sum, as first built, −9e-3, −4e-3 (+1e-2 at B0 = 30 Hz, a grid point 1.25 Hz from
#      the singularity), −2e-3 (first order: the super-Lorentzian's log singularity). Measured
#      2026-12-06 by a scratch check, not this script: the slope's term of the subtraction
#      changes the rate only where the grid is not symmetric about the singularity (B0 = 0 and
#      500 Hz are cell edges at 1/(16·T), where the term sums to zero); at B0 = 30 Hz, 1-ms
#      pulses, with it and without: the sinc 5.0e-7 and 7.4e-7, a Gaussian 4.2e-7 and 9.9e-7, a
#      block 9.8e-6 and 1.7e-6. The bump's integral by 64-point Gauss–Legendre (x = 8w·u³): 8e-11
#      for the super-Lorentzian against 4096 points, rounding for the Gaussian and Lorentzian.
#      One pulse's map, segments and ODE at 1e-10: the excitation 0.08 and 0.15 ms (6e-9 apart), a
#      block MT pulse at 5 kHz 0.001 and 1.7 ms (2e-9: the free pool's precession about the
#      effective field sets the solver's steps), the 2400-sample Gaussian 1.1 and 1.9 ms (2e-7:
#      held samples against interpolated). A free recovery, the 2×2 closed form, 19 ns
#   3. played against instant, 1.1% to 2.5% lower: (a) the free pool's relaxation during the
#      1-ms pulse, 1.2% in every image (1.03-1.21%), which M0f takes (fitted: M0f −1.2%, PSR
#      +0.1%, T2f +0.2%); (b) the excitation's saturation of the bound pool, at 5.16 /s over the
#      1 ms: 0.04% (1 kHz, 6 µT) to 1.3% (no MT pulse), largest where the MT pulse saturates the
#      bound pool least: MTR lower by up to 0.006 (1-3% of each); the instant model fitted to the
#      played signals: PSR −2.5%, T2f +2.5%, M0f −2.4%, kmf −0.1%, T2m +0.1%; the played model:
#      the truth. The RF solvers: the ODE 8.5e-8 from the segments at 1e-10 and at 1e-12 (held
#      samples against interpolated; the ODE's own error at 1e-10 about 2e-9)
#   4. the excitation's segments against 1 µs: 2.5 µs 2.1e-7, 5 µs 9.7e-7, 10 µs 4.0e-6, 25 µs
#      2.5e-5, 50 µs 1.0e-4; nearly all Graham's rate (−6.8e-5 at 5 µs, −7.0e-3 at 50 µs: the
#      held segments' spectral copies at multiples of 1/τ, inside the super-Lorentzian's width
#      at 50 µs), the free pool's part 8.2e-8 at 5 µs and 8.5e-6 at 50 µs. The MT pulse's: 5 µs
#      3.0e-8, 10 µs 1.2e-7, 25 µs 7.7e-7 (at 1 kHz), 50 µs 1.6e-3 (at 20 kHz: its 1/τ, where the
#      spectral copy saturates the free pool); time ∝ segments (11.3, 7.1, 2.5, 1.3 ms, 11 images)
#   5. P's largest eigenvalue 0.80-0.95: played TR by TR from equilibrium, 31-143 TRs to 1e-3,
#      61-286 to 1e-6 (the slowest without the MT pulse and far off resonance); the model solves
#      for the fixed point, one 2×2 solve
# Every image's MT pulse in one ODE solve (48 states; the owner's MATLAB experience), measured with
# QMTODE (commit 8bded12): no gain, 1.55 against 1.57 ms for 12 solves (the steps are the fastest
# image's for all; a Julia solve's own overhead is small, where MATLAB's ode45 per call is what
# batching saves)
# =================================================================================================

using EQUIP, BenchmarkTools, Printf, StaticArrays
using EQUIP: jacobian, superlorentzian
using OrdinaryDiffEqTsit5: Tsit5
using LinearAlgebra: eigvals
using EQUIP: _playedpulse, _grahamrate, _PowerSpectrum, _exp2x2

ms(f) = (b = @benchmark $f() samples = 20 evals = 1 seconds = 10; minimum(b).time / 1e6)

# ---- 1. speed ---------------------------------------------------------------------------------
θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 0.95, B0 = 30.0)
gp = gaussianpulse(500, 12e-3)
acqb = (offset = [1e3, 2e3, 5e3, 0.0], B1e = [6.0, 6.0, 6.0, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
acqg = (offset = [1e3, 2e3, 5e3, 0.0], mtpulse = gp, mtflip = [500, 500, 500, 0], ts = 0.002, TR = 0.030, FA = 10)
for (name, acq) in (("a block MT pulse", acqb), ("a Gaussian MT pulse, 2400 samples", acqg))
    println("== 1. 4 images, ", name)
    for (lab, m) in (("QMTYarnykh", QMTYarnykh(; acq...)), ("QMTMAMT, instant excitation", QMTMAMT(; acq..., excitation = nothing)),
                     ("QMTMAMT, played, segments", QMTMAMT(; acq...)), ("QMTMAMT, played, ODE (1e-10)", QMTMAMT(; acq..., rf = :continuous)))
        @printf("   %-29s signal %8.3f ms   jacobian %8.3f ms\n", lab, ms(() -> signal(m, θ)), ms(() -> jacobian(m, θ)))
    end
end

# ---- 2. the parts ------------------------------------------------------------------------------
println("== 2. the parts")
ex = sincpulse(1, 1e-3; tbw = 4, hann = true)
sp = _PowerSpectrum(ex)
@printf("   the excitation's power spectrum (once, as the model is made): %.1f ms, %d points\n", ms(() -> _PowerSpectrum(ex)), length(sp.f))
@printf("   Graham's rate (once a signal): %.3f ms\n", ms(() -> _grahamrate(sp, superlorentzian, 12e-6, -30.0)))
# Graham's rate's grid: the plain midpoint sum (as first built) against the singularity
# subtracted (as built, at 1/(16·T)), each against the subtracted sum at 1/(256·T)
function spectrumat(p, h)
    τ, K = p.duration[1], length(p.flip)
    a = deg2rad.(p.flip) .* cosd.(p.phase) ./ τ
    f = collect(range(-50e3 + h / 2, 50e3 - h / 2; step = h))
    S = [abs2(τ * sinc(fi * τ)) * abs2(sum(k -> a[k] * cis(-2π * fi * (k - 0.5) * τ), 1:K)) for fi in f]
    _PowerSpectrum(f, S, h, K * τ, a, τ)
end
plainrate(s, Δ) = π / s.T * s.h * sum(i -> s.S[i] * superlorentzian(12e-6, Δ + s.f[i]), eachindex(s.f))
for Δ in (0.0, -30.0)
    ref = _grahamrate(spectrumat(ex, 1 / (256e-3)), superlorentzian, 12e-6, Δ)
    @printf("   Graham's rate at B0 = %2.0f Hz, against 1/(256·T):", -Δ)
    for n in (8, 16, 32, 64)
        sn = spectrumat(ex, 1 / (n * 1e-3))
        @printf("  1/(%d·T) %+.0e (plain %+.0e)", n, _grahamrate(sn, superlorentzian, 12e-6, Δ) / ref - 1, plainrate(sn, Δ) / ref - 1)
    end
    println()
end
# one pulse's map from a spoiled state (blochmcconnell.jl), by each solver (in a function: closures over
# globals would not be type-stable, and would time dispatch, not the maps)
function partstimes(ex, gp)
    rates = (R2f = 25.0, R1f = 1.2, kfm = 3.0, kmf = 20.0, R1m = 1.0, PSR = 0.15)
    ω1e = 2π * 42.577478518 * 0.95 * 6.0
    gm = superlorentzian(12e-6, 4970.0)
    ag = gp.flip ./ sqrt(sum(abs2, gp.flip) / length(gp.flip))
    s10 = 0.95 * 10 / sum(ex.flip)
    pulses = (("the excitation (1-ms sinc, 200 samples)", k -> s10 * deg2rad(ex.flip[k]) / 5e-6, _ -> 4.6, 200, 5e-6, 2π * -30.0),
              ("the MT pulse, a 12-ms block (5 kHz)", k -> ω1e, w -> π * w^2 * gm, 1, 0.012, 2π * 4970.0),
              ("the MT pulse, the 2400-sample Gaussian", k -> ω1e * ag[k], w -> π * w^2 * gm, 2400, 5e-6, 2π * 4970.0))
    for (lab, f, W, K, τ, Δω) in pulses
        Gs, Go = _playedpulse(Val(:piecewise), 0.0, f, W, K, τ, Δω, rates), _playedpulse(Val(:continuous), 1e-10, f, W, K, τ, Δω, rates)
        @printf("   %-40s segments %7.3f ms   ODE %7.3f ms   apart %.0e\n", lab, ms(() -> _playedpulse(Val(:piecewise), 0.0, f, W, K, τ, Δω, rates)),
                ms(() -> _playedpulse(Val(:continuous), 1e-10, f, W, K, τ, Δω, rates)), maximum(abs, Go - Gs))
    end
    A = SMatrix{2,2}(-(1.2 + 3.0), 3.0, 20.0, -(1.0 + 20.0))
    b = @benchmark _exp2x2($A * 0.016)
    @printf("   a free recovery (the 2×2 closed form): %.1f ns\n", minimum(b).time)
end
partstimes(ex, gp)

# ---- 3. the excitation's effect ------------------------------------------------------------------
θw = merge(θ, (B1 = 1.0, B0 = 0.0))
off = [1e3, 2e3, 5e3, 10e3, 20e3]
acq = (offset = [off; off; 0.0], B1e = [fill(3.0, 5); fill(6.0, 5); 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
mi = QMTMAMT(; acq..., excitation = nothing)                     # the excitation instant
mp = QMTMAMT(; acq...)                                           # played (the default), the segments
sp0 = mp.graham.sp
nosat = EQUIP._GrahamTable(_PowerSpectrum(sp0.f, zero(sp0.S), sp0.h, sp0.T, zero(sp0.ω1), sp0.τ), superlorentzian)
m0 = QMTMAMT(mp.offset, mp.B1e, mp.tm, mp.ts, mp.TR, mp.FA, mp.mtpulse, mp.lineshape, mp.excitation, nosat, Val(:piecewise), 1e-10)
yi, yp, y0 = signal(mi, θw), signal(mp, θw), signal(m0, θw)
yo, yo12 = signal(QMTMAMT(; acq..., rf = :continuous), θw), signal(QMTMAMT(; acq..., rf = :continuous, tol = 1e-12), θw)
@printf("== 3. played/instant − 1 (%%); Graham's rate at 10°: %.2f /s\n", 100 * mp.graham(12e-6, 0.0))
@printf("   the RF solvers: the ODE against the segments, %.1e at its tolerance 1e-10, %.1e at 1e-12 (held samples against interpolated)\n",
        maximum(abs, yo ./ yp .- 1), maximum(abs, yo12 ./ yp .- 1))
println("   image             all   (a) relaxation during the pulse   (b) the bound pool's saturation")
for j in eachindex(yi)
    @printf("   %5.0f Hz %3.0f µT  %6.2f   %6.2f   %6.2f\n", acq.offset[j], acq.B1e[j], 100(yp[j] / yi[j] - 1),
            100(y0[j] / yi[j] - 1), 100(yp[j] / y0[j] - 1))
end
mtri, mtrp = mtr(yi; reference = 11), mtr(yp; reference = 11)
println("   MTR: instant, played, the difference")
for j in 1:10
    @printf("   %5.0f Hz %3.0f µT  %.4f  %.4f  %+.4f\n", acq.offset[j], acq.B1e[j], mtri[j], mtrp[j], mtrp[j] - mtri[j])
end
println("   QMTMAMT fitted to noise-free signals (truth: PSR 0.15, kmf 20, T2f 0.04, T2m 12 µs, M0f 1; R1f fixed)")
for (lab, y, mf) in (("played, by the instant", yp, mi), ("(a) alone, by the instant", y0, mi), ("instant, by the instant", yi, mi),
                     ("played, by the played", yp, mp))
    p = fit(mf, y; R1f = 1.2).params
    @printf("   %-26s PSR %+5.1f%%  kmf %+5.1f%%  T2f %+5.1f%%  T2m %+5.1f%%  M0f %+5.1f%%\n", lab, 100(p.PSR / 0.15 - 1),
            100(p.kmf / 20 - 1), 100(p.T2f / 0.04 - 1), 100(p.T2m / 12e-6 - 1), 100(p.M0f - 1))
end

# ---- 4. segments: how fine the excitation's, and the MT pulse's ----------------------------------
# the default excitation sampled at τ (the same continuous shape), against 1 µs: the whole signal,
# and its two parts: Graham's rate (the held segments' spectral copies, at multiples of 1/τ,
# inside the super-Lorentzian's width when τ is long) and the free pool (the rate kept at 1 µs's)
println("== 4. the excitation's segments (a 1-ms Hann sinc; the 11 images of 3), against 1 µs: max |error| over the images")
sincat(τ) = sincpulse(1, 1e-3; tbw = 4, hann = true, raster = τ)
mref = QMTMAMT(; acq..., excitation = sincat(1e-6))
yref = signal(mref, θw)
Wref = _grahamrate(mref.graham.sp, superlorentzian, 12e-6, 0.0)
for τ in (2.5e-6, 5e-6, 10e-6, 25e-6, 50e-6)
    mτ = QMTMAMT(; acq..., excitation = sincat(τ))
    Wτ = _grahamrate(mτ.graham.sp, superlorentzian, 12e-6, 0.0)
    # the free pool's part: the τ segments with 1 µs's spectrum (both shapes' net flip 1°, so one scale)
    mfree = QMTMAMT(mτ.offset, mτ.B1e, mτ.tm, mτ.ts, mτ.TR, mτ.FA, mτ.mtpulse, mτ.lineshape, mτ.excitation, mref.graham, Val(:piecewise), 1e-10)
    @printf("   τ = %4.1f µs (%4d segments): signal %.1e   Graham's rate %+.1e   the free pool's part %.1e   %.3f ms a signal\n",
            1e6τ, length(mτ.excitation.flip), maximum(abs, signal(mτ, θw) ./ yref .- 1), Wτ / Wref - 1,
            maximum(abs, signal(mfree, θw) ./ yref .- 1), ms(() -> signal(mτ, θw)))
end
# the MT pulse: a 12-ms Gaussian sampled at τ, against 1 µs (Portnoy & Stanisz's 50 µs: changes under 0.1% above 800 Hz)
println("   the MT pulse's segments (a 12-ms Gaussian, 500° and 1000°: B1e 3.9 and 7.9 µT), against 1 µs")
gacq(τ) = (offset = acq.offset, mtpulse = gaussianpulse(500, 12e-3; raster = τ), mtflip = [fill(500, 5); fill(1000, 5); 0], ts = 0.002,
           TR = 0.030, FA = 10, excitation = nothing)
ygref = signal(QMTMAMT(; gacq(1e-6)...), θw)
for τ in (5e-6, 10e-6, 25e-6, 50e-6)
    mg = QMTMAMT(; gacq(τ)...)
    e = signal(mg, θw) ./ ygref .- 1
    k = argmax(abs.(e))
    @printf("   τ = %4.1f µs (%4d segments): max %.1e (at %5.0f Hz)   %.3f ms a signal\n", 1e6τ, length(mg.mtpulse.flip), abs(e[k]),
            acq.offset[k], ms(() -> signal(mg, θw)))
end

# ---- 5. the steady state: the TR's map's fixed point, or the TR played until it settles ---------
# The TR maps (Mzf, Mzm) before one excitation to the same point a TR later, affinely: z' = P·z + b.
# Its fixed point is the steady state, (I − P)⁻¹·b, exact (one 2×2 solve). Played TR by TR from
# equilibrium, the error shrinks by P's largest eigenvalue each TR: the TRs needed for an error
# of 1e-3 and 1e-6
println("== 5. the steady state played TR by TR: the TRs it needs (the 11 images of 3, instant excitation)")
function trmap(o, b1e, θ)                 # P for one image: Es·Gzz·Er·C, as QMTMAMT builds it (a block MT pulse)
    (; PSR, kmf, T2f, T2m, R1f, R1m) = θ
    kfm = kmf * PSR
    ω1 = 2π * 42.577478518 * b1e
    Wm = b1e == 0 ? 0.0 : π * ω1^2 * superlorentzian(T2m, o)
    H = [-1/T2f -2π*o 0 0; 2π*o -1/T2f -ω1 0; 0 ω1 -(R1f + kfm) kmf; 0 0 kfm -(R1m + kmf + Wm)]
    G = exp(H * 0.012)
    A = [-(R1f + kfm) kmf; kfm -(R1m + kmf)]
    return exp(A * 0.002) * G[3:4, 3:4] * exp(A * (0.030 - 0.014)) * [cosd(10) 0; 0 1]
end
for j in eachindex(acq.offset)
    λ = maximum(abs, eigvals(trmap(acq.offset[j], acq.B1e[j], θw)))
    @printf("   %5.0f Hz %3.0f µT: largest eigenvalue %.4f, %4.0f TRs to 1e-3, %4.0f to 1e-6\n", acq.offset[j], acq.B1e[j], λ,
            ceil(log(1e-3) / log(λ)), ceil(log(1e-6) / log(λ)))
end
