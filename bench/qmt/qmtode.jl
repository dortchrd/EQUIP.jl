# =================================================================================================
# bench/qmt/qmtode.jl: the excitation played, by QMTODE (an ODE solver) and by QMTMAMT (its
# segments' exponentials, `excitation`): speed against QMTMAMT's instant excitation and
# QMTYarnykh, where QMTODE's time goes, what the excitation changes, how fine its segments must be,
# the steady state, and every image in one ODE solve
#
#     julia -t 1 --project=bench bench/qmt/qmtode.jl          (about a minute)
#
#   1. speed: one signal and one fit's Jacobian (5 free parameters), 4 images (1, 2, 5 kHz at
#      6 µT and one without the MT pulse; a 12-ms MT pulse, a block and a 2400-sample Gaussian;
#      ts 2 ms, TR 30 ms, 10°; the default excitation, a 1-ms Hann sinc, tbw 4, 200 segments),
#      white matter, B1 0.95, B0 30 Hz
#   2. QMTODE's parts, and Graham's rate's grid
#   3. the excitation's effect: QMTODE against QMTMAMT on an 11-image protocol (1-20 kHz at 3 and
#      6 µT, and without the MT pulse; the default excitation at 10°), decomposed by switching off
#      the bound pool's saturation by the excitation (its spectrum set to zero); the MTRs;
#      QMTMAMT fitted to QMTODE's noise-free signals (R1f fixed at its value), instant and played
#   4. segments: the excitation sampled at 2.5-50 µs against 1 µs (Graham's rate and the free
#      pool's part apart); the MT pulse (a 12-ms Gaussian) at 5-50 µs (Portnoy & Stanisz's 50 µs)
#   5. the steady state: the TRs it takes played TR by TR (P's largest eigenvalue), against the
#      fixed point the models solve for
#   6. QMTODE's MT pulse for all images and starting states in one solve (48 states), against one
#      solve each (the owner: "for ODE I have found it better to do all offsets at once (at least
#      in MATLAB)")
#
# Measured 2026-11-29 (one thread; timings vary by about 30% between runs in the container), as
# built now: QMTMAMT plays the excitation by default, QMTODE at tolerance 1e-10 steps on the
# pulses' samples, Graham's rate with the singularity subtracted at 1/(16·T):
#   1. block MT pulse: QMTYarnykh 1 µs a signal, 28 µs a Jacobian; QMTMAMT, instant excitation,
#      4 µs and 50 µs; QMTMAMT, the excitation played, 0.20 ms and 1.1 ms; QMTODE 7.6 ms and 14 ms
#      (39× and 13× QMTMAMT's). The 2400-sample Gaussian: QMTMAMT 4.0 ms and 25 ms (2400
#      exponentials an image, the excitation's 200 besides); QMTODE 12.6 ms and 20 ms (stepping on
#      2400 samples; without the steps on the samples it was 2.4 ms, but stalled near 1e-10)
#   2. the spectrum 2.5 ms as the model is made (Horner's rule; 37 ms summed term by term), 1336
#      points; Graham's rate 0.10 ms a signal, half of QMTMAMT's played-excitation signal; the
#      solves: the excitation 0.08 ms, the block MT pulse at 5 kHz 0.52 ms (2021 steps: the free
#      pool's precession about the effective field), the Gaussian 0.73 ms (stepping on its 2400
#      samples), free recovery 0.02 ms; an image is three passes and an excitation, the MT pulse
#      three times, most of the time. The three passes as one solve of 12 states: 0.57 against
#      0.75 ms; tolerance 1e-6: 2.5× faster, 5e-5 off. Graham's rate against 1/(256·T): with the
#      singularity subtracted, 1/(8·T) 3e-6, 1/(16·T) 4e-7 to 7e-7, 1/(32·T) 5e-8 to 7e-8 (about h³);
#      the plain midpoint sum, as first built, −9e-3, −4e-3 (+1e-2 at B0 = 30 Hz, a grid point
#      1.25 Hz from the singularity), −2e-3: only first order, from the super-Lorentzian's log
#      singularity on resonance
#   3. QMTODE below QMTMAMT (instant) by 1.1% to 2.5%: (a) the free pool's relaxation during the
#      1-ms pulse, 1.2% in every image (1.03-1.21%), which M0f takes (fitted: M0f −1.2%, PSR +0.1%,
#      T2f +0.2%); (b) the excitation's saturation of the bound pool, at 5.16 /s over the 1 ms:
#      0.04% (1 kHz, 6 µT) to 1.3% (no MT pulse), largest where the MT pulse saturates the bound
#      pool least: MTR lower by up to 0.006 (1-3% of each); QMTMAMT, instant, fitted to QMTODE's
#      signals: PSR −2.5%, T2f +2.5%, M0f −2.4%, kmf −0.1%, T2m +0.1%; with the excitation played:
#      the truth (all within 0.05%). QMTMAMT played against QMTODE: 8.5e-8, held samples against
#      interpolated (QMTODE's own error at 1e-10 about 2e-9; at 1e-8, before it stepped on the
#      samples, 2.3e-5: the solver's error, amplified by the steady state, 1/(1 − λ) ≈ 20)
#   4. the excitation's segments against 1 µs: 2.5 µs 2.1e-7, 5 µs 9.7e-7, 10 µs 4.0e-6, 25 µs
#      2.5e-5, 50 µs 1.0e-4; nearly all Graham's rate (−6.8e-5 at 5 µs, −7.0e-3 at 50 µs: the
#      held segments' spectral copies at multiples of 1/τ, inside the super-Lorentzian's width
#      at 50 µs), the free pool's part 8.2e-8 at 5 µs and 8.5e-6 at 50 µs. The MT pulse's: 5 µs
#      3.0e-8, 10 µs 1.2e-7, 25 µs 7.7e-7 (at 1 kHz), 50 µs 1.6e-3 (at 20 kHz: its 1/τ, where the
#      spectral copy saturates the free pool); time ∝ segments (11.1, 5.6, 2.4, 1.3 ms, 11 images)
#   5. P's largest eigenvalue 0.80-0.95: played TR by TR from equilibrium, 31-143 TRs to 1e-3,
#      61-286 to 1e-6 (the slowest without the MT pulse and far off resonance); the fixed point:
#      QMTMAMT one 2×2 solve, QMTODE three passes
#   6. one solve each (12): 1.57 ms; all in one (48 states): 1.55 ms. No gain here: the solver's
#      steps are set by the fastest image for all of them, and a Julia solve's own overhead is small
#      (in MATLAB, ode45's overhead per call is what batching saves)
# =================================================================================================

using EQUIP, BenchmarkTools, Printf, StaticArrays
using OrdinaryDiffEqTsit5: Tsit5
using EQUIP: _odestep, _qmtode_rhs, _Waveform, _grahamrate, _PowerSpectrum
const SCIML = Base.get_extension(EQUIP, :EQUIPSciMLBaseExt)    # its ODEProblem and solve, for the step counts

ms(f) = (b = @benchmark $f() samples = 20 evals = 1 seconds = 10; minimum(b).time / 1e6)

# ---- 1. speed ---------------------------------------------------------------------------------
θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 0.95, B0 = 30.0)
gp = gaussianpulse(500, 12e-3)
acqb = (offset = [1e3, 2e3, 5e3, 0.0], B1e = [6.0, 6.0, 6.0, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
acqg = (offset = [1e3, 2e3, 5e3, 0.0], mtpulse = gp, mtflip = [500, 500, 500, 0], ts = 0.002, TR = 0.030, FA = 10)
for (name, acq) in (("a block MT pulse", acqb), ("a Gaussian MT pulse, 2400 samples", acqg))
    println("== 1. 4 images, ", name)
    for (lab, m) in (("QMTYarnykh", QMTYarnykh(; acq...)), ("QMTMAMT, instant excitation", QMTMAMT(; acq..., excitation = nothing)),
                     ("QMTMAMT, the excitation played", QMTMAMT(; acq...)),
                     ("QMTODE", QMTODE(; acq..., solver = Tsit5())))
        @printf("   %-31s signal %8.3f ms   jacobian %8.3f ms\n", lab, ms(() -> signal(m, θ)), ms(() -> jacobian(m, θ)))
    end
end

# ---- 2. QMTODE's parts (one image's pieces, Float64) ---------------------------------------------
m = QMTODE(; acqb..., solver = Tsit5())
sp = m.spectrum
println("== 2. QMTODE's parts")
@printf("   the excitation's power spectrum (once, as the model is made): %.1f ms, %d points\n", ms(() -> _PowerSpectrum(m.excitation)), length(sp.f))
@printf("   Graham's rate (each signal): %.3f ms\n", ms(() -> _grahamrate(sp, superlorentzian, 12e-6, -30.0)))
rates = (R2f = 25.0, R1f = 1.2, kfm = 3.0, kmf = 20.0, R1m = 1.0, PSR = 0.15)
e = m.excitation
ae = deg2rad.(e.flip) .* cosd.(e.phase) ./ e.duration[1]
exc = merge(rates, (Δω = 2π * -30.0, ω1 = _Waveform(ae, e.duration[1], 0.95 * 10 / sum(e.flip)), W0 = 4.6, πg = 0.0))
ω1e = 2π * 42.577478518 * 0.95 * 6.0
mt = merge(rates, (Δω = 2π * 4970.0, ω1 = _Waveform([1.0], 0.012, ω1e), W0 = 0.0, πg = π * superlorentzian(12e-6, 4970.0)))
ag = gp.flip ./ sqrt(sum(abs2, gp.flip) / length(gp.flip))
mtg = merge(mt, (ω1 = _Waveform(ag, 0.012 / 2400, ω1e),))
free = merge(rates, (Δω = 0.0, ω1 = 0.0, W0 = 0.0, πg = 0.0))
x0 = SVector(0.0, 0.0, 0.9, 0.12)
for (lab, q, T) in (("the excitation (1-ms sinc)", exc, 1e-3), ("the MT pulse, a block (5 kHz)", mt, 0.012),
                    ("the MT pulse, the Gaussian", mtg, 0.012), ("free recovery, 13 ms", free, 0.013))
    sol = SCIML.solve(SCIML.ODEProblem(_qmtode_rhs, x0, (0.0, T), q), Tsit5(); reltol = 1e-8, abstol = 1e-8,
                      save_everystep = false, save_start = false)
    @printf("   %-31s %7.3f ms  %5d steps\n", lab, ms(() -> _odestep(Tsit5(), _qmtode_rhs, x0, T, q, 1e-8)), sol.stats.naccept)
end
# the steady state's three passes as one solve: three states side by side (12)
f12(x, q, t) = vcat(_qmtode_rhs(x[SVector(1, 2, 3, 4)], q, t), _qmtode_rhs(x[SVector(5, 6, 7, 8)], q, t),
                    _qmtode_rhs(x[SVector(9, 10, 11, 12)], q, t))
x3 = SVector(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0)
three() = map(x -> _odestep(Tsit5(), _qmtode_rhs, x, 0.012, mt, 1e-8),
              (SVector(0.0, 0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0, 0.0), SVector(0.0, 0.0, 0.0, 1.0)))
b8 = _odestep(Tsit5(), f12, x3, 0.012, mt, 1e-8)
@printf("   the MT pulse's three passes: three solves %.3f ms, one of 12 states %.3f ms\n", ms(three), ms(() -> _odestep(Tsit5(), f12, x3, 0.012, mt, 1e-8)))
@printf("   ... at tolerance 1e-6: %.3f ms, %.1e from 1e-8's\n", ms(() -> _odestep(Tsit5(), f12, x3, 0.012, mt, 1e-6)),
        maximum(abs.(_odestep(Tsit5(), f12, x3, 0.012, mt, 1e-6) .- b8)))
# Graham's rate's grid: the plain midpoint sum (as first built) against the singularity subtracted
# (as built now, at 1/(16·T)), each against the subtracted sum at 1/(256·T)
function spectrumat(p, h)
    τ, K = p.duration[1], length(p.flip)
    a = deg2rad.(p.flip) .* cosd.(p.phase) ./ τ
    f = collect(range(-50e3 + h / 2, 50e3 - h / 2; step = h))
    S = [abs2(τ * sinc(fi * τ)) * abs2(sum(k -> a[k] * cis(-2π * fi * (k - 0.5) * τ), 1:K)) for fi in f]
    _PowerSpectrum(f, S, h, K * τ, a, τ)
end
plainrate(sp, Δ) = π / sp.T * sp.h * sum(i -> sp.S[i] * superlorentzian(12e-6, Δ + sp.f[i]), eachindex(sp.f))
for Δ in (0.0, -30.0)
    ref = _grahamrate(spectrumat(m.excitation, 1 / (256e-3)), superlorentzian, 12e-6, Δ)
    @printf("   Graham's rate at B0 = %2.0f Hz, against 1/(256·T):", -Δ)
    for n in (8, 16, 32, 64)
        spn = spectrumat(m.excitation, 1 / (n * 1e-3))
        @printf("  1/(%d·T) %+.0e (plain %+.0e)", n, _grahamrate(spn, superlorentzian, 12e-6, Δ) / ref - 1, plainrate(spn, Δ) / ref - 1)
    end
    println()
end

# ---- 3. the excitation's effect ------------------------------------------------------------------
θw = merge(θ, (B1 = 1.0, B0 = 0.0))
off = [1e3, 2e3, 5e3, 10e3, 20e3]
acq = (offset = [off; off; 0.0], B1e = [fill(3.0, 5); fill(6.0, 5); 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
mm = QMTMAMT(; acq..., excitation = nothing)                    # the instant excitation
mo = QMTODE(; acq..., solver = Tsit5())
mx = QMTMAMT(; acq..., excitation = mo.excitation)              # the excitation played, as its segments
nosat = _PowerSpectrum(mo.spectrum.f, zero(mo.spectrum.S), mo.spectrum.h, mo.spectrum.T, zero(mo.spectrum.a), mo.spectrum.τ)   # no saturation of the bound pool
m0 = QMTODE(mo.offset, mo.B1e, mo.tm, mo.ts, mo.TR, mo.FA, mo.mtpulse, mo.excitation, mo.lineshape, mo.solver, mo.tol, nosat)
ym, yo, y0, yx = signal(mm, θw), signal(mo, θw), signal(m0, θw), signal(mx, θw)
yo12 = signal(QMTODE(; acq..., solver = Tsit5(), tol = 1e-12), θw)
@printf("== 3. QMTODE/QMTMAMT − 1 (%%); Graham's rate at 10°: %.2f /s\n", 100 * _grahamrate(mo.spectrum, superlorentzian, 12e-6, 0.0))
@printf("   QMTMAMT with the excitation played, against QMTODE: %.1e (QMTODE at its tolerance, 1e-10), %.1e (at 1e-12): held segments against interpolated\n",
        maximum(abs, yx ./ yo .- 1), maximum(abs, yx ./ yo12 .- 1))
println("   image             all   (a) relaxation during the pulse   (b) the bound pool's saturation")
for j in eachindex(ym)
    @printf("   %5.0f Hz %3.0f µT  %6.2f   %6.2f   %6.2f\n", acq.offset[j], acq.B1e[j], 100(yo[j] / ym[j] - 1),
            100(y0[j] / ym[j] - 1), 100(yo[j] / y0[j] - 1))
end
mtrm, mtro = mtr(ym; reference = 11), mtr(yo; reference = 11)
println("   MTR: QMTMAMT's, QMTODE's, the difference")
for j in 1:10
    @printf("   %5.0f Hz %3.0f µT  %.4f  %.4f  %+.4f\n", acq.offset[j], acq.B1e[j], mtrm[j], mtro[j], mtro[j] - mtrm[j])
end
println("   QMTMAMT fitted to noise-free signals (truth: PSR 0.15, kmf 20, T2f 0.04, T2m 12 µs, M0f 1; R1f fixed)")
for (lab, y, mf) in (("QMTODE's", yo, mm), ("QMTODE's, (a) alone", y0, mm), ("QMTMAMT's own", ym, mm),
                     ("QMTODE's, by QMTMAMT with the excitation played", yo, mx))
    p = fit(mf, y; R1f = 1.2).params
    @printf("   %-48s PSR %+5.1f%%  kmf %+5.1f%%  T2f %+5.1f%%  T2m %+5.1f%%  M0f %+5.1f%%\n", lab, 100(p.PSR / 0.15 - 1),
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
Wref = EQUIP._grahamrate(mref.spectrum, superlorentzian, 12e-6, 0.0)
for τ in (2.5e-6, 5e-6, 10e-6, 25e-6, 50e-6)
    mτ = QMTMAMT(; acq..., excitation = sincat(τ))
    Wτ = EQUIP._grahamrate(mτ.spectrum, superlorentzian, 12e-6, 0.0)
    # the free pool's part: the τ segments with 1 µs's spectrum (both shapes' net flip 1°, so one scale)
    mfree = QMTMAMT(mτ.offset, mτ.B1e, mτ.tm, mτ.ts, mτ.TR, mτ.FA, mτ.mtpulse, mτ.lineshape, mτ.excitation, mref.spectrum)
    @printf("   τ = %4.1f µs (%4d segments): signal %.1e   Graham's rate %+.1e   the free pool's part %.1e   %.3f ms a signal\n",
            1e6τ, length(mτ.excitation.flip), maximum(abs, signal(mτ, θw) ./ yref .- 1), Wτ / Wref - 1,
            maximum(abs, signal(mfree, θw) ./ yref .- 1), ms(() -> signal(mτ, θw)))
end
# the MT pulse: a 12-ms Gaussian (500°) sampled at τ, against 1 µs (Portnoy & Stanisz's 50 µs: changes under 0.1% above 800 Hz)
println("   the MT pulse's segments (a 12-ms Gaussian, 500° and 1000°: B1e 3.9 and 7.9 µT), against 1 µs")
gacq(τ) = (offset = acq.offset, mtpulse = gaussianpulse(500, 12e-3; raster = τ), mtflip = [fill(500, 5); fill(1000, 5); 0], ts = 0.002, TR = 0.030, FA = 10,
           excitation = nothing)
ygref = signal(QMTMAMT(; gacq(1e-6)...), θw)
for τ in (5e-6, 10e-6, 25e-6, 50e-6)
    mg = QMTMAMT(; gacq(τ)...)
    local e = signal(mg, θw) ./ ygref .- 1
    k = argmax(abs.(e))
    @printf("   τ = %4.1f µs (%4d segments): max %.1e (at %5.0f Hz)   %.3f ms a signal\n", 1e6τ, length(mg.mtpulse.flip), abs(e[k]), acq.offset[k], ms(() -> signal(mg, θw)))
end

# ---- 5. the steady state: the TR's map's fixed point, or the TR played until it settles ---------
# The TR maps (Mzf, Mzm) before one excitation to the same point a TR later, affinely: z' = P·z + b.
# Its fixed point is the steady state, (I − P)⁻¹·b, exact (QMTMAMT: one 2×2 solve; QMTODE: P and b
# from three passes). Played TR by TR from equilibrium, the error shrinks by P's largest
# eigenvalue each TR: the TRs needed for an error of 1e-3 and 1e-6
println("== 5. the steady state played TR by TR: the TRs it needs (the 11 images of 3, instant excitation)")
using LinearAlgebra: eigvals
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

# ---- 6. QMTODE: every image's MT pulse in one solve (the owner's MATLAB experience) --------------
# The MT pulse's ODE for the 4 images of 1 (block, 1, 2, 5 kHz and none) and the three starting
# states each, 12 systems of 4: one solve each, against one solve of all 48 states side by side
println("== 6. QMTODE's MT pulse, 4 images × 3 starting states: one solve each, against one solve of all")
qs = [merge(rates, (Δω = 2π * (o - 30.0), ω1 = _Waveform([1.0], 0.012, 2π * 42.577478518 * 0.95 * b), W0 = 0.0,
                    πg = b == 0 ? 0.0 : π * superlorentzian(12e-6, o - 30.0))) for (o, b) in zip(acqb.offset, acqb.B1e)]
starts = (SVector(0.0, 0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0, 0.0), SVector(0.0, 0.0, 0.0, 1.0))
each() = [_odestep(Tsit5(), _qmtode_rhs, x, 0.012, q, 1e-8) for q in qs for x in starts]
qt = Tuple(qs)
fall(x, qt, t) = vcat(ntuple(i -> _qmtode_rhs(x[SVector{4}((4i - 3):(4i))], qt[(i - 1) ÷ 3 + 1], t), Val(12))...)
xall = vcat(ntuple(i -> starts[(i - 1) % 3 + 1], Val(12))...)
together() = _odestep(Tsit5(), fall, xall, 0.012, qt, 1e-8)
@printf("   one solve each (12): %.3f ms   all in one (48 states): %.3f ms   max difference %.1e\n", ms(each), ms(together),
        maximum(abs, reduce(vcat, each()) .- together()))
