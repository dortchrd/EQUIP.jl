# =================================================================================================
# bench/magnetizationtransfer/mamt_ode.jl: QMTMAMT (MAMT) against SciML's ODE solvers: accuracy, the segments a
# shaped pulse needs, and speed (validation stage 2, docs/validation.md)
#
#     julia -t 1 --project=bench bench/magnetizationtransfer/mamt_ode.jl          (a few minutes)
#
# The same physics, another numerical method: Portnoy & Stanisz's Eqs. 1a-1d (Magn Reson Med
# 2007) as an ODE in (Mx, My, Mzf, Mzm) with the MT pulse's ω1(t), solved by OrdinaryDiffEq's
# Vern9 (an adaptive ninth-order Runge-Kutta) at tolerance 1e-13, through one TR as MAMT plays it
# (the excitation, free recovery, the MT pulse, spoiling, free recovery for ts); the steady state
# the fixed point of the TR's affine map on (Mzf, Mzm), found from three runs. Where MAMT takes a
# segment as one exact 5×5 matrix exponential, the solver steps through it.
#
#   1. accuracy: the pulse as MAMT's own segments (a block; a 64-segment Gaussian), solved
#      segment by segment, so a difference is MAMT's numerics
#   2. segments: a continuous Gaussian (truncated at 60 dB, σ = T/7.434: Bernstein et al.,
#      Handbook of MRI Pulse Sequences 2004, Eq. 4.10, as qMRLab's gaussian_pulse) against MAMT
#      with K segments sampled at their midpoints and scaled to the same flip angle: how many a
#      shaped pulse needs
#   3. speed: one signal (7 images) and one fit's Jacobian (5 free parameters, dual numbers
#      through both), MAMT against Tsit5 at a tolerance that gives about MAMT's accuracy
#
# The bench environment holds the solvers (OrdinaryDiffEqVerner 2.4, OrdinaryDiffEqTsit5 2.1), so
# they are not EQUIP's dependencies.
#
# Measured 2026-11-28 (white matter, B1 0.95, B0 30 Hz; 12-ms pulses, TR 30 ms, 10°; one thread):
#   1. MAMT within 3.8e-13 (a block) and 7.3e-14 (a 64-segment Gaussian) of Vern9 at 1e-13: its
#      numerics exact to rounding (the RK4 test's 3.6e-10 was RK4's own error)
#   2. a continuous Gaussian against K segments: O(τ²) away from trouble (1 kHz: 4.1e-5, 1.1e-5,
#      2.8e-6, 7.0e-7, 1.7e-7 at K = 64 to 1024), but a spike where an offset is near a multiple
#      of the segments' rate 1/τ (18% at 1 kHz with K = 16, 1/τ 1.3 kHz; 1.2e-3 at 5 kHz with
#      K = 32 and 64; 3.8e-5 at 10 kHz with 128): holding each segment's amplitude puts copies of
#      the pulse's spectrum at multiples of 1/τ, which saturate the free pool directly where they
#      land. With 1/τ about twice the largest offset (K = 512 for 12 ms, 43 kHz) every offset to
#      50 kHz is within 7e-7. A scanner's pulse is itself held at its raster (µs), so given as its
#      samples MAMT is exact for it; a smooth shape needs K by this rule
#   3. one signal, 7 images: MAMT 6.2 µs (a block), 231 µs (64 segments); Tsit5 at 1e-8 (3e-7 of
#      the reference) 5.4 and 35 ms (870× and 150×). A fit's Jacobian: MAMT 121 µs and 1.8 ms,
#      Tsit5 8.2 and 67 ms (68× and 37×). The continuous pulse by Tsit5: 127 ms. MAMT is the engine;
#      an ODE solver is the reference. A shaped pulse costs MAMT about K exponentials an image
#      (0.5 µs each plain, about 4 µs in a fit's dual numbers)
# =================================================================================================

using EQUIP, OrdinaryDiffEqVerner, OrdinaryDiffEqTsit5, StaticArrays, LinearAlgebra, ForwardDiff, Printf
using EQUIP: jacobian, RFPulse

const GAMMA = 2π * 42.577478518            # rad/s/µT, as EQUIP's

# Eqs. 1a-1d, the pulse's ω1 a number (a segment, or 0 for free recovery) or a function of time
function bloch(x, p, t)
    (; R2f, Δω, R1f, kfm, kmf, R1m, PSR, πgm, ω1) = p
    w = ω1 isa Function ? ω1(t) : ω1
    Wm = πgm * w^2                                             # Eq. 2: the bound pool's saturation
    return SVector(-Δω * x[2] - R2f * x[1],
                   Δω * x[1] - w * x[3] - R2f * x[2],
                   w * x[2] + R1f * (1 - x[3]) - kfm * x[3] + kmf * x[4],
                   R1m * (PSR - x[4]) - (Wm + kmf) * x[4] + kfm * x[3])
end
evolve(x, p, T, alg, tol) = T <= 0 ? x :
    solve(ODEProblem(bloch, x, (zero(T), T), p), alg; reltol = tol, abstol = tol, save_everystep = false).u[end]

# The signal of every image, by the solver; `pulse(j)` gives image j's ω1: a vector of segment
# amplitudes (rad/s, equal durations) or a function of time over [0, tm]
function ode_signal(m, θ, pulse; alg = Vern9(), tol = 1e-13)
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = θ
    kfm = kmf * PSR
    T = typeof(PSR * T2f * kmf * M0f * B1)
    out = Vector{T}(undef, length(m.offset))
    for j in eachindex(out)
        α, Δ = B1 * deg2rad(m.FA[j]), m.offset[j] - B0
        base = (R2f = 1 / T2f, Δω = 2π * Δ, R1f, kfm, kmf, R1m, PSR, πgm = π * m.lineshape(T2m, Δ))
        free = merge(base, (ω1 = zero(T),))
        w = pulse(j)
        tr, ts = m.TR[j] - m.tm[j] - m.ts[j], m.ts[j]
        function trmap(z)
            x = SVector(zero(T), zero(T), cos(α) * z[1], z[2])            # the excitation, spoiled
            x = evolve(x, free, tr, alg, tol)
            if w isa Function
                x = evolve(x, merge(base, (ω1 = t -> B1 * w(t),)), m.tm[j], alg, tol)
            else
                τ = m.tm[j] / length(w)
                for k in eachindex(w)
                    x = evolve(x, merge(base, (ω1 = B1 * w[k],)), τ, alg, tol)
                end
            end
            x = SVector(zero(T), zero(T), x[3], x[4])                    # spoiled
            x = evolve(x, free, ts, alg, tol)
            return SVector(x[3], x[4])
        end
        z0 = trmap(SVector(zero(T), zero(T)))
        P = hcat(trmap(SVector(one(T), zero(T))) - z0, trmap(SVector(zero(T), one(T))) - z0)
        z = (I - P) \ z0
        out[j] = M0f * sin(α) * z[1]
    end
    return out
end

# The segments' amplitudes MAMT plays (rad/s): B1e, the power equivalent, times each segment's
# amplitude over the shape's root mean square (as its signal! does)
segments(m, j) = (p = m.mtpulse; rms = sqrt(sum(abs2, p.flip) / length(p.flip));
                  [GAMMA * m.B1e[j] * p.flip[k] * cosd(p.phase[k]) / rms for k in eachindex(p.flip)])

θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 0.95, B0 = 30.0)
offs = [1e3, 2e3, 5e3, 1e3, 2e3, 5e3, 0.0]
b1e = [fill(4.0, 3); fill(8.0, 3); 0.0]
rel(a, b) = maximum(abs.(a ./ b .- 1))

# --- 1. accuracy: MAMT's own segments ------------------------------------------------------------
println("1. MAMT against Vern9 (tolerance 1e-13), the pulse as MAMT's own segments")
mb = QMTMAMT(offset = offs, B1e = b1e, tm = 0.012, ts = 0.002, TR = 0.030, FA = 10, excitation = nothing)
@printf("   block, 12 ms:          largest relative difference %.1e\n", rel(signal(mb, θ), ode_signal(mb, θ, j -> segments(mb, j))))
T = 0.012; σ = T / 7.434
g(t) = exp(-(t - T / 2)^2 / (2σ^2))                          # the Gaussian envelope, peak 1
gs = RFPulse([g((k - 0.5) * T / 64) for k in 1:64], zeros(64), T)
mg = QMTMAMT(offset = offs, mtpulse = gs, mtflip = b1e ./ EQUIP._b1eperdegree(gs, :QMTMAMT), ts = 0.002, TR = 0.030, FA = 10, excitation = nothing)
@printf("   Gaussian, 64 segments: largest relative difference %.1e\n", rel(signal(mg, θ), ode_signal(mg, θ, j -> segments(mg, j))))

# --- 2. segments: a continuous Gaussian ----------------------------------------------------------
# the continuous pulse at a flip angle (its ∫ω1 dt), and MAMT with K segments of it, sampled at
# their midpoints, at the same flip angle; offsets from 1 to 50 kHz at one power (B1e 8 µT for
# the 64-segment shape), so the error can be read against the segments' rate 1/τ
area = σ * sqrt(2π) * EQUIP.erf(T / (2 * sqrt(2) * σ))   # ∫ g dt over [0, T]
offs2 = [1e3, 2e3, 5e3, 10e3, 20e3, 50e3, 0.0]
flip2 = [fill(8.0 / EQUIP._b1eperdegree(gs, :QMTMAMT), 6); 0.0]           # degrees, per image
m2 = QMTMAMT(offset = offs2, mtpulse = gs, mtflip = flip2, ts = 0.002, TR = 0.030, FA = 10, excitation = nothing)
cont2(j) = t -> deg2rad(flip2[j]) / area * g(t)
ref2 = ode_signal(m2, θ, cont2)
println("\n2. a continuous Gaussian (12 ms, 60 dB, B1e 8 µT) against MAMT with K segments: relative difference by offset")
println("   K     1/τ (kHz) " * join((lpad("$(Int(o / 1e3)) kHz", 9) for o in offs2[1:6]), ""))
for K in (16, 32, 64, 128, 256, 512, 1024)
    pk = RFPulse([g((k - 0.5) * T / K) for k in 1:K], zeros(K), T)
    mk = QMTMAMT(offset = offs2, mtpulse = pk, mtflip = flip2, ts = 0.002, TR = 0.030, FA = 10, excitation = nothing)
    d = abs.(signal(mk, θ) ./ ref2 .- 1)
    @printf("   %4d %9.1f  %s\n", K, K / T / 1e3, join((@sprintf("%9.1e", x) for x in d[1:6]), ""))
end
cont(j) = t -> deg2rad(b1e[j] / EQUIP._b1eperdegree(gs, :QMTMAMT)) / area * g(t)   # for 3, mg's images
ref = ode_signal(mg, θ, cont)

# --- 3. speed --------------------------------------------------------------------------------------
best(f, n = 3) = (f(); minimum(@elapsed(f()) for _ in 1:n))
println("\n3. speed: one signal (7 images) and one fit's Jacobian (5 free parameters), one thread")
for tol in (1e-6, 1e-8, 1e-10)
    @printf("   Tsit5 at %.0e: block %.1e, Gaussian (continuous) %.1e from the reference\n", tol,
            rel(ode_signal(mb, θ, j -> segments(mb, j); alg = Tsit5(), tol), ode_signal(mb, θ, j -> segments(mb, j))),
            rel(ode_signal(mg, θ, cont; alg = Tsit5(), tol), ref))
end
free = (:PSR, :kmf, :T2f, :T2m, :M0f)
θv(v) = merge(θ, NamedTuple{free}(Tuple(v)))
v0 = [θ[k] for k in free]
for (name, m, w) in (("block", mb, j -> segments(mb, j)), ("Gaussian, 64 segments", mg, j -> segments(mg, j)))
    tm_sig = best(() -> signal(m, θ))
    tm_jac = best(() -> jacobian(m, θ))
    to_sig = best(() -> ode_signal(m, θ, w; alg = Tsit5(), tol = 1e-8))
    to_jac = best(() -> ForwardDiff.jacobian(v -> ode_signal(m, θv(v), w; alg = Tsit5(), tol = 1e-8), v0))
    @printf("   %-22s signal: MAMT %8.1f µs, Tsit5 (1e-8) %9.1f µs (%5.0f×);  Jacobian: MAMT %8.1f µs, Tsit5 %9.1f µs (%5.0f×)\n",
            name, 1e6 * tm_sig, 1e6 * to_sig, to_sig / tm_sig, 1e6 * tm_jac, 1e6 * to_jac, to_jac / tm_jac)
end
tc = best(() -> ode_signal(mg, θ, cont; alg = Tsit5(), tol = 1e-8))
@printf("   %-22s signal: Tsit5 (1e-8) %9.1f µs\n", "Gaussian, continuous", 1e6 * tc)
