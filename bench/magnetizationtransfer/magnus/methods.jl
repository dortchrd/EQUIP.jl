# =================================================================================================
# Magnus integrators against EQUIP's segments, for the two-pool Bloch–McConnell equations of
# QMTMAMT (EQUIP's generator `_blochmcconnell` and exponential `_expaffine`): the methods and the
# pulses, included by accuracy.jl, thresholds.jl and timing.jl in this folder. A measurement, not
# EQUIP code (docs/decisions.md, 2026-12-14: not adopted).
#
# The pulse is a smooth waveform: amplitude a(t), b(t) (rad/s at B1 = 1) and RF frequency offset
# f(t) (Hz). Each method takes N equal steps of h = T/N:
#   :mid   the generator at the step's midpoint, exponentiated: EQUIP's segments with the stock
#          pulses' midpoint samples; the exponential midpoint rule, 2nd-order Magnus
#   :avg   the amplitude averaged over the step (area kept), W from that average squared:
#          mamtsegments' merge (`_resegmented`)
#   :avgE  the same, W from the mean of the amplitude squared (energy kept too)
#   :rms   the amplitude's root mean square over the step, its sign the area's (energy kept)
#   :m4    4th-order Magnus: the generator at the two Gauss nodes, plus their commutator,
#          Ω = h/2·(A1 + A2) + √3/12·h²·[A2, A1]
# A symmetric pulse's mirror steps share their exponential (as `_playedpulse`) in the one-node
# methods; :m4's mirror steps differ (the commutator changes sign), so it cannot share.
# Parameters x = (B1, B0, kmf, PSR, T2m), the others fixed (T2f 60 ms, R1f = R1m = 1 /s).
# =================================================================================================

using EQUIP, StaticArrays, ForwardDiff, LinearAlgebra, Printf
const EQ = EQUIP

const T2F, R1F, R1M = 0.06, 1.0, 1.0       # fixed: T2f, R1f, R1m

# The pulse: its duration, waveform functions, carrier offset from water and lineshape
struct Pulse{A,B,F,L}
    T::Float64
    a::A
    b::B
    f::F
    offset::Float64
    lineshape::L
    fm::Bool            # frequency modulated: the lineshape changes along the pulse
    symmetric::Bool     # a(T − t) = a(t), b and f zero: mirror segments share an exponential
end

# Gauss–Legendre nodes and weights on [0, 1] (Golub–Welsch), for the step means
function gausslegendre01(n)
    β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    F = eigen(SymTridiagonal(zeros(n), β))
    return (F.values .+ 1) ./ 2, F.vectors[1, :] .^ 2
end
const GLX, GLW = gausslegendre01(8)
stepmean(g, t0, h) = sum(w * g(t0 + x * h) for (x, w) in zip(GLX, GLW))

# Each step's nodes, from the pulse alone (no parameter): (a, b, f, e) with e the amplitude²
# for W; precomputed, as EQUIP precomputes a pulse's samples
function nodes(method, p, N)
    h = p.T / N
    node(t) = (p.a(t), p.b(t), p.f(t), p.a(t)^2 + p.b(t)^2)
    out = NTuple{4,Float64}[]
    for k in 1:N
        t0 = (k - 1) * h
        if method === :mid
            push!(out, node(t0 + h / 2))
        elseif method === :avg || method === :avgE
            ā, b̄, f̄ = stepmean(p.a, t0, h), stepmean(p.b, t0, h), stepmean(p.f, t0, h)
            e = method === :avg ? ā^2 + b̄^2 : stepmean(t -> p.a(t)^2 + p.b(t)^2, t0, h)
            push!(out, (ā, b̄, f̄, e))
        elseif method === :rms
            # the amplitude's root mean square, its sign the area's: energy kept, area not
            e = stepmean(t -> p.a(t)^2, t0, h)
            push!(out, (sign(stepmean(p.a, t0, h)) * sqrt(e), 0.0, stepmean(p.f, t0, h), e))
        elseif method === :m4
            push!(out, node(t0 + (0.5 - sqrt(3) / 6) * h), node(t0 + (0.5 + sqrt(3) / 6) * h))
        end
    end
    return out
end

# The 5×5 generator for parameters x = (B1, B0, kmf, PSR, T2m) at one node; g the lineshape's
# value when it is the same for the whole pulse
@inline function generator(p, x, (a, b, f, e), g)
    B1, B0, kmf, PSR, T2m = x
    r = (R2f = 1 / T2F, R1f = R1F, kfm = kmf * PSR, kmf, R1m = R1M, PSR)
    Δ = p.offset - B0 + f                                  # the RF's offset from water (Hz)
    gΔ = p.fm ? p.lineshape(T2m, Δ) : g
    W = π * B1^2 * e * gΔ
    return EQ._blochmcconnell(B1 * a, B1 * b, -2π * Δ, W, r)
end

@inline expstep(Ω) = EQ._expaffine(Ω[SOneTo(4), SOneTo(4)], Ω[SOneTo(4), 5])

# One step's map
@inline function stepmap(::Val{:m4}, p, x, nd, k, h, g)
    A1 = generator(p, x, nd[2k-1], g)
    A2 = generator(p, x, nd[2k], g)
    Ω = (h / 2) * (A1 + A2) + (sqrt(3) / 12 * h^2) * (A2 * A1 - A1 * A2)
    return expstep(Ω)
end
@inline stepmap(::Val, p, x, nd, k, h, g) = expstep(h * generator(p, x, nd[k], g))

# The pulse's 4×3 map from a spoiled state (as `_playedpulse`); mirrored for a symmetric pulse
# with a one-node method (EQUIP's sharing), else in the order played
function pulsemap(method, p, x, nd, N)
    h = p.T / N
    g = p.lineshape(x[5], p.offset - x[2])
    M = Val(method)
    if p.symmetric && method !== :m4 && N > 1
        npairs = N ÷ 2
        S = stepmap(M, p, x, nd, npairs, h, g)
        G = isodd(N) ? S * stepmap(M, p, x, nd, npairs + 1, h, g) * S : S * S
        for k in npairs-1:-1:1
            S = stepmap(M, p, x, nd, k, h, g)
            G = S * G * S
        end
    else
        G = stepmap(M, p, x, nd, 1, h, g)
        for k in 2:N
            G = stepmap(M, p, x, nd, k, h, g) * G
        end
    end
    return hcat(G.E[SOneTo(4), 3], G.E[SOneTo(4), 4], G.c)
end

# exponentials a map takes
nexp(method, p, N) = method === :m4 || !p.symmetric ? N : cld(N, 2)

# the map and its Jacobian in x, each column times its parameter (B0: per 100 Hz), so the
# errors are in units of M0f per relative change
mapjac(method, p, x, nd, N) =
    (pulsemap(method, p, x, nd, N),
     ForwardDiff.jacobian(y -> vec(pulsemap(method, p, y, nd, N)), x) .*
     SVector(x[1], 100.0, x[3], x[4], x[5])')

# the fastest of a few runs (s)
function besttime(f; n = 5)
    f()
    return minimum(@elapsed(f()) for _ in 1:n)
end

using EQUIP: gaussian, superlorentzian

const X0 = SVector(1.0, 100.0, 10.0, 0.15, 12e-6)     # B1, B0 (Hz), kmf, PSR, T2m

# --- The pulses ----------------------------------------------------------------------------------
# block: 180°, 1 ms, on resonance (the bound pool by the Gaussian lineshape, finite there)
block = Pulse(1e-3, t -> π / 1e-3, t -> 0.0, t -> 0.0, 0.0, gaussian, false, true)

# Gaussian MT pulse as gaussianpulse(500, 25e-3): σ = T/7.434, net flip 500°, at an offset
function gaussmt(offset; T = 25e-3, flip = 500)
    σ = T / 7.434
    env(t) = exp(-(t - T / 2)^2 / (2σ^2))
    area = stepmean(env, 0.0, T) * T
    A = deg2rad(flip) / area
    return Pulse(T, t -> A * env(t), t -> 0.0, t -> 0.0, Float64(offset), superlorentzian,
                 false, true)
end

# Gaussian excitation: 90°, 2 ms, on resonance
function gaussexc(; T = 2e-3, flip = 90)
    σ = T / 7.434
    env(t) = exp(-(t - T / 2)^2 / (2σ^2))
    A = deg2rad(flip) / (stepmean(env, 0.0, T) * T)
    return Pulse(T, t -> A * env(t), t -> 0.0, t -> 0.0, 0.0, gaussian, false, true)
end

# hyperbolic secant adiabatic inversion: 10 ms, β̂ = 5, μ = 6, 15 µT peak
function hs(; T = 10e-3, βh = 5.0, μ = 6.0, B1max = 15.0)
    β = 2βh / T
    w = EQUIP.γH * B1max
    return Pulse(T, t -> w * sech(β * (t - T / 2)), t -> 0.0,
                 t -> -μ * β * tanh(β * (t - T / 2)) / (2π), 0.0, gaussian, true, false)
end
