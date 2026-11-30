# =================================================================================================
# The two pools through RF pulses: the Bloch–McConnell equations with the free pool's transverse
# magnetization, how a pulse is played (by either of two numerical methods), and QMTMAMT, the
# exact model built on them
#
#   _twopoolgenerator    the equations as a 5×5 generator (Portnoy & Stanisz 2007, Eqs. 1a-1d)
#   _pulsemap            a pulse's map from a spoiled state: MatrixExponential(), its segments'
#                        exact exponentials, or an ODE solver (SciML's, the extension)
#   QMTMAMT              pulsed MT with SPGR by these equations: the reference for spgr.jl's
#                        approximations (QMTYarnykh, QMTRamani, QMTSledPike)
#
# Shared: QMTSledPike plays its MT pulse through `_pulsemap` for its Sf; the free recoveries
# between pulses are longitudinal.jl's.
# =================================================================================================

# --- An RF pulse on the two pools: the Bloch–McConnell generator ---------------------------------
# Portnoy & Stanisz, Magn Reson Med 2007;58:144, Eqs. 1a-1d, with the RF's phase: the free pool's
# (Mx, My, Mzf) and the macromolecular pool's Mzm, in units of M0f, with 1 as a fifth coordinate
# carrying the recovery terms, so that d/dt [M; 1] = H·[M; 1] is homogeneous and every operation on
# the state is a 5×5 matrix (an affine map of M):
#
#   dMx/dt  = −Δω·My + ω1y·Mzf − R2f·Mx
#   dMy/dt  =  Δω·Mx − ω1x·Mzf − R2f·My
#   dMzf/dt =  ω1x·My − ω1y·Mx + R1f·(1 − Mzf) − kfm·Mzf + kmf·Mzm
#   dMzm/dt =  R1m·(PSR − Mzm) − (W + kmf)·Mzm + kfm·Mzf
#
# the free pool's precession dM/dt = Ω × M about Ω = (ω1x, ω1y, Δω) (ω1x = ω1·cos φ, ω1y = ω1·sin φ
# for the RF's phase φ, 0 along x, as `inversionefficiency`'s rotation), Δω = 2π·Δ the RF's offset
# from the free pool's resonance, W the macromolecular pool's saturation rate (π·ω1²·g(Δ) off
# resonance, Eq. 2; Graham's spectral rate on resonance, pulses.jl). `r` the rates: R2f, R1f,
# kfm, kmf, R1m, PSR.
@inline function _twopoolgenerator(ω1x, ω1y, Δω, W, r)
    (; R2f, R1f, kfm, kmf, R1m, PSR) = r
    return @SMatrix [-R2f -Δω    ω1y           0                 0
                      Δω  -R2f  -ω1x           0                 0
                     -ω1y  ω1x  -(R1f + kfm)   kmf               R1f
                      0    0     kfm          -(R1m + kmf + W)   R1m * PSR
                      0    0     0             0                 0]
end

# --- A segment's exponential, written for the generator -------------------------------------------
# H·τ = [A b; 0 0], its last row zero (the constant coordinate), so every power of it is
# Xʲ = [Aʲ Aʲ⁻¹·b; 0 0] and exp(H·τ) = [exp(A) φ₁(A)·b; 0 1] (φ₁(A) = Σ Aʲ/(j + 1)!): Padé's
# approximant of exp computed on the pairs (4×4, 4-vector), `_Affine` (longitudinal.jl), what
# StaticArrays' `exp` computes on the 5×5 matrix, with the same degrees (3 to 13), thresholds and
# scaling by the 1-norm of H·τ (Higham, SIAM J Matrix Anal Appl 2005; his Table 2.3's θₘ), so the
# two differ by rounding. Two savings: Higham's shared powers, X², X⁴, X⁶, X⁸ used by both U and
# V, where StaticArrays evaluates degrees 3-9 by Horner's rule in X², about twice the products;
# and every product a 4×4 one with a vector, the zero row never multiplied. Then
# exp ≈ (V − U)⁻¹(V + U), whose block form needs one 4×4 solve:
#   V ± U = [Va ± Ua  vb ± ub; 0 v₀] (U has no constant term), so (V − U)·[E c; 0 1] = V + U gives
#   E = (Va − Ua) \ (Va + Ua), c = (Va − Ua) \ (2·ub)
# and the squarings [E c; 0 1]² = [E² E·c + c; 0 1]. The exponentials were 88% of QMTMAMT's time
# (bench/magnetizationtransfer/mamt_profile.jl).
@inline function _expaffine(A::SMatrix{4,4}, b::SVector{4})
    n = _plain(max(maximum(sum(abs.(A); dims = Val(1))), sum(abs, b)))   # ‖H·τ‖₁
    s = n > 2.1 ? max(0, ceil(Int, log2(n / 5.4))) : 0                    # halvings, reversed by squaring
    if s > 0
        A, b = A / 2^s, b / 2^s
    end
    Id = one(A)
    A2, c2 = A * A, A * b                                   # X² = [A² A·b; 0 0]
    if n <= 0.015                                           # degree 3
        Wa, wb, w0 = 60 * Id + A2, c2, 60                   # W = 60 I + X², U = X·W
        Va, vb = 120 * Id + 12 * A2, 12 * c2                # V = 120 I + 12 X²
    elseif n <= 0.25                                        # degree 5
        A4, c4 = A2 * A2, A2 * c2
        Wa, wb, w0 = 15120 * Id + 420 * A2 + A4, 420 * c2 + c4, 15120
        Va, vb = 30240 * Id + 3360 * A2 + 30 * A4, 3360 * c2 + 30 * c4
    elseif n <= 0.95                                        # degree 7
        A4, c4 = A2 * A2, A2 * c2
        A6, c6 = A2 * A4, A2 * c4
        Wa, wb, w0 = 8648640 * Id + 277200 * A2 + 1512 * A4 + A6, 277200 * c2 + 1512 * c4 + c6, 8648640
        Va, vb = 17297280 * Id + 1995840 * A2 + 25200 * A4 + 56 * A6, 1995840 * c2 + 25200 * c4 + 56 * c6
    elseif n <= 2.1                                         # degree 9
        A4, c4 = A2 * A2, A2 * c2
        A6, c6 = A2 * A4, A2 * c4
        A8, c8 = A4 * A4, A4 * c4
        Wa = 8821612800 * Id + 302702400 * A2 + 2162160 * A4 + 3960 * A6 + A8
        wb, w0 = 302702400 * c2 + 2162160 * c4 + 3960 * c6 + c8, 8821612800
        Va = 17643225600 * Id + 2075673600 * A2 + 30270240 * A4 + 110880 * A6 + 90 * A8
        vb = 2075673600 * c2 + 30270240 * c4 + 110880 * c6 + 90 * c8
    else                                                    # degree 13: X⁶·(…) + …, as Higham
        A4, c4 = A2 * A2, A2 * c2
        A6, c6 = A2 * A4, A2 * c4
        Ya, yb = A6 + 16380 * A4 + 40840800 * A2, c6 + 16380 * c4 + 40840800 * c2
        Wa = A6 * Ya + 33522128640 * A6 + 10559470521600 * A4 + 1187353796428800 * A2 + 32382376266240000 * Id
        wb = A6 * yb + 33522128640 * c6 + 10559470521600 * c4 + 1187353796428800 * c2
        w0 = 32382376266240000
        Za, zb = 182 * A6 + 960960 * A4 + 1323241920 * A2, 182 * c6 + 960960 * c4 + 1323241920 * c2
        Va = A6 * Za + 670442572800 * A6 + 129060195264000 * A4 + 7771770303897600 * A2 + 64764752532480000 * Id
        vb = A6 * zb + 670442572800 * c6 + 129060195264000 * c4 + 7771770303897600 * c2
    end
    Ua, ub = A * Wa, A * wb + w0 * b                        # U = X·W: [A·Wa A·wb + w₀·b; 0 0]
    R = (Va - Ua) \ hcat(Va + Ua, 2 * ub)                   # one 4×4 solve, five right-hand sides
    G = _affine(R[SOneTo(4), SOneTo(4)], R[SOneTo(4), 5])
    for _ in 1:s
        G = G * G
    end
    return G
end

# --- A pulse's map from a spoiled state, by either numerical method -------------------------------
# Every pulse in a spoiled sequence starts with no transverse magnetization, so its effect is the
# affine map from (Mzf, Mzm) to (Mx, My, Mzf, Mzm): three columns of its propagator, from Mzf = 1,
# from Mzm = 1 (the linear part) and from zero (the offset: recovery and exchange during it), a
# static 4×3 matrix. The pulse as K samples of its amplitude, `ω1(k)` (rad/s, signed: a real
# amplitude, phase 0 or 180°), each held for τ, at the offset Δω from the free pool, the
# macromolecular pool saturated at `W(ω1)`; `r` the rates.
#
#   solver = MatrixExponential(): each segment exactly, exp(H·τ) (StaticArrays' 5×5 exponential), their product
#     in the order played: exact for the pulse as its samples (Portnoy & Stanisz's method; 3.8e-13
#     against Vern9, bench/magnetizationtransfer/mamt_ode.jl). A symmetric pulse (`mirrored`, its
#     samples a palindrome: `_palindromic`) has segment K + 1 − k equal to segment k, so its map
#     G = E_K ⋯ E₂·E₁ = E₁·E₂ ⋯ E_h·E_h ⋯ E₂·E₁ is built from the middle out, G ← E_k·G·E_k, one
#     exponential for each pair: the exponentials are 88% of QMTMAMT's time
#     (bench/magnetizationtransfer/mamt_profile.jl)
#   solver = an ODE solver (SciML's, the extension): the pulse as a continuous function, its samples
#     interpolated linearly (held at the ends), d/dt V = H(t)·V for the three columns at once (12
#     states), relative and absolute tolerance `tol`, the solver told to step on the samples, where
#     the interpolation has kinks (without, it stalls near 1e-10)
"""
    MatrixExponential()

QMTMAMT's RF solver by default (`solver = MatrixExponential()`): each pulse as its segments of
constant amplitude, each one exact 5×5 matrix exponential of the two-pool Bloch–McConnell
equations, their product in the order played: exact for the pulse as its samples (Portnoy &
Stanisz's method). The other is any ODE solver of SciML's (`using OrdinaryDiffEqTsit5`, then
`solver = Tsit5()`), which plays the pulse as a continuous function.
"""
struct MatrixExponential end

@inline function _pulsemap(::MatrixExponential, tol, ω1, W, K, τ, Δω, r, mirrored::Bool = false)
    function segment(k)                                     # exp(H·τ) as its pair (above)
        w = ω1(k)
        H = _twopoolgenerator(w, zero(w), Δω, W(w), r)
        return _expaffine(H[SOneTo(4), SOneTo(4)] * τ, H[SOneTo(4), 5] * τ)
    end
    if mirrored && K > 1
        h = K ÷ 2                                           # the pairs (k, K + 1 − k), k ≤ h
        E = segment(h)
        G = isodd(K) ? E * segment(h + 1) * E : E * E       # the middle: one segment between, or none
        for k in h-1:-1:1
            E = segment(k)
            G = E * G * E
        end
    else
        G = segment(1)
        for k in 2:K
            G = segment(k) * G
        end
    end
    return hcat(G.E[SOneTo(4), SVector(3, 4)], G.c)          # from Mzf = 1, from Mzm = 1, from zero
end
# whether a pulse's samples read the same backwards (its segments' durations are equal: _checkpulse)
_palindromic(p::RFPulse) = all(k -> p.flip[k] == p.flip[end+1-k] && p.phase[k] == p.phase[end+1-k], 1:length(p.flip)÷2)
function _pulsemap(solver, tol, ω1, W, K, τ, Δω, r, _mirrored::Bool = false)
    function ω1at(t)                                        # the samples (segment midpoints) interpolated
        u = t / τ + 0.5                                     # sample k at u = k
        u <= 1 && return ω1(1)
        u >= K && return ω1(K)
        k = floor(Int, u)
        return (1 - (u - k)) * ω1(k) + (u - k) * ω1(k + 1)
    end
    # the three columns side by side; the third from zero, so the generator's recovery column
    # (its fifth) drives it alone
    function rhs(V, _, t)
        w = ω1at(t)
        H = _twopoolgenerator(w, zero(w), Δω, W(w), r)
        X = SMatrix{4,3}(Tuple(V))
        dX = H[SOneTo(4), SOneTo(4)] * X + hcat(zero(H[SOneTo(4), 5]), zero(H[SOneTo(4), 5]), H[SOneTo(4), 5])
        return SVector{12}(Tuple(dX))
    end
    T = eltype(_twopoolgenerator(ω1(1), zero(ω1(1)), Δω, W(ω1(1)), r))
    o, z = one(T), zero(T)
    V0 = SVector(z, z, o, z, z, z, z, o, z, z, z, z)
    kinks = K > 1 ? ((1:K) .- 0.5) .* τ : Float64[]
    return SMatrix{4,3}(Tuple(_odesolve(solver, rhs, V0, K * τ, kinks, tol)))
end

# The state after T seconds of dV/dt = f(V, nothing, t) from V0, stepping on `tstops`: the
# extension's method, for SciML's ODE algorithms (ext/EQUIPSciMLBaseExt.jl)
_odesolve(solver, f, V0, T, tstops, tol) =
    throw(ArgumentError("QMTMAMT's `solver`: MatrixExponential() (the pulses as their segments' exponentials), or an ODE " *
                        "solver of SciML's (`using OrdinaryDiffEqTsit5`, then `solver = Tsit5()`); got $(repr(solver))"))

# --- Portnoy & Stanisz's minimal approximation (MAMT) ----------------------------------------------
# The two-pool Bloch equations with no approximation but the two pools (Portnoy & Stanisz, Magn
# Reson Med 2007;58:144-155, Eqs. 1a-1d, in EQUIP's notation: A the free pool, B the
# macromolecular; their R = kmf with M0A = 1, M0B = PSR, so R·M0B = kfm), written once, as the
# generator `_twopoolgenerator` (above):
#
#   dMx/dt  = −Δω·My − R2f·Mx                                   (1a)
#   dMy/dt  =  Δω·Mx − ω1·Mzf − R2f·My                           (1b)
#   dMzf/dt =  ω1·My + R1f·(1 − Mzf) − kfm·Mzf + kmf·Mzm         (1c)
#   dMzm/dt =  R1m·(PSR − Mzm) − (Wm + kmf)·Mzm + kfm·Mzf        (1d)
#
# Wm = π·ω1²·gm(Δ) (Eq. 2), Δω = 2π·Δ. The free pool's direct saturation is its own rotation and
# relaxation (Yarnykh's model has it as a rate, π·ω1²·gf: right only far from resonance; the
# paper: Yarnykh's overestimates MAMT below about 2 kHz).
#
# One TR, ideal spoiling (the transverse magnetization gone before each excitation and after the
# MT pulse), in Yarnykh's order: the excitation, free recovery tr, the MT pulse, free recovery ts.
# Each pulse is an affine map from a spoiled state (`_pulsemap`, above): the MT pulse's on
# (Mzf, Mzm), G; the excitation's, C, with the transverse magnetization at its end, the signal.
# The free recoveries in closed form, Er and Es. Each a 3×3 operator on (Mzf, Mzm, 1)
# (longitudinal.jl), the TR is their product and the steady state its fixed point, one 2×2 solve:
#
#   L = Es·G·Er·C,   Mz = (I − P)⁻¹·b   (L = [P b; 0 1])
#
# just before the excitation (instant, the free pool alone: C = diag(cos α, 1), Yarnykh's formula
# with G his Em); played TR by TR it would take 30-300 TRs (bench/magnetizationtransfer/mamt_excitation.jl).
#
# The pulses, played by either of two numerical methods for the one physical model (design.md
# item 6), `solver`:
#   - MatrixExponential() (the default): each pulse as its constant-amplitude segments, each an exact 5×5
#     exponential (the paper's method, its 50-µs segments; the stock pulses' 5 µs), exact for the
#     pulse as its samples; allocation-free, either precision
#   - an ODE solver (SciML's, the extension: `using OrdinaryDiffEqTsit5`, `solver = Tsit5()`): the
#     pulse as a continuous function, its samples interpolated linearly, at tolerance `tol` (1e-10:
#     the signals within about 2e-9; the steady state amplifies a pulse's error by 1/(1 − λ), about
#     20). The independent check of the segments, by another numerical method; Float64
# The excitation played by default (`excitation`, an RFPulse; a 1-ms Hann sinc unless given),
# scaled to each image's flip angle, on resonance (Δω = −2π·B0), the macromolecular pool
# saturated meanwhile at Graham's spectral rate (pulses.jl; the super-Lorentzian is infinite on
# resonance); the signal M0f·|Mxy| at its end. `instant = true`: the same excitation taken as
# instantaneous, the free pool rotated by α and the macromolecular pool
# saturated by its integrated rate, Sm = exp(−s²·W̄·Te), relaxation and exchange during it
# neglected (SIR's Sf, Sm approximation): C = diag(cos α, Sm), c = 0, S = M0f·sin α·Mzf.
# `excitation = nothing`: an instant hard pulse on the free pool alone, Sm = 1 (Yarnykh's SPGR). Either way, the excitation every TR is
# Yarnykh's SPGR, not the paper's: its sequence had none inside the TR, a 7.5-s train of 150
# Gaussian MT pulses (15 ms, TR 50 ms) and then one 90° readout of Mzf (Materials and Methods;
# its simulations the same, Figs. 3-5).

# The excitation taken as instantaneous (`instant = true`): its shape, for its saturation of the
# macromolecular pool; a type of its own, so the branch is known when compiling
struct _InstantPulse
    pulse::RFPulse
end

"""
    QMTMAMT(; offset, B1e, tm, ts, TR, FA, excitation, instant = false, solver = MatrixExponential(), lineshape = superlorentzian)
    QMTMAMT(; offset, mtpulse, mtflip, ts, TR, FA, excitation, instant = false, solver = MatrixExponential(), lineshape = superlorentzian)

Pulsed MT with a spoiled gradient echo, by the two-pool Bloch equations with no further
approximation: Portnoy & Stanisz's minimal approximation (MAMT; Magn Reson Med 2007). The free
pool's magnetization (Mx, My, Mz) follows each pulse exactly, its direct saturation included; the
macromolecular pool's Mz is saturated at π·ω1²·g(Δ). Ideal spoiling. The reference for
[`QMTYarnykh`](@ref) and [`QMTRamani`](@ref), whose acquisition it takes, the MT pulse given
either way: a block, by its power-equivalent amplitude `B1e` and duration `tm`; or its shape,
`mtpulse`, an [`RFPulse`](@ref) of equal segments with real amplitudes (phases 0 or 180°), and its
nominal flip angle per image, `mtflip`, as the scanner gives them. The parameters: `QMTCW`'s.

The excitation is played too: `excitation`, an [`RFPulse`](@ref) scaled to each image's `FA`, by
default a 1-ms Hann-windowed sinc, time-bandwidth 4 (`sincpulse(1, 1e-3; tbw = 4, hann = true)`);
the free pool follows it, the macromolecular pool is saturated by it at Graham's spectral rate,
and the signal is the transverse magnetization at its end. TR must hold it, the MT pulse and ts.
`instant = true`: the excitation taken as instantaneous, the free pool rotated by the flip angle
and the macromolecular pool saturated by the excitation's integrated rate (relaxation and
exchange during it neglected), S = M0f·sin α·Mzf: most of what playing it changes, at about the
instant one's cost. `excitation = nothing`: an instant hard pulse on the free pool alone
(Yarnykh's SPGR).

How the pulses are played, `solver`:
- `MatrixExponential()` (the default): as their segments, each an exact 5×5 matrix exponential: one an image
  for a block MT pulse, one a segment for a shape, the excitation's once for images at one flip
  angle (about 0.05 ms an image with the default excitation; a microsecond with it instant)
- an ODE solver of SciML's (`using OrdinaryDiffEqTsit5`, then `solver = Tsit5()`), at tolerance
  `tol` (1e-10): each pulse as a continuous function, its samples interpolated linearly. The same
  model by another numerical method, the check of the segments; milliseconds an image, Float64

```julia
m = QMTMAMT(offset = [1e3, 2e3, 0.0], mtpulse = gaussianpulse(500, 12e-3), mtflip = [500, 500, 0],
            ts = 0.002, TR = 0.030, FA = 10)
using OrdinaryDiffEqTsit5
mo = QMTMAMT(offset = [1e3, 2e3, 0.0], mtpulse = gaussianpulse(500, 12e-3), mtflip = [500, 500, 0],
             ts = 0.002, TR = 0.030, FA = 10, solver = Tsit5())
```
"""
struct QMTMAMT{A<:AbstractVector,L,E,S,V} <: MRIModel
    offset::A           # the MT pulse's offset from water (Hz)
    B1e::A              # its power-equivalent amplitude (µT): √(∫B1²dt/tm); 0, no MT pulse
    tm::A               # its duration (s)
    ts::A               # from its end to the excitation (s)
    TR::A               # repetition time (s)
    FA::A               # the excitation's flip angle (degrees)
    mtpulse::RFPulse    # its shape: equal segments, real amplitudes (one segment for a block)
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
    excitation::E       # its shape, an RFPulse, scaled to FA (played); _InstantPulse (instant, Sm); nothing (instant, the free pool alone)
    graham::S           # nothing, or Graham's rate for the excitation as given, a table in (T2m, −B0) (pulses.jl)
    solver::V           # how the pulses are played: MatrixExponential() (segments), or an ODE solver (SciML's)
    tol::Float64        # the ODE solver's relative and absolute tolerance
end
function QMTMAMT(; mtpulse = nothing, excitation = sincpulse(1, 1e-3; tbw = 4, hann = true), instant::Bool = false,
                 solver = MatrixExponential(), tol::Real = 1e-10, kw...)
    f, shape, graham = _playedpulses(QMTMAMT; mtpulse, excitation, kw...)   # (spgr.jl)
    exc = excitation === nothing ? nothing : instant ? _InstantPulse(excitation) : excitation
    if exc isa RFPulse                                       # played: the TR holds it too
        Te = sum(exc.duration)
        t, tsv, TRv = f[3], f[4], f[5]
        for j in eachindex(TRv)
            TRv[j] >= Te + t[j] + tsv[j] ||
                throw(ArgumentError("QMTMAMT: TR must hold the excitation, the MT pulse and ts; image $j: " *
                                    "TR = $(TRv[j]), Te + tm + ts = $(Te + t[j] + tsv[j])"))
        end
    end
    return QMTMAMT(f[1:6]..., shape, f[7], exc, graham, solver, Float64(tol))
end

# The parameters: QMTCW's, as the other pulsed models
parameters(::Type{<:QMTMAMT}) = parameters(QMTCW)


# QMTMAMT's TR holds its excitation too, when it is played
_acquisitionviolation(m::QMTMAMT) = (Te = m.excitation isa RFPulse ? sum(m.excitation.duration) : 0.0;
    sum(j -> max(0.0, Float64(Te + m.tm[j] + m.ts[j] - m.TR[j])), eachindex(m.TR); init = 0.0))

# The excitation's map from a spoiled state (4×3: to Mx, My, Mzf, Mzm), at the flip angle fa, by
# its kind, the type of the model's `excitation` (Julia picks the method from the type, so each
# kind compiles alone):
#   nothing         an instant hard pulse on the free pool: rotated by α = B1·fa (Mzf → My = sin α·Mzf,
#                   Mzf → cos α·Mzf), the macromolecular pool untouched (Yarnykh's SPGR)
#   _InstantPulse   the same, the macromolecular pool saturated by the pulse's integrated rate,
#                   Sm = exp(−s²·W̄·Tp) (relaxation and exchange during it neglected: SIR's Sf, Sm)
#   RFPulse         the pulse played, its samples' amplitudes scaled by s, through `_pulsemap` (by the
#                   model's solver), on resonance (−B0 from the free pool), the macromolecular pool
#                   saturated meanwhile at s²·W̄
# with W̄ the excitation's Graham rate as given (pulses.jl) and s = B1·fa over its own net flip
_netflip(p::RFPulse) = sum(k -> p.flip[k] * cosd(p.phase[k]), eachindex(p.flip))
function _instantexcitation(α, Sm)
    z = zero(α * Sm)
    sα, cα = sincos(α)
    return SMatrix{4,3}(z, sα, cα, z,  z, z, z, Sm,  z, z, z, z)   # by column: from Mzf, from Mzm, the offset
end
_excitationmap(::Nothing, m, fa, B1, B0, W̄, rates) = _instantexcitation(B1 * deg2rad(fa), one(W̄))
_excitationmap(e::_InstantPulse, m, fa, B1, B0, W̄, rates) =
    _instantexcitation(B1 * deg2rad(fa), exp(-(B1 * fa / _netflip(e.pulse))^2 * W̄ * sum(e.pulse.duration)))
function _excitationmap(e::RFPulse, m, fa, B1, B0, W̄, rates)
    τe = e.duration[1]
    s = B1 * fa / _netflip(e)
    W0 = s^2 * W̄
    # its samples as the segments (the raster the pulse was made on: pulses.jl)
    ω1(k) = s * deg2rad(e.flip[k] * cosd(e.phase[k])) / τe
    return _pulsemap(m.solver, m.tol, ω1, _ -> W0, length(e.flip), τe, -2 * oftype(s, π) * B0, rates, _palindromic(e))
end
# the signal, the transverse magnetization's magnitude at the excitation's end (an instant
# excitation's lies along y alone: its magnitude without the square root, so its derivative holds
# at α = 0 as sin α·Mzf's does)
_transverse(x) = iszero(x[1]) ? abs(x[2]) : sqrt(x[1]^2 + x[2]^2)

function signal!(out, m::QMTMAMT, p)
    (; offset, B1e, tm, ts, TR, FA, mtpulse, lineshape, excitation, graham, solver, tol) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    isempty(out) && return out
    kfm = kmf * PSR                                         # exchange f→m
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))  # longitudinal relaxation and exchange, by column
    M0 = SVector(one(PSR), PSR)                             # equilibrium, in units of M0f
    rates = (R2f = 1 / T2f, R1f, kfm, kmf, R1m, PSR)        # the generator's (above)
    K = length(mtpulse.flip)
    # each segment's amplitude relative to the pulse's root mean square, so that ω1 = γ·B1·B1e·aₖ
    # keeps the power equivalent B1e: aₖ = flipₖ·cos(phaseₖ)/rms(flip) (equal durations cancel)
    rms = sqrt(sum(abs2, mtpulse.flip) / K)
    mirrored = _palindromic(mtpulse)                        # a symmetric pulse: half the exponentials
    W̄ = excitation === nothing ? zero(T2m) : graham(T2m, -B0)                 # the excitation's Graham rate
    Te = excitation isa RFPulse ? eltype(TR)(sum(excitation.duration)) : zero(eltype(TR))   # its time in the TR, when played
    # the excitation's map: made for the first image's flip angle, again where an image's differs
    FAX = first(FA)
    X = _excitationmap(excitation, m, FAX, B1, B0, W̄, rates)
    # the free recoveries depend on the parameters and the timings alone: made for the first
    # image, again only where an image's tr or ts differs from the one before (QMTYarnykh's way)
    j1 = firstindex(out)
    trp, tsp = TR[j1] - Te - tm[j1] - ts[j1], ts[j1]
    Er, Es = _relax(A, M0, trp), _relax(A, M0, tsp)
    @inbounds for j in eachindex(out, offset, B1e, tm, ts, TR, FA)
        trj = TR[j] - Te - tm[j] - ts[j]
        if trj != trp
            Er, trp = _relax(A, M0, trj), trj
        end
        if ts[j] != tsp
            Es, tsp = _relax(A, M0, ts[j]), ts[j]
        end
        FA[j] == FAX || (FAX = FA[j]; X = _excitationmap(excitation, m, FAX, B1, B0, W̄, rates))
        Δ = offset[j] - B0
        ω1e = oftype(B1e[j], _GAMMA_H) * B1 * B1e[j]        # the MT pulse's power-equivalent amplitude (rad/s)
        gm = lineshape(T2m, Δ)
        # the MT pulse, its segments' amplitudes ω1e·aₖ, the macromolecular pool saturated at
        # π·ω1²·gm (none without the MT pulse, whatever gm), then spoiled
        G = _spoiled(_pulsemap(solver, tol, k -> ω1e * oftype(ω1e, mtpulse.flip[k] * cosd(mtpulse.phase[k]) / rms),
                               ω1 -> iszero(B1e[j]) ? zero(gm) * ω1 : π * ω1^2 * gm, K, tm[j] / K,
                               2 * oftype(B1e[j], π) * Δ, rates, mirrored))
        # one TR, played right to left: the excitation (spoiled), free recovery tr, the MT pulse,
        # free recovery ts; z just before the excitation, the signal at its end
        z = _steadystate(Es * G * Er * _spoiled(X))
        out[j] = M0f * _transverse(X * SVector(z[1], z[2], one(z[1])))
    end
    return out
end
