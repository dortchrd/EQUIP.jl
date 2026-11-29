# =================================================================================================
# Two-pool (qMT) relaxation, exchange and RF: the operators the models' sequences are built from
# (the owner, 2026-11-29: "I'd like to avoid duplicating the underlying physics across models"):
#
#   - free recovery and constant saturation on (Mzf, Mzm): the 2×2 matrix exponential in closed
#     form, `_expm2` (QMTYarnykh, QMTMAMT; QMTSIR writes the same biexponential inline, in its R1±
#     form, 3-4× faster for its closed form: bench/qmt/mamt_excitation.jl's notes, design.md item 6)
#   - an RF pulse with the free pool's transverse magnetization: the Bloch–McConnell generator,
#     `_twopoolgenerator`, and a pulse's map from a spoiled state, `_pulsemap`, by either of two
#     numerical methods, the pulse's constant-amplitude segments' exact exponentials or an ODE
#     solver (QMTMAMT; the extension for SciML's solvers)
#
# Each model's sequence (the order of the operators, its approximations, its steady state) is
# written in its own signal!.
#
# The longitudinal magnetizations of the free (f) and macromolecular (m) pools, M = [Mzf, Mzm], in
# units of the free pool's equilibrium M0f (so M0 = [1, PSR]), follow the Bloch–McConnell equations
# without transverse terms (Henkelman et al., Magn Reson Med 1993):
#
#   dM/dt = A·M + R1·M0 − W·M
#
#   A  = [ −(R1f + kfm)       kmf      ]     relaxation and exchange; kfm = kmf·PSR (mass balance)
#        [      kfm      −(R1m + kmf)  ]
#   R1·M0 = [R1f, R1m·PSR]                   recovery toward equilibrium (A·M0 = −R1·M0)
#   W  = diag(Wf, Wm)                         saturation by RF, π·ω1²·g(Δ) per pool (lineshapes.jl)
#
# Over a time t with W constant, M relaxes toward its steady state Mss = (W − A)⁻¹·R1·M0:
#
#   M(t) = E·M(0) + (I − E)·Mss,   E = exp((A − W)·t)
#
# (W = 0: Mss = M0, free recovery). The 2×2 exponential in closed form: with τ = tr(X)/2 and
# δ² = ((X₁₁ − X₂₂)/2)² + X₁₂·X₂₁, the eigenvalues are τ ± δ, and (Cayley–Hamilton)
#
#   exp(X) = e^τ·[cosh δ·I + (sinh δ/δ)·(X − τI)]
#
# For A − W the off-diagonals are both ≥ 0 (rates), so δ² ≥ 0 and the eigenvalues are real;
# δ² < 0 (complex eigenvalues) is taken too, by cos and sin, and δ² near 0 by the series of cosh
# and sinh(δ)/δ in δ², so a dual number passes through (no √ of 0). Equal to LinearAlgebra's
# `exp` to 2e-16 (checked in Octave against `expm` on the lab's matrices, 2026-11-26; in the tests
# against `exp` on random matrices). The lab's MATLAB (yarnykh_pulseMT.m) took exponentials by
# `eig`, which has no method for dual numbers.
# =================================================================================================

# cosh δ and sinh(δ)/δ as functions of q = δ²: by cos and sin for q < 0 (δ = i·√−q), by their
# series near 0 (to q³; the next term, q⁴/8! or q⁴/9!, below 3e-29 for |q| < 1e-6)
@inline function _coshsinhc(q)
    pq = _plain(q)
    if abs(pq) < 1e-6
        # integer divisors, so a Float32 (or its dual numbers) stays one: the branches agree in type
        return 1 + q / 2 + q^2 / 24 + q^3 / 720, 1 + q / 6 + q^2 / 120 + q^3 / 5040
    elseif pq > 0
        δ = sqrt(q)
        return cosh(δ), sinh(δ) / δ
    else
        δ = sqrt(-q)
        return cos(δ), sin(δ) / δ
    end
end

# exp(X) for a static 2×2 matrix X (above)
@inline function _expm2(X::SMatrix{2,2})
    a, c, b, d = X                                   # column-major: X₁₁, X₂₁, X₁₂, X₂₂
    τ = (a + d) / 2
    ch, sh = _coshsinhc(((a - d) / 2)^2 + b * c)
    e = exp(τ)
    return SMatrix{2,2}(e * (ch + sh * (a - τ)), e * (sh * c), e * (sh * b), e * (ch + sh * (d - τ)))
end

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
#     against Vern9, bench/qmt/mamt_ode.jl)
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

@inline function _pulsemap(::MatrixExponential, tol, ω1, W, K, τ, Δω, r)
    segment(k) = (w = ω1(k); exp(_twopoolgenerator(w, zero(w), Δω, W(w), r) * τ))
    G = segment(1)
    for k in 2:K
        G = segment(k) * G
    end
    return G[SOneTo(4), SVector(3, 4, 5)]
end
function _pulsemap(solver, tol, ω1, W, K, τ, Δω, r)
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
