# =================================================================================================
# The two-pool Bloch–McConnell equations and their solutions: the operators every pulsed-MT
# model's sequence is written with (the physics written once: CONTRIBUTING.md, section 1)
#
#   1. The equations
#   2. The tools that solve them: affine maps as pairs, `_exp2x2` (a 2×2 exponential in closed
#      form) and `_expaffine` (a 5×5 generator's), EQUIP's own (why: section 2)
#   3. Operators on the spoiled state z = (Mzf, Mzm), from the least of the equations kept to the
#      most, and who uses them:
#        a. no RF:                      `_recovery`; every pulsed model
#        b. RF as a rate on each pool:  `_saturation`; QMTYarnykh's MT pulse, QMTSledPike's
#                                       macromolecular pool
#        c. RF instantaneous:           `_instantpulse`; excitations (Sf = cos α), QMTSledPike's
#                                       MT pulse (its Sf)
#                                       `_instantexcitation`, the same with My kept, for the
#                                       signal; QMTMAMT's instant excitation
#        d. RF played:                  `_blochmcconnell`, `_playedpulse` (piecewise or
#                                       continuous), then `_spoil`; QMTMAMT, QMTSledPike's Sf
#   4. A TR: the operators' product in the order played, and its `_steadystate`
#
# Each model's sequence (which operators, in what order, with what approximations) is written in
# its own signal!: QMTYarnykh and QMTSledPike (spgr.jl), QMTMAMT (mamt.jl). QMTSIR (sir.jl) and
# QMTCW (cw.jl) write these equations' closed forms in their own signal! instead (the
# biexponential recovery, faster than the matrices; Henkelman's steady state), readable there
# against their papers.
# =================================================================================================

# --- 1. The equations -----------------------------------------------------------------------------
# The free pool (f) and the macromolecular pool (m), each magnetization in units of the free pool's
# equilibrium M0f (so the equilibria are 1 and PSR). Under RF of amplitude ω1 and phase φ, with
# the free pool resonating Δω = 2π·Δ above the RF's frequency (Δ: a B0 map's value for a pulse at
# the scanner's frequency, B0 − f for an MT pulse at offset f) (Portnoy & Stanisz, Magn Reson Med
# 2007;58:144-155, Eqs. 1a-1d, with the RF's phase; their R = kmf with M0A = 1, M0B = PSR, so
# R·M0B = kfm):
#
#   dMx/dt  =  Δω·My − ω1y·Mzf − R2f·Mx
#   dMy/dt  = −Δω·Mx + ω1x·Mzf − R2f·My
#   dMzf/dt =  ω1y·Mx − ω1x·My + R1f·(1 − Mzf) − kfm·Mzf + kmf·Mzm
#   dMzm/dt =  R1m·(PSR − Mzm) − (W + kmf)·Mzm + kfm·Mzf
#
# with ω1x = ω1·cos φ, ω1y = ω1·sin φ (phase 0 along x). The free pool precesses clockwise about
# Ω = (ω1x, ω1y, Δω), dM/dt = M × Ω, as the Bloch equation dM/dt = γ·M × B turns protons (γ > 0;
# rf.jl's `inversionefficiency` the same). For a pulse of real amplitude (phases 0 or 180°: every
# pulse played here) the sense changes no Mz and no |Mxy|, only the signs of Mx and My; for one
# of complex amplitude, off resonance, the other sense would give Sf(−Δ) for Sf(Δ). The free
# pool relaxes as it precesses, so its direct saturation is its own rotation and relaxation. The
# macromolecular pool's transverse magnetization, which decays in T2m ≈ 10 µs, is not followed:
# the RF saturates its Mz at the rate W = π·ω1²·g(Δ) (rf.jl, with Graham's spectral rate for a
# pulse near resonance). That is Portnoy & Stanisz's minimal approximation (where it
# holds: mamt.jl). Exchange moves longitudinal magnetization only, kfm = kmf·PSR (mass balance).
#
# Between pulses, and once a pulse's transverse magnetization is spoiled, the longitudinal part
# alone, M = [Mzf, Mzm] (Henkelman et al., Magn Reson Med 1993):
#
#   dM/dt = A·M + R1·M0 − W·M
#
#   A  = [ −(R1f + kfm)       kmf      ]     relaxation and exchange
#        [      kfm      −(R1m + kmf)  ]
#   R1·M0 = [R1f, R1m·PSR]                   recovery toward equilibrium (A·M0 = −R1·M0)
#   W  = diag(Wf, Wm)                         RF as a rate on each pool, π·ω1²·g(Δ) (0 between
#                                             pulses)
#
# Over a time t with W constant, M relaxes toward its steady state Mss = (W − A)⁻¹·R1·M0:
#
#   M(t) = E·M(0) + (I − E)·Mss,   E = exp((A − W)·t)
#
# (W = 0: Mss = M0, free recovery).

# --- 2. The tools that solve them -----------------------------------------------------------------
# EQUIP's own, not a package's (docs/architecture.md, "Hand-written numerical tools"):
# StaticArrays' 2×2 `exp` loses precision near equal eigenvalues, which a fit reaches;
# StaticArrays' 5×5 `exp` and ExponentialUtilities' are slower than `_expaffine` with dual
# numbers, and ExponentialUtilities' allocates. Each is tested against LinearAlgebra's or
# StaticArrays' `exp` (test/unit/models.jl).
#
# Affine maps as pairs. An affine map z ↦ E·z + c is the matrix [E c; 0 1] with 1 as a last
# coordinate, so maps compose by multiplication. Each is held as its pair (E, c), without the
# constant last row, and `*` multiplies two as their matrices do: [E c; 0 1]·[F d; 0 1] =
# [E·F E·d + c; 0 1]. (The full 3×3 products would multiply that row's zeros too, which with the
# fit's dual numbers costs as much as the rest.) N = 2 for the longitudinal state (Mzf, Mzm),
# section 3's operators; N = 4 for a pulse segment's map of (Mx, My, Mzf, Mzm), `_expaffine`
# below.
struct _Affine{N,T,L}
    E::SMatrix{N,N,T,L}
    c::SVector{N,T}
end
@inline Base.:*(L::_Affine, K::_Affine) = _affine(L.E * K.E, L.E * K.c + L.c)

# z ↦ E·z + c
@inline _affine(E::SMatrix{N,N,<:Any,L}, c::SVector{N}) where {N,L} =
    _Affine{N,promote_type(eltype(E), eltype(c)),L}(E, c)


# The 2×2 exponential in closed form, for section 3's operators a and b.
# With τ = tr(X)/2 and δ² = ((X₁₁ − X₂₂)/2)² + X₁₂·X₂₁, the eigenvalues are τ ± δ, and
# (Cayley–Hamilton)
#
#   exp(X) = e^τ·[cosh δ·I + (sinh δ/δ)·(X − τI)]
#
# For the longitudinal generator A − W (section 1) the off-diagonals are both ≥ 0 (rates),
# so δ² ≥ 0 and the eigenvalues are real; δ² < 0 (complex eigenvalues) is taken too, by cos and
# sin, and δ² near 0 by the series of cosh and sinh(δ)/δ in δ², so a dual number passes through
# (no √ of 0) and nearly equal eigenvalues lose nothing. Equal to LinearAlgebra's `exp` to 2e-16
# (checked against Octave's `expm` on the lab's matrices, and in the tests against `exp` on random
# matrices). The lab's MATLAB (yarnykh_pulseMT.m) took exponentials by `eig`, which has no method
# for dual numbers. Not StaticArrays' 2×2 `exp`, the same formula: it divides by δ, so near equal
# eigenvalues (a fit reaches them: PSR → 0, kmf ≈ R1obs − R1m) its error grows as eps/δ, 3e-3 in
# Float32.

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
@inline function _exp2x2(X::SMatrix{2,2})
    a, c, b, d = X                                   # column-major: X₁₁, X₂₁, X₁₂, X₂₂
    τ = (a + d) / 2
    ch, sh = _coshsinhc(((a - d) / 2)^2 + b * c)
    e = exp(τ)
    return SMatrix{2,2}(e * (ch + sh * (a - τ)), e * (sh * c),
                        e * (sh * b), e * (ch + sh * (d - τ)))
end


# The exponential of an affine generator: a pulse segment, for section 3's d.
# H·τ = [A b; 0 0], its last row zero (the constant coordinate), so every power of it is
# Xʲ = [Aʲ Aʲ⁻¹·b; 0 0] and exp(H·τ) = [exp(A) φ₁(A)·b; 0 1] (φ₁(A) = Σ Aʲ/(j + 1)!): Padé's
# approximant of exp computed on the pairs (4×4, 4-vector), `_Affine` (above), what
# StaticArrays' `exp` computes on the 5×5 matrix, with the same degrees (3 to 13), thresholds and
# scaling by the 1-norm of H·τ (Higham, SIAM J Matrix Anal Appl 2005; the paper's Table 2.3, θₘ),
# so the two differ by rounding. Two savings: Higham's shared powers, X², X⁴, X⁶, X⁸ used by both
# U and V, where StaticArrays evaluates degrees 3-9 by Horner's rule in X², about twice the
# products; and every product a 4×4 one with a vector, the zero row never multiplied. Then
# exp ≈ (V − U)⁻¹(V + U), whose block form needs one 4×4 solve:
#   V ± U = [Va ± Ua  vb ± ub; 0 v₀] (U has no constant term), so (V − U)·[E c; 0 1] = V + U gives
#   E = (Va − Ua) \ (Va + Ua), c = (Va − Ua) \ (2·ub)
# and the squarings [E c; 0 1]² = [E² E·c + c; 0 1]. The exponentials are most of QMTMAMT's time,
# hence the care.
@inline function _expaffine(A::SMatrix{4,4}, b::SVector{4})
    n = _plain(max(maximum(sum(abs.(A); dims = Val(1))), sum(abs, b)))  # ‖H·τ‖₁
    # a generator that is not finite gives NaN, not an error, so one voxel cannot stop a dataset's
    # fit: an MT pulse exactly on resonance (B0 at its offset), where the super-Lorentzian, and so
    # the macromolecular pool's rate π·ω1²·g, is infinite
    if !isfinite(n)
        nan = (A[1] + b[1]) * NaN
        return _affine(SMatrix{4,4}(ntuple(_ -> nan, Val(16))),
                       SVector{4}(ntuple(_ -> nan, Val(4))))
    end
    s = n > 2.1 ? max(0, ceil(Int, log2(n / 5.4))) : 0      # halvings, reversed by squaring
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
        Wa, wb, w0 = (8648640 * Id + 277200 * A2 + 1512 * A4 + A6,
                      277200 * c2 + 1512 * c4 + c6, 8648640)
        Va, vb = (17297280 * Id + 1995840 * A2 + 25200 * A4 + 56 * A6,
                  1995840 * c2 + 25200 * c4 + 56 * c6)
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
        Wa = A6 * Ya + 33522128640 * A6 + 10559470521600 * A4 + 1187353796428800 * A2 +
             32382376266240000 * Id
        wb = A6 * yb + 33522128640 * c6 + 10559470521600 * c4 + 1187353796428800 * c2
        w0 = 32382376266240000
        Za, zb = 182 * A6 + 960960 * A4 + 1323241920 * A2, 182 * c6 + 960960 * c4 + 1323241920 * c2
        Va = A6 * Za + 670442572800 * A6 + 129060195264000 * A4 + 7771770303897600 * A2 +
             64764752532480000 * Id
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

# --- 3. Operators on the spoiled state z = (Mzf, Mzm) ---------------------------------------------
# Each operation of a TR on z is affine, z ↦ E·z + c (an `_Affine` pair, the 3×3 matrix
# [E c; 0 1] on (Mzf, Mzm, 1)), so a TR's operations compose by multiplication, in the order played
# (the last on the left). From the least of the equations kept to the most:

# a. No RF: relaxation and exchange for a time t, toward equilibrium M0 (free recovery)
@inline _recovery(A, M0, t) = (E = _exp2x2(A * t); _affine(E, (I - E) * M0))

# b. RF as a rate on each pool: saturation at the constant rates W = diag(Wf, Wm) for a time t,
# toward its steady state Mss = (W − A)⁻¹·R1·M0 (`r` = R1·M0), the transverse magnetization not
# followed (Yarnykh's rectangular MT pulse; Sled & Pike's macromolecular pool, spgr.jl)
@inline _saturation(A, W, r, t) = (E = _exp2x2((A - W) * t); _affine(E, (I - E) * ((W - A) \ r)))

# c. RF instantaneous: a pulse short against T1 and 1/kmf, relaxation and exchange during it
# neglected, multiplies each pool's Mz, Mzf ↦ Sf·Mzf and Mzm ↦ Sm·Mzm (SIR's notation: Sf = cos α
# for an excitation of flip angle α, or Sled & Pike's free-pool saturation by an MT pulse; Sm the
# macromolecular pool's saturation, 1 when untouched)
@inline _instantpulse(Sf, Sm) =
    (z = zero(Sf * Sm); _affine(SMatrix{2,2}(Sf, z, z, Sm), SVector(z, z)))
# the same excitation with its transverse magnetization kept, for the signal (QMTMAMT's instant
# excitation): its map from a spoiled state, 4×3 (to Mx, My, Mzf, Mzm; by column: from Mzf = 1,
# from Mzm = 1, from zero), as `_playedpulse` gives a played pulse's; spoiled,
# `_spoil(_instantexcitation(α, Sm)) == _instantpulse(cos α, Sm)`
function _instantexcitation(α, Sm)
    z = zero(α * Sm)
    sα, cα = sincos(α)
    # by column: from Mzf = 1, from Mzm = 1, the offset
    return SMatrix{4,3}(z, sα, cα, z,  z, z, z, Sm,  z, z, z, z)
end

# d. RF played: the pulse through the equations of section 1, the free pool's transverse
# magnetization followed, then spoiled.
#
# The equations as one 5×5 matrix: with 1 as a fifth coordinate carrying the recovery terms,
# d/dt [M; 1] = BM·[M; 1] (M = Mx, My, Mzf, Mzm) is homogeneous, so a segment of constant RF is
# exp(BM·τ), an affine map of M. W the macromolecular pool's saturation rate (section 1); `r` the
# rates: R2f, R1f, kfm, kmf, R1m, PSR.
@inline function _blochmcconnell(ω1x, ω1y, Δω, W, r)
    (; R2f, R1f, kfm, kmf, R1m, PSR) = r
    return @SMatrix [-R2f  Δω   -ω1y           0                 0
                     -Δω  -R2f   ω1x           0                 0
                      ω1y -ω1x  -(R1f + kfm)   kmf               R1f
                      0    0     kfm          -(R1m + kmf + W)   R1m * PSR
                      0    0     0             0                 0]
end


# A pulse's map from a spoiled state, by either of two numerical methods, the model's `rf`.
# Every pulse in a spoiled sequence starts with no transverse magnetization, so its effect is the
# affine map from (Mzf, Mzm) to (Mx, My, Mzf, Mzm): three columns of its propagator, from Mzf = 1,
# from Mzm = 1 (the linear part) and from zero (the offset: recovery and exchange during it), a
# static 4×3 matrix. The pulse as K samples of its amplitude, `ω1(k)` (rad/s, signed: a real
# amplitude, phase 0 or 180°), each held for τ, the free pool resonating Δω above it (section 1),
# the macromolecular pool saturated at `W(ω1)`; `r` the rates.
#
#   rf = Val(:piecewise): each segment exactly, exp(H·τ) (`_expaffine`, above), their product
#     in the order played: exact for the pulse as its samples (Portnoy & Stanisz's method; within
#     3.8e-13 of a high-order ODE solver, Vern9). A symmetric pulse (`mirrored`, its samples the
#     same backwards: `_symmetricpulse`, rf.jl) has segment K + 1 − k equal to segment k, so
#     its map G = E_K ⋯ E₂·E₁ = E₁·E₂ ⋯ E_h·E_h ⋯ E₂·E₁ is built from the middle out,
#     G ← E_k·G·E_k, one exponential for each pair: half the work
#   rf = Val(:continuous): an ODE solver (Tsit5, the extension): the pulse as a continuous
#     function, its samples interpolated linearly (held at the ends), d/dt V = H(t)·V for the three
#     columns at once (12 states), relative and absolute tolerance `tol`, the solver told to step
#     on the samples, where the interpolation has kinks (without, it stalls near 1e-10)
@inline function _playedpulse(::Val{:piecewise}, tol, ω1, W, K, τ, Δω, r, mirrored::Bool = false)
    function segment(k)                                     # exp(H·τ) as its pair (above)
        w = ω1(k)
        H = _blochmcconnell(w, zero(w), Δω, W(w), r)
        return _expaffine(H[SOneTo(4), SOneTo(4)] * τ, H[SOneTo(4), 5] * τ)
    end
    if mirrored && K > 1
        h = K ÷ 2                                           # the pairs (k, K + 1 − k), k ≤ h
        E = segment(h)
        G = isodd(K) ? E * segment(h + 1) * E : E * E       # the middle: one segment, or none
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
function _playedpulse(::Val{:continuous}, tol, ω1, W, K, τ, Δω, r, _mirrored::Bool = false)
    function ω1at(t)                                        # the samples (midpoints), interpolated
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
        H = _blochmcconnell(w, zero(w), Δω, W(w), r)
        X = SMatrix{4,3}(Tuple(V))
        dX = H[SOneTo(4), SOneTo(4)] * X +
             hcat(zero(H[SOneTo(4), 5]), zero(H[SOneTo(4), 5]), H[SOneTo(4), 5])
        return SVector{12}(Tuple(dX))
    end
    T = eltype(_blochmcconnell(ω1(1), zero(ω1(1)), Δω, W(ω1(1)), r))
    o, z = one(T), zero(T)
    V0 = SVector(z, z, o, z, z, z, z, o, z, z, z, z)
    kinks = K > 1 ? ((1:K) .- 0.5) .* τ : Float64[]
    return SMatrix{4,3}(Tuple(_odesolve(rhs, V0, K * τ, kinks, tol)))
end

# The state after T seconds of dV/dt = f(V, nothing, t) from V0, stepping on `tstops`, by Tsit5:
# the extension's method (ext/EQUIPOrdinaryDiffEqTsit5Ext.jl, loaded with `using
# OrdinaryDiffEqTsit5`; QMTMAMT's constructor says so when it is not loaded)
function _odesolve end

# ideal spoiling after a pulse: its map from a spoiled state (4×3, `_playedpulse`'s or
# `_instantexcitation`'s) with the transverse magnetization destroyed, the operator on z
@inline _spoil(X) =
    _affine(SMatrix{2,2}(X[3, 1], X[4, 1], X[3, 2], X[4, 2]), SVector(X[3, 3], X[4, 3]))


# --- 4. A TR --------------------------------------------------------------------------------------
# A TR is its operators' product, read right to left as it is played, L = [P b; 0 1]. Its steady
# state, just before its first operation, is the fixed point z = P·z + b: z = (I − P)⁻¹·b.
@inline _steadystate(L::_Affine) = (I - L.E) \ L.c
