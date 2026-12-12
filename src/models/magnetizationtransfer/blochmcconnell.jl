# =================================================================================================
# The two-pool Bloch–McConnell equations and their solutions: the operators every pulsed-MT
# model's sequence is written with (the physics written once: CONTRIBUTING.md, section 1)
#
#   1. The equations
#   2. The tools that solve them, EQUIP's own (why: section 2):
#        a. affine maps as pairs, `_Affine`
#        b. the 2×2 exponential in closed form, `_exp2x2`
#        c. a pulse segment's exponential (5×5, as a pair), `_expaffine`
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
# its own signal!: QMTYarnykh (yarnykh.jl), QMTSledPike (sledpike.jl), QMTMAMT (mamt.jl). QMTSIR
# (sir.jl) and QMTCW (cw.jl) write these equations' closed forms in their own signal! instead (the
# biexponential recovery, faster than the matrices; Henkelman's steady state), readable there
# against their papers.
# =================================================================================================

# --- 1. The equations ----------------------------------------------------------------------------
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

# --- 2. The tools that solve them ----------------------------------------------------------------
# EQUIP's own, not a package's (docs/architecture.md, "Hand-written numerical tools", with the
# measurements): StaticArrays' 2×2 `exp` loses precision near equal eigenvalues, which a fit
# reaches; StaticArrays' 5×5 `exp` and ExponentialUtilities' are slower than `_expaffine` with dual
# numbers, and ExponentialUtilities' allocates. Each is tested against LinearAlgebra's or
# StaticArrays' `exp` (test/unit/models.jl).

# --- 2a. Affine maps as pairs --------------------------------------------------------------------
# An affine map z ↦ E·z + c is the matrix [E c; 0 1] with 1 as a last coordinate, so maps compose
# by multiplication. Each is held as its pair (E, c), without the constant last row, and `*`
# multiplies two as their matrices do. (The full matrices' products would multiply that row's
# zeros too, which with the fit's dual numbers costs as much as the rest.) N = 2 for the
# longitudinal state (Mzf, Mzm), section 3's operators; N = 4 for a pulse segment's map of
# (Mx, My, Mzf, Mzm), `_expaffine` below.
struct _Affine{N,T,L}
    E::SMatrix{N,N,T,L}
    c::SVector{N,T}
end

# z ↦ E·z + c. E and c may differ in element type (a dual matrix with a plain vector, when only
# the matrix depends on the fitted parameters): both are promoted to the wider one.
@inline function _affine(E::SMatrix{N,N,<:Any,L}, c::SVector{N}) where {N,L}
    T = promote_type(eltype(E), eltype(c))
    return _Affine{N,T,L}(E, c)
end

# composition, L after K: [E c; 0 1]·[F d; 0 1] = [E·F  E·d + c; 0 1]
@inline function Base.:*(L::_Affine, K::_Affine)
    E = L.E * K.E
    c = L.E * K.c + L.c
    return _affine(E, c)
end

# --- 2b. The 2×2 exponential in closed form ------------------------------------------------------
# For section 3's operators a and b. The eigenvalues of a 2×2 matrix X are τ ± δ, with
#
#   τ = (X₁₁ + X₂₂)/2,   δ² = ((X₁₁ − X₂₂)/2)² + X₁₂·X₂₁
#
# and by Cayley–Hamilton
#
#   exp(X) = e^τ·[cosh δ·I + (sinh δ/δ)·(X − τI)]
#
# For the longitudinal generator A − W (section 1) the off-diagonals are both ≥ 0 (rates), so
# δ² ≥ 0 and the eigenvalues are real. δ² < 0 (complex eigenvalues) is taken too, by cos and sin.
# Near δ² = 0, cosh δ and sinh(δ)/δ are taken by their series in δ², so a dual number passes
# through (no √ of 0) and nearly equal eigenvalues lose nothing. That is why not StaticArrays'
# 2×2 `exp`, the same formula: it divides by δ, so near equal eigenvalues (a fit reaches them:
# PSR → 0, kmf ≈ R1obs − R1m) its error grows as eps/δ. The lab's MATLAB (yarnykh_pulseMT.m)
# took exponentials by `eig`, which has no method for dual numbers.

# cosh δ and sinh(δ)/δ as functions of q = δ²
@inline function _coshsinhc(q)
    qplain = _plain(q)
    if abs(qplain) < 1e-6
        # near 0, their series to q³ (the next terms, q⁴/8! and q⁴/9!, below 3e-29 here), with
        # integer divisors, so a Float32 (or its dual numbers) stays one: the branches agree in
        # type
        coshδ = 1 + q / 2 + q^2 / 24 + q^3 / 720            # 1 + δ²/2! + δ⁴/4! + δ⁶/6!
        sinhδ_over_δ = 1 + q / 6 + q^2 / 120 + q^3 / 5040   # 1 + δ²/3! + δ⁴/5! + δ⁶/7!
        return coshδ, sinhδ_over_δ
    elseif qplain > 0
        # real eigenvalues
        δ = sqrt(q)
        return cosh(δ), sinh(δ) / δ
    else
        # complex eigenvalues, δ = i·√−q: cosh δ = cos √−q, sinh(δ)/δ = sin(√−q)/√−q
        δimag = sqrt(-q)
        return cos(δimag), sin(δimag) / δimag
    end
end

# exp(X) for a static 2×2 matrix X (above)
@inline function _exp2x2(X::SMatrix{2,2})
    X11, X21, X12, X22 = X                              # column-major order

    # the eigenvalues τ ± δ
    τ = (X11 + X22) / 2
    halfdifference = (X11 - X22) / 2
    δ² = halfdifference^2 + X12 * X21
    coshδ, sinhδ_over_δ = _coshsinhc(δ²)

    # e^τ·[cosh δ·I + (sinh δ/δ)·(X − τI)], entry by entry
    eτ = exp(τ)
    E11 = eτ * (coshδ + sinhδ_over_δ * (X11 - τ))
    E21 = eτ * (sinhδ_over_δ * X21)
    E12 = eτ * (sinhδ_over_δ * X12)
    E22 = eτ * (coshδ + sinhδ_over_δ * (X22 - τ))
    return SMatrix{2,2}(E11, E21, E12, E22)
end

# --- 2c. A pulse segment's exponential -----------------------------------------------------------
# For section 3's d. A segment's generator times its duration is a 5×5 matrix with a zero last
# row (the constant coordinate):
#
#   X = H·τ = [A b; 0 0],   A 4×4, b a 4-vector
#
# so every power of it is Xʲ = [Aʲ Aʲ⁻¹·b; 0 0], and exp(X) = [exp(A) φ₁(A)·b; 0 1], an affine map
# (φ₁(A) = Σ Aʲ/(j + 1)!). Its exponential is computed as StaticArrays' `exp` computes the 5×5
# matrix's, by Padé's approximant with the same degrees (3 to 13), thresholds and scaling by the
# 1-norm of X (Higham, SIAM J Matrix Anal Appl 2005; the paper's Table 2.3, θₘ), so the two differ
# by rounding. Two savings: every polynomial is computed on the pairs (`_Affine`, above), each
# product a 4×4 one with a vector, the zero row never multiplied; and Higham's shared powers, X²,
# X⁴, X⁶, X⁸ used by both of Padé's polynomials, where StaticArrays evaluates degrees 3-9 by
# Horner's rule in X², with more products. The exponentials are most of QMTMAMT's time, hence the
# care.
@inline function _expaffine(A::SMatrix{4,4}, b::SVector{4})
    # 1. The 1-norm of X, its largest column sum of absolute values: A's four columns and b, the
    #    fifth (the last row is zero)
    columnsums = sum(abs.(A); dims = Val(1))
    norm1 = _plain(max(maximum(columnsums), sum(abs, b)))
    # A generator that is not finite gives NaN, not an error, so one voxel cannot stop a dataset's
    # fit: an MT pulse exactly on resonance (B0 at its offset), where the super-Lorentzian, and so
    # the macromolecular pool's rate π·ω1²·g, is infinite. The NaN takes the generator's type, so
    # a dual stays a dual and a Float32 a Float32 (norm1's type: NaN alone is a Float64).
    if !isfinite(norm1)
        nan = (A[1] + b[1]) * oftype(norm1, NaN)
        return _affine(fill(nan, SMatrix{4,4}), fill(nan, SVector{4}))
    end

    # 2. Scaling: beyond degree 13's threshold (5.4), X is halved s times to within it; the
    #    squarings (step 5) undo it, exp(X) = exp(X/2ˢ)^(2ˢ)
    halvings = norm1 > 2.1 ? max(0, ceil(Int, log2(norm1 / 5.4))) : 0
    if halvings > 0
        A = A / 2^halvings
        b = b / 2^halvings
    end

    # 3. Padé's approximant of degree m, the lowest accurate to rounding at this norm (Higham's
    #    θₘ: 0.015, 0.25, 0.95, 2.1, else 13). Its numerator and denominator are V + U and V − U,
    #    with U = X·W the odd powers of X and V the even ones, the coefficients bⱼ Higham's (his
    #    Eq. 2.2). Each polynomial is computed as its pair, the even powers' vector parts cⱼ:
    #      X² = [A² c₂; 0 0], c₂ = A·b;  X⁴ = [A⁴ c₄; 0 0], c₄ = A²·c₂;  and so on
    #      W = [Wa wb; 0 w₀] (w₀ its constant term),  V = [Va vb; 0 v₀]
    Id = one(A)
    A2 = A * A
    c2 = A * b
    if norm1 <= 0.015
        # degree 3, b = (120, 60, 12, 1):
        #   W = X² + 60I,  V = 12X² + 120I
        Wa = 60 * Id + A2
        wb = c2
        w0 = 60
        Va = 120 * Id + 12 * A2
        vb = 12 * c2
    elseif norm1 <= 0.25
        # degree 5, b = (30240, 15120, 3360, 420, 30, 1):
        #   W = X⁴ + 420X² + 15120I,  V = 30X⁴ + 3360X² + 30240I
        A4 = A2 * A2
        c4 = A2 * c2
        Wa = 15120 * Id + 420 * A2 + A4
        wb = 420 * c2 + c4
        w0 = 15120
        Va = 30240 * Id + 3360 * A2 + 30 * A4
        vb = 3360 * c2 + 30 * c4
    elseif norm1 <= 0.95
        # degree 7, b = (17297280, 8648640, 1995840, 277200, 25200, 1512, 56, 1):
        #   W = X⁶ + 1512X⁴ + 277200X² + 8648640I
        #   V = 56X⁶ + 25200X⁴ + 1995840X² + 17297280I
        A4 = A2 * A2
        c4 = A2 * c2
        A6 = A2 * A4
        c6 = A2 * c4
        Wa = 8648640 * Id + 277200 * A2 + 1512 * A4 + A6
        wb = 277200 * c2 + 1512 * c4 + c6
        w0 = 8648640
        Va = 17297280 * Id + 1995840 * A2 + 25200 * A4 + 56 * A6
        vb = 1995840 * c2 + 25200 * c4 + 56 * c6
    elseif norm1 <= 2.1
        # degree 9, b = (17643225600, 8821612800, 2075673600, 302702400, 30270240, 2162160,
        # 110880, 3960, 90, 1):
        #   W = X⁸ + 3960X⁶ + 2162160X⁴ + 302702400X² + 8821612800I
        #   V = 90X⁸ + 110880X⁶ + 30270240X⁴ + 2075673600X² + 17643225600I
        A4 = A2 * A2
        c4 = A2 * c2
        A6 = A2 * A4
        c6 = A2 * c4
        A8 = A4 * A4
        c8 = A4 * c4
        Wa = 8821612800 * Id + 302702400 * A2 + 2162160 * A4 + 3960 * A6 + A8
        wb = 302702400 * c2 + 2162160 * c4 + 3960 * c6 + c8
        w0 = 8821612800
        Va = 17643225600 * Id + 2075673600 * A2 + 30270240 * A4 + 110880 * A6 + 90 * A8
        vb = 2075673600 * c2 + 30270240 * c4 + 110880 * c6 + 90 * c8
    else
        # degree 13, b = (64764752532480000, 32382376266240000, 7771770303897600,
        # 1187353796428800, 129060195264000, 10559470521600, 670442572800, 33522128640,
        # 1323241920, 40840800, 960960, 16380, 182, 1), with X⁶ factored out of the highest
        # powers, as Higham does:
        #   W = X⁶·Y + 33522128640X⁶ + 10559470521600X⁴ + 1187353796428800X² + 32382376266240000I
        #   Y = X⁶ + 16380X⁴ + 40840800X²
        #   V = X⁶·Z + 670442572800X⁶ + 129060195264000X⁴ + 7771770303897600X² + 64764752532480000I
        #   Z = 182X⁶ + 960960X⁴ + 1323241920X²
        A4 = A2 * A2
        c4 = A2 * c2
        A6 = A2 * A4
        c6 = A2 * c4
        Ya = A6 + 16380 * A4 + 40840800 * A2
        yb = c6 + 16380 * c4 + 40840800 * c2
        Wa = A6 * Ya + 33522128640 * A6 + 10559470521600 * A4 + 1187353796428800 * A2 +
             32382376266240000 * Id
        wb = A6 * yb + 33522128640 * c6 + 10559470521600 * c4 + 1187353796428800 * c2
        w0 = 32382376266240000
        Za = 182 * A6 + 960960 * A4 + 1323241920 * A2
        zb = 182 * c6 + 960960 * c4 + 1323241920 * c2
        Va = A6 * Za + 670442572800 * A6 + 129060195264000 * A4 + 7771770303897600 * A2 +
             64764752532480000 * Id
        vb = A6 * zb + 670442572800 * c6 + 129060195264000 * c4 + 7771770303897600 * c2
    end
    # (The coefficients stay integers: a Float64 constant would turn a Float32 fit's numbers into
    # Float64.)

    # 4. exp(X) ≈ (V − U)⁻¹·(V + U), with U = X·W = [A·Wa  A·wb + w₀·b; 0 0]. U has no constant
    #    term, so V ± U = [Va ± Ua  vb ± ub; 0 v₀], and (V − U)·[E c; 0 1] = V + U gives
    #      E = (Va − Ua) \ (Va + Ua),   c = (Va − Ua) \ (2·ub)
    #    one 4×4 solve with five right-hand sides
    Ua = A * Wa
    ub = A * wb + w0 * b
    solution = (Va - Ua) \ hcat(Va + Ua, 2 * ub)
    expX = _affine(solution[SOneTo(4), SOneTo(4)], solution[SOneTo(4), 5])

    # 5. Squaring undoes the halvings: [E c; 0 1]² = [E² E·c + c; 0 1]
    for _ in 1:halvings
        expX = expX * expX
    end
    return expX
end

# --- 3. Operators on the spoiled state z = (Mzf, Mzm) --------------------------------------------
# Each operation of a TR on z is affine, z ↦ E·z + c (an `_Affine` pair, the 3×3 matrix
# [E c; 0 1] on (Mzf, Mzm, 1)), so a TR's operations compose by multiplication, in the order played
# (the last on the left). From the least of the equations kept to the most:

# a. No RF: relaxation and exchange for a time t, toward equilibrium M0 (free recovery):
#    M(t) = E·M(0) + (I − E)·M0, E = exp(A·t)
@inline function _recovery(A, M0, t)
    E = _exp2x2(A * t)
    return _affine(E, (I - E) * M0)
end

# b. RF as a rate on each pool: saturation at the constant rates W = diag(Wf, Wm) for a time t,
#    the transverse magnetization not followed (Yarnykh's rectangular MT pulse; Sled & Pike's
#    macromolecular pool, sledpike.jl): M(t) = E·M(0) + (I − E)·Mss, E = exp((A − W)·t), toward the
#    steady state under the saturation Mss = (W − A)⁻¹·R1·M0 (`r` = R1·M0)
@inline function _saturation(A, W, r, t)
    E = _exp2x2((A - W) * t)
    Mss = (W - A) \ r
    return _affine(E, (I - E) * Mss)
end

# c. RF instantaneous: a pulse short against T1 and 1/kmf, relaxation and exchange during it
#    neglected, multiplies each pool's Mz, Mzf ↦ Sf·Mzf and Mzm ↦ Sm·Mzm (SIR's notation: Sf = cos α
#    for an excitation of flip angle α, or Sled & Pike's free-pool saturation by an MT pulse; Sm the
#    macromolecular pool's saturation, 1 when untouched)
@inline function _instantpulse(Sf, Sm)
    z = zero(Sf * Sm)                                   # zero in the type of both
    E = SMatrix{2,2}(Sf, z, z, Sm)                      # diag(Sf, Sm)
    c = SVector(z, z)
    return _affine(E, c)
end

# The same excitation with its transverse magnetization kept, for the signal (QMTMAMT's instant
# excitation): its map from a spoiled state, 4×3, as `_playedpulse` gives a played pulse's (below).
# Spoiled, `_spoil(_instantexcitation(α, Sm)) == _instantpulse(cos α, Sm)`.
function _instantexcitation(α, Sm)
    z = zero(α * Sm)
    sinα, cosα = sincos(α)
    # its columns, what each becomes as (Mx, My, Mzf, Mzm):
    fromMzf = SVector(z, sinα, cosα, z)                 # Mzf = 1, turned toward +y about x
    fromMzm = SVector(z, z, z, Sm)                      # Mzm = 1, saturated, not turned
    fromzero = SVector(z, z, z, z)                      # zero: no recovery during it
    return hcat(fromMzf, fromMzm, fromzero)
end

# d. RF played: the pulse through the equations of section 1, the free pool's transverse
#    magnetization followed, then spoiled.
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
#     in the order played: exact for the pulse as its samples (Portnoy & Stanisz's method). A
#     symmetric pulse (`mirrored`, its samples the same backwards: `_symmetricpulse`, rf.jl) has
#     segment K + 1 − k equal to segment k, so its map is built from the middle out, one
#     exponential for each pair: half the work
#   rf = Val(:continuous): an ODE solver (Tsit5, the extension): the pulse as a continuous
#     function, its samples interpolated linearly (held at the ends), d/dt V = H(t)·V for the three
#     columns at once (12 states), relative and absolute tolerance `tol`, the solver told to step
#     on the samples, where the interpolation has kinks (without, it stalls near 1e-10)
@inline function _playedpulse(::Val{:piecewise}, tol, ω1, W, K, τ, Δω, r, mirrored::Bool = false)
    # segment k: section 1's equations at amplitude ω1(k), H, and their exact exponential over τ,
    # as the pair of H·τ = [A b; 0 0] (`_expaffine`)
    function segment(k)
        w = ω1(k)
        H = _blochmcconnell(w, zero(w), Δω, W(w), r)
        A = H[SOneTo(4), SOneTo(4)] * τ                 # rotation, relaxation, exchange
        b = H[SOneTo(4), 5] * τ                         # recovery toward equilibrium
        return _expaffine(A, b)
    end

    if mirrored && K > 1
        # A symmetric pulse: segment K + 1 − k is segment k, so its map, h = K ÷ 2 pairs and for
        # odd K a middle segment between them,
        #   G = E_K ⋯ E₂·E₁ = E₁·E₂ ⋯ E_h·[E_(h+1)]·E_h ⋯ E₂·E₁
        # is built from the middle out, G ← E_k·G·E_k, one exponential for each pair
        npairs = K ÷ 2
        E = segment(npairs)
        if isodd(K)
            G = E * segment(npairs + 1) * E
        else
            G = E * E
        end
        for k in npairs-1:-1:1
            E = segment(k)
            G = E * G * E
        end
    else
        # in the order played, each segment's map applied after (to the left of) those before
        G = segment(1)
        for k in 2:K
            G = segment(k) * G
        end
    end

    # the map from a spoiled state: G's columns for Mzf and Mzm (its linear part's third and
    # fourth), and its offset, the map of zero
    fromMzf = G.E[SOneTo(4), 3]
    fromMzm = G.E[SOneTo(4), 4]
    fromzero = G.c
    return hcat(fromMzf, fromMzm, fromzero)
end

# The ODE method's solve, `_odesolve(f, V0, duration, tstops, tol)`: the state after `duration`
# seconds of dV/dt = f(V, nothing, t) from V0, stepping on `tstops`, by Tsit5. Declared here
# without a method; its one method is in the extension (ext/EQUIPOrdinaryDiffEqTsit5Ext.jl), which
# Julia loads with `using OrdinaryDiffEqTsit5` (QMTMAMT's constructor says so when it is not
# loaded)
function _odesolve end

# rf = Val(:continuous): the pulse as a continuous function, the three columns solved together
# (above)
function _playedpulse(::Val{:continuous}, tol, ω1, W, K, τ, Δω, r, _mirrored::Bool = false)
    # (`_mirrored` is not used: the solver follows the pulse as it is)
    # the amplitude at time t: sample k at segment k's middle, t = (k − ½)·τ, interpolated
    # linearly between samples
    function ω1at(t)
        position = t / τ + 0.5                          # sample k at position k
        if position <= 1
            return ω1(1)                                # held before the first sample
        elseif position >= K
            return ω1(K)                                # and after the last
        else
            k = floor(Int, position)
            fraction = position - k                     # of the way from sample k to k + 1
            return (1 - fraction) * ω1(k) + fraction * ω1(k + 1)
        end
    end

    # the three columns side by side, X (12 states): the generator H = [H₄₄ h; 0 0] moves the
    # columns from Mzf = 1 and Mzm = 1 by H₄₄ alone, and the column from zero by H₄₄ and the
    # recovery column h
    function rhs(V, _, t)
        w = ω1at(t)
        H = _blochmcconnell(w, zero(w), Δω, W(w), r)
        H44 = H[SOneTo(4), SOneTo(4)]
        h = H[SOneTo(4), 5]
        X = SMatrix{4,3}(Tuple(V))
        dX = H44 * X + hcat(zero(h), zero(h), h)
        return SVector{12}(Tuple(dX))
    end

    # The solver keeps the state in V0's number type, so V0 must already be in the type the
    # equations produce: a dual when a fit differentiates, a Float32 in a Float32 fit. That is the
    # generator's element type (the promotion of ω1, Δω, W and the rates), taken from it at the
    # first sample. The start's values are constant: the identity's columns for Mzf and Mzm, and
    # zero.
    numbertype = eltype(_blochmcconnell(ω1(1), zero(ω1(1)), Δω, W(ω1(1)), r))
    o, z = one(numbertype), zero(numbertype)
    V0 = SVector(z, z, o, z,  z, z, z, o,  z, z, z, z)

    # where the interpolation has kinks, the samples' times (k − ½)·τ; a single sample is held
    # throughout, without any
    kinks = K > 1 ? collect(((1:K) .- 0.5) .* τ) : Float64[]
    return SMatrix{4,3}(Tuple(_odesolve(rhs, V0, K * τ, kinks, tol)))
end

# Ideal spoiling after a pulse: its map from a spoiled state (4×3, `_playedpulse`'s or
# `_instantexcitation`'s) with the transverse magnetization destroyed, the operator on z: the
# rows for Mzf and Mzm (third and fourth) of its columns from Mzf = 1 and Mzm = 1, and of its
# column from zero
@inline function _spoil(X)
    E = SMatrix{2,2}(X[3, 1], X[4, 1], X[3, 2], X[4, 2])
    c = SVector(X[3, 3], X[4, 3])
    return _affine(E, c)
end

# --- 4. A TR -------------------------------------------------------------------------------------
# A TR is its operators' product, read right to left as it is played, L = [P b; 0 1]. Its steady
# state, just before its first operation, is the fixed point z = P·z + b: z = (I − P)⁻¹·b.
@inline function _steadystate(L::_Affine)
    P = L.E
    b = L.c
    return (I - P) \ b
end
