# =================================================================================================
# Matrix exponentials and affine maps, EQUIP's own: the MT models' operators are built on them
# (models/magnetizationtransfer/longitudinal.jl between pulses, blochmcconnell.jl through them)
#
#   _Affine, _affine     an affine map z ↦ E·z + c held as its pair (E, c); `*` composes two
#   _exp2x2(X)           exp of a static 2×2 matrix, in closed form (the longitudinal recoveries)
#   _expaffine(A, b)     exp of a generator [A b; 0 0], A 4×4, as an _Affine pair (a pulse segment)
#
# Why not a package's (docs/design.md, the "tried and not adopted" table): StaticArrays' 2×2 `exp`
# loses precision near equal eigenvalues, which a fit reaches (bench/magnetizationtransfer/
# exp2x2_staticarrays.jl); StaticArrays' 5×5 `exp` and ExponentialUtilities' are 1.7-2× slower
# than _expaffine with dual numbers, ExponentialUtilities' allocating (bench/magnetizationtransfer/
# mamt_expu.jl). Each is tested against LinearAlgebra's or StaticArrays' `exp` (test/unit/models.jl).
# =================================================================================================

# --- Affine maps as pairs ---------------------------------------------------------------------------
# An affine map z ↦ E·z + c is the matrix [E c; 0 1] with 1 as a last coordinate, so maps compose by
# multiplication. Each is held as its pair (E, c), without the constant last row, and `*` multiplies two
# as their matrices do: [E c; 0 1]·[F d; 0 1] = [E·F E·d + c; 0 1]. The full 3×3 products, which
# multiply that row's zeros too (dual numbers in a Jacobian, as costly as the rest), made
# Yarnykh's signal 24% slower and Sled & Pike's Jacobian 15% (design.md item 6, the MT code audit).
# N = 2 for the longitudinal state (Mzf, Mzm), longitudinal.jl's operators; N = 4 for a pulse
# segment's map of (Mx, My, Mzf, Mzm), `_expaffine` below and blochmcconnell.jl's `_pulsemap`.
struct _Affine{N,T,L}
    E::SMatrix{N,N,T,L}
    c::SVector{N,T}
end
@inline Base.:*(L::_Affine, K::_Affine) = _affine(L.E * K.E, L.E * K.c + L.c)

# z ↦ E·z + c
@inline _affine(E::SMatrix{N,N,<:Any,L}, c::SVector{N}) where {N,L} = _Affine{N,promote_type(eltype(E), eltype(c)),L}(E, c)

# --- The 2×2 exponential in closed form --------------------------------------------------------------
# With τ = tr(X)/2 and δ² = ((X₁₁ − X₂₂)/2)² + X₁₂·X₂₁, the eigenvalues are τ ± δ, and
# (Cayley–Hamilton)
#
#   exp(X) = e^τ·[cosh δ·I + (sinh δ/δ)·(X − τI)]
#
# For the longitudinal generator A − W (longitudinal.jl) the off-diagonals are both ≥ 0 (rates),
# so δ² ≥ 0 and the eigenvalues are real; δ² < 0 (complex eigenvalues) is taken too, by cos and
# sin, and δ² near 0 by the series of cosh and sinh(δ)/δ in δ², so a dual number passes through
# (no √ of 0) and nearly equal eigenvalues lose nothing. Equal to LinearAlgebra's `exp` to 2e-16
# (checked in Octave against `expm` on the lab's matrices, 2026-11-26; in the tests against `exp`
# on random matrices). The lab's MATLAB (yarnykh_pulseMT.m) took exponentials by `eig`, which has
# no method for dual numbers. Not StaticArrays' 2×2 `exp`, the same formula: it divides by δ, so
# near equal eigenvalues (a fit reaches them: PSR → 0, kmf ≈ R1obs − R1m) its error grows as
# eps/δ, 3e-3 in Float32 (bench/magnetizationtransfer/exp2x2_staticarrays.jl). Named for its size,
# as Julia names a matrix exponential `exp` (it was `_expm2`, MATLAB's `expm`, until 2026-12-01).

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
    return SMatrix{2,2}(e * (ch + sh * (a - τ)), e * (sh * c), e * (sh * b), e * (ch + sh * (d - τ)))
end

# --- The exponential of an affine generator: a pulse segment -------------------------------------------
# H·τ = [A b; 0 0], its last row zero (the constant coordinate), so every power of it is
# Xʲ = [Aʲ Aʲ⁻¹·b; 0 0] and exp(H·τ) = [exp(A) φ₁(A)·b; 0 1] (φ₁(A) = Σ Aʲ/(j + 1)!): Padé's
# approximant of exp computed on the pairs (4×4, 4-vector), `_Affine` (above), what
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
    # a generator that is not finite gives NaN, not an error, so one voxel cannot stop a dataset's
    # fit: an MT pulse exactly on resonance (B0 at its offset), where the super-Lorentzian, and so
    # the macromolecular pool's rate π·ω1²·g, is infinite
    if !isfinite(n)
        nan = (A[1] + b[1]) * NaN
        return _affine(SMatrix{4,4}(ntuple(_ -> nan, Val(16))), SVector{4}(ntuple(_ -> nan, Val(4))))
    end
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
