# =================================================================================================
# The two pools' longitudinal magnetizations between RF pulses: relaxation, exchange and constant
# saturation on (Mzf, Mzm), in closed form; the operators the MT models' sequences share (the
# physics written once: CLAUDE.md, Style). The RF
# pulses themselves, with the free pool's transverse magnetization: blochmcconnell.jl.
#
#   - free recovery and constant saturation: the 2×2 matrix exponential in closed form, `_expm2`
#     (QMTYarnykh, QMTSledPike, QMTMAMT; QMTSIR writes the same biexponential inline, in its R1±
#     form, 3-4× faster for its closed form: bench/magnetizationtransfer/mamt_excitation.jl's notes, design.md item 6)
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
# `eig`, which has no method for dual numbers. Not StaticArrays' 2×2 `exp`, the same formula: it
# divides by δ, so near equal eigenvalues (a fit reaches them: PSR → 0, kmf ≈ R1obs − R1m) its
# error grows as eps/δ, 3e-3 in Float32 (bench/magnetizationtransfer/expm2_staticarrays.jl).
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

# --- A TR's operations on the longitudinal state, as 3×3 matrices -----------------------------------
# Between pulses, and through a pulse once its transverse magnetization is spoiled, each operation
# on z = (Mzf, Mzm) is affine, z ↦ E·z + c. With 1 as a third coordinate it is one 3×3 matrix,
#
#   [E c]
#   [0 1]
#
# so a TR's operations compose by multiplication, in the order played (the last on the left), and
# its steady state is the fixed point of their product L = [P b; 0 1]: z = P·z + b, so
# z = (I − P)⁻¹·b. Shared by the pulsed models' sequences (QMTYarnykh, QMTSledPike, QMTMAMT), each
# then written as its operators' product, read right to left as the TR is played.
#
# Each matrix is held as its pair (E, c), without the constant last row, and `*` multiplies two
# as their matrices do: [E c; 0 1]·[F d; 0 1] = [E·F E·d + c; 0 1]. The full 3×3 products, which
# multiply that row's zeros too (dual numbers in a Jacobian, as costly as the rest), made
# Yarnykh's signal 24% slower and Sled & Pike's Jacobian 15% (design.md item 6, the MT code audit).
# The same pair holds a pulse segment's map of (Mx, My, Mzf, Mzm), N = 4 (blochmcconnell.jl).
struct _Affine{N,T,L}
    E::SMatrix{N,N,T,L}
    c::SVector{N,T}
end
@inline Base.:*(L::_Affine, K::_Affine) = _affine(L.E * K.E, L.E * K.c + L.c)

# z ↦ E·z + c
@inline _affine(E::SMatrix{N,N,<:Any,L}, c::SVector{N}) where {N,L} = _Affine{N,promote_type(eltype(E), eltype(c)),L}(E, c)

# relaxation and exchange for a time t: free (toward M0), or under constant saturation W =
# diag(Wf, Wm) (toward its steady state Mss = (W − A)⁻¹·R1·M0, `r` = R1·M0): z ↦ E·z + (I − E)·Mss
@inline _relax(A, M0, t) = (E = _expm2(A * t); _affine(E, (I - E) * M0))
@inline _saturate(A, W, r, t) = (E = _expm2((A - W) * t); _affine(E, (I - E) * ((W - A) \ r)))

# an instantaneous pulse: Mzf ↦ a·Mzf, Mzm ↦ b·Mzm (an excitation, cos α and Sm; Sled & Pike's Sf)
@inline _scale(a, b) = (z = zero(a * b); _affine(SMatrix{2,2}(a, z, z, b), SVector(z, z)))

# a pulse's map from a spoiled state (to Mx, My, Mzf, Mzm: 4×3, blochmcconnell.jl's `_pulsemap`),
# its transverse magnetization then spoiled
@inline _spoiled(X) = _affine(SMatrix{2,2}(X[3, 1], X[4, 1], X[3, 2], X[4, 2]), SVector(X[3, 3], X[4, 3]))

# the steady state of a TR's map L, just before its first operation: z = (I − P)⁻¹·b
@inline _steadystate(L::_Affine) = (I - L.E) \ L.c
