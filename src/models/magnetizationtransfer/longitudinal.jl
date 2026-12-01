# =================================================================================================
# The two pools' longitudinal magnetizations between RF pulses: relaxation, exchange and constant
# saturation on (Mzf, Mzm), in closed form; the operators the MT models' sequences share (the
# physics written once: CLAUDE.md, Style). The RF
# pulses themselves, with the free pool's transverse magnetization: blochmcconnell.jl.
#
#   - free recovery and constant saturation: the 2×2 matrix exponential in closed form, `_exp2x2`
#     (src/numerics/matrixexp.jl; QMTYarnykh, QMTSledPike, QMTMAMT; QMTSIR writes the same biexponential inline, in its R1±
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
# (W = 0: Mss = M0, free recovery). E by `_exp2x2`, the 2×2 exponential in closed form
# (src/numerics/matrixexp.jl).
# =================================================================================================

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
# Each matrix is held as its pair (E, c), `_Affine` (src/numerics/matrixexp.jl), whose `*`
# multiplies two as their matrices do.

# relaxation and exchange for a time t: free (toward M0), or under constant saturation W =
# diag(Wf, Wm) (toward its steady state Mss = (W − A)⁻¹·R1·M0, `r` = R1·M0): z ↦ E·z + (I − E)·Mss
@inline _relax(A, M0, t) = (E = _exp2x2(A * t); _affine(E, (I - E) * M0))
@inline _saturate(A, W, r, t) = (E = _exp2x2((A - W) * t); _affine(E, (I - E) * ((W - A) \ r)))

# an instantaneous pulse: Mzf ↦ a·Mzf, Mzm ↦ b·Mzm (an excitation, cos α and Sm; Sled & Pike's Sf)
@inline _scale(a, b) = (z = zero(a * b); _affine(SMatrix{2,2}(a, z, z, b), SVector(z, z)))

# a pulse's map from a spoiled state (to Mx, My, Mzf, Mzm: 4×3, blochmcconnell.jl's `_pulsemap`),
# its transverse magnetization then spoiled
@inline _spoiled(X) = _affine(SMatrix{2,2}(X[3, 1], X[4, 1], X[3, 2], X[4, 2]), SVector(X[3, 3], X[4, 3]))

# the steady state of a TR's map L, just before its first operation: z = (I − P)⁻¹·b
@inline _steadystate(L::_Affine) = (I - L.E) \ L.c
