# =================================================================================================
# The 2×2 longitudinal exponential: EQUIP's _exp2x2 (named _expm2 until 2026-12-01) against
# StaticArrays' exp, near equal eigenvalues
#
#     julia --project=test bench/magnetizationtransfer/exp2x2_staticarrays.jl     (seconds)
#
# The question (the owner, 2026-12-01: "Did you also suggest getting rid of _expm2? If so, do
# that"): StaticArrays' 2×2 exp is the same Cayley–Hamilton formula, equal to ours to 4.6e-16 on
# a thousand tissue matrices and about 20% faster (12 against 15 ns), dual numbers too. But it
# divides by δ, half the eigenvalues' gap, and subtracts e^(m+δ) − e^(m−δ), so its error grows as
# eps/δ when the two eigenvalues nearly meet; ours takes cosh δ and sinh(δ)/δ by their series in
# δ² there. Measured against BigFloat (256 bits):
#   - X = [−1 0.5; 0 −1+2δ]: ours at rounding (≤ 3e-16) for every δ; StaticArrays' 8.1e-15 at
#     δ = 1e-3, 1.9e-12 at 1e-5, 2.9e-11 at 1e-7, 3.4e-8 at 1e-9 (exactly equal: its own branch, exact)
#   - a fit's corner: free recovery (tr 16 ms) with PSR → 0 (its lower bound, a voxel without MT),
#     R1f → R1obs = 1.2, R1m = 1 and kmf = 0.2 + ε, where the diagonals meet: Float64 1.0e-13 at
#     ε = 1e-4, 1.1e-11 at 1e-6; Float32 4.1e-5 and 3.2e-3, against ours' rounding (≤ 6e-8)
# Kept: _expm2, since renamed _exp2x2 (src/models/magnetizationtransfer/blochmcconnell.jl). Its 3 ns are nothing in a signal; 3e-3 of a Float32 fit's recovery is not.
# =================================================================================================

using EQUIP, StaticArrays, Printf
setprecision(BigFloat, 256)
# exp(X) exactly (Cayley–Hamilton in BigFloat): e^τ·[cosh δ·I + (sinh δ/δ)(X − τI)]
function exact(X)
    a, c, b, d = big.(X)
    τ = (a + d) / 2; q = ((a - d) / 2)^2 + b * c
    δ = sqrt(complex(q)); ch = real(cosh(δ)); sh = iszero(δ) ? one(a) : real(sinh(δ) / δ)
    e = exp(τ)
    return [e * (ch + sh * (a - τ)) e * sh * b; e * sh * c e * (ch + sh * (d - τ))]
end
println("relative error against BigFloat, eigenvalues 2δ apart (X = [−1  0.5; 0  −1 + 2δ], one TR's scale):")
for δ in (1e-1, 1e-3, 1e-5, 1e-7, 1e-9, 0.0)
    X = SMatrix{2,2}(-1.0, 0.0, 0.5, -1.0 + 2δ)
    E = exact(X)
    r(M) = Float64(maximum(abs.(big.(Matrix(M)) .- E)) / maximum(abs.(E)))
    @printf("  δ = %-6g  ours %.1e   StaticArrays %.1e\n", δ, r(EQUIP._exp2x2(X)), r(exp(X)))
end

# Can a fit reach it? Free recovery, A = [−(R1f + kfm)  kmf; kfm  −(R1m + kmf)]: equal diagonals
# and kfm·kmf ≈ 0 when PSR → 0 (its lower bound, a voxel without MT) and R1f + kfm ≈ R1m + kmf,
# e.g. R1obs = 1.2 (R1f → R1obs as PSR → 0), R1m = 1 (the convention), kmf near 0.2 /s
println("\nfree recovery over tr = 16 ms, R1f = 1.2, R1m = 1, PSR = 0 (kfm = 0), kmf = 0.2 + ε; relative error:")
for ε in (1e-2, 1e-4, 1e-6), T in (Float64, Float32)
    kmf = 0.2 + ε
    A = SMatrix{2,2}(-1.2, 0.0, kmf, -(1.0 + kmf))
    X = T.(A * 0.016)
    E = exact(Float64.(X))
    r(M) = Float64(maximum(abs.(big.(Float64.(Matrix(M))) .- E)) / maximum(abs.(E)))
    @printf("  ε = %-6g %-8s ours %.1e   StaticArrays %.1e\n", ε, T, r(EQUIP._exp2x2(X)), r(exp(X)))
end
