# =================================================================================================
# QMTMAMT's segment exponential: EQUIP's _expaffine against StaticArrays' exp and ExponentialUtilities
#
#     julia --project=bench/gbloch bench/magnetizationtransfer/mamt_expu.jl     (about a minute)
#
# The question (the owner, 2026-12-01, on hand-written code against packages: "So you can't use
# exponential utilities on our affine matrices and just do in-place operations. Double check
# that."). One segment's exp(H·τ), H the two-pool generator [A b; 0 0] (5×5), for a 10-µT segment
# at 1 kHz and 25 µs (‖H·τ‖₁ 0.2, no squaring) and at 16 kHz and 352 µs (mamtsegments' length for
# a 25-ms pulse; ‖H·τ‖₁ 36, squarings); in Float64 (signals) and with the rates as dual numbers of
# 6 partials (a Jacobian's). Each method's time a call, its allocations a call, its largest error
# against LinearAlgebra's exp.
#
# Measured 2026-12-01 (ExponentialUtilities 1.38.0, StaticArrays 1.9.25, one thread), a call:
#                                       Float64 (25, 352 µs)   dual, 6 partials   allocations
#   EQUIP _expaffine                    183, 362 ns            1.6, 3.9 µs        none
#   StaticArrays exp (5×5)              345, 500 ns            3.2, 6.6 µs        none
#   ExponentialUtilities Higham2005,    658, 1171 ns           3.3, 7.4 µs        none; 96 bytes with
#     no balancing, in place                                                      dual numbers
#   the same, balancing (its default)   1070, 1610 ns          4.1, 7.8 µs        288; 624 bytes
#   ExponentialUtilities Generic        666-2372 ns            7.0-13.3 µs        none static; 1-6 kB in place
# All within 1.4e-15 of LinearAlgebra's exp (Generic 8e-15). So ExponentialUtilities does work on
# these matrices, in place and with dual numbers; but on a 5×5 it is no faster than StaticArrays'
# exp, which EQUIP already has, and with dual numbers it allocates (fit!'s allocation checks would
# fail). _expaffine is 1.7-2.0× faster than either with dual numbers, 2-3.6× in Float64; the
# exponentials are 73% of a QMTMAMT fit. (ExponentialUtilities 1.31, before updating: 2.3-3.3 µs
# in place in Float64, 96 bytes.) Kept: _expaffine. Were it dropped, StaticArrays' exp is the
# fallback, not ExponentialUtilities (test/unit/models.jl already tests the one against the other).
# =================================================================================================

using EQUIP, StaticArrays, ForwardDiff, ExponentialUtilities, BenchmarkTools, LinearAlgebra, Printf
using ForwardDiff: Dual, value
const gen = EQUIP._twopoolgenerator
D(v, i) = Dual{:t}(v, ntuple(j -> float(j == i), 6))           # a rate as a dual number, 6 partials (a Jacobian's)
rates(T) = T === Float64 ? (R2f = 25.0, R1f = 1.0, kfm = 3.0, kmf = 20.0, R1m = 1.0, PSR = 0.15) :
           (R2f = D(25.0, 1), R1f = D(1.0, 2), kfm = D(3.0, 3), kmf = D(20.0, 4), R1m = D(1.0, 5), PSR = D(0.15, 6))
ω1, W = 2675.0, 200.0                                           # 10 µT; the bound pool's rate (1/s)
ours(X) = EQUIP._expaffine(X[SOneTo(4), SOneTo(4)], X[SOneTo(4), 5])
function inplace!(M, X, method, cache)                          # copy the generator in, exponentiate in place
    copyto!(M, X)
    return exponential!(M, method, cache)                       # its result (the generic method returns a new one)
end
allocs(f) = (f(); @allocated f())
for T in (Float64, Dual), (τ, Δ) in ((25e-6, 1e3), (352e-6, 16e3))
    X = gen(ω1, 0.0, 2π * Δ, W, rates(T)) * τ
    Xp = map(value, X)
    ref = exp(Matrix(Xp))
    err(E) = maximum(abs, map(value, Matrix(E)) .- ref)
    @printf("\n%s, τ = %.0f µs, Δ = %.0f Hz (‖H·τ‖₁ = %.1f)\n", T === Float64 ? "Float64" : "dual (6 partials)", 1e6τ, Δ, opnorm(Matrix(Xp), 1))
    G = ours(X)
    Eours = vcat(hcat(G.E, G.c), SMatrix{1,5}(0, 0, 0, 0, 1))
    @printf("  %-44s %8.0f ns  %6d bytes  error %.1e\n", "EQUIP _expaffine (static, the pair)", 1e9 * @belapsed(ours($X)), allocs(() -> ours(X)), err(Eours))
    @printf("  %-44s %8.0f ns  %6d bytes  error %.1e\n", "StaticArrays exp (static 5×5)", 1e9 * @belapsed(exp($X)), allocs(() -> exp(X)), err(exp(X)))
    for (name, method) in (("ExponentialUtilities Higham2005, in place", ExpMethodHigham2005()),
                           ("ExponentialUtilities Higham2005(false)", ExpMethodHigham2005(false)),
                           ("ExponentialUtilities Generic, in place", ExpMethodGeneric()))
        M = Matrix(X)
        try
            cache = ExponentialUtilities.alloc_mem(M, method)
            E = inplace!(M, X, method, cache)
            @printf("  %-44s %8.0f ns  %6d bytes  error %.1e\n", name, 1e9 * @belapsed(inplace!($M, $X, $method, $cache)),
                    allocs(() -> inplace!(M, X, method, cache)), err(E))
        catch e
            @printf("  %-44s fails: %s\n", name, first(split(sprint(showerror, e), '\n')))
        end
    end
    try
        g(X) = exponential!(X, ExpMethodGeneric())
        @printf("  %-44s %8.0f ns  %6d bytes  error %.1e\n", "ExponentialUtilities Generic (static 5×5)", 1e9 * @belapsed($g($X)),
                allocs(() -> g(X)), err(g(X)))
    catch e
        @printf("  %-44s fails: %s\n", "Generic (static)", first(split(sprint(showerror, e), '\n')))
    end
end
