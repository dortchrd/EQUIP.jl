# Can an @inline make LinearAlgebra's ⋅ as fast as `inner` on dual numbers? (docs/design.md, item 30)
#   julia --project=bench bench/dot/inline.jl          (under a minute)
#
# The owner (2026-12-01): "it's just doing a multiply add", then "You can't just put an @inline
# around the standard dot?". StaticArrays' ⋅ is `_vecdot` (StaticArrays 1.9.25, src/linalg.jl):
#     ret = product(za, zb) + product(za, zb)               (two products of zeros)
#     @inbounds @simd for j = 1:prod(S); ret += product(a[j], b[j]); end
# with `product` LinearAlgebra's scalar `dot(x::Number, y::Number) = conj(x) * y`, not marked
# @inline. Measured here, at length 15, plain weights against x (Float64, duals of 5 and 22
# partials): ⋅ with a call-site @inline; and StaticArrays' loop copied four ways, the product a
# call (the scalar dot) or inlined, with and without @simd.
#
# Measured 2026-12-01 (Julia 1.13.3, StaticArrays 1.9.25, ForwardDiff 1.5.0), ns a dot:
#                         ⋅      @inline ⋅   call+@simd  call  inlined+@simd  inlined  inner
#   Float64              3.9      3.9          3.9       4.2       3.9         4.2     5.0
#   dual, 5 partials    24.9     24.9         24.9       9.0      24.9         9.0     9.1
#   dual, 22 partials   94.5     92.2         90.0      90.0     137.8        28.7    28.1
# - A call-site @inline does nothing: it reaches the call it is written on, ⋅ itself, not the
#   scalar dot calls inside StaticArrays' loop (still in the optimized code).
# - Two things slow ⋅ on dual numbers, and an @inline fixes one: the scalar dot left a call at 22
#   partials (each term's 23 numbers returned through memory), and `@simd`, which lets the compiler
#   reorder the sum across terms, the right direction to vectorize for Float64 (four terms to a
#   register) and the wrong one for a dual, whose 23 numbers already fill the registers (several
#   partial sums of whole duals at once). With the product inlined but @simd kept, 22 partials get
#   slower still (138 ns: a second fix needed); at 5 partials the scalar dot is inlined already
#   and @simd alone costs 2.8× at this length. Inlined and without @simd: inner's speed. The zero
#   start term costs nothing measurable (bench/dot/dot.jl's ordered loop and this one agree).
# - So upstream, StaticArrays' `_vecdot` would need both: the product inlined (an @inline at its
#   call site) and @simd kept for plain floats only.

using EQUIP, StaticArrays, ForwardDiff, LinearAlgebra, BenchmarkTools, Printf, InteractiveUtils
using EQUIP: inner
using ForwardDiff: Dual
d(v, n) = Dual{:t}(v, ntuple(i -> v / i, n))
plain(a, b) = a ⋅ b
callsite(a, b) = @inline a ⋅ b
# calls left in the optimized code, by name
function calls(f, a, b)
    ci = first(code_typed(f, (typeof(a), typeof(b)); optimize = true)).first
    names = [string(st.args[1] isa Core.MethodInstance ? st.args[1].def.name : st.args[1].def.def.name)
             for st in ci.code if st isa Expr && st.head === :invoke]
    return isempty(names) ? "none" : join(unique(names), ", ")
end
# StaticArrays' loop, copied: the product a call (LinearAlgebra's scalar dot) or inlined, ± @simd
@inline function vd(a, b, prod, ::Val{simd}) where {simd}
    ret = prod(zero(a[1]), zero(b[1])) + prod(zero(a[1]), zero(b[1]))
    if simd
        @inbounds @simd for j in eachindex(a)
            ret += prod(a[j], b[j])
        end
    else
        @inbounds for j in eachindex(a)
            ret += prod(a[j], b[j])
        end
    end
    return ret
end
@inline mul(a, b) = a * b
for (label, n) in (("Float64", 0), ("dual, 5 partials", 5), ("dual, 22 partials", 22))
    w = SVector{15}(rand(15))
    x = n == 0 ? SVector{15}(rand(15)) : SVector{15}(d.(rand(15), n))
    t(f) = 1e9 * @belapsed($f($w, $x))
    tv(prod, s) = 1e9 * @belapsed(vd($w, $x, $prod, $(Val(s))))
    @printf("%-18s ⋅ %.1f (calls left: %s), @inline ⋅ %.1f (%s) | loop: call+@simd %.1f, call %.1f, inlined+@simd %.1f, inlined %.1f | inner %.1f ns\n",
            label, t(plain), calls(plain, w, x), t(callsite), calls(callsite, w, x),
            tv(dot, true), tv(dot, false), tv(mul, true), tv(mul, false), t(inner))
end
