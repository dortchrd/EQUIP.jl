# =================================================================================================
# inner: EQUIP's dot product
#
#   inner(a, b) = a[1]·b[1] + a[2]·b[2] + … + a[N]·b[N], summed in that order
#
# Every dot product in EQUIP's code is written `inner(a, b)`: a gradient direction's cosine with a
# fiber, g·n; gᵀDg and DKI's kurtosis term, weights against the model's parameters; the solver's
# predicted decrease; crlb's sums. Not LinearAlgebra's `⋅` (StaticArrays' method, for static
# vectors), which (docs/design.md, item 30):
#   - calls LinearAlgebra's scalar `dot` once per term, a function not marked @inline, which the
#     compiler declines to inline for dual numbers of many partials (a DKI fit's 22; crlb's nested
#     duals): each term a call returning a large struct through memory;
#   - reorders its sum (@simd), so its last bits depend on the vector width, and differ between
#     machines; and on dual numbers it vectorizes across terms, the wrong way for them.
# Here the products are inlined (ForwardDiff's are), there is one accumulator, and the terms are
# summed in order: the same bits on every machine, nothing allocated, and one product alive at a
# time (an unrolled sum holds all of them, which costs most on the largest nested duals).
# =================================================================================================

"""
    inner(a, b)

The dot product a₁b₁ + a₂b₂ + … + a_N·b_N, summed in that order: EQUIP's, which its models and
routines use (a gradient direction's cosine with a fiber, `ξ = inner(g[j], n)`; gᵀDg as weights
against the tensor's elements). For static vectors (`SVector`, the form of every direction and
weight vector in EQUIP) of any number type (plain, or the dual numbers of a fit's derivatives
and crlb's second derivatives): inlined, one accumulator, nothing allocated, the same result on
every machine. Faster than LinearAlgebra's `⋅` on dual numbers of many partials, which it calls
one term at a time (docs/design.md, item 30); `⋅` gives the same value to the last bits or so
(EQUIP does not export it: a model that uses it loads LinearAlgebra). Other arrays (a `Vector`)
go to LinearAlgebra's `dot`.

```julia
using EQUIP: fiberdirection, inner   # public, not exported

n = fiberdirection(0.7, 0.3)
g = uniformdirections(30)
ξ = inner.(g, Ref(n))              # each gradient direction against the fiber
```
"""
@inline function inner(a::StaticVector{N}, b::StaticVector{N}) where {N}
    s = a[1] * b[1]                     # empty vectors have no physics: a BoundsError, not a zero
    @inbounds for j in 2:N
        s += a[j] * b[j]
    end
    return s
end

# any other array: LinearAlgebra's (BLAS for long vectors of floats; static vectors of different
# lengths come here too, and its DimensionMismatch says so)
inner(a, b) = LinearAlgebra.dot(a, b)
