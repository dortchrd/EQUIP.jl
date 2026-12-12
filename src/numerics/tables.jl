# =================================================================================================
# Tables of functions EQUIP needs often and cannot write in closed form: made once, then read
#
#   _QuinticTable, _interp           one variable: quintic Hermite interpolation on a uniform grid
#   _chebcoefficients, _chebeval     two or three variables: a Chebyshev series (below)
#
# Ranges, for both: each table covers a range, stated with its accuracy above the table. Its user
# checks the plain value (`_plain`: a dual number does not change the branch) before reading, with
# `_intable` for a quintic table and on [−1, 1] for a Chebyshev series, and sends anything else
# (outside, NaN, Inf) to the function computed exactly or to its expansion: a table is never
# extrapolated and never raises an error. A quintic table must not be read outside its range: its
# reader takes the cell from x and does not check the index.
#
# One variable:
#
#   f(x) ≈ H0·fᵢ + h·H1·f′ᵢ + h²·H2·f″ᵢ + H3·fᵢ₊₁ + h·H4·f′ᵢ₊₁ + h²·H5·f″ᵢ₊₁
#
# on the cell [xᵢ, xᵢ₊₁] of a grid xᵢ = x₀ + i·h, t = (x − xᵢ)/h: the basis matches the value, the
# slope and the curvature at both ends, so the interpolant is twice continuously differentiable
# across the points (a fit's Jacobian and crlb's Hessians are smooth there), with an error of
# order h⁶·f⁽⁶⁾. For functions EQUIP needs often and cannot write in closed form, made once (when
# EQUIP is precompiled) from their exact values and two derivatives, and only read after: the
# Watson stick's kₗ(β) (models/diffusion/dispersion.jl), the super-Lorentzian lineshape's
# G(x) (models/magnetizationtransfer/rf.jl) and the Rician factor R(s) (models/rician.jl).
#
# EQUIP's own, not a package's (docs/design.md, item 30): DataInterpolations' QuinticHermiteSpline
# is the same method, but runs a fit's dual numbers through the basis, where this file's chain
# rule (below) keeps the interpolation in plain numbers; a cubic spline from the values alone
# misses the second derivatives crlb uses.
#
# Dual numbers (a fit's derivatives; crlb's nested ones) take the table's own chain rule: the
# value and the derivative at the plain value, then the partials, so the interpolation's
# arithmetic stays in plain numbers, not dual arithmetic through the basis. The tables are
# read-only: held in a struct with indexing and no assignment, so nothing in EQUIP can write them,
# and every thread reads them at once.
# =================================================================================================

# a vector that can be read and not written
struct _ReadOnly{T}
    v::Vector{T}
end

# read by index, and its length
Base.@propagate_inbounds Base.getindex(t::_ReadOnly, i::Int) = t.v[i]
Base.length(t::_ReadOnly) = length(t.v)

# The quintic Hermite basis on [0, 1]: each Hᵣ(t) = Σₖ cᵣₖ·tᵏ, k = 0 … 5
const _QUINTIC = ((1.0, 0.0, 0.0, -10.0, 15.0, -6.0),        # H0
                  (0.0, 1.0, 0.0, -6.0, 8.0, -3.0),          # H1
                  (0.0, 0.0, 0.5, -1.5, 1.5, -0.5),          # H2
                  (0.0, 0.0, 0.0, 10.0, -15.0, 6.0),         # H3
                  (0.0, 0.0, 0.0, -4.0, 7.0, -3.0),          # H4
                  (0.0, 0.0, 0.0, 0.5, -1.0, 0.5))           # H5

# dᵐHᵣ/dtᵐ at t: Σₖ cᵣₖ·k!/(k − m)!·t^(k−m), m known when compiling (Val), 0 past the fifth
@inline function _basisderiv(c, t, ::Val{m}) where {m}
    s = zero(t)
    @inbounds for k in 5:-1:m                                 # Horner in t
        s = s * t + c[k+1] * prod(ntuple(q -> k - q + 1, Val(m)); init = 1.0)
    end
    return s
end

# A table: f, f′ and f″ at xᵢ = x₀ + i·h, i = 0 … n − 1. Its values can be numbers or static
# vectors (the stick's 21 kₗ at once).
struct _QuinticTable{T}
    x0::Float64                 # the first point
    h::Float64                  # the spacing
    top::Float64                # the last point
    v::_ReadOnly{T}             # f at the points
    d1::_ReadOnly{T}            # f′
    d2::_ReadOnly{T}            # f″
end

# made from a function returning (f, f′, f″) at x, at n points
function _QuinticTable(f, x0, h, n)
    tab = [f(x0 + i * h) for i in 0:(n - 1)]
    top = Float64(x0) + (n - 1) * Float64(h)
    return _QuinticTable(Float64(x0), Float64(h), top, _ReadOnly(getindex.(tab, 1)),
                         _ReadOnly(getindex.(tab, 2)), _ReadOnly(getindex.(tab, 3)))
end

# x inside the table, from its first point up to, not at, its last (the cell's second point is
# read): false outside it and for NaN
@inline _intable(tab::_QuinticTable, x) = tab.x0 <= _plain(x) < tab.top

# The m-th derivative in x of the interpolant (m = 0: f itself) at a plain x in [x₀, the last
# point): the basis' m-th derivatives in t, over hᵐ. The caller checks the range (`_intable`).
@inline function _interp(tab::_QuinticTable, x::Real, ::Val{m}) where {m}
    y = (x - tab.x0) / tab.h
    i = unsafe_trunc(Int, y)
    t = y - i
    H = map(c -> _basisderiv(c, t, Val(m)), _QUINTIC)
    h, h2, s = tab.h, tab.h^2, inv(tab.h)^m
    v, d1, d2 = tab.v, tab.d1, tab.d2
    @inbounds return (s * H[1]) * v[i+1] + (s * h * H[2]) * d1[i+1] + (s * h2 * H[3]) * d2[i+1] +
                     (s * H[4]) * v[i+2] + (s * h * H[5]) * d1[i+2] + (s * h2 * H[6]) * d2[i+2]
end

# ... at a dual number: its value at the value, and its derivative times the partials, the
# chain rule written once. Recursive: the value of a nested dual is itself a dual. `map` takes
# the values one by one, whether a number or a static vector.
@inline function _interp(tab::_QuinticTable, x::Dual{T}, ::Val{m}) where {T,m}
    v, p = value(x), partials(x)
    a, d = _interp(tab, v, Val(m)), _interp(tab, v, Val(m + 1))
    return map((ai, di) -> Dual{T}(ai, di * p), a, d)
end

# f itself
@inline _interp(tab::_QuinticTable, x) = _interp(tab, x, Val(0))

# -------------------------------------------------------------------------------------------------
# Chebyshev series in a few variables
#
# For a smooth function of two or three variables a model tabulates once, when it is made (QMTMAMT's
# and QMTSledPike's Graham rate for the excitation, rf.jl; Sled & Pike's Sf, sledpike.jl):
#
#   f(u₁, u₂, ...) ≈ Σ c_ij... · T_i(u₁)·T_j(u₂)···,   each variable mapped to [−1, 1]
#
# the coefficients from f at the Chebyshev nodes (u = cos(π(k + ½)/(n + 1)), k = 0..n, the
# Gauss–Chebyshev rule's of the first kind), one discrete cosine sum per variable (Gauss–Chebyshev
# quadrature of f·Tᵢ, its weights π/(n + 1); the series then interpolates f at the nodes), read by
# Clenshaw's recurrence, one variable inside another, the first outermost: put the variables a fit
# holds fixed (maps, plain numbers) last, so the inner sums run in plain numbers and only the
# outermost in dual numbers. Not FastChebInterp's, which makes every coordinate a dual number and
# depends on FFTW, a GPL library (docs/design.md, item 30).
#
# The Bessel functions have their own Chebyshev series of one variable (numerics/bessel.jl): two
# series of one point summed in one loop, since they run at every observation of a Rician fit and
# every node of Bingham's quadrature (docs/decisions.md, 2026-12-11).

# the n + 1 nodes from FastGaussQuadrature (as the Gauss–Legendre rule's, numerics/quadrature.jl),
# reversed: the package's ascend, the coefficient sum below takes them descending, k = 0 first
# (u₀ = cos(π/(2(n + 1))) ≈ 1)
_chebnodes(n) = reverse(first(gausschebyshevt(n + 1)))

# a variable's range to [−1, 1], and back
_tounit(x, lo, hi) = (2 * x - lo - hi) / (hi - lo)          # [lo, hi] → [−1, 1]
_fromunit(u, lo, hi) = (lo + hi) / 2 + (hi - lo) / 2 * u    # and back

# The coefficients from f's values at the nodes, F[k₁+1, k₂+1, ...] (one dimension per variable):
# along each, cᵢ = (2/(n + 1))·Σₖ F(uₖ)·cos(iπ(k + ½)/(n + 1)), halved for i = 0
function _chebcoefficients(F::AbstractArray{<:Real})
    c = Array{Float64}(F)
    for d in 1:ndims(c)
        n = size(c, d) - 1
        W = [(i == 0 ? 0.5 : 1.0) * 2 / (n + 1) * cos(i * π * (k + 0.5) / (n + 1))
             for i in 0:n, k in 0:n]
        c = mapslices(v -> W * v, c; dims = d)
    end
    return c
end

# Σₖ f(k)·T_k(x), k = 0..n (Clenshaw's recurrence)
@inline function _clenshaw(f, x, n)
    b1 = b2 = zero(f(0) * x)
    for k in n:-1:1
        b1, b2 = 2x * b1 - b2 + f(k), b1
    end
    return x * b1 - b2 + f(0)
end

# The series at u = (x, y) or (x, y, z), each in [−1, 1], the first variable outermost: nested
# Clenshaw sums, one method per number of variables (two, Graham's table; three, Sled & Pike's).
# Written out, not by recursion over the variables: the compiler stops specializing a function
# that calls itself with growing arguments, and the 3-D sum then allocated in every fit. The
# degrees read once, not in each inner sum (121 of them in 3-D).
function _chebeval(c::AbstractMatrix, (x, y))
    n1, n2 = size(c, 1) - 1, size(c, 2) - 1
    return _clenshaw(i -> _clenshaw(j -> c[i + 1, j + 1], y, n2), x, n1)
end

# three variables
function _chebeval(c::AbstractArray{<:Real,3}, (x, y, z))
    n1, n2, n3 = size(c, 1) - 1, size(c, 2) - 1, size(c, 3) - 1
    return _clenshaw(i -> _clenshaw(j -> _clenshaw(k -> c[i + 1, j + 1, k + 1], z, n3), y, n2),
                     x, n1)
end
