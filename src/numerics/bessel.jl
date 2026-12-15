# =================================================================================================
# The scaled modified Bessel functions of the first kind, orders 0 and 1, for x ≥ 0
#
#   _i01e(x)    (e^(−x)·I₀(x), e^(−x)·I₁(x)), as SpecialFunctions' (besselix(0, x), besselix(1, x))
#
# Scaled, so that they stay finite where I₀ and I₁ overflow (both grow as eˣ). Needed at every
# observation or quadrature node: Rician noise (its mean, models/rician.jl; the likelihood's
# I₁/I₀, fit/rician.jl) and the dispersed stick's integral around the fiber, 2π·I₀ (Bingham's,
# and Watson's at high b·D; models/diffusion/dispersion.jl).
#
# Not SpecialFunctions' `besselix`, which calls the AMOS Fortran library and on dual numbers (a
# fit's derivatives) differentiates through more calls: a fit of the Rician mean spent nearly all
# its time there (docs/design.md, tier 2, "Step 1, measured"). So here:
#   - they are Chebyshev series, fitted when EQUIP is precompiled to `besselix` itself (no
#     constants typed in: the method of Cephes and SciPy's i0e and i1e), equal to it within
#     3e-14 (relative, x from 0 to 10⁶; tested);
#   - on dual numbers they follow their exact derivatives, d/dx[e^(−x)I₀] = e^(−x)(I₁ − I₀) and
#     d/dx[e^(−x)I₁] = e^(−x)(I₀ − I₁ − I₁/x) (from I₀′ = I₁, I₁′ = I₀ − I₁/x), computed from the
#     same two values, so a dual number costs one evaluation, at any nesting (crlb's Hessians).
#     As x grows the two values approach each other, so their derivatives, made from differences,
#     lose digits: relative error about 1e-15·x in the first, 1e-15·x² in the second (3e-10 and
#     1e-4 at x = 2.5e5). Their one user there, the Rician mean (up to x = 2.5e5, where it
#     switches to its expansion), has the same difference with both signs, so its own derivatives
#     keep to about 1e-10 (tested).
#
# Their own Chebyshev code, not tables.jl's: the two series of one point summed in one loop, where
# tables.jl's sum takes one series at a time (docs/decisions.md, 2026-12-11).
# =================================================================================================

# Chebyshev coefficients of f on [−1, 1] from its values at n Chebyshev points: interpolation,
# which for a smooth f converges as fast as the best polynomial of that degree (Trefethen,
# Approximation Theory and Approximation Practice, SIAM 2013, ch. 4). Run while EQUIP is
# precompiled; the coefficients are then constants of the package.
function _chebcoeffs(f, n)
    θ = [π * (j + 0.5) / n for j in 0:n-1]
    fx = f.(cos.(θ))
    c = [2 / n * sum(fx[j+1] * cos(k * θ[j+1]) for j in 0:n-1) for k in 0:n-1]
    c[1] /= 2
    return Tuple(c)
end

# Two Chebyshev series at one point t ∈ [−1, 1], by Clenshaw's recurrence, in one loop.
@inline function _clenshaw2(a::NTuple{N,Float64}, b::NTuple{N,Float64}, t::Float64) where {N}
    a1, a2, b1, b2 = 0.0, 0.0, 0.0, 0.0
    t2 = 2t
    @inbounds for k in N:-1:2
        a1, a2 = muladd(t2, a1, -a2) + a[k], a1
        b1, b2 = muladd(t2, b1, -b2) + b[k], b1
    end
    return muladd(t, a1, -a2) + a[1], muladd(t, b1, -b2) + b[1]
end

# x ∈ [0, 8] as t = x/4 − 1, with I₁ as e^(−x)·I₁(x)/x (so that it is accurate relative to its
# size near 0, where I₁ ≈ x/2); x ∈ [8, ∞) as t = 16/x − 1, with √x·e^(−x)·I(x), which tends to
# 1/√(2π). 26 and 24 terms: more give no better agreement.
const _I0E_LO = _chebcoeffs(t -> besselix(0, 4(t + 1)), 26)
const _I1E_LO = _chebcoeffs(t -> (x = 4(t + 1); besselix(1, x) / x), 26)
const _I0E_HI = _chebcoeffs(t -> (x = 16 / (t + 1); sqrt(x) * besselix(0, x)), 24)
const _I1E_HI = _chebcoeffs(t -> (x = 16 / (t + 1); sqrt(x) * besselix(1, x)), 24)

# (e^(−x)·I₀(x), e^(−x)·I₁(x)) for x ≥ 0; as SpecialFunctions' (besselix(0, x), besselix(1, x)).
# Computed in Float64 and returned in x's precision, as SpecialFunctions does for Float32, so a
# Float32 value is the series' rounded.
function _i01e(x::Real)
    x < 0 && throw(DomainError(x, "the scaled Bessel functions are used here for x ≥ 0 only"))
    T = typeof(float(x))
    z = Float64(x)
    if z <= 8
        p, q = _clenshaw2(_I0E_LO, _I1E_LO, z / 4 - 1)
        return T(p), T(z * q)
    end
    p, q = _clenshaw2(_I0E_HI, _I1E_HI, 16 / z - 1)
    s = 1 / sqrt(z)
    return T(s * p), T(s * q)
end

# On a dual number (ForwardDiff): the values at its value, and the exact derivatives above times
# its partials. Its value may itself be a dual number (nested, for second derivatives): the same
# method then runs on it. r = e^(−x)·I₁(x)/x below x = 1e-3 from its series (`_i1overxseries`):
# right at x = 0 (1/2), and its derivative right there and just above, where the derivative of
# i1/x would take the difference of two numbers near 1/2 over x (dispersion.jl's Bingham moments
# write the same ratio the same way).
function _i01e(x::Dual{Tag}) where {Tag}
    v = value(x)
    i0, i1 = _i01e(v)
    r = _plain(v) < 1e-3 ? _i1overxseries(v) : i1 / v
    p = partials(x)
    return Dual{Tag}(i0, (i1 - i0) * p), Dual{Tag}(i1, (i0 - i1 - r) * p)
end

# e^(−x)·I₁(x)/x near 0 from its series, e^(−x)·(1/2 + x²/16 + x⁴/384). Its own function, never
# inlined: written into `_i01e` above, the rarely taken branch kept that method from being
# inlined into a fit's loop, and fits of the Rician mean took twice as long (docs/decisions.md,
# 2026-12-15).
@noinline _i1overxseries(v) = exp(-v) * (one(v) / 2 + v^2 / 16 + v^4 / 384)
