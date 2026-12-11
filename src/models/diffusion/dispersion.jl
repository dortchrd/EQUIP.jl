# =================================================================================================
# Dispersed views: a compartment's signal averaged over a distribution of fiber directions
#
#   w = watson(κ, μ)                   Watson's distribution: W(n) ∝ exp(κ·(μ·n)²), about the axis μ
#   B = bingham(κ, β, μ, μβ)           Bingham's: B(n) ∝ exp(κ·(μ·n)² + β·(μβ·n)²), 0 ≤ β ≤ κ,
#                                      Watson's spread further toward μβ
#
#   stick(b, D, w(g))                  the stick's signal averaged over W, along the gradient
#                                      direction g
#   zeppelin(b, D∥, D⊥, w(g))          the zeppelin's, likewise: exp(−b·D⊥)·stick(b, D∥ − D⊥, w(g))
#   tensoraverage(b, D∥, D⊥, w(g))     the signal of the zeppelin's tensor averaged over W
#   w(ξ)                               the view from the cosine ξ = g·μ itself (w = watson(κ) or
#                                      watson(κ, μ)): one fixed angle, or a cosine the model has
#   B(g) in place of w(g)              the same over B
#
# A compartment's view (compartments.jl) says which directions its signal is seen along: one
# direction (the cosine ξ), every direction equally (`powder`, the spherical mean), or here a
# distribution of fiber directions about an axis, seen along the gradient direction g. The three
# are one family: one direction is Watson at κ → ∞, powder is Watson at κ = 0, and Watson is
# Bingham at β = 0 (the tests check the three).
#
# A view averages the compartment's signal, as the spherical mean does: a voxel's signal is the
# sum of its fibers'. `tensoraverage` averages the zeppelin's diffusion tensor instead and gives
# that tensor's signal (Zhang et al., NeuroImage 2012, Eq. 5: NODDI's extra-neurite space), the
# limit where each water molecule samples many fiber directions within the diffusion time. Over W
# the averaged tensor is again a zeppelin along μ (`watsontensor`); over B it has three
# eigenvalues (`binghamtensor`).
#
# The dispersed stick, A(ξ) = ∫ W(n)·exp(−b·D·(g·n)²) dn, is computed (each step explained where it
# is done, below):
#   - Watson, b·D up to 12.75: a series in Legendre polynomials (Funk–Hecke), from the
#     distribution's coefficients, made once per voxel, and the stick's, tabulated once in b·D;
#   - Watson above 12.75, and Bingham: a one-dimensional quadrature, the azimuth integrated
#     exactly.
# Both checked against a two-dimensional quadrature over the sphere (2e-8), for κ up to 64
# (NODDI's ODI ≥ 0.01), where the series' coefficients are accurate.
#
# The distribution is made once per voxel, a view once per image: in an `@mrimodel` model, the
# distribution in an `@hoist` line.
# =================================================================================================

# =================================================================================================
# Watson
# =================================================================================================

"""
    watson(κ, μ)
    watson(κ)

The Watson distribution of fiber directions, W(n) ∝ exp(κ·(μ·n)²) about the axis μ (a unit
vector, `fiberdirection(θ, φ)`; κ ≥ 0: 0 is isotropic, a large κ concentrated about μ; NODDI's
ODI = (2/π)·arctan(1/κ)), as a compartment's view: `w = watson(κ, μ)` once per voxel, then
`stick(b, D, w(g))` and `zeppelin(b, D∥, D⊥, w(g))` for an image with gradient direction g (a
model's `g[j]`): the compartment's signal averaged over the distribution, as
[`bingham`](@ref)'s view is used ([`tensoraverage`](@ref) takes the same view: the zeppelin's
tensor averaged instead). The average depends on the cosine ξ = g·μ alone (the
distribution is symmetric about μ), which `w(g)` makes; `w(ξ)`, a number, is the same view from
the cosine itself (one fixed angle, or a cosine the model has made already), and `watson(κ)`,
without an axis, takes only cosines. Accurate to 2e-8 for κ up to 64.

```julia
μ = fiberdirection(0.7, 0.3)
g = fiberdirection(1.2, 0.0)             # an image's gradient direction
w = watson(5.0, μ)                       # about μ
stick(1000.0, 1.7e-3, w(g))              # the dispersed stick along the gradient direction g
stick(1000.0, 1.7e-3, w(0.8))            # ... along a gradient at cosine 0.8 to μ
stick(1000.0, 1.7e-3, watson(0.0)(0.8))  # = stick(1000.0, 1.7e-3, powder): κ = 0 is isotropic
```
"""
function watson end

# The series' length (below): l even, to 40, so 21 coefficients, which the distribution holds
const _WATSON_L = 40
const _WATSON_NL = _WATSON_L ÷ 2 + 1

# The distribution, made once per voxel: κ, its coefficients wₗ/w₀ (l even to 40), τ = ⟨(μ·n)²⟩
# (the averaged tensor's) and the axis μ (`nothing` for `watson(κ)`, which takes cosines only)
struct Watson{T,R,M}
    κ::T
    w::SVector{_WATSON_NL,R}          # (R may be wider than T: Float64 nodes in a Float32 fit)
    τ::T
    μ::M
end

# A view: the distribution, and the cosine between the gradient and its axis
struct WatsonView{W<:Watson,X}
    dist::W
    ξ::X
end

# From the cosine itself (a number: a dual one too), or from the gradient direction g (an
# SVector{3}, a model's g[j]), its cosine with the axis made here
@inline (w::Watson)(ξ::Real) = WatsonView(w, ξ)
@inline (w::Watson)(g::StaticVector{3}) = WatsonView(w, inner(g, _watsonaxis(w)))

# The axis; without one, an error that says how to give it
@inline _watsonaxis(w::Watson) = w.μ
@noinline _watsonaxis(::Watson{T,R,Nothing}) where {T,R} =
    throw(ArgumentError("this Watson distribution has no axis: make it with `watson(κ, μ)` to " *
                        "give it gradient directions, or give it the cosine ξ = inner(g, μ)"))

# The distribution from κ alone (cosines only), or from κ and the axis μ
@inline watson(κ) = Watson(κ, _watsoncoeffs(κ), _watsoncos2(κ), nothing)
@inline watson(κ, μ) = Watson(κ, _watsoncoeffs(κ), _watsoncos2(κ), SVector{3}(μ[1], μ[2], μ[3]))

# The stick averaged over W: 1 at b = 0; by the series up to β = b·D = 12.75, by the quadrature
# above (the sections below)
@inline function stick(b, D, v::WatsonView)
    w, ξ = v.dist, v.ξ
    β = b * D
    iszero(b) && return one(ξ * β * first(w.w))
    abs(β) <= _WATSON_βMAX && return _jacobisum(_shellcoeffs(β, w.w), 2ξ^2 - 1)
    return _watsonstick(β, ξ, w.κ) / _watsonnorm(w.κ)
end

# The zeppelin averaged over W: every direction sees D⊥, the excess D∥ − D⊥ is a stick's
@inline zeppelin(b, Dpar, Dperp, v::WatsonView) = exp(-b * Dperp) * stick(b, Dpar - Dperp, v)

"""
    watsontensor(D∥, D⊥, w) -> (D∥ₑ, D⊥ₑ)

A zeppelin's diffusion tensor averaged over the Watson distribution `w` ([`watson`](@ref)): again a
zeppelin along the axis, D∥ₑ = D⊥ + (D∥ − D⊥)·τ and D⊥ₑ = D⊥ + (D∥ − D⊥)·(1 − τ)/2, τ = ⟨(μ·n)²⟩
(Zhang et al., NeuroImage 2012, Eq. 5). Its signal, `zeppelin(b, D∥ₑ, D⊥ₑ, ξ)`, is
[`tensoraverage`](@ref)'s.

```julia
watsontensor(1.7e-3, 0.7e-3, watson(5.0))   # (D∥ₑ, D⊥ₑ), the trace kept
```
"""
@inline watsontensor(Dpar, Dperp, w::Watson) =
    (Dperp + (Dpar - Dperp) * w.τ, Dperp + (Dpar - Dperp) * (1 - w.τ) / 2)

"""
    tensoraverage(b, D∥, D⊥, view)

The signal of a zeppelin (D∥ along a fiber, D⊥ across it) whose diffusion *tensor* is averaged
over the view's distribution of fiber directions, seen along the view's gradient direction:
`view` is `w(g)` ([`watson`](@ref)) or `B(g)` ([`bingham`](@ref)). NODDI's extra-neurite space
(Zhang et al., NeuroImage 2012, Eq. 5; Tariq et al., NeuroImage 2016, for Bingham), and the
default `extraneurite` of [`WatsonNODDI`](@ref) and [`BinghamNODDI`](@ref). [`zeppelin`](@ref)
with the same view averages the zeppelin's *signal* instead; the two take the same arguments.

```julia
w = watson(5.0)
tensoraverage(1000.0, 1.7e-3, 0.7e-3, w(0.8))   # along a gradient at cosine 0.8 to the axis
zeppelin(1000.0, 1.7e-3, 0.7e-3, w(0.8))        # the zeppelin's signal averaged instead
```
"""
function tensoraverage end

# The averaged tensor's signal over W: a zeppelin along μ (`watsontensor`), seen at the view's
# cosine
@inline function tensoraverage(b, Dpar, Dperp, v::WatsonView)
    Dpare, Dperpe = watsontensor(Dpar, Dperp, v.dist)
    return zeppelin(b, Dpare, Dperpe, v.ξ)
end

# τ(κ) = ⟨(μ·n)²⟩ under the Watson distribution: below κ = 1 the ratio of two power series,
# Σκᵏ/(k!(2k+3)) / Σκᵏ/(k!(2k+1)) (to k = 20, the terms then below 1e-19); above, Dawson's
# function
function _watsoncos2(κ)
    if κ < 1
        num, den, term = zero(κ), zero(κ), one(κ)
        for k in 0:20
            num += term / (2k + 3)
            den += term / (2k + 1)
            term *= κ / (k + 1)
        end
        return num / den
    end

    s = sqrt(κ)
    return 1 / (2s * dawson(s)) - 1 / (2κ)
end

# -------------------------------------------------------------------------------------------------
# Watson's stick by its series, β = b·D up to 12.75
#
# W and the stick are both axially symmetric (about μ and g), so by the Funk–Hecke theorem their
# average is a series in the Legendre polynomials of the cosine ξ = g·μ:
#
#   A(ξ) = Σₗ (2l + 1)/2 · kₗ(β) · wₗ(κ)/w₀(κ) · Pₗ(ξ),   l even ≤ 40
#   wₗ(κ) = ∫₋₁¹ e^(κ(u² − 1))·Pₗ(u) du      the distribution's coefficients, once per voxel
#   kₗ(β) = ∫₋₁¹ e^(−βv²)·Pₗ(v) dv           the stick's, tabulated once in β
#
# Both integrals by Gauss–Legendre, with the Legendre values at the nodes tabulated once, not by
# their closed forms, which cancel at small κ and β. The series' error grows with β, as the stick
# sharpens: 1e-13 up to 8.5, 6e-9 up to 12.75, 3e-5 at 17 (against the quadrature, κ to 64).
# -------------------------------------------------------------------------------------------------

const _WATSON_βMAX = 12.75                               # b·D up to which the series is used

# P₀, P₂, …, P₄₀ at the nodes x, times the weights w (a column per node), by the recurrence
function _evenlegendretable(x, w)
    tab = zeros(_WATSON_NL, length(x))
    for k in eachindex(x)
        u = x[k]
        p0, p1 = 1.0, u
        tab[1, k] = w[k]
        for l in 2:_WATSON_L
            p0, p1 = p1, ((2l - 1) * u * p1 - (l - 1) * p0) / l
            iseven(l) && (tab[l ÷ 2 + 1, k] = w[k] * p1)
        end
    end
    return tab
end

# wₗ by 64 nodes in s, u = 1 − s² (du = 2s ds; the even integrand on [0, 1], its factor 2 divides
# out of wₗ/w₀), the nodes where the distribution peaks; kₗ by 40 on [0, 1], times 2 for [−1, 1]
const _WATSON_S, _WATSON_SW = _gausslegendre01(64)
const _WATSON_U = map(s -> 1 - s^2, _WATSON_S)
const _WATSON_TAB = _evenlegendretable(_WATSON_U, map((s, w) -> 2s * w, _WATSON_S, _WATSON_SW))
const _STICK_V, _STICK_VW = _gausslegendre01(40)
const _STICK_TAB = _evenlegendretable(_STICK_V, map(w -> 2w, _STICK_VW))

# Σₖ tab[:, k]·f(x[k]): the coefficients for every even l at once (a stack array, no allocation)
@inline function _tablesum(tab, x, f)
    c = zero(MVector{_WATSON_NL,typeof(f(first(x)))})
    @inbounds for k in eachindex(x)
        e = f(x[k])
        for l in 1:_WATSON_NL
            c[l] += tab[l, k] * e
        end
    end
    return SVector(c)
end

# The distribution's coefficients wₗ/w₀
@inline function _watsoncoeffs(κ)
    w0 = _tablesum(_WATSON_TAB, _WATSON_U, u -> exp(κ * (u^2 - 1)))
    return w0 / w0[1]
end

# kₗ(β), k′ₗ(β) and k″ₗ(β) exactly, from one set of exponentials at the 40 nodes
# (dᵐ/dβᵐ e^(−βv²) = (−v²)ᵐ·e^(−βv²))
@inline function _stickk(β)
    T = typeof(exp(-β * one(eltype(_STICK_V))))
    k = zero(MVector{_WATSON_NL,T})
    d1 = zero(MVector{_WATSON_NL,T})
    d2 = zero(MVector{_WATSON_NL,T})

    @inbounds for j in eachindex(_STICK_V)
        v2 = _STICK_V[j]^2
        e = exp(-β * v2)
        for l in 1:_WATSON_NL
            a = _STICK_TAB[l, j] * e
            k[l] += a
            d1[l] -= v2 * a
            d2[l] += v2^2 * a
        end
    end
    return SVector(k), SVector(d1), SVector(d2)
end

# The kₗ depend on β alone, so they are tabulated once, with their first two derivatives, at
# β = 0, 0.05, …, 12.85 (258 points, 130 kB), and each image's read by quintic Hermite
# interpolation at its own β (src/numerics/tables.jl, shared with the super-Lorentzian lineshape's;
# on dual numbers, its own chain rule): twice continuously differentiable, so a fit's Jacobian and
# crlb's Hessians are smooth across the points, and within 3e-14 of kₗ made exactly, 5e-12 for k′ₗ
# and 1e-9 for k″ₗ (relative to their largest). The same work whatever the b-values, which
# scanners write per direction (995, 1000, 1005). Made when EQUIP is precompiled and only read
# after: threads read it at once, nothing writes it.
const _STICK_TABLE = _QuinticTable(_stickk, 0.0, 0.05, ceil(Int, _WATSON_βMAX / 0.05) + 3)
const _STICK_TOP = _tabletop(_STICK_TABLE)                     # the table's last point, 12.85

# kₗ(β) read from the table
@inline _stickkinterp(β) = _interp(_STICK_TABLE, β)

# (2l + 1)/2, l even
const _SERIES_FAC = SVector{_WATSON_NL}(ntuple(i -> (4(i - 1) + 1) / 2, Val(_WATSON_NL)))

# the series coefficients, (2l + 1)/2 · kₗ(β) · wₗ/w₀: kₗ from the table where 0 ≤ β < 12.85, and
# made exactly anywhere else (β < 0, a zeppelin with D∥ < D⊥; past the table; NaN), so the table
# is never read outside its range
@inline function _shellcoeffs(β, w)
    pβ = _plain(β)
    k = 0 <= pβ < _STICK_TOP ? _stickkinterp(β) : first(_stickk(β))
    return _SERIES_FAC .* k .* w
end

# ... with kₗ always made exactly (the tests' check of the table)
@inline _shellcoeffsexact(β, w) = _SERIES_FAC .* first(_stickk(β)) .* w

# The series has even l only, so it is summed in z = 2ξ² − 1: P₂ₙ(ξ) = Pₙ^(0,−1/2)(z), the Jacobi
# polynomials, whose recurrence is Pₙ = (Aₙz + Bₙ)·Pₙ₋₁ − Cₙ·Pₙ₋₂ (the standard one at a = 0,
# b = −1/2), the coefficients over their common denominator Dₙ
_jacobiD(n) = 2n * (n - 0.5) * (2n - 2.5)
const _JA = ntuple(n -> (2n - 1.5) * (2n - 0.5) * (2n - 2.5) / _jacobiD(n), _WATSON_NL + 1)
const _JB = ntuple(n -> -0.25 * (2n - 1.5) / _jacobiD(n), _WATSON_NL + 1)
const _JC = ntuple(n -> 2 * (n - 1) * (n - 1.5) * (2n - 0.5) / _jacobiD(n), _WATSON_NL + 1)

# Σₙ cₙ·Pₙ(z), n = 0 … 20, by Clenshaw's recurrence
@inline function _jacobisum(c, z)
    b1 = zero(z * c[1]); b2 = b1
    @inbounds for k in (_WATSON_NL - 1):-1:1
        b1, b2 = c[k+1] + (_JA[k+1] * z + _JB[k+1]) * b1 - _JC[k+2] * b2, b1
    end
    return c[1] + (_JA[1] * z + _JB[1]) * b1 - _JC[2] * b2
end

# the series at one (β, t, κ), as the signal sums it (for the tests)
function _watsonseries(β, t, κ)
    w0 = _tablesum(_WATSON_TAB, _WATSON_U, u -> exp(κ * (u^2 - 1)))
    w = w0 / w0[1]
    return _jacobisum(_shellcoeffs(β, w), 2t^2 - 1)
end

# -------------------------------------------------------------------------------------------------
# Watson's stick by quadrature, β = b·D above 12.75 (and the tests' reference)
#
# The integral is ∫ exp(nᵀMn) dn with M = κμμᵀ − βggᵀ, of rank two. In M's eigenvectors (the third
# perpendicular to μ and g) the azimuth integrates exactly, to 2π·I0, leaving one integral along
# the third:
#
#   ∫ = 2π·∫₋₁¹ e^(r·T/2)·I0(r·q) dz,   r = 1 − z²,  T = κ − β,  q = √(T²/4 + κβ(1 − ξ²))
#
# by Gauss–Legendre, the normalization (β = 0) on the same nodes, every exponential relative to
# e^κ, and I0 scaled (`_i01e`, src/numerics/bessel.jl: Chebyshev series, exact derivatives on
# dual numbers).
# -------------------------------------------------------------------------------------------------

# The nodes and weights on [0, 1] for the z integral, Watson's and Bingham's (`_gausslegendre01`,
# src/numerics/quadrature.jl). 16 nodes: within 2e-8 over κ from 0 to 64, b·D from 0.5 to 10 and
# every angle, against 24 nodes, which agree with a two-dimensional quadrature to 1e-14.
const _WATSON_Z, _WATSON_W = _gausslegendre01(16)

# ∫₀¹ e^(r·(T/2 + q) − κ)·[e^(−rq)·I0(rq)] dz, r = 1 − z²: the stick's integral up to the factor
# 2π·e^κ, which the normalization divides out
@inline function _watsonstick(β, t, κ)
    T = κ - β
    q = sqrt(T^2 / 4 + κ * β * (1 - t^2))
    a = T / 2 + q
    s = zero(a)
    @inbounds for k in eachindex(_WATSON_Z)
        r = 1 - _WATSON_Z[k]^2
        s += _WATSON_W[k] * exp(r * a - κ) * first(_i01e(r * q))
    end
    return s
end

# ... at β = 0 (T/2 + q = κ, q = κ/2): its normalization
@inline function _watsonnorm(κ)
    s = zero(κ)
    @inbounds for k in eachindex(_WATSON_Z)
        r = 1 - _WATSON_Z[k]^2
        s += _WATSON_W[k] * exp((r - 1) * κ) * first(_i01e(r * κ / 2))
    end
    return s
end

# =================================================================================================
# Bingham
# =================================================================================================

"""
    bingham(κ, β, μ, μβ)

The Bingham distribution of fiber directions, B(n) ∝ exp(κ·(μ·n)² + β·(μβ·n)²), about the axis μ
and fanning toward μβ (a unit vector perpendicular to μ), 0 ≤ β ≤ κ: β = 0 is [`watson`](@ref)`(κ)`,
β = κ spread evenly in the plane of μ and μβ (Tariq et al., NeuroImage 2016). As a view:
`B = bingham(κ, β, μ, μβ)` once per voxel, then `stick(b, D, B(g))` and `zeppelin(b, D∥, D⊥, B(g))`
for an image with gradient direction `g` (three components): the compartment's signal averaged
over the distribution ([`tensoraverage`](@ref) takes the same view).

```julia
B = bingham(5.0, 2.0, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])   # about z, fanning toward x
stick(1000.0, 1.7e-3, B([0.6, 0.0, 0.8]))                  # along the gradient direction g
```
"""
function bingham end

# The distribution, made once per voxel: κ, β, its axes μ, μβ and μ3 = μ × μβ, its form
# Q = κμμᵀ + βμβμβᵀ, the normalization and the moments along the three axes (the averaged
# tensor's)
struct Bingham{T,V,Q,R}
    κ::T
    β::T
    μ::V
    μβ::V
    μ3::V
    Q::Q
    den::R                            # (R may be wider than T: Float64 nodes in a Float32 fit)
    m::NTuple{3,R}
end

# A view: the distribution, and the gradient direction g
struct BinghamView{B<:Bingham,G}
    dist::B
    g::G
end

# From the gradient direction g (any three components: a model's g[j], a vector)
@inline (B::Bingham)(g) = BinghamView(B, SVector{3}(g[1], g[2], g[3]))

# The distribution from κ, β and its axes: μ3, the form Q, the normalization and the moments
@inline function bingham(κ, β, μ, μβ)
    κ, β = promote(κ, β)
    μv, μβv = SVector{3}(μ[1], μ[2], μ[3]), SVector{3}(μβ[1], μβ[2], μβ[3])
    den, mx, my, mz = _binghammoments(κ, β)
    return Bingham(κ, β, μv, μβv, cross(μv, μβv), κ * μv * μv' + β * μβv * μβv', den, (mx, my, mz))
end

# The axes from angles (the models' parameters): μ(θ, φ); μβ at the angle ψ about μ, from e_θ;
# μ3 = μ × μβ
@inline function _binghamaxes(theta, phi, psi)
    st, ct, sp, cp = sin(theta), cos(theta), sin(phi), cos(phi)
    μ = SVector(st * cp, st * sp, ct)
    eθ = SVector(ct * cp, ct * sp, -st)
    eφ = SVector(-sp, cp, zero(sp))
    sψ, cψ = sin(psi), cos(psi)
    return μ, cψ * eθ + sψ * eφ, cψ * eφ - sψ * eθ
end

# The stick averaged over B: 1 at b = 0; by the quadrature (below), the stick's term b·D·ggᵀ
# subtracted from the distribution's form
@inline function stick(b, D, v::BinghamView)
    B, g = v.dist, v.g
    iszero(b) && return one(B.den * b * D)
    return _binghamstick(B.Q - (b * D) * g * g', B.κ) / B.den
end

# The zeppelin averaged over B, as over W: every direction sees D⊥, the excess is a stick's
@inline zeppelin(b, Dpar, Dperp, v::BinghamView) = exp(-b * Dperp) * stick(b, Dpar - Dperp, v)

"""
    binghamtensor(D∥, D⊥, B) -> 3×3 tensor

A zeppelin's diffusion tensor averaged over the Bingham distribution `B` ([`bingham`](@ref)):
D⊥·I + (D∥ − D⊥)·(⟨x²⟩·μμᵀ + ⟨y²⟩·μβμβᵀ + ⟨z²⟩·μ3μ3ᵀ), the moments of B along its axes; three
eigenvalues, so a tensor and not a zeppelin. Its signal, exp(−b·gᵀDg), is
[`tensoraverage`](@ref)'s.

```julia
binghamtensor(1.7e-3, 0.7e-3, bingham(5.0, 2.0, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]))
```
"""
@inline function binghamtensor(Dpar, Dperp, B::Bingham)
    mx, my, mz = B.m
    return Dperp * I + (Dpar - Dperp) * (mx * B.μ * B.μ' + my * B.μβ * B.μβ' + mz * B.μ3 * B.μ3')
end

# The averaged tensor's signal over B, exp(−b·gᵀDg) along g (`binghamtensor`'s D, of three
# eigenvalues): gᵀDg from its eigenvectors μ, μβ, μ3 and the moments along them, three dot
# products an image (the matrix itself would be made again for every image)
@inline function tensoraverage(b, Dpar, Dperp, v::BinghamView)
    B, g = v.dist, v.g
    mx, my, mz = B.m
    spread = mx * inner(g, B.μ)^2 + my * inner(g, B.μβ)^2 + mz * inner(g, B.μ3)^2
    gDg = Dperp * inner(g, g) + (Dpar - Dperp) * spread
    return exp(-b * gDg)
end

# -------------------------------------------------------------------------------------------------
# Bingham's stick by quadrature
#
# B is not axially symmetric, so there is no series: M = κμμᵀ + βμβμβᵀ − b·D·ggᵀ is of rank three.
# In its eigenvectors nᵀMn = λ3 + a1x² + a2y² on the sphere (aᵢ = λᵢ − λ3), and the integral is
# Watson's one-dimensional Bessel integral, along the third eigenvector, on the same nodes. Only
# the smallest eigenvalue λ3 is solved for (the cubic's trigonometric solution; on dual numbers
# its derivative by perturbation), the rest from M's invariants. The moments ⟨(μ·n)²⟩, ⟨(μβ·n)²⟩,
# ⟨(μ3·n)²⟩ come from the normalization's integral, with I0 and I1.
# -------------------------------------------------------------------------------------------------

# ∫ exp(nᵀMn) dn / (2π·e^κ) for a symmetric 3×3 M with eigenvalues at most κ. Only the smallest
# eigenvalue λ3 is solved for; the rest from M's invariants, tr = λ1 + λ2 + λ3 and c2 (the sum of
# its principal 2×2 minors, λ1λ2 + λ1λ3 + λ2λ3): h = (a1 + a2)/2 = (tr − 3λ3)/2 and
# q² = ((a1 − a2)/2)² = h² − a1·a2, a1·a2 = c2 − 2λ3·tr + 3λ3² (q enters through I0, even in q).
@inline function _binghamstick(M, κ)
    λ3 = _smallesteig(M)
    tr = M[1, 1] + M[2, 2] + M[3, 3]
    c2 = M[1, 1] * M[2, 2] + M[1, 1] * M[3, 3] + M[2, 2] * M[3, 3] -
         M[1, 2]^2 - M[1, 3]^2 - M[2, 3]^2
    h = (tr - 3λ3) / 2
    Q = max(h^2 - (c2 - 2λ3 * tr + 3λ3^2), zero(h))             # q²

    s = zero(h)
    if _plain(Q) < 1e-12
        # q at 0 (two eigenvalues equal at the top: ODI = 1, or b = 0): I0 by its series in q²,
        # e^(rh)·I0(rq) = e^(rh)·(1 + r²q²/4 + r⁴q⁴/64 + …), so the derivatives stay finite (√q²
        # has none at 0)
        @inbounds for k in eachindex(_WATSON_Z)
            r = 1 - _WATSON_Z[k]^2
            s += _WATSON_W[k] * exp(λ3 + r * h - κ) * (1 + r^2 * Q / 4 + r^4 * Q^2 / 64)
        end
        return s
    end

    q = sqrt(Q)
    @inbounds for k in eachindex(_WATSON_Z)
        r = 1 - _WATSON_Z[k]^2
        s += _WATSON_W[k] * exp(λ3 + r * (h + q) - κ) * first(_i01e(r * q))
    end
    return s
end

# The smallest eigenvalue of a symmetric 3×3 matrix: the trigonometric solution of the cubic
# (Smith, Commun ACM 1961). On dual numbers, the value's, and its derivative by first-order
# perturbation, dλ3 = u3ᵀ·dM·u3 (u3 its unit eigenvector, from the cross products of the rows of
# M − λ3·I, the largest taken; where λ3 is a double eigenvalue every vector of the pair's plane is
# one, and the stick's integral, a symmetric function of the eigenvalues, does not depend on which).
@inline function _smallesteig(M::SMatrix{3,3,<:Real})
    q = (M[1, 1] + M[2, 2] + M[3, 3]) / 3
    p1 = M[1, 2]^2 + M[1, 3]^2 + M[2, 3]^2
    p2 = (M[1, 1] - q)^2 + (M[2, 2] - q)^2 + (M[3, 3] - q)^2 + 2p1
    iszero(p2) && return q                                       # M = q·I
    p = sqrt(p2 / 6)
    B = (M - q * I) / p
    r = clamp(det(B) / 2, -one(q), one(q))
    return q + 2p * cos(acos(r) / 3 + 2 * oftype(q, π) / 3)
end

# ... on dual numbers: the value's, then its derivative by perturbation (above)
@inline function _smallesteig(M::SMatrix{3,3,Dual{Tg,V,N}}) where {Tg,V,N}
    Mv = map(value, M)
    λ = _smallesteig(Mv)

    A = Mv - λ * I
    r1, r2, r3 = A[1, :], A[2, :], A[3, :]
    c1, c2, c3 = cross(r1, r2), cross(r1, r3), cross(r2, r3)
    n1, n2, n3 = sum(abs2, c1), sum(abs2, c2), sum(abs2, c3)
    # the largest cross product: the eigenvector's direction, most accurately
    if n1 >= n2 && n1 >= n3
        c = c1
    elseif n2 >= n3
        c = c2
    else
        c = c3
    end
    nc = max(n1, n2, n3)
    u = iszero(nc) ? _anyeigvec(Mv, λ) : c / sqrt(nc)

    return Dual{Tg}(λ, ntuple(k -> u' * map(x -> partials(x, k), M) * u, Val(N)))
end

# Where every cross product vanishes (λ3 a double or triple eigenvalue), the decomposition's own
_anyeigvec(Mv, λ) = (U = last(_symeigen(Mv)); U[:, 1])

# The normalization (eigenvalues κ, β, 0: z along μ3), and the moments ⟨x²⟩, ⟨y²⟩, ⟨z²⟩ along μ,
# μβ, μ3, from the same nodes
@inline function _binghammoments(κ, β)
    h, q = (κ + β) / 2, (κ - β) / 2
    qa = abs(q)                                                  # q ≥ 0 within the bounds (β ≤ κ)
    s0 = sz = sd = zero(h)

    @inbounds for k in eachindex(_WATSON_Z)
        z = _WATSON_Z[k]
        r = 1 - z^2
        e = _WATSON_W[k] * exp(r * (h + qa) - κ)
        x = r * qa
        i0, i1 = _i01e(x)
        s0 += e * i0
        sz += e * z^2 * i0
        # I1(rq) = rq·[I1(x)/x], the ratio even: right in sign and derivative at q = 0 (β = κ),
        # where it is the series e^(−x)·(1/2 + x²/16 + x⁴/384)
        ratio = _plain(x) < 1e-3 ? exp(-x) * (one(x) / 2 + x^2 / 16 + x^4 / 384) : i1 / x
        sd += e * r * (r * q) * ratio
    end

    mz2 = sz / s0
    d = sd / s0                                                  # ⟨x²⟩ − ⟨y²⟩
    return s0, (1 - mz2 + d) / 2, (1 - mz2 - d) / 2, mz2
end
