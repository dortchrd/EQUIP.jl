# =================================================================================================
# Rician noise, the parts a fit uses: what taking the magnitude of noisy complex data does to its
# mean, its variance and the information it carries about the signal, and a model fitted to the
# mean
#
#   ricianmean(A, σ)            E|y|: above A at low SNR (the noise floor, σ√(π/2) at A = 0)
#   ricianvar(A, σ)             Var|y|
#   ricianinformation(A, σ)     the Fisher information about A in one magnitude value, R(A/σ)/σ²
#   RicianMean(m; σ, ...)       a model whose signal is the mean of the magnitude data
#
# and, for the fit and crlb, R(s) as a table (`_ricianRtable`, made once from its quadrature,
# `_ricianR`); for crlb's second-order bias, the moments of the log-likelihood's derivatives
# (`_ricianmoments`), with the ratio I₁/I₀ and its derivatives (`_besselratio`).
#
# (The Rician bound, `ricianbound`, is in src/sim/rician.jl; crlb of magnitude data is crlb's
# `noise = :rician` and `likelihood = :rician`, src/errors/crlb.jl. This file is included before
# src/fit/, so that the fit can use it.)
#
# A is the true signal amplitude, σ the noise SD of each of the real and imaginary channels, y the
# measured magnitude (Gudbjartsson & Patz, Magn Reson Med 1995;34:910). With averages: averaged
# as complex data, the magnitude of the mean is Rician with σ/√NEX (the floor falls); averaged as
# magnitudes (a spherical mean over directions is one), the mean of NEX Rician values has the
# same mean E|y| at σ (the floor stays) and the variance Var|y|/NEX.
#
# Everything here rests on two Bessel functions, scaled: e^(−x)·I₀(x) and e^(−x)·I₁(x) (`_i01e`,
# src/numerics/bessel.jl). R(s), the information's factor, is tabulated once from its quadrature.
# =================================================================================================

# --- The magnitude's mean, variance and information ----------------------------------------------

# Above this A/σ, the mean's and the variance's expansions in σ/A, exact there to rounding (the
# variance's difference A² + 2σ² − E|y|² has lost its precision by then)
const _SNR_EXPANSION = 1000

"""
    ricianmean(A, σ) -> E|y|

The mean of the magnitude of a complex signal of amplitude `A` with Gaussian noise of SD `σ` in
each channel (Rician; Gudbjartsson & Patz, Magn Reson Med 1995):

    E|y| = σ·√(π/2)·L₁/₂(−A²/2σ²) = σ·√(π/2)·[(1 + ν)·I₀(ν/2) + ν·I₁(ν/2)]·e^(−ν/2),  ν = A²/2σ²

(L₁/₂ a Laguerre function, I₀ and I₁ modified Bessel functions, computed scaled: no overflow at
high SNR). σ√(π/2) at A = 0 (the noise floor), A + σ²/(2A) at high SNR (above A/σ = 1000, its
expansion A + σ²/(2A) + σ⁴/(8A³), exact there to rounding). Differentiable in A and σ (dual
numbers, with the Bessel functions' exact derivatives), so it can be part of a signal model
([`RicianMean`](@ref)).
"""
function ricianmean(A, σ)
    abs(A) > _SNR_EXPANSION * σ && return abs(A) + σ^2 / (2abs(A)) + σ^4 / (8abs(A)^3)
    x = A^2 / (4σ^2)                                    # ν/2
    i0, i1 = _i01e(x)
    return σ * sqrt(oftype(float(x), π) / 2) * ((1 + 2x) * i0 + 2x * i1)
end

"""
    ricianvar(A, σ) -> Var|y|

The variance of the magnitude of a complex signal of amplitude `A` with Gaussian noise of SD `σ`
in each channel: A² + 2σ² − (E|y|)² ([`ricianmean`](@ref)). (2 − π/2)·σ² at A = 0, σ² at high
SNR (above A/σ = 1000, its expansion σ²·(1 − σ²/2A²): the difference loses precision there).
Computed in Float64 at least, so Float32 inputs give a Float64: the difference of two numbers near
A² would lose most of a Float32's digits (19% of the variance at A/σ = 977).

```julia
using EQUIP: ricianvar   # public, not exported

ricianvar(0.0, 1.0)            # 0.429: (2 − π/2)σ², the noise floor's
ricianvar(3.0, 1.0)            # 0.935: near σ² by A/σ = 3
```
"""
function ricianvar(A, σ)
    A, σ, _ = promote(A, σ, 1.0)          # Float64 at least: the difference below cancels
    s = abs(A) / σ
    s > _SNR_EXPANSION && return σ^2 * (1 - 1 / (2s^2))
    return A^2 + 2σ^2 - ricianmean(A, σ)^2
end

"""
    ricianinformation(A, σ) -> R(A/σ)/σ²

The Fisher information about the amplitude `A` in one Rician magnitude value: R(s)/σ², s = A/σ,
with R(s) = E[u²·(I₁(us)/I₀(us))²] − s² over u, the magnitude in units of σ (the factor R(S, σ) of
Devan et al., Magn Reson Imaging 2020;74:56, Appendix, in units of σ; Karlsen et al., Magn Reson
Med 1999). R is 0 at A = 0 (no information), about 0.52 at s = 1, 0.94 at s = 3, and
1 − 1/(2s²) − 1/(4s⁴) at high SNR (Gaussian: 1/σ²). From a table of R made once by quadrature
over u (`_ricianR`: s from 0 to 40 in steps of 0.02, with its first two derivatives, quintic
Hermite interpolation, within 5e-12 of the quadrature), the expansion above s = 40.

```julia
using EQUIP: ricianinformation   # public, not exported

ricianinformation(1.0, 1.0)    # 0.52: about half the Gaussian 1/σ² (here 1)
ricianinformation(3.0, 1.0)    # 0.94
```
"""
ricianinformation(A::Real, σ::Real) = _ricianRtable(abs(A) / σ) / σ^2

# --- R(s), the information's factor: its quadrature and its table --------------------------------

# R(s) at high SNR, 1 − 1/(2s²) − 1/(4s⁴), used above s = 40 (at 40 within 1.2e-10 of the
# quadrature)
const _R_SMAX = 40.0
_ricianRexpansion(s) = 1 - 1 / (2s^2) - 1 / (4s^4)

# The quadratures over the Rician density (R's, and the moments' below): Simpson's rule on 1201
# points over s ± 12 (from 0 at most), where the density lies
const _RICE_NODES = 1201
const _RICE_HALFWIDTH = 12

# R(s) by quadrature over u, on that grid; the expansion above s = 40. The reference the table is
# made from (and tested against).
function _ricianR(s::Real)
    s <= 0 && return 0.0
    s > _R_SMAX && return _ricianRexpansion(s)

    n = _RICE_NODES
    lo, hi = max(0.0, s - _RICE_HALFWIDTH), s + _RICE_HALFWIDTH
    h = (hi - lo) / (n - 1)
    total = 0.0
    for i in 1:n
        u = lo + (i - 1) * h
        z = u * s
        i0, i1 = _i01e(z)
        r = z == 0 ? 0.0 : i1 / i0                             # I₁/I₀
        pdf = u * i0 * exp(-(u - s)^2 / 2)                     # the Rician density (σ = 1)
        total += _simpsonweight(i, n) * u^2 * r^2 * pdf
    end

    return total * h / 3 - s^2
end

# R(s) tabulated at s = 0, 0.02, ..., 40 with its first two derivatives, read by quintic Hermite
# interpolation, the shared table (src/numerics/tables.jl, as the super-Lorentzian's and the
# Watson stick's), made while EQUIP is precompiled: within 5e-12 of the quadrature everywhere
# (1.2e-12 below s = 0.5), the quadrature's own level; the expansion above s = 40. The
# derivatives by dual numbers through the quadrature; at s = 0, where the quadrature returns 0
# early, its limits, R ≈ s² − s⁴: 0, 0 and 2.
function _ricianRnode(s)
    s == 0 && return (0.0, 0.0, 2.0)
    d1(s) = ForwardDiff.derivative(_ricianR, s)
    return (_ricianR(s), d1(s), ForwardDiff.derivative(d1, s))
end

# One point past s = 40 (40.02), so that 40 itself is read from the table: the expansion only
# above 40, where `_ricianR` switches to it too
const _RTABLE = _QuinticTable(_ricianRnode, 0.0, 0.02, round(Int, _R_SMAX / 0.02) + 2)

# R(s) for s ≥ 0: 0 at 0, the table up to 40, the expansion above (and for NaN)
function _ricianRtable(s::Real)
    s <= 0 && return zero(float(s))
    intable = _intable(_RTABLE, s) && s <= _R_SMAX
    return intable ? _interp(_RTABLE, s) : _ricianRexpansion(s)
end

# --- The ratio I₁/I₀ and the log-likelihood's moments, for crlb's second-order bias --------------

# ρ = I₁(z)/I₀(z) and its first two derivatives, ρ′ = 1 − ρ/z − ρ², ρ″ = −ρ′/z + ρ/z² − 2ρρ′,
# accurate where those closed forms cancel (ρ″ is formed from terms 1/z² times larger than
# itself near 0, and z³ times larger at high z: at z = 1e4 the closed form's ρ″ is off by 0.4%):
#
#   z < 0.1   the Taylor series ρ = Σₖ cₖz²ᵏ⁺¹, c = 1/2, −1/16, 1/96, −11/6144, 19/61440
#   z > 50    the asymptotic series ρ = Σₖ qₖtᵏ, t = 1/z, q = 1, −1/2, −1/8, −1/8, −25/128,
#             −13/32, −1073/1024, −103/32, −375733/32768, −23797/512
#   between   the closed forms, from `_i01e`
#
# Both series are I₁'s divided by I₀'s (their power series, and their asymptotic ones, Abramowitz
# and Stegun 9.6.10 and 9.7.1), divided in exact rationals; ρ′ and ρ″ are their term-by-term
# derivatives. Checked against I₀ and I₁ summed in 320-bit arithmetic from z = 0.001 to 1e5: ρ
# within 4e-15, ρ′ and ρ″ within 3e-10 (relative), at worst just below the switches.
const _RHO_TAYLOR = (1 / 2, -1 / 16, 1 / 96, -11 / 6144, 19 / 61440)
const _RHO_ASYMPTOTIC = (1.0, -1 / 2, -1 / 8, -1 / 8, -25 / 128, -13 / 32, -1073 / 1024, -103 / 32,
                         -375733 / 32768, -23797 / 512)

# (ρ, ρ′, ρ″) at z ≥ 0: a series below 0.1 or above 50, the closed forms between
function _besselratio(z::Float64)
    ρ = ρ1 = ρ2 = 0.0
    if z < 0.1
        for (k, c) in enumerate(_RHO_TAYLOR)
            n = 2k - 1                                   # the power of z
            ρ += c * z^n
            ρ1 += n * c * z^(n - 1)
            if n > 1                                     # (the z term's is 0: none at z = 0)
                ρ2 += n * (n - 1) * c * z^(n - 2)
            end
        end
        return ρ, ρ1, ρ2
    elseif z > 50
        t = 1 / z
        for (k, q) in enumerate(_RHO_ASYMPTOTIC)
            n = k - 1                                    # the power of t; d/dz = −t² d/dt
            ρ += q * t^n
            ρ1 -= n * q * t^(n + 1)
            ρ2 += n * (n + 1) * q * t^(n + 2)
        end
        return ρ, ρ1, ρ2
    end

    i0, i1 = _i01e(z)
    ρ = i1 / i0
    ρ1 = 1 - ρ / z - ρ^2
    return ρ, ρ1, -ρ1 / z + ρ / z^2 - 2ρ * ρ1
end

# The Rician log-likelihood's first three derivatives in the amplitude, and their expectations
# over the data: what the maximum-likelihood fit's second-order bias needs (crlb's `secondorder =
# true` with `likelihood = :rician`; src/errors/crlb.jl, `_mlnoisebias`). For one magnitude value
# y, ℓ(A) = −A²/2σ² + log I₀(yA/σ²) + (terms without A). In units of σ (x = y/σ, a = A/σ the
# amplitude the fit evaluates, as = A★/σ the data's true one) and with ρ = I₁/I₀ at z = x·a:
#
#   u = σ·∂ℓ/∂A    = −a + x·ρ(z)
#   v = σ²·∂²ℓ/∂A² = −1 + x²·ρ′(z),     ρ′ = 1 − ρ/z − ρ²      (from I₀′ = I₁, I₁′ = I₀ − I₁/z)
#   w = σ³·∂³ℓ/∂A³ = x³·ρ″(z),          ρ″ = −ρ′/z + ρ/z² − 2ρρ′
#
# Returned over x ~ Rice(as, 1): (u = E[u], v = E[v], w = E[w], uu = Var[u], vu = Cov[v, u]); in
# A's units divide by σ, σ², σ³, σ² and σ³. With a = as (the model right) Bartlett's identities
# hold: E[u] = 0 and Var[u] = −E[v] = R(a), the information (`_ricianR`). Gaussian noise would
# give (0, −1, 0, 1, 0), the limit at high SNR. By quadrature on R's grid (over as ± 12),
# normalized by the density's own sum; ρ, ρ′ and ρ″ from `_besselratio`.
function _ricianmoments(a::Real, as::Real)
    n = _RICE_NODES
    lo, hi = max(0.0, as - _RICE_HALFWIDTH), as + _RICE_HALFWIDTH
    h = (hi - lo) / (n - 1)
    s0 = su = sv = sw = suu = svu = 0.0
    for i in 1:n
        x = lo + (i - 1) * h
        i0s, _ = _i01e(x * as)
        pdf = x * i0s * exp(-(x - as)^2 / 2)       # Rice(as, 1): x e^(−(x²+as²)/2) I₀(x·as)
        ρ, ρ1, ρ2 = _besselratio(x * a)
        u, v, w = -a + x * ρ, -1 + x^2 * ρ1, x^3 * ρ2
        c = _simpsonweight(i, n) * pdf
        s0 += c
        su += c * u
        sv += c * v
        sw += c * w
        suu += c * u^2
        svu += c * v * u
    end

    Eu, Ev = su / s0, sv / s0
    return (u = Eu, v = Ev, w = sw / s0, uu = suu / s0 - Eu^2, vu = svu / s0 - Ev * Eu)
end

# --- RicianMean: a model of the magnitude's mean -------------------------------------------------

"""
    RicianMean(m; σ, averages = nothing, averaging = :complex)

A model whose signal is the mean of the magnitude data that model `m` gives with Rician noise:
[`ricianmean`](@ref) of `m`'s signal (its magnitude), observation by observation. The same
parameters and acquisition as `m`, and its derived quantities. `σ` is the noise SD of one image,
a number or one per observation. With `averages`: complex averaging (the scanner's, usually)
divides σ by √NEX, so the floor falls; `:magnitude` (a spherical mean over directions is one)
leaves the mean, so the floor, as it is.

As the data a fit is judged against, it gives the bias of a least-squares fit of magnitude data
(the noise floor's): what `crlb(m, θ; snr, noise = :rician)` uses. Fitted itself, it is least
squares on the expected magnitude, a correction of the floor for any model (with σ known):
`fit(m, data; likelihood = :rician, σ, method = :mean)` does that. With the floor in its signal
already, it is refused by another `RicianMean`, the Rician likelihood and Rician noise
(`likelihood = :rician`, `noise = :rician`, `ricianbound`): give them `m`; data for a fit of it,
`simulate_with = m => θ`.

```julia
using EQUIP: RicianMean   # public, not exported

m = T2Decay(TE = 0.01:0.01:0.32)
θ = (S0 = 1.0, T2 = 0.07)
lift = signal(RicianMean(m; σ = 0.02), θ) .- signal(m, θ)   # the noise floor: late echoes most
```
"""
struct RicianMean{M<:MRIModel,S<:AbstractVector} <: MRIModel
    model::M
    σ::S                                # each observation's σ, after complex averaging
    # By position, the model and one σ per observation. An inner constructor (the only way to make
    # one), so a RicianMean never wraps another, which would add the noise floor again.
    function RicianMean(model::MRIModel, σ::AbstractVector)
        _refuse_ricianmean(model)
        return new{typeof(model),typeof(σ)}(model, σ)
    end
end

# By keyword: σ one number or one per observation, divided by √NEX for complex averaging
function RicianMean(m::MRIModel; σ, averages = nothing, averaging::Symbol = :complex)
    averaging in (:complex, :magnitude) || throw(ArgumentError("RicianMean: `averaging` is " *
        ":complex (the floor falls with the averages) or :magnitude (it stays), got :$averaging"))
    n = nobs(m)
    σv = σ isa Real ? fill(Float64(σ), n) : Float64.(collect(σ))
    length(σv) == n || throw(DimensionMismatch("RicianMean: $(length(σv)) σ for $n observations"))
    usable(s) = isfinite(s) && s > 0
    all(usable, σv) || throw(ArgumentError("RicianMean: σ, the noise SD, must be finite and > 0; " *
                                           "got $σ"))

    if averages !== nothing
        _check_averages(averages, n, nothing)        # whole numbers ≥ 1, as `simulate`'s
        if averaging === :complex
            σv = σv ./ sqrt.(_averages(averages, n))
        end
    end

    return RicianMean(m, σv)
end

# The wrapped model's parameters, observations and hooks (its derived quantities too, both ways:
# a fit of the Rician mean of DTI gives FA and MD, and `nominal` takes qMT's MPF); the signal
# through the Rician mean.
parameters(w::RicianMean) = parameters(w.model)
nobs(w::RicianMean) = nobs(w.model)
datastart(w::RicianMean, y, p) = datastart(w.model, y, p)
relabel(w::RicianMean, θ) = relabel(w.model, θ)
derived(w::RicianMean, p) = derived(w.model, p)
fromderived(::Type{<:RicianMean{M}}, q::NamedTuple) where {M} = fromderived(M, q)
fromderived(::Type{<:RicianMean{M}}) where {M} = fromderived(M)
_with_precision(w::RicianMean, ::Type{T}) where {T} =
    RicianMean(_with_precision(w.model, T), Vector{T}(w.σ))

# A RicianMean's signal has the noise floor in it already; another RicianMean, the Rician likelihood
# and Rician noise would add it again. Refused where they are given one: RicianMean's constructor,
# `fit`, `crlb`, `simulate`, `ricianbound`.
_refuse_ricianmean(m) = m isa RicianMean && throw(ArgumentError("a RicianMean's signal has the " *
    "noise floor in it already: another RicianMean, the Rician likelihood (likelihood = :rician, " *
    "ricianbound) or Rician noise (noise = :rician) would add it again; give them the model " *
    "inside it (to judge a least-squares fit of the RicianMean: simulate_with = model => θ)"))

# The wrapped model's signal, then each observation's Rician mean
function signal!(out, w::RicianMean, p)
    signal!(out, w.model, p)
    @inbounds for j in eachindex(out, w.σ)
        out[j] = ricianmean(abs(out[j]), w.σ[j])
    end
    return out
end
