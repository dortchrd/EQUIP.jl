# =================================================================================================
# Compartments: the diffusion compartments models are written with (exported by EQUIP)
#
#   iso(b, D)                   exp(−b·D)                         isotropic: no view (D = 0: a dot)
#   stick(b, D, view)           exp(−b·D·ξ²)                      a cylinder of zero radius
#   zeppelin(b, D∥, D⊥, view)   exp(−b·D⊥)·exp(−b·(D∥ − D⊥)·ξ²)   an axially symmetric tensor
#
# b in s/mm², D in mm²/s; ξ the cosine between the fiber and the gradient direction. The view, the
# last argument of a stick or a zeppelin, says which directions its signal is seen along, and
# Julia picks the method by the view's type:
#
#   ξ            one gradient direction, at cosine ξ to the fiber: what each image samples
#   powder       every direction, averaged: the spherical mean (NMR's powder average; SMT)
#   w(g), B(g)   a distribution of fiber directions, Watson or Bingham, seen along the gradient
#                direction g (dispersion.jl; NODDI)
#
# The isotropic compartment is the same in every view and takes none; `stick(b, D)` without a
# view is an error that says which to write. The cosine for image j comes from `fiberdirection`
# (directions.jl) and EQUIP's dot product: ξ = inner(g[j], n). Below: the view `powder`, which
# the compartments' methods are chosen by; the compartments; the integral their spherical means
# share (`_meanexp`).
#
# The names are the literature's: the compartments of Panagiotaki et al.'s taxonomy (NeuroImage
# 2012: ball, stick, zeppelin, tensor, cylinder, sphere, dot) and of Microstructure.jl (Gong &
# Yendiki, Imaging Neuroscience 2026: Cylinder, Stick, Zeppelin, Sphere, Iso), whose names EQUIP
# follows: `iso` is Panagiotaki's ball, and with D = 0 the dot (Gong & Yendiki, section 2.2.1.5).
# A model made of them is a multi-compartment model. ("Kernel", in the standard-model and SMI
# papers, is the signal of one fiber bundle, its compartments together: a stick plus a zeppelin
# is one; Gong & Yendiki's Eqs. 6–8 use ξ = g·n, as here.)
#
# Plain functions, for writing a multi-compartment model as its paper writes it (ball and stick,
# direction-averaged):
#
#   @mrimodel PowderBallStick(b; S0 = Free(start = :scale, lower = 0),
#                             f = Free(start = 0.5, lower = 0, upper = 1),
#                             d = Free(start = 1.7e-3, lower = 0, upper = 3e-3)) =
#       S0 * ((1 - f) * iso(b, d) + f * stick(b, d, powder))
#
# Such a model is an ordinary one (a struct, `parameters`, `signal!`), EQUIP's own included, and
# the compartments cost nothing against the equation written out: the compiler inlines them. A
# model of one or two exponentials writes its equation out instead, as its paper does (ADCDecay,
# IVIM: CONTRIBUTING.md, section 2): `iso` would claim an isotropic compartment, and ADCDecay
# along one direction is not one.
#
# Diffusion only. Microstructure.jl's compartments carry a T2 each (the factor e^(−t/T2) of Gong &
# Yendiki's Eqs. 1–5, included only with multi-TE data); here a compartment's T2 weighting is
# written in the model's equation, `vax * exp(-TE / T2ax) * stick(...)`, in a model whose
# acquisition has the echo times to measure it (SMTT2), so the others have no T2 to switch off.
# More: docs/guide.md, "Compartments", and examples/compartments.jl.
#
# Kaden et al., NeuroImage 2016; Panagiotaki et al., NeuroImage 2012; Gong & Yendiki, Imaging
# Neuroscience 2026 (doi:10.1162/IMAG.a.1102).
# =================================================================================================

# `Powder` is a type with one value, `powder`: a stick or a zeppelin given it picks its
# spherical-mean method; given a number, its directional one; given w(g) or B(g), its dispersed
# one (dispersion.jl). Julia chooses the method by the argument's type, when compiling
# (dispatch), so the view costs no test at run time.
struct Powder end

"""
    powder

The view of a diffusion compartment averaged over all gradient directions: the spherical mean
(NMR's powder average), what SMT fits. `stick(b, D, powder)`; `stick(b, D, ξ)` is one direction.

```julia
using EQUIP: powder, stick, zeppelin   # public, not exported

stick(1000.0, 2e-3, powder)               # 0.598: the sticks' mean over all directions
zeppelin(1000.0, 2e-3, 0.5e-3, powder)    # a zeppelin's
```
"""
const powder = Powder()

"""
    iso(b, D) = exp(−b·D)

An isotropic compartment: Gaussian diffusion, the same along every direction and in the powder
average, so it takes no view. As Gong & Yendiki use it (Imaging Neuroscience 2026, Eq. 5): CSF or
free water (D about 3e-3 mm²/s at body temperature), an extra-cellular space (D from the tissue),
or, with D = 0, immobile water (a signal of 1 at every b: the "dot" of Panagiotaki et al.,
NeuroImage 2012, whose name for this compartment is the "ball").

```julia
using EQUIP: iso   # public, not exported

iso(1000.0, 1e-3)                # exp(−1)
iso(4000.0, 0.0)                 # 1: a dot
```
"""
@inline iso(b, D) = exp(-b * D)

"""
    stick(b, D, ξ)         along one gradient direction: exp(−b·D·ξ²)
    stick(b, D, powder)    the spherical mean: √π·erf(√(b·D)) / (2√(b·D))

A stick: a cylinder of zero radius, diffusion along the fiber only (an axon in SMT, a neurite in
NODDI), b in s/mm², D in mm²/s. With a number `ξ`, the cosine of the angle between the fiber and
the gradient, the signal along that one direction; with `powder`, the signal averaged over all
gradient directions (1 at b = 0), the directional signal's average over ξ ∈ [0, 1] (Kaden et al.,
NeuroImage 2016). Averaged over a distribution of fiber directions instead: [`watson`](@ref),
[`bingham`](@ref).

```julia
using EQUIP: powder, stick   # public, not exported

stick(1000.0, 2e-3, 1.0)         # exp(−2): along the fiber
stick(1000.0, 2e-3, 0.0)         # 1: across it
stick(1000.0, 2e-3, powder)      # 0.598: the spherical mean at b = 1000 s/mm²
```
"""
function stick end                       # the function, for the docstring (CONTRIBUTING.md)

# S(ξ) = exp(−b·D·ξ²): diffusion along the fiber only, seen at the cosine ξ to it
@inline stick(b, D, ξ::Real) = exp(-b * D * ξ^2)

# S̄ = ∫₀¹ exp(−b·D·ξ²) dξ = √π·erf(√(b·D)) / (2√(b·D))                     (Gong & Yendiki, Eq. 3)
@inline stick(b, D, ::Powder) = _meanexp(b * D)

# Without a view: an error that says which to write
stick(b, D) = throw(ArgumentError("stick(b, D) needs its view: stick(b, D, powder) for the " *
    "spherical mean, stick(b, D, ξ) along one direction at cosine ξ to the fiber"))

"""
    zeppelin(b, D∥, D⊥, ξ)         along one direction: exp(−b·D⊥)·exp(−b·(D∥ − D⊥)·ξ²)
    zeppelin(b, D∥, D⊥, powder)    the spherical mean

A zeppelin: an axially symmetric tensor, diffusivity D∥ along the fiber and D⊥ across it (the
extra-axonal space in SMT and NODDI), b in s/mm², D in mm²/s. With a number `ξ`, the cosine
between the fiber and the gradient, the signal along that one direction (Gong & Yendiki, Imaging
Neuroscience 2026, Eq. 7); with `powder`, its average over all directions,
exp(−b·D⊥)·√π·erf(√(b·(D∥ − D⊥))) / (2√(b·(D∥ − D⊥))) (their Eq. 1; Kaden et al., NeuroImage
2016). Averaged over a distribution of fiber directions instead: [`watson`](@ref),
[`bingham`](@ref). With D⊥ = (1 − v_ax)·D_ax, the tortuosity limit, it is Kaden's extra-axonal
compartment; with D∥ = D⊥ = D, it is `iso(b, D)`.

D⊥ > D∥ (an oblate tensor) is allowed and correct in both views: the spherical mean then takes
the imaginary error function, exp(−b·D⊥)·√π·erfi(√(b·(D⊥ − D∥))) / (2√(b·(D⊥ − D∥))). Whether
it is physical is the model's to say: to keep D⊥ ≤ D∥, give the model a fraction, D⊥ =
fperp·D∥ with 0 ≤ fperp ≤ 1 (as Microstructure.jl does; SMT's tortuosity limit is the case
fperp = 1 − v_ax).

```julia
using EQUIP: powder, zeppelin   # public, not exported

zeppelin(1000.0, 2e-3, 0.5e-3, 1.0)      # exp(−2): along the fiber
zeppelin(1000.0, 2e-3, 0.5e-3, 0.0)      # exp(−0.5): across it
zeppelin(1000.0, 2e-3, 0.5e-3, powder)   # the spherical mean
```
"""
function zeppelin end                    # the function, for the docstring (as `stick`'s above)

# S(ξ) = exp(−b·D⊥)·exp(−b·(D∥ − D⊥)·ξ²): every direction sees D⊥; only the excess D∥ − D⊥
# depends on the angle (= exp(−b·D∥·ξ² − b·D⊥·(1 − ξ²)), Gong & Yendiki, Eq. 7). One exp of the
# two exponents: the same numbers as the product, without a second exp per image.
@inline zeppelin(b, Dpar, Dperp, ξ::Real) = exp(-b * Dperp - b * (Dpar - Dperp) * ξ^2)

# S̄ = exp(−b·D⊥)·∫₀¹ exp(−b·(D∥ − D⊥)·ξ²) dξ: the same factors, the angle's averaged
#   = exp(−b·D⊥)·√π·erf(√(b·(D∥ − D⊥))) / (2√(b·(D∥ − D⊥)))                (Gong & Yendiki, Eq. 1)
@inline zeppelin(b, Dpar, Dperp, ::Powder) = exp(-b * Dperp) * _meanexp(b * (Dpar - Dperp))

# Without a view: an error that says which to write
zeppelin(b, Dpar, Dperp) = throw(ArgumentError("zeppelin(b, D∥, D⊥) needs its view: " *
    "zeppelin(b, D∥, D⊥, powder) for the spherical mean, zeppelin(b, D∥, D⊥, ξ) along one " *
    "direction"))

# ∫₀¹ exp(−a·ξ²) dξ: the mean over all directions of exp(−a·ξ²), ξ the cosine between a fiber and
# a gradient direction spread uniformly over the sphere. Every axially symmetric compartment's
# spherical mean is made of it: the stick's is _meanexp(b·D), the zeppelin's exp(−b·D⊥)·
# _meanexp(b·(D∥ − D⊥)) (and a cylinder's would be the zeppelin's with its restricted D⊥). Closed
# forms:
#   a > 0:  √π·erf(√a) / (2√a)          (Gong & Yendiki's √(π/(4a))·erf(√a))
#   a < 0:  √π·erfi(√−a) / (2√−a)       (exp(+|a|·ξ²): a zeppelin with D⊥ > D∥, oblate)
#   a = 0:  1
# Near 0 (|a| < 0.005, either sign) its Taylor series instead, Σ (−1)ⁿ aⁿ / (n!·(2n + 1)), 6 terms
# (the first left out below 2e-18, under Float64's rounding): no 0/0 at b = 0 or at D∥ = D⊥, and
# no square root, whose derivative is infinite at 0 (the fit's dual numbers would carry it). The
# coefficients are integers, and π enters converted to a's type, so a Float32 fit stays in Float32.
@inline function _meanexp(a)
    if abs(a) < 0.005                   # (comparing a dual number compares its value)
        t = a
        s = 1 - t / 3
        t *= a; s += t / 10
        t *= a; s -= t / 42
        t *= a; s += t / 216
        t *= a; s -= t / 1320
        return s
    elseif a > 0
        x = sqrt(a)
        return erf(x) / x * (sqrt(oftype(x, π)) / 2)
    else
        x = sqrt(-a)
        return erfi(x) / x * (sqrt(oftype(x, π)) / 2)
    end
end
