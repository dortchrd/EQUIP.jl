# =================================================================================================
# NODDI: sticks and a zeppelin dispersed over orientations, and a ball
#
#   S = S0·[(1 − viso)·(vic·A_ic + (1 − vic)·A_ec) + viso·A_iso]
#   A_ic  = stick(b, D∥, v)                  the sticks averaged over the distribution
#                                            (intra-neurite)
#   A_ec  = extraneurite(b, D∥, D⊥, v)       the zeppelin, D⊥ = (1 − vic)·D∥ (the tortuosity
#                                            limit), averaged (extra-neurite)
#   A_iso = iso(b, Diso)                     a ball (CSF, free water)
#
# v is the image's view of the neurites' distribution (dispersion.jl): w(g) for Watson's, B(g) for
# Bingham's. The two models differ in the distribution; each averages the zeppelin either way:
#
#                                 WatsonNODDI (κ about μ)     BinghamNODDI (κ, β: a fan about μ)
#   extraneurite = tensoraverage  Zhang et al. 2012           Tariq et al. 2016
#     (the tensor averaged)
#   extraneurite = zeppelin       as dmipy disperses NODDI    as dmipy
#     (the signal averaged)
#
# Both fix D∥ and Diso at Zhang 2012's in vivo values, 1.7e-3 and 3.0e-3 mm²/s, as the NODDI
# toolbox does, bound ODI as it does, and start the orientation from the voxel's diffusion tensor.
#
# --- Watson: WatsonNODDI (Zhang et al., NeuroImage 2012;61:1000) ---------------------------------
#
#   w = watson(κ, μ): W(n) ∝ exp(κ·(μ·n)²) about μ(θ, φ),  ODI = (2/π)·arctan(1/κ)
#   tensoraverage: a zeppelin along μ, its tensor averaged over W, (D∥ₑ, D⊥ₑ) =
#   watsontensor(D∥, D⊥, w): the approximation NODDI makes (Eq. 5)
#
# At κ → ∞ (ODI → 0) it is StickZeppelinBall with Dax = D∥ (multicompartment.jl); at κ = 0
# (ODI = 1) the sticks' spherical mean, with an isotropic tensor (tensoraverage) or the
# zeppelin's spherical mean (zeppelin).
#
# --- Bingham: BinghamNODDI (Tariq et al., NeuroImage 2016;133:207) -------------------------------
#
#   NODDI with anisotropic dispersion, the neurites fanning more in one plane than across it:
#   B = bingham(κ, β, μ, μβ): B(n) ∝ exp(κ·(μ·n)² + β·(μβ·n)²),  0 ≤ β ≤ κ
#   tensoraverage: the tensor averaged over B, of three eigenvalues (binghamtensor), its signal
#   exp(−b·gᵀD_ec·g)
#
# μ(θ, φ) the mean orientation, μβ ⊥ μ the direction the neurites fan toward (the angle ψ about
# μ), μ3 = μ × μβ the third axis. β = 0 is Watson's; as β grows the distribution spreads in the
# plane of μ and μβ, and at β = κ it is uniform in that plane (a girdle about μ3). The
# parameterization is dmipy's (its `SD2Bingham`: κ = cot(π·ODI/2), β = betafraction·κ, ψ about
# μ); Tariq 2016 is its source.
# =================================================================================================

# ODI's lower bound: κ = 64, the NODDI toolbox's largest concentration
const _ODI_MIN = 2 / π * atan(1 / 64)

# κ from ODI = (2/π)·arctan(1/κ): κ = cot(π·ODI/2), 0 at ODI = 1
@inline _kappa(ODI) = cot(oftype(float(ODI), π) * ODI / 2)

# =================================================================================================
# Watson: WatsonNODDI (the header)
# =================================================================================================

"""
    WatsonNODDI(; b, g, extraneurite = tensoraverage)

NODDI, neurite orientation dispersion and density imaging (Zhang et al., NeuroImage
2012;61:1000): sticks (neurites) and a zeppelin (the space around them, its radial diffusivity
from the tortuosity limit) spread over orientations about μ(θ, φ) by a Watson distribution, and
a ball (CSF),

    S = S0·[(1 − viso)·(vic·A_ic + (1 − vic)·A_ec) + viso·exp(−b·Diso)]

- acquisition: `b` (s/mm²) and the gradient direction `g` (a unit vector) of every image, from a
  .bval and a .bvec by [`diffusionencoding`](@ref); two shells or more (e.g. b = 700 or 1000
  and 2000 or more), as NODDI needs
- option: `extraneurite`, how the zeppelin is averaged over the orientations:
  [`tensoraverage`](@ref), its diffusion tensor (Zhang's; the default), or [`zeppelin`](@ref),
  its signal (below)
- free by default: `S0`; `vic`, the intra-neurite fraction of the tissue (the neurite density
  index, NDI; the toolbox's `ficvf`); `viso`, the isotropic (CSF) fraction (`fiso`); `ODI`, the
  orientation dispersion index (2/π)·arctan(1/κ), from 0.01 (κ = 64, the toolbox's bound) to 1
  (isotropic); `theta` and `phi`, the mean orientation μ (radians, unbounded: reported in the
  upper hemisphere, z ≥ 0)
- fixed by default: `Dpar` = 1.7e-3 mm²/s, the intrinsic diffusivity along a neurite (also the
  zeppelin's parallel one); `Diso` = 3.0e-3 mm²/s, the ball's (Zhang 2012's in vivo values);
  estimated, `Dpar` up to 3.05e-3 (free water's, as an intrinsic diffusivity), `Diso` up to 4e-3
- derived: `kappa`, the Watson concentration κ = 1/tan(π·ODI/2)

The orientation starts from the voxel's diffusion tensor, as [`StickZeppelin`](@ref)'s.

With `extraneurite = zeppelin` every compartment is averaged the same way, as a voxel's signal is
the sum of its parts' (two regions of differently oriented fibers give the mean of their
signals), as in SMT and the Standard Model (Novikov et al., NeuroImage 2019) and as dmipy
disperses NODDI. Zhang's tensor average is the limit where each extra-neurite water molecule
samples many orientations within the diffusion time. The two differ by 2–4% at b = 2500, which
the residuals cannot show, and shift white matter's vic and ODI by about 1.5–2 SDs at SNR 100: a
choice to make, and to report.

```julia
using EQUIP: zeppelin   # public, not exported

acq = diffusionencoding("dwi.bval", "dwi.bvec")
res = fit(WatsonNODDI(; acq...), dwi; mask)
res = fit(WatsonNODDI(; acq..., extraneurite = zeppelin), dwi; mask)   # the signal averaged
```
"""
@mrimodel function WatsonNODDI(b, g, extraneurite = tensoraverage;
                               S0 = Free(start = :scale, lower = 0),
                               vic = Free(start = 0.5, lower = 0, upper = 1),
                               viso = Free(start = 0.1, lower = 0, upper = 1),
                               ODI = Free(start = 0.3, lower = _ODI_MIN, upper = 1),
                               theta = Free(start = :data),    # the mean orientation: from the
                               phi = Free(start = :data),      #   voxel's tensor, unbounded
                               Dpar = Fixed(1.7e-3; lower = 0, upper = _DFREE),
                               Diso = Fixed(3.0e-3; lower = 0, upper = _DMAX))
    @hoist w = watson(_kappa(ODI), fiberdirection(theta, phi))  # the neurites' distribution
    v = w(g)                                                    # this image's view of it
    Aic = stick(b, Dpar, v)
    Aec = extraneurite(b, Dpar, (1 - vic) * Dpar, v)            # D⊥: the tortuosity limit
    return S0 * ((1 - viso) * (vic * Aic + (1 - vic) * Aec) + viso * iso(b, Diso))
end

# κ reported; the orientation started from the voxel's tensor, reported in the upper hemisphere
derived(::WatsonNODDI, p) = (kappa = _kappa(p.ODI),)
datastart(m::WatsonNODDI, y, p) = _tensordirection(m, y)
relabel(::WatsonNODDI, θ) = _upperdirection(θ)

# =================================================================================================
# Bingham: BinghamNODDI (the header)
# =================================================================================================

"""
    BinghamNODDI(; b, g, extraneurite = tensoraverage)

NODDI with anisotropic orientation dispersion, the Bingham distribution (Tariq et al.,
NeuroImage 2016;133:207): neurites that fan more in one plane than across it, as where fibers
fan out or bend,

    S = S0·[(1 − viso)·(vic·A_ic + (1 − vic)·A_ec) + viso·exp(−b·Diso)]
    B(n) ∝ exp(κ(μ·n)² + β(μβ·n)²)

- acquisition: as [`WatsonNODDI`](@ref)'s (`b`, `g`; two shells or more)
- option: `extraneurite`, as WatsonNODDI's: [`tensoraverage`](@ref), the zeppelin's tensor
  averaged over the distribution (Tariq's; the default), or [`zeppelin`](@ref), its signal
- free by default: `S0`, `vic`, `viso`, `ODI` (κ = cot(π·ODI/2), 0.01 to 1, as WatsonNODDI's), and
  `betafraction`, β/κ from 0 (Watson: [`WatsonNODDI`](@ref)) to 1 (spread evenly in the fan's
  plane); `theta`, `phi`, the mean orientation μ, and `psi`, the fan's direction μβ as an angle
  about μ (radians, unbounded: reported with μ in the upper hemisphere and ψ in [0, π))
- fixed by default: `Dpar` = 1.7e-3, `Diso` = 3.0e-3 mm²/s, as WatsonNODDI's
- derived, Tariq 2016's indices (Eqs. 17–22): `kappa`, `beta`; `ODIP` = (2/π)·arctan(1/(κ − β)),
  the dispersion along the primary dispersion orientation μβ (the fan's plane); `ODItot` =
  (2/π)·arctan(1/√((κ − β)·κ)), the overall dispersion; `DAB` = (2/π)·arctan(β/(κ − β)), the
  dispersion anisotropy, 0 for Watson and 1 at β = κ; `DAT` = (τ2 − τ3)/τ1, the planarity of the
  orientation tensor ⟨nnᵀ⟩ (eigenvalues τ1 ≥ τ2 ≥ τ3). The fitted `ODI` is Tariq's ODI_S, the
  dispersion along μ3 (across the fan), (2/π)·arctan(1/κ)

The orientations start from the voxel's diffusion tensor: μ its principal eigenvector, as
[`StickZeppelin`](@ref)'s, and ψ from its second (the fan spreads the diffusion along μβ).

```julia
res = fit(BinghamNODDI(; diffusionencoding("dwi.bval", "dwi.bvec")...), dwi; mask)
```
"""
@mrimodel function BinghamNODDI(b, g, extraneurite = tensoraverage;
                                S0 = Free(start = :scale, lower = 0),
                                vic = Free(start = 0.5, lower = 0, upper = 1),
                                viso = Free(start = 0.1, lower = 0, upper = 1),
                                ODI = Free(start = 0.3, lower = _ODI_MIN, upper = 1),
                                betafraction = Free(start = 0.3, lower = 0, upper = 1),
                                theta = Free(start = :data),   # the orientations: from the
                                phi = Free(start = :data),     #   voxel's tensor, unbounded
                                psi = Free(start = :data),
                                Dpar = Fixed(1.7e-3; lower = 0, upper = _DFREE),
                                Diso = Fixed(3.0e-3; lower = 0, upper = _DMAX))
    @hoist begin
        κ = _kappa(ODI)
        μ, μβ = _binghamaxes(theta, phi, psi)                   # the mean orientation, the fan's
        B = bingham(κ, betafraction * κ, μ, μβ)                 # the neurites' distribution
    end
    v = B(g)                                                    # this image's view of it
    Aic = stick(b, Dpar, v)
    Aec = extraneurite(b, Dpar, (1 - vic) * Dpar, v)            # D⊥: the tortuosity limit
    return S0 * ((1 - viso) * (vic * Aic + (1 - vic) * Aec) + viso * iso(b, Diso))
end

# Tariq et al. 2016's indices (Eqs. 17–22; checked against their Table 1 in the tests), written
# with two-argument arctangents, arctan(y/x) = atan(y, x), so that they stay defined, with finite
# derivatives, where κ − β = 0 (β = κ) or κ = 0 (ODI = 1): ODI_P = (2/π)·atan(1, κ − β), DA_B =
# (2/π)·atan(β, κ − β) = (2/π)·atan(f, 1 − f) with f = β/κ. (Their Eq. 18 prints ODI_S with
# κ − β; their text and Table 1 have 1/κ, the fitted ODI.) τ, the orientation tensor's eigenvalues,
# are the distribution's moments along its axes.
function derived(::BinghamNODDI, p)
    κ = _kappa(p.ODI)
    f = p.betafraction
    β = f * κ
    c = 2 / oftype(κ, π)
    _, τ1, τ2, τ3 = _binghammoments(κ, β)

    return (kappa = κ, beta = β, ODIP = c * atan(one(κ), κ - β),
            ODItot = c * atan(one(κ), sqrt(κ * (κ - β))), DAB = c * atan(f, 1 - f),
            DAT = (τ2 - τ3) / τ1)
end

# The start from the voxel's tensor: μ its principal eigenvector, μβ its second (a fan spreads the
# diffusion most along μ, then along the fan); ψ the second's angle about μ
function datastart(m::BinghamNODDI, y, p)
    T = eltype(y)
    U = _tensorvectors(m, y)
    # without a tensor (too few directions, say), μ along x
    U === nothing && return (theta = T(π) / 2, phi = zero(T), psi = zero(T))

    n = _upperhemisphere(U[:, 3])                                # μ: the principal eigenvector
    θ, φ = acos(clamp(n[3], -one(T), one(T))), atan(n[2], n[1])

    _, eθ, eφ = _binghamaxes(θ, φ, zero(T))                      # ψ = 0: μβ = e_θ, μ3 = e_φ
    v = U[:, 2]                                                  # μβ: the second eigenvector
    return (theta = θ, phi = φ, psi = mod(atan(inner(v, eφ), inner(v, eθ)), T(π)))
end

# μ in the upper hemisphere (as the other directional models), and ψ for the same fan: μβ (or −μβ,
# the same fan) as an angle about the new μ from its e_θ, in [0, π)
function relabel(::BinghamNODDI, θ)
    hasangles = haskey(θ, :theta) && haskey(θ, :phi) && haskey(θ, :psi)
    hasangles || return θ

    μ, μβ, _ = _binghamaxes(θ.theta, θ.phi, θ.psi)
    u = _upperhemisphere(μ)                                      # μ, in the upper hemisphere
    t, f = acos(clamp(u[3], -one(u[3]), one(u[3]))), atan(u[2], u[1])

    _, eθ, eφ = _binghamaxes(t, f, zero(t))                      # μβ's angle about the new μ
    ψ = mod(atan(inner(μβ, eφ), inner(μβ, eθ)), oftype(t, π))
    return merge(θ, (theta = t, phi = f, psi = ψ))
end
