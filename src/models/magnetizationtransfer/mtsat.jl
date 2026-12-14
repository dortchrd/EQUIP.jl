# =================================================================================================
# MTsat, the magnetization transfer saturation (Helms et al., Magn Reson Med 2008;60:1396, erratum
# 2010;64:1856), calculated from three FLASH images: not a model, as MTR is not (three images for
# three unknowns; design.md item 5)
#
#   S = A·α·R1·TR / (R1·TR + α²/2)            PD- and T1-weighted, without the MT pulse
#   S = A·α·R1·TR / (R1·TR + α²/2 + δ)        MT-weighted
#
# the FLASH equations in their small-flip-angle, short-TR forms, δ the free pool's additional
# saturation by one MT pulse per TR. Solved exactly, as qMRLab's MTSAT_exec (MIT License) writes it
# (the algebra of the Spinal Cord Toolbox's and the hMRI toolbox's too), α in radians:
#
#   R1 = ½·(α_T1·S_T1/TR_T1 − α_PD·S_PD/TR_PD) / (S_PD/α_PD − S_T1/α_T1)
#   A  = S_PD·S_T1·(TR_PD·α_T1/α_PD − TR_T1·α_PD/α_T1) / (TR_PD·α_T1·S_T1 − TR_T1·α_PD·S_PD)
#   δ  = (A·α_MT/S_MT − 1)·R1·TR_MT − α_MT²/2
#
# B1, Helms' pipeline (Helms, Weiskopf & Lutti, arXiv:2104.14878, 2021; the hMRI toolbox's): δ at
# the nominal flip angles, where a flip-angle error fT scales A by fT and R1 by 1/fT², cancelling
# the fT² of the MT pulse's saturation to first order; then the residual corrected,
#
#   δ_corrected = δ·(1 − C)/(1 − C·fT)                              (Helms 2021, Eq. 9)
#
# C = 0.4 for the MPM protocol's MT pulse (Weiskopf et al., Front Neurosci 2013; Helms 2021
# measured 0.402 in white matter, 0.385 in grey); another pulse's from EQUIP's qMT models,
# `mtsatcalibration`. qMRLab and the Spinal Cord Toolbox instead correct R1 and A for B1 but keep
# the MT image's nominal angle, which leaves 5-6% at fT = 1.2 against 1.5-1.8% (design.md item 5).
# =================================================================================================

"""
    mtsat(S_MT, S_PD, S_T1; FA, TR, mask = nothing) -> (MTsat, R1, A)

MT saturation (Helms et al. 2008) from an MT-, a PD- and a T1-weighted FLASH image, at the nominal
flip angles: a named tuple of MTsat (a fraction), the apparent R1 (1/s) and the amplitude A. `FA`
(degrees) and `TR` (s) by image, `FA = (MT = 6, PD = 6, T1 = 21)`; the PD- and T1-weighted images'
FA²/TR must differ. Numbers, arrays and `mask` as for [`mtr`](@ref); `NaN` where an image is not
positive or R1, A or MTsat is not finite. With a B1 map: MTsat by [`b1correctedmtsat`](@ref), R1
and A as `R1 .* B1.^2` and `A ./ B1`.

```julia
# mt, pd, t1: your MT-, PD- and T1-weighted images
r = mtsat(mt, pd, t1; FA = (MT = 6, PD = 6, T1 = 21), TR = (MT = 0.025, PD = 0.025, T1 = 0.011),
          mask)
# a qMT model's images (PD, T1, MT): the MTsat a tissue shows
m = QMTYarnykh(; offset = [0.0, 0.0, 2e3], mtpulse = gaussianpulse(1, 4e-3), mtflip = [0, 0, 220],
               ts = 0.5e-3, TR = [0.0237, 0.0187, 0.0237], FA = [6, 20, 6])
y = signal(m, merge(nominal(m), (R1obs = 1.1,)))   # white matter
mtsat(y[3], y[1], y[2]; FA = (MT = 6, PD = 6, T1 = 20),
      TR = (MT = 0.0237, PD = 0.0237, T1 = 0.0187)).MTsat
```
"""
function mtsat(Smt::Real, Spd::Real, St1::Real; FA, TR)
    _checkpdt1(FA, TR)
    return _mtsat(Smt, Spd, St1; FA, TR)
end

# Arrays: each voxel by `_mtsat`, then its three results split into three maps (`r` holds one
# named tuple per voxel), NaN outside the mask
function mtsat(Smt::AbstractArray{<:Real}, Spd::AbstractArray{<:Real}, St1::AbstractArray{<:Real};
               FA, TR, mask = nothing)
    _checkpdt1(FA, TR)                                   # once, not in every voxel
    r = _mtsat.(Smt, Spd, St1; FA, TR)
    out = (MTsat = getfield.(r, :MTsat), R1 = getfield.(r, :R1), A = getfield.(r, :A))
    if mask !== nothing
        for x in out
            x .= ifelse.(iszero.(mask), NaN, x)
        end
    end
    return out
end

# The protocol check, for both methods: α/S = 1/A + (α²/TR)/(2·A·R1), so equal α²/TR leave R1 and
# A undetermined (with noise the closed forms give R1 = −α²/(2·TR), finite and wrong, everywhere)
function _checkpdt1(FA, TR)
    FA.PD^2 / TR.PD != FA.T1^2 / TR.T1 && return nothing
    throw(ArgumentError("mtsat: the PD- and T1-weighted images need different FA²/TR; " *
                        "got FA = $FA, TR = $TR"))
end

# One voxel: R1, A and δ by the closed forms (the header's equations); NaN where an image is not
# positive or a result is not finite
function _mtsat(Smt, Spd, St1; FA, TR)
    αmt, αpd, αt1 = deg2rad(FA.MT), deg2rad(FA.PD), deg2rad(FA.T1)
    R1 = (αt1 * St1 / TR.T1 - αpd * Spd / TR.PD) / 2 / (Spd / αpd - St1 / αt1)
    A = Spd * St1 * (TR.PD * αt1 / αpd - TR.T1 * αpd / αt1) /
        (TR.PD * αt1 * St1 - TR.T1 * αpd * Spd)
    δ = (A * αmt / Smt - 1) * R1 * TR.MT - αmt^2 / 2

    valid_images = Smt > 0 && Spd > 0 && St1 > 0
    valid_results = all(isfinite, (R1, A, δ))
    if valid_images && valid_results
        return (MTsat = δ, R1 = R1, A = A)
    else
        return (MTsat = oftype(δ, NaN),
                R1 = oftype(R1, NaN),
                A = oftype(A, NaN))
    end
end

"""
    b1correctedmtsat(MTsat, B1, C)

MTsat at the nominal flip angles (from `mtsat`) corrected for B1, the actual flip angle over the
nominal: MTsat·(1 − C)/(1 − C·B1) (Helms et al. 2021). `C` depends on the MT pulse: 0.4 for the
MPM protocol's (220°, 4 ms Gaussian, 2 kHz at 3T; Weiskopf et al. 2013); for another,
[`mtsatcalibration`](@ref). Numbers or maps; `NaN` where B1 is not positive, the result is not
finite, or B1 lies past the correction's singularity at 1/C (C = 1: everywhere).

```julia
# mt, pd, t1: your MT-, PD- and T1-weighted images; b1map: your B1 map (relative)
r = mtsat(mt, pd, t1; FA = (MT = 6, PD = 6, T1 = 21), TR = (MT = 0.025, PD = 0.025, T1 = 0.011),
          mask)
M = b1correctedmtsat(r.MTsat, b1map, 0.4)              # the MPM protocol's MT pulse
```
"""
function b1correctedmtsat(MTsat::Real, B1::Real, C::Real)
    f = (1 - C) / (1 - C * B1)      # singular at B1 = 1/C; positive on the side holding B1 = 1
    M = MTsat * f
    return B1 > 0 && f > 0 && isfinite(M) ? M : oftype(M, NaN)
end

# ... over maps, voxel by voxel
b1correctedmtsat(MTsat::AbstractArray{<:Real}, B1, C) = b1correctedmtsat.(MTsat, B1, C)

"""
    mtsatcalibration(m, θ; indices = (PD = 1, T1 = 2, MT = 3), B1 = 0.8:0.1:1.2) -> C

The constant `C` of [`b1correctedmtsat`](@ref) for a protocol and a tissue, from EQUIP's qMT
models: the C that makes the corrected MTsat of the model's noise-free images least dependent on
B1 over the values `B1`, by least squares on δ(b)·(1 − C) − δ(1)·(1 − C·b), linear in C (the
corrected MTsat's deviation from δ(1), weighted by 1 − C·b). `m` is a pulsed-MT SPGR model
(`QMTYarnykh`, `QMTSledPike`, `QMTMAMT`) whose acquisition holds the three images, the MT pulse off
in the PD- and T1-weighted ones (`indices`, each image's index in it); `θ` the tissue, every
parameter. Not `QMTRamani`: it leaves out the excitations, so its PD- and T1-weighted images are
M0f whatever the flip angle, TR or B1, and carry none of what MTsat measures. For the MPM
protocol, 0.38-0.39 in white and grey matter (Helms 2021 measured 0.40 in vivo).

```julia
m = QMTYarnykh(; offset = [0.0, 0.0, 2e3], mtpulse = gaussianpulse(1, 4e-3), mtflip = [0, 0, 220],
               ts = 0.5e-3, TR = [0.0237, 0.0187, 0.0237], FA = [6, 20, 6])
C = mtsatcalibration(m, merge(nominal(m), (R1obs = 1.1,)))         # white matter
```
"""
function mtsatcalibration(m::Union{QMTYarnykh,QMTSledPike,QMTMAMT}, θ;
                          indices = (PD = 1, T1 = 2, MT = 3),
                          B1 = 0.8:0.1:1.2)
    # the three images in the model's acquisition: the MT pulse off, off, on; their FA and TR
    (; PD, T1, MT) = indices
    if !(iszero(m.B1e[PD]) && iszero(m.B1e[T1]) && m.B1e[MT] > 0)
        throw(ArgumentError("mtsatcalibration: the MT pulse must be off in the PD- and " *
                            "T1-weighted images and on in the MT-weighted one " *
                            "(B1e = $(m.B1e[[PD, T1, MT]]))"))
    end
    FA = (MT = m.FA[MT], PD = m.FA[PD], T1 = m.FA[T1])
    TR = (MT = m.TR[MT], PD = m.TR[PD], T1 = m.TR[T1])

    # MTsat at the nominal flip angles, from the model's images at each B1
    function mtsatat(bi)
        S = signal(m, merge(θ, (B1 = bi,)))
        return mtsat(S[MT], S[PD], S[T1]; FA, TR).MTsat
    end
    b = union(1.0, B1)                     # B1 = 1, the reference, first; each value simulated once
    δ = mtsatat.(b)
    δref = δ[1]

    # C by closed-form least squares on δ(b)·(1 − C) − δref·(1 − C·b), the correction
    # cross-multiplied, linear in C (NaN when the values leave C undetermined)
    u = δ .- δref
    v = δ .- b .* δref
    return sum(u .* v) / sum(abs2, v)
end
