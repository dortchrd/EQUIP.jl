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
(degrees) and `TR` (s) by image, `FA = (MT = 6, PD = 6, T1 = 21)`. Numbers, arrays, `mask` and
precision as for [`mtr`](@ref); `NaN` where an image is 0, negative or not finite, or the images
leave R1 or A undetermined. The PD- and T1-weighted images need different FA²/TR. With a B1 map:
MTsat by [`b1correctedmtsat`](@ref), R1 and A as `R1 .* B1.^2` and `A ./ B1`.

```julia
r = mtsat(mt, pd, t1; FA = (MT = 6, PD = 6, T1 = 21), TR = (MT = 0.025, PD = 0.025, T1 = 0.011), mask = brain)
y = signal(m, θ)                                   # a qMT model's images: the MTsat a tissue shows
mtsat(y[3], y[1], y[2]; FA, TR).MTsat
```
"""
function mtsat(Smt::Real, Spd::Real, St1::Real; FA, TR)
    # α/S = 1/A + (α²/TR)/(2·A·R1): R1 and A are determined only by two different α²/TR
    all(x -> 0 < x < 90, (FA.MT, FA.PD, FA.T1)) && all(x -> 0 < x < Inf, (TR.MT, TR.PD, TR.T1)) &&
        FA.PD^2 / TR.PD != FA.T1^2 / TR.T1 ||
        throw(ArgumentError("mtsat: FA between 0 and 90°, TR > 0, by image, and the PD- and T1-weighted images' FA²/TR " *
                            "different; got FA = $FA, TR = $TR"))
    smt, spd, st1 = promote(float(Smt), float(Spd), float(St1))
    T = typeof(smt)
    αmt, αpd, αt1 = T.(deg2rad.((FA.MT, FA.PD, FA.T1)))
    trmt, trpd, trt1 = T.((TR.MT, TR.PD, TR.T1))
    R1 = (αt1 * st1 / trt1 - αpd * spd / trpd) / 2 / (spd / αpd - st1 / αt1)
    A = spd * st1 * (trpd * αt1 / αpd - trt1 * αpd / αt1) / (trpd * αt1 * st1 - trt1 * αpd * spd)
    δ = (A * αmt / smt - 1) * R1 * trmt - αmt^2 / 2
    ok = all(isfinite, (smt, spd, st1, R1, A, δ)) && smt > 0 && spd > 0 && st1 > 0
    return ok ? (MTsat = δ, R1 = R1, A = A) : (MTsat = T(NaN), R1 = T(NaN), A = T(NaN))
end
function mtsat(Smt::AbstractArray{<:Real}, Spd::AbstractArray{<:Real}, St1::AbstractArray{<:Real}; FA, TR, mask = nothing)
    r = mtsat.(Smt, Spd, St1; FA, TR)
    out = (MTsat = getfield.(r, :MTsat), R1 = getfield.(r, :R1), A = getfield.(r, :A))
    if mask !== nothing
        for x in out
            x .= ifelse.(iszero.(mask), eltype(x)(NaN), x)
        end
    end
    return out
end

"""
    b1correctedmtsat(MTsat, B1; C)

MTsat at the nominal flip angles (from `mtsat`) corrected for B1, the actual flip angle over the
nominal: MTsat·(1 − C)/(1 − C·B1) (Helms et al. 2021). `C` depends on the MT pulse: 0.4 for the
MPM protocol's (220°, 4 ms Gaussian, 2 kHz at 3T; Weiskopf et al. 2013); for another,
[`mtsatcalibration`](@ref). Numbers or maps, in the precision of MTsat and B1; `NaN` where MTsat or
B1 is not finite, B1 is not positive, or B1 lies past the correction's singularity at 1/C.

```julia
M = b1correctedmtsat(r.MTsat, b1map; C = 0.4)
```
"""
function b1correctedmtsat(MTsat::Real, B1::Real; C::Real)
    isfinite(C) && C != 1 || throw(ArgumentError("b1correctedmtsat: C finite, not 1 (0.4 for the MPM protocol's MT pulse); got $C"))
    δ, b = promote(float(MTsat), float(B1))
    c = oftype(δ, C)
    f = (1 - c) / (1 - c * b)          # singular at B1 = 1/C; positive on the side that holds B1 = 1
    return isfinite(δ) && isfinite(b) && b > 0 && isfinite(f) && f > 0 ? δ * f : oftype(δ, NaN)
end
b1correctedmtsat(MTsat::AbstractArray{<:Real}, B1::Union{Real,AbstractArray{<:Real}}; C::Real) = b1correctedmtsat.(MTsat, B1; C)

"""
    mtsatcalibration(m, θ; images = (PD = 1, T1 = 2, MT = 3), B1 = 0.8:0.1:1.2) -> C

The constant `C` of [`b1correctedmtsat`](@ref) for a protocol and a tissue, from EQUIP's qMT
models: the C that makes the corrected MTsat of the model's noise-free images least dependent on
B1 over the values `B1`, by least squares on δ(b)·(1 − C) − δ(1)·(1 − C·b), linear in C (the
corrected MTsat's deviation from δ(1), weighted by 1 − C·b). `m` is a pulsed-MT SPGR model
(`QMTYarnykh`, `QMTSledPike`, `QMTMAMT`) whose acquisition holds the three images, the MT pulse off
in the PD- and T1-weighted ones (`images` says which is which); `θ` the tissue, every parameter.
For the MPM protocol, 0.38-0.39 in white and grey matter (Helms 2021 measured 0.40 in vivo).

```julia
m = QMTYarnykh(; offset = [0.0, 0.0, 2e3], mtpulse = gaussianpulse(1, 4e-3), mtflip = [0, 0, 220],
               ts = 0.5e-3, TR = [0.0237, 0.0187, 0.0237], FA = [6, 20, 6])
C = mtsatcalibration(m, merge(nominal(m), (R1obs = 1.1,)))         # white matter
```
"""
function mtsatcalibration(m::MRIModel, θ; images = (PD = 1, T1 = 2, MT = 3), B1 = 0.8:0.1:1.2)
    (; PD, T1, MT) = images
    iszero(m.B1e[PD]) && iszero(m.B1e[T1]) && m.B1e[MT] > 0 ||
        throw(ArgumentError("mtsatcalibration: the MT pulse must be off in the PD- and T1-weighted images and on in the " *
                            "MT-weighted one (B1e = $(m.B1e[[PD, T1, MT]]))"))
    FA = (MT = m.FA[MT], PD = m.FA[PD], T1 = m.FA[T1])
    TR = (MT = m.TR[MT], PD = m.TR[PD], T1 = m.TR[T1])
    b = union(1.0, B1)                     # B1 = 1, the reference, first; each value simulated once
    δ = map(b) do bi
        S = signal(m, merge(θ, (B1 = bi,)))
        mtsat(S[MT], S[PD], S[T1]; FA, TR).MTsat
    end
    # δ(b)·(1 − C)/(1 − C·b) = δ(1) cross-multiplied, δ(b) − δ(1) = C·(δ(b) − b·δ(1)), is linear in
    # C: least squares on it, the corrected MTsat's residual times 1 − C·b (about 0.5-0.7 here)
    u, v = δ .- δ[1], δ .- b .* δ[1]
    den = sum(abs2, v)
    den > 0 || throw(ArgumentError("mtsatcalibration: C is undetermined by MTsat = $δ at B1 = $b"))
    return sum(u .* v) / den
end
