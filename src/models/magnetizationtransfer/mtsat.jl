# =================================================================================================
# MTsat, the magnetization transfer saturation: calculated from three spoiled gradient echo
# (FLASH) images, not fitted (as MTR, mtr.jl)
#
#   δ = (A·α_MT/S_MT − 1)·R1·TR_MT − α_MT²/2
#
# Helms et al., Magn Reson Med 2008;60:1396-1407 (erratum 2010;64:1856): the additional
# saturation of the free pool by one MT pulse per TR, by analogy with a dual-excitation FLASH
# sequence whose second excitation's saturation, 1 − cos α, is replaced by δ. R1 and the
# amplitude A come from a PD-weighted and a T1-weighted image without the MT pulse (dual flip
# angles), δ from the MT-weighted image; all three FLASH equations in their small-flip-angle and
# short-TR forms,
#
#   S = A·α·R1·TR / (R1·TR + α²/2)            (PDw, T1w)
#   S = A·α·R1·TR / (R1·TR + α²/2 + δ)        (MTw)
#
# which the closed forms below solve exactly (α in radians, the nominal flip angles).
#
# Not a model, as MTR is not: three images for three unknowns, the closed form the exact answer
# (decided 2026-12-04, design.md item 5). The physics is in the qMT models: what MTsat a tissue
# shows under a protocol is their noise-free images' MTsat, `mtsat` on `signal(m, θ)`, and its
# errors come from the images' noise, `propagate(m, θ, g)` (src/errors/images.jl).
#
# B1, Helms' pipeline (Helms, Weiskopf & Lutti, arXiv:2104.14878, 2021; as the hMRI toolbox's
# `hmri_calc_MTsat` with B1 = 1 and `hmri_correct_MTsat(..., 'helms', C)`), in two steps as MTR's:
# `mtsat` at the NOMINAL flip angles, from the apparent R1 and A: a flip-angle error fT scales A by
# fT and R1 by 1/fT², which cancels the fT² of the MT pulse's saturation (δ ∝ α_sat²) to first
# order. Then `b1correctedmtsat` corrects the residual, the bound pool's saturation growing more
# slowly than α_sat², by
#
#   δ_corrected = δ·(1 − C)/(1 − C·fT)                              (Helms 2021, Eq. 9)
#
# C = 0.4 for the MPM protocol's MT pulse (220°, 4 ms Gaussian, 2 kHz, 3T: Weiskopf et al.,
# Front Neurosci 2013; Helms 2021 measured 0.402 in white matter, 0.385 in grey). Another MT
# pulse needs its own C: `mtsatcalibration` computes it from EQUIP's qMT models (0.38-0.39 for the
# MPM protocol, design.md item 5). R1 and A corrected for B1 are R1·fT² and A/fT.
#
# Not as qMRLab's `MTSAT_exec` and the Spinal Cord Toolbox's `compute_mtsat` do it: they correct R1
# and A for B1 but keep the MT image's nominal angle, then apply the same correction; that mix
# leaves 5-6% at fT = 1.2 where Helms' pipeline leaves 1.5-1.8% (images from QMTYarnykh and
# QMTMAMT; design.md item 5). Their formulas for R1, A and δ are these, qMRLab's (MIT License)
# written out below.
#
# Where there is no answer, NaN: an image that is 0, negative or not finite, or a dual-flip-angle
# system without a solution. Nothing is clamped.
# =================================================================================================

"""
    mtsat(S_MT, S_PD, S_T1; FA, TR, mask = nothing) -> (MTsat, R1, A)

MT saturation (Helms et al., Magn Reson Med 2008) from three FLASH images: MT-weighted `S_MT`,
PD-weighted `S_PD` and T1-weighted `S_T1` (the last two without the MT pulse), at the nominal flip
angles. `FA` (degrees) and `TR` (s) by image: `FA = (MT = 6, PD = 6, T1 = 21)`,
`TR = (MT = 0.025, PD = 0.025, T1 = 0.011)`. Returns a named tuple: `MTsat` (a fraction; ×100 for
percent units), the apparent longitudinal relaxation rate `R1` (1/s) and the signal amplitude `A`
(proportional to the proton density).

The images are numbers or arrays of matching size, as for [`mtr`](@ref): as in Julia's
broadcasting, a stack of MT images (x × y × z × n) against one PD- and T1-weighted pair (x × y × z)
gives one map per MT image. `NaN` where there is no answer (an image 0, negative or not finite, a
dual-flip-angle system without a solution), and outside `mask` where it is given (zero or false
outside; the size of the images, or of one image of a stack). Integer data gives floating-point
maps; Float32 data, Float32 maps.

With a B1 map: MTsat by [`b1correctedmtsat`](@ref), R1 and A as `R1 .* B1.^2` and `A ./ B1`.

```julia
r = mtsat(mt, pd, t1; FA = (MT = 6, PD = 6, T1 = 21), TR = (MT = 0.025, PD = 0.025, T1 = 0.011), mask = brain)
r.MTsat, r.R1, r.A
y = signal(m, θ)                                   # a qMT model's images: the MTsat a tissue shows
mtsat(y[3], y[1], y[2]; FA, TR).MTsat
```
"""
mtsat(Smt::Real, Spd::Real, St1::Real; FA, TR) = _mtsat(Smt, Spd, St1, FA, TR)
function mtsat(Smt::AbstractArray{<:Real}, Spd::AbstractArray{<:Real}, St1::AbstractArray{<:Real}; FA, TR, mask = nothing)
    r = _mtsat.(Smt, Spd, St1, Ref(FA), Ref(TR))          # broadcast: one named tuple a voxel
    out = (MTsat = getfield.(r, :MTsat), R1 = getfield.(r, :R1), A = getfield.(r, :A))
    if mask !== nothing
        size(mask) == size(r)[1:min(ndims(mask), ndims(r))] && ndims(mask) <= ndims(r) ||
            throw(DimensionMismatch("mtsat: the mask has size $(size(mask)), the maps $(size(r))"))
        for x in out
            x .= ifelse.(iszero.(mask), eltype(x)(NaN), x)   # the mask's dimensions first: one per image
        end
    end
    return out
end

# One voxel (Helms 2008 with the erratum; qMRLab's MTSAT_exec): in floating point (a scanner's
# integers too), NaN where there is no answer
@inline function _mtsat(Smt::Real, Spd::Real, St1::Real, FA, TR)
    smt, spd, st1 = promote(float(Smt), float(Spd), float(St1))
    T = typeof(smt)
    αmt, αpd, αt1 = T(deg2rad(FA.MT)), T(deg2rad(FA.PD)), T(deg2rad(FA.T1))
    trmt, trpd, trt1 = T(TR.MT), T(TR.PD), T(TR.T1)
    # R1 and A from the two images without the MT pulse, then δ from the MT-weighted one
    R1 = (αt1 * st1 / trt1 - αpd * spd / trpd) / 2 / (spd / αpd - st1 / αt1)
    A = spd * st1 * (trpd * αt1 / αpd - trt1 * αpd / αt1) / (trpd * αt1 * st1 - trt1 * αpd * spd)
    δ = (A * αmt / smt - 1) * R1 * trmt - αmt^2 / 2
    ok = isfinite(smt) && isfinite(spd) && isfinite(st1) && smt > 0 && spd > 0 && st1 > 0 && isfinite(δ)
    return ok ? (MTsat = δ, R1 = R1, A = A) : (MTsat = T(NaN), R1 = T(NaN), A = T(NaN))
end

"""
    b1correctedmtsat(MTsat, B1; C)
    b1correctedmtsat(MTsat, B1; model, θ = nominal(model), images = (PD = 1, T1 = 2, MT = 3))

MTsat corrected for B1 (`B1`, the actual flip angle over the nominal; a number or a map) by
MTsat·(1 − C)/(1 − C·B1) (Helms, Weiskopf & Lutti 2021), `MTsat` as `mtsat` gives it, at the
nominal flip angles (a number or a map). `C` depends on the MT pulse: 0.4 for the MPM protocol's
(220°, 4 ms Gaussian, 2 kHz at 3T; Weiskopf et al. 2013); for another, give your protocol as a
pulsed-MT `model` (and a tissue `θ`, by default `nominal(model)`, white matter), and C is computed
from it by [`mtsatcalibration`](@ref).

`NaN` where MTsat or B1 is not finite, or B1 is not positive.

```julia
r = mtsat(mt, pd, t1; FA, TR, mask = brain)
M = b1correctedmtsat(r.MTsat, b1map; C = 0.4)                 # the MPM protocol's MT pulse
M = b1correctedmtsat(r.MTsat, b1map; model = m, θ = wm)       # C from your protocol's model
```
"""
function b1correctedmtsat(MTsat, B1; C = nothing, model = nothing, θ = nothing, images = (PD = 1, T1 = 2, MT = 3))
    if model !== nothing
        C === nothing || throw(ArgumentError("b1correctedmtsat: give `C` or `model`, not both"))
        C = mtsatcalibration(model, θ === nothing ? nominal(model) : θ; images)
    end
    C isa Real && isfinite(C) || throw(ArgumentError("b1correctedmtsat: give `C`, the correction's constant (Helms et al. 2021): " *
        "0.4 for the MPM protocol's MT pulse (220°, 4 ms, 2 kHz; Weiskopf et al. 2013); or `model`, your protocol as a " *
        "pulsed-MT model, to compute it (`mtsatcalibration`); got $(repr(C))"))
    corr(m, b) = (mf = float(m); c = oftype(mf, C);
                  (isfinite(mf) && isfinite(b) && b > 0) ? mf * (1 - c) / (1 - c * oftype(mf, b)) : oftype(mf, NaN))
    return MTsat isa Real && B1 isa Real ? corr(MTsat, B1) : corr.(MTsat, B1)
end

"""
    mtsatcalibration(m, θ; images = (PD = 1, T1 = 2, MT = 3), B1 = 0.8:0.1:1.2) -> C

The constant `C` of MTsat's B1 correction, MTsat·(1 − C)/(1 − C·B1) (Helms, Weiskopf & Lutti
2021), for your protocol and a tissue, from EQUIP's qMT models: the C that makes the corrected
MTsat of the model's noise-free images least dependent on B1 over the values `B1` (least squares,
against B1 = 1). `m` is a pulsed-MT SPGR model (`QMTYarnykh`, `QMTSledPike`, `QMTMAMT`) whose
acquisition holds the three images, its MT pulse off in the PD- and T1-weighted ones; `images` says
which is which; `θ` the tissue (every parameter, as for `signal`). For the MPM protocol's MT pulse,
0.38-0.39 (white and grey matter, QMTYarnykh and QMTMAMT), where Helms 2021 measured 0.40 in vivo.

```julia
m = QMTYarnykh(; offset = [0.0, 0.0, 2e3], mtpulse = gaussianpulse(1, 4e-3), mtflip = [0, 0, 220],
               ts = 0.5e-3, TR = [0.0237, 0.0187, 0.0237], FA = [6, 20, 6])
θ = merge(nominal(m), (PSR = 0.15, kmf = 20.0, T2f = 0.04, R1obs = 1.1))     # white matter
C = mtsatcalibration(m, θ)
```
"""
function mtsatcalibration(m::MRIModel, θ; images = (PD = 1, T1 = 2, MT = 3), B1 = 0.8:0.1:1.2)
    (; PD, T1, MT) = images
    iszero(m.B1e[PD]) && iszero(m.B1e[T1]) && m.B1e[MT] > 0 ||
        throw(ArgumentError("mtsatcalibration: the MT pulse must be off in the PD- and T1-weighted images and on in the MT-weighted one " *
                            "(B1e = $(m.B1e[PD]), $(m.B1e[T1]), $(m.B1e[MT]))"))
    FA, TR = (MT = m.FA[MT], PD = m.FA[PD], T1 = m.FA[T1]), (MT = m.TR[MT], PD = m.TR[PD], T1 = m.TR[T1])
    # MTsat at the nominal angles from the model's images at B1 = b
    δ(b) = (S = signal(m, merge(θ, (B1 = Float64(b),))); mtsat(S[MT], S[PD], S[T1]; FA, TR).MTsat)
    # δ(b)·(1 − C)/(1 − C·b) = δ(1) is linear in C, δ(b) − δ(1) = C·(δ(b) − b·δ(1)): least squares
    d1 = δ(1)
    u = [δ(b) - d1 for b in B1]
    v = [δ(b) - b * d1 for b in B1]
    return sum(u .* v) / sum(abs2, v)
end
