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
# which the closed forms below solve exactly (α in radians).
#
# B1, Helms' pipeline (Helms, Weiskopf & Lutti, arXiv:2104.14878, 2021; as the hMRI toolbox's
# `hmri_calc_MTsat` with B1 = 1 and `hmri_correct_MTsat(..., 'helms', C)`): δ is computed at the
# NOMINAL flip angles, from the apparent R1 and A. A flip-angle error fT then scales A by fT and
# R1 by 1/fT², which cancels the fT² of the MT pulse's saturation (δ ∝ α_sat²) to first order. The
# residual, the bound pool's saturation growing more slowly than α_sat², is corrected by
#
#   δ_corrected = δ·(1 − C)/(1 − C·fT)                              (Helms 2021, Eq. 9)
#
# C = 0.4 for the MPM protocol's MT pulse (220°, 4 ms Gaussian, 2 kHz, 3T: Weiskopf et al.,
# Front Neurosci 2013; Helms 2021 measured 0.402 in white matter, 0.385 in grey). Another MT
# pulse needs its own C: `mtsatcalibration` computes it from EQUIP's qMT models (0.38-0.39 for the MPM
# protocol, design.md item 5). R1 and A themselves are returned B1-corrected, R1·fT² and A/fT.
#
# Not as qMRLab's `MTSAT_exec` and the Spinal Cord Toolbox's `compute_mtsat` do it: they correct R1
# and A for B1 but keep the MT image's nominal angle, then apply the same correction; that mix
# leaves 5-6% at fT = 1.2 where Helms' pipeline leaves 1.5-1.8% (images from QMTYarnykh and
# QMTMAMT; design.md item 5). Their formulas for R1, A and δ are these, qMRLab's (MIT License)
# written out below.
# =================================================================================================

"""
    mtsat(S_MT, S_PD, S_T1; FA, TR, B1 = nothing, C = nothing, mask = nothing) -> (MTsat, R1, A)

MT saturation (Helms et al., Magn Reson Med 2008) from three FLASH images: MT-weighted `S_MT`,
PD-weighted `S_PD` and T1-weighted `S_T1` (the last two without the MT pulse), each a number or an
array, broadcast as `mtr`'s. `FA` (degrees) and `TR` (s) by image: `FA = (MT = 6, PD = 6, T1 = 21)`,
`TR = (MT = 0.025, PD = 0.025, T1 = 0.011)`. Returns a named tuple: `MTsat` (a fraction; ×100 for
percent units), the longitudinal relaxation rate `R1` (1/s) and the signal amplitude `A`
(proportional to the proton density), in the shape of the images.

With a B1 map (`B1`, the actual flip angle over the nominal), MTsat is computed at the nominal
flip angles and corrected for B1's residual effect by MTsat·(1 − C)/(1 − C·B1) (Helms, Weiskopf
& Lutti 2021), so `C` is then required: 0.4 for the MPM protocol's MT pulse (220°, 4 ms, 2 kHz at
3T; Weiskopf et al. 2013), or computed for your protocol by [`mtsatcalibration`](@ref). R1 and A are
corrected for B1 (R1·B1², A/B1).

`NaN` where there is no answer (an image that is 0, negative or not finite, a B1 that is not
positive, a dual-flip-angle system without a solution) and outside `mask`. Nothing is clamped.

```julia
r = mtsat(mt, pd, t1; FA = (MT = 6, PD = 6, T1 = 21), TR = (MT = 0.025, PD = 0.025, T1 = 0.011))
r = mtsat(mt, pd, t1; FA, TR, B1 = b1map, C = 0.4, mask = brain)    # the MPM protocol's C
r.MTsat, r.R1, r.A
```
"""
function mtsat(Smt, Spd, St1; FA, TR, B1 = nothing, C = nothing, mask = nothing)
    fa, tr = _mtsatacquisition(FA, "FA"), _mtsatacquisition(TR, "TR")
    if B1 === nothing
        C === nothing || throw(ArgumentError("mtsat: `C` corrects MTsat with a B1 map; give `B1` too, or leave `C` out"))
    else
        C isa Real && isfinite(C) || throw(ArgumentError("mtsat: with a B1 map, give `C`, the residual B1 " *
            "correction's constant (Helms et al. 2021): 0.4 for the MPM protocol's MT pulse (220°, 4 ms, 2 kHz; " *
            "Weiskopf et al. 2013), or computed for your protocol by `mtsatcalibration(m, θ)`; got $(repr(C))"))
    end
    b1, c = B1 === nothing ? true : B1, C === nothing ? false : C
    if Smt isa Real && Spd isa Real && St1 isa Real && b1 isa Real
        mask === nothing || throw(ArgumentError("mtsat: a `mask` is for images (arrays)"))
        return _mtsat(Smt, Spd, St1, b1, fa, tr, c)
    end
    r = _mtsat.(Smt, Spd, St1, b1, Ref(fa), Ref(tr), c)          # broadcast: one named tuple a voxel
    out = (MTsat = getfield.(r, :MTsat), R1 = getfield.(r, :R1), A = getfield.(r, :A))
    if mask !== nothing
        size(mask) == size(r) || throw(DimensionMismatch("mtsat: the mask has size $(size(mask)), the images $(size(r))"))
        foreach(x -> x .= ifelse.(iszero.(mask), eltype(x)(NaN), x), out)
    end
    return out
end

# FA or TR by image, checked: a named tuple with MT, PD and T1, each a number > 0
function _mtsatacquisition(x, name)
    x isa NamedTuple && all(k -> haskey(x, k) && x[k] isa Real && isfinite(x[k]) && x[k] > 0, (:MT, :PD, :T1)) ||
        throw(ArgumentError("mtsat: `$name` by image, `$name = (MT = ..., PD = ..., T1 = ...)`, each a number > 0; got $(repr(x))"))
    return (MT = Float64(x.MT), PD = Float64(x.PD), T1 = Float64(x.T1))
end

# One voxel: in floating point (a scanner's integers too; Float32 stays Float32)
@inline function _mtsat(Smt::Real, Spd::Real, St1::Real, b1::Real, fa, tr, C::Real)
    smt, spd, st1 = promote(float(Smt), float(Spd), float(St1))
    T = typeof(smt)
    b = T(b1)                                    # B1 in the images' precision (no B1: true, 1)
    none = (MTsat = T(NaN), R1 = T(NaN), A = T(NaN))
    (isfinite(smt) && isfinite(spd) && isfinite(st1) && isfinite(b) && smt > 0 && spd > 0 && st1 > 0 && b > 0) ||
        return none
    αmt, αpd, αt1 = T(deg2rad(fa.MT)), T(deg2rad(fa.PD)), T(deg2rad(fa.T1))     # nominal angles, radians
    trmt, trpd, trt1 = T(tr.MT), T(tr.PD), T(tr.T1)
    # the apparent R1 and A from the two images without the MT pulse (Helms 2008, the erratum's
    # forms; qMRLab's MTSAT_exec)
    R1 = (αt1 * st1 / trt1 - αpd * spd / trpd) / 2 / (spd / αpd - st1 / αt1)
    A = spd * st1 * (trpd * αt1 / αpd - trt1 * αpd / αt1) / (trpd * αt1 * st1 - trt1 * αpd * spd)
    (isfinite(R1) && isfinite(A)) || return none                 # equal angles, or no solution
    δ = (A * αmt / smt - 1) * R1 * trmt - αmt^2 / 2                 # at the nominal angles
    c = T(C)
    return (MTsat = δ * (1 - c) / (1 - c * b), R1 = R1 * b^2, A = A / b)
end

"""
    mtsatcalibration(m, θ; images = (PD = 1, T1 = 2, MT = 3), B1 = 0.8:0.1:1.2) -> C

The constant `C` of MTsat's residual B1 correction, MTsat·(1 − C)/(1 − C·B1) (Helms, Weiskopf &
Lutti 2021), for your protocol and a tissue, from EQUIP's qMT models: the C that makes the
corrected MTsat of the model's noise-free images least dependent on B1 over the values `B1`
(least squares, against B1 = 1). `m` is a pulsed-MT SPGR model (`QMTYarnykh`, `QMTSledPike`,
`QMTMAMT`) whose acquisition holds the three images, its MT pulse off in the PD- and T1-weighted
ones; `images` says which is which; `θ` the tissue (every parameter, as for `signal`). For the MPM
protocol's MT pulse, 0.38-0.39 (white and grey matter, QMTYarnykh and QMTMAMT), where Helms 2021
measured 0.40 in vivo.

```julia
m = QMTYarnykh(; offset = [0.0, 0.0, 2e3], mtpulse = gaussianpulse(1, 4e-3), mtflip = [0, 0, 220],
               ts = 0.5e-3, TR = [0.0237, 0.0187, 0.0237], FA = [6, 20, 6])
θ = merge(nominal(m), (PSR = 0.15, kmf = 20.0, T2f = 0.04, R1obs = 1.1))     # white matter
C = mtsatcalibration(m, θ)
mtsat(mt, pd, t1; FA = (MT = 6, PD = 6, T1 = 20), TR = (MT = 0.0237, PD = 0.0237, T1 = 0.0187), B1 = b1map, C)
```
"""
function mtsatcalibration(m::MRIModel, θ; images = (PD = 1, T1 = 2, MT = 3), B1 = 0.8:0.1:1.2)
    hasproperty(m, :FA) && hasproperty(m, :TR) && hasproperty(m, :B1e) ||
        throw(ArgumentError("mtsatcalibration: `m` is a pulsed-MT SPGR model (QMTYarnykh, QMTSledPike, QMTMAMT), got $(nameof(typeof(m)))"))
    images isa NamedTuple && all(k -> haskey(images, k) && images[k] in eachindex(m.FA), (:PD, :T1, :MT)) ||
        throw(ArgumentError("mtsatcalibration: `images = (PD = ..., T1 = ..., MT = ...)`, indices of m's images; got $(repr(images))"))
    iszero(m.B1e[images.PD]) && iszero(m.B1e[images.T1]) && m.B1e[images.MT] > 0 ||
        throw(ArgumentError("mtsatcalibration: the MT pulse must be off in the PD- and T1-weighted images and on in the MT-weighted one " *
                            "(B1e = $(m.B1e[images.PD]), $(m.B1e[images.T1]), $(m.B1e[images.MT]))"))
    fa = (MT = m.FA[images.MT], PD = m.FA[images.PD], T1 = m.FA[images.T1])
    tr = (MT = m.TR[images.MT], PD = m.TR[images.PD], T1 = m.TR[images.T1])
    # MTsat at the nominal angles (uncorrected) from the images at B1 = b
    function δ(b)
        S = signal(m, merge(θ, (B1 = Float64(b),)))
        return _mtsat(S[images.MT], S[images.PD], S[images.T1], true, fa, tr, false).MTsat
    end
    # δ(b)·(1 − C)/(1 − C·b) = δ(1) is linear in C, δ(b) − δ(1) = C·(δ(b) − b·δ(1)): least squares
    d1 = δ(1)
    u = [δ(b) - d1 for b in B1]
    v = [δ(b) - b * d1 for b in B1]
    return sum(u .* v) / sum(abs2, v)
end
