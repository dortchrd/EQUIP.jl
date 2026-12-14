# =================================================================================================
# MTR, the magnetization transfer ratio, calculated from images: not a model, nothing is fitted
# (design.md item 5)
#
#   MTR = 1 − S/S_ref
#
# S an image with the MT pulse, S_ref one acquired the same way without the MT effect (the MT
# pulse off, or far off resonance). The MTR a tissue shows under a protocol is a qMT model's
# noise-free images' MTR, `mtr` on `signal(m, θ)`; its errors come from the images' noise,
# `propagate(m, θ, g)` (src/errors/images.jl).
#
# B1 corrections, `b1correctedmtr`, with c the relative B1:
#
#   Yarnykh (Proc ISMRM 2009;17:4482, Eq. 2), analytical, from the pulsed-MT SPGR equations with
#   the bound pool selectively saturated and a short TR:
#
#       MTR_cor = A·B·MTR / (1 − (1 − A·B)·MTR)
#       A = (R·TR + c²·tm·W) / (c²·(R·TR + tm·W))
#       B = (R1·TR − ln cos(c·α)) / (R1·TR − ln cos α)
#
#   W = π·ω1²·g(Δ) the bound pool's saturation rate at nominal B1 (ω1 the MT pulse's
#   power-equivalent amplitude, g its lineshape at T2m, super-Lorentzian as Yarnykh's and the qMT
#   models' by default), R = kmf, R1 the observed rate, α the readout's flip angle. Yarnykh's
#   constants for brain at 3T, kmf = 30 s⁻¹, T2m = 11 µs and R1 = 1 s⁻¹, vary little across
#   tissues (under 1% bias over c = 0.5-1.4 in the paper's simulations). NaN where the actual
#   flip angle c·α is outside 0-90° (ln cos) or the denominator is not positive.
#
#   Ropele (Proc ISMRM 2004;11:2329; Magn Reson Med 2005;53:134), empirical: MTR linear in B1 over
#   ±20%, with a slope largely independent of the tissue,
#
#       MTR_cor = MTR − slope·(c − 1)
#
#   the slope by linear regression of MTR on c − 1 in a mask (theirs: white matter eroded by a
#   voxel), or given (it depends strongly on the coil).
# =================================================================================================

"""
    mtr(S, Sref; mask = nothing)

The magnetization transfer ratio, 1 − S/Sref, of an image with the MT pulse `S` against its
reference `Sref`, voxel by voxel: a fraction (×100 for percent units). Numbers, or arrays
broadcast against each other (a stack of MT images, x × y × z × n, against one reference gives one
map per MT image). `NaN` where the reference is not positive or the ratio is not finite, and
outside `mask` (zero or false outside, the size of one image). Integer data gives
floating-point MTR; Float32 data, Float32.

```julia
mtr(700.0, 1000.0)                        # 0.3
M = mtr(mtstack, ref; mask)               # your MT images and MT-off image: one map per MT image
```
"""
function mtr(S::Real, Sref::Real)
    M = 1 - S / Sref
    return Sref > 0 && isfinite(M) ? M : oftype(M, NaN)
end

# Arrays: each voxel by the method for numbers, then NaN outside the mask
function mtr(S::AbstractArray{<:Real}, Sref::Union{Real,AbstractArray{<:Real}}; mask = nothing)
    M = mtr.(S, Sref)
    if mask !== nothing
        M .= ifelse.(iszero.(mask), NaN, M)      # the mask's dimensions first: one per image
    end
    return M
end

"""
    mtr(y; reference, mask = nothing)

Every image's MTR against the reference: `y` holds the images along its last dimension (one
voxel's images as a vector, or maps), `reference` the index of the reference image, or several
whose mean is the reference (references at ±100 kHz, say). The result has `y`'s shape.

```julia
m = QMTYarnykh(offset = [2e3, 0.0], B1e = [3.92, 0.0], tm = 0.012, ts = 0.002, TR = 0.043,
               FA = 10)
mtr(signal(m, nominal(m)); reference = 2)     # a protocol's MTRs, its MT-off reference second
M = mtr(data; reference = 13, mask)           # M[:, :, :, j] is image j's MTR
```
"""
function mtr(y::AbstractArray{<:Real}; reference, mask = nothing)
    # the reference: the mean of the reference images (`selectdim` takes image k, along y's last
    # dimension)
    Sref = sum(k -> selectdim(y, ndims(y), k), reference) ./ length(reference)
    return mtr(y, Sref; mask)
end

"""
    b1correctedmtr(MTR, B1; method = :yarnykh, offset, B1e, tm, TR, FA,
                   kmf = 30, T2m = 11e-6, R1 = 1, lineshape = superlorentzian)
    b1correctedmtr(MTR, B1; method = :ropele, mask)
    b1correctedmtr(MTR, B1; method = :ropele, slope)

MTR (a fraction, as `mtr` gives it) corrected for B1 (the actual flip angle over the nominal),
each a number or a map. `:yarnykh` (Yarnykh 2009), analytical, from the MT image's acquisition:
the MT pulse's `offset` (Hz), power-equivalent amplitude `B1e` (µT) and duration `tm` (s), the
`TR` (s) and the readout's flip angle `FA` (degrees); `kmf` (1/s), `T2m` (s) and the observed
`R1` (1/s) are Yarnykh's constants for brain at 3T; `lineshape`, the bound pool's, as the qMT
models take it. `:ropele` (Ropele et al. 2005): MTR − slope·(B1 − 1), the slope regressed within
`mask` (white matter, eroded by a voxel) or given (given both, `slope` is used and `mask`
ignored). `NaN` where B1 is not positive, the result is not finite, or the correction is
singular.

```julia
# mtrmap and b1map: your MTR map and B1 map (relative); wmmask: a white-matter mask
Mc = b1correctedmtr(mtrmap, b1map; offset = 2e3, B1e = 3.92, tm = 0.019, TR = 0.043, FA = 10)
Mc = b1correctedmtr(mtrmap, b1map; method = :ropele, mask = wmmask)
```
"""
function b1correctedmtr(MTR, B1; method = :yarnykh, kw...)
    method === :yarnykh && return _mtryarnykh(MTR, B1; kw...)
    method === :ropele && return _mtrropele(MTR, B1; kw...)
    throw(ArgumentError("b1correctedmtr: `method = :yarnykh` (analytical, Yarnykh 2009) or " *
                        "`:ropele` (the slope in a mask, Ropele et al. 2005); got $(repr(method))"))
end

# Yarnykh's correction: W once, then voxel by voxel
function _mtryarnykh(MTR, B1; offset, B1e, tm, TR, FA,
                     kmf = 30.0, T2m = 11e-6, R1 = 1.0, lineshape = superlorentzian)
    W = saturationrate(γH * B1e, lineshape, T2m, offset)    # the bound pool's, nominal B1
    α = deg2rad(FA)

    # one voxel's correction, c its relative B1 (the header's A and B)
    function corrected(M, c)
        θ = c * α                                   # the actual flip angle
        0 < θ < π / 2 || return oftype(M * θ, NaN)  # before ln cos θ, which throws past 90°
        A = (kmf * TR + c^2 * tm * W) / (c^2 * (kmf * TR + tm * W))
        B = (R1 * TR - log(cos(θ))) / (R1 * TR - log(cos(α)))
        d = 1 - (1 - A * B) * M
        return d > 0 ? A * B * M / d : oftype(M * θ, NaN)
    end
    return corrected.(MTR, B1)
end

# Ropele's correction: the slope regressed in the mask, or given
function _mtrropele(MTR, B1; mask = nothing, slope = nothing)
    if slope === nothing && mask === nothing
        throw(ArgumentError("b1correctedmtr(...; method = :ropele): give `mask` (white matter, " *
                            "where MTR is regressed on B1) or `slope`"))
    end

    # the slope by linear regression of MTR on B1, over the mask's voxels with finite values
    if slope === nothing
        keep = @. !iszero(mask) & isfinite(MTR) & isfinite(B1) & (B1 > 0)
        x, y = B1[keep], MTR[keep]
        slope = cov(x, y) / var(x)
    end

    # one voxel's correction, b its relative B1
    function corrected(M, b)
        Mc = M - slope * (b - 1)
        return b > 0 && isfinite(Mc) ? Mc : oftype(Mc, NaN)
    end
    return corrected.(MTR, B1)
end
