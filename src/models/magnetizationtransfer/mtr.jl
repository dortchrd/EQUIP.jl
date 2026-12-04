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
#   power-equivalent amplitude, g the super-Lorentzian of T2m), R = kmf, R1 the observed rate, α
#   the readout's flip angle. His constants for brain at 3T, kmf = 30 s⁻¹, T2m = 11 µs and
#   R1 = 1 s⁻¹, vary little across tissues (under 1% bias over c = 0.5-1.4 in his simulations).
#   It holds for an actual flip angle c·α between 0 and 90° (ln cos) and a positive denominator:
#   NaN elsewhere.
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
map per MT image). `NaN` where the reference is 0, negative or not finite, or `S` is not finite,
and outside `mask` (zero or false outside, the size of one image). Integer data gives
floating-point MTR; Float32 data, Float32.

```julia
mtr(700.0, 1000.0)                        # 0.3
M = mtr(mtstack, ref; mask = brain)       # one map per MT image
```
"""
function mtr(S::Real, Sref::Real)
    s, r = promote(float(S), float(Sref))
    return isfinite(s) && isfinite(r) && r > 0 ? 1 - s / r : oftype(s, NaN)
end
function mtr(S::AbstractArray{<:Real}, Sref::Union{Real,AbstractArray{<:Real}}; mask = nothing)
    M = mtr.(S, Sref)
    if mask !== nothing
        M .= ifelse.(iszero.(mask), eltype(M)(NaN), M)      # the mask's dimensions first: one per image
    end
    return M
end

"""
    mtr(y; reference, mask = nothing)

Every image's MTR against the reference: `y` holds the images along its last dimension (one
voxel's images as a vector, or maps), `reference` the index of the reference image, or several
whose mean is the reference (references at ±100 kHz, say). The result has `y`'s shape.

```julia
mtr(signal(m, θ); reference = 5)              # a protocol's MTRs, its MT-off reference fifth
M = mtr(data; reference = 13, mask = brain)   # M[:, :, :, j] is image j's MTR
```
"""
function mtr(y::AbstractArray{<:Real}; reference, mask = nothing)
    d, n = ndims(y), size(y, ndims(y))
    refs = collect(reference)
    !isempty(refs) && all(k -> k isa Integer && 1 <= k <= n, refs) ||
        throw(ArgumentError("mtr: `reference` is an image's index, or several, 1 to $n; got $(repr(reference))"))
    Sref = sum(k -> selectdim(y, d, k), refs) ./ length(refs)     # the references' mean: one image
    return mtr(y, Sref; mask)
end

"""
    b1correctedmtr(MTR, B1; method = :yarnykh, offset, B1e, tm, TR, FA, kmf = 30, T2m = 11e-6, R1 = 1)
    b1correctedmtr(MTR, B1; method = :ropele, mask)
    b1correctedmtr(MTR, B1; method = :ropele, slope)

MTR (a fraction, as `mtr` gives it) corrected for B1 (the actual flip angle over the nominal),
each a number or a map. `:yarnykh` (Yarnykh 2009), analytical, from the MT image's acquisition:
the MT pulse's `offset` (Hz), power-equivalent amplitude `B1e` (µT) and duration `tm` (s), the
`TR` (s) and the readout's flip angle `FA` (degrees); `kmf` (1/s), `T2m` (s) and the observed `R1`
(1/s) are his constants for brain at 3T. `:ropele` (Ropele et al. 2005): MTR − slope·(B1 − 1),
the slope regressed within `mask` (white matter, eroded by a voxel) or given. `NaN` where MTR or
B1 is not finite, B1 is not positive, or the correction is singular.

```julia
Mc = b1correctedmtr(M, b1map; offset = 2e3, B1e = 3.92, tm = 0.019, TR = 0.043, FA = 10)
Mc = b1correctedmtr(M, b1map; method = :ropele, mask = whitematter)
```
"""
function b1correctedmtr(MTR, B1; method = :yarnykh, kw...)
    method === :yarnykh && return _mtryarnykh(MTR, B1; kw...)
    method === :ropele && return _mtrropele(MTR, B1; kw...)
    throw(ArgumentError("b1correctedmtr: `method = :yarnykh` (analytical, Yarnykh 2009) or `:ropele` (the slope in a mask, " *
                        "Ropele et al. 2005); got $(repr(method))"))
end

# Yarnykh's correction: W once, then voxel by voxel in the precision of MTR and B1
function _mtryarnykh(MTR, B1; offset, B1e, tm, TR, FA, kmf = 30.0, T2m = 11e-6, R1 = 1.0)
    all(isfinite, (offset, B1e, tm, TR)) && offset != 0 && B1e >= 0 && tm > 0 && TR > 0 && 0 < FA < 90 ||
        throw(ArgumentError("b1correctedmtr(...; method = :yarnykh): the MT image's acquisition, offset ≠ 0 (Hz), " *
                            "B1e ≥ 0 (µT), tm > 0 (s), TR > 0 (s), 0 < FA < 90 (degrees); got $((; offset, B1e, tm, TR, FA))"))
    W = π * (_GAMMA_H * B1e)^2 * superlorentzian(T2m, offset)
    function corrected(M, b)
        m, c = promote(float(M), float(b))
        T = typeof(m)
        R, tr, t, w, r1, α = T.((kmf, TR, tm, W, R1, deg2rad(FA)))
        (isfinite(m) && isfinite(c) && 0 < c * α < π / 2) || return T(NaN)
        A = (R * tr + c^2 * t * w) / (c^2 * (R * tr + t * w))
        B = (r1 * tr - log(cos(c * α))) / (r1 * tr - log(cos(α)))
        d = 1 - (1 - A * B) * m
        return d > 0 ? A * B * m / d : T(NaN)
    end
    return corrected.(MTR, B1)
end

# Ropele's correction: the slope regressed in the mask, or given
function _mtrropele(MTR, B1; mask = nothing, slope = nothing)
    if slope === nothing
        mask === nothing && throw(ArgumentError("b1correctedmtr(...; method = :ropele): give `mask` (white matter, where MTR " *
                                                "is regressed on B1) or `slope`"))
        keep = @. !iszero(mask) & isfinite(MTR) & isfinite(B1) & (B1 > 0)
        x, y = Float64.(B1[keep]) .- 1, Float64.(MTR[keep])       # sums over a map: in Float64
        x̄, ȳ = sum(x) / length(x), sum(y) / length(y)
        sxx = sum(abs2, x .- x̄)
        sxx > 0 || throw(ArgumentError("b1correctedmtr(...; method = :ropele): the mask needs voxels with at least two B1 " *
                                       "values (found $(length(x)) voxels)"))
        slope = sum((x .- x̄) .* (y .- ȳ)) / sxx
    end
    function corrected(M, b)
        m, c = promote(float(M), float(b))
        return isfinite(m) && isfinite(c) && c > 0 ? m - oftype(m, slope) * (c - 1) : oftype(m, NaN)
    end
    return corrected.(MTR, B1)
end
