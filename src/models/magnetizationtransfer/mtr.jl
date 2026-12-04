# =================================================================================================
# MTR, the magnetization transfer ratio: a quantity of the experiment, calculated from images
#
#   MTR = 1 − S/S_ref = (S_ref − S)/S_ref
#
# S an image with the MT pulse (one MTR for every MT image: every offset and power), S_ref a
# reference acquired the same way without the MT effect (the MT pulse off, or far off resonance,
# e.g. 100 kHz). A fraction, as every fraction in EQUIP (×100 for percent units).
#
# Not a model: no parameters stand behind it, one for every MT image; nothing is fitted (decided
# 2026-11-27, design.md item 5). From two matched arrays, or from the
# images of an acquisition with the reference named by its index (`mtr(y; reference)`): which
# image is the reference is for the user to say, who made the protocol. The physics is in the qMT
# models: what MTR a tissue shows under a protocol is their noise-free signals' MTR, and its
# errors come from the images' noise, `propagate(m, θ, g)` (src/errors/images.jl; docs/design.md,
# roadmap item 5, which also says what was trimmed and where it is archived).
#
# Where there is no answer, NaN: a reference that is 0 (outside the field of view, a resampled
# image's edge), negative or not finite, or an image that is not finite. No threshold on how
# small a reference may be: noise in the background gives noise in MTR, which a mask removes.
# =================================================================================================

"""
    mtr(S, Sref; mask = nothing)

The magnetization transfer ratio, MTR = 1 − S/S_ref, of an image with the MT pulse `S` against
its reference `Sref` (acquired the same way without the MT effect: the MT pulse off, or far off
resonance), voxel by voxel. A fraction (×100 for percent units).

`S` and `Sref` are numbers or arrays of matching size; as in Julia's broadcasting, a stack of MT
images (x × y × z × n) against one reference (x × y × z) gives one MTR map per MT image.
`NaN` where there is no answer: the reference 0, negative or not finite, or `S` not finite; and
outside `mask` where it is given (zero or false outside, as `fit`'s; the size of the images, or
of one image of a stack). Integer data (a scanner's) gives floating-point MTR; Float32 data,
Float32 MTR.

```julia
mtr(700.0, 1000.0)                        # 0.3
M = mtr(mt, ref)                          # one map: two images of the same size
M = mtr(mtstack, ref; mask = brain)       # one map per MT image, NaN outside the brain
```
"""
mtr(S::Real, Sref::Real) = _mtr(S, Sref)
function mtr(S::AbstractArray{<:Real}, Sref::AbstractArray{<:Real}; mask = nothing)
    r = _mtr.(S, Sref)                    # broadcast: one reference for a stack of MT images
    if mask !== nothing
        size(mask) == size(r)[1:min(ndims(mask), ndims(r))] && ndims(mask) <= ndims(r) ||
            throw(DimensionMismatch("mtr: the mask has size $(size(mask)), the MTR maps $(size(r))"))
        r .= ifelse.(iszero.(mask), eltype(r)(NaN), r)    # the mask's dimensions first: one per image
    end
    return r
end

# One voxel: in floating point (a scanner's integers too), NaN where the reference cannot divide
@inline function _mtr(S::Real, Sref::Real)
    s, r = promote(float(S), float(Sref))
    return isfinite(s) && isfinite(r) && r > 0 ? 1 - s / r : oftype(s, NaN)
end

"""
    mtr(y; reference, mask = nothing)

Every image's MTR against the reference: `y` holds the images along its last dimension (one
voxel's images as a vector, or maps, x × y × z × n), `reference` the index of the reference
image, or several indices whose mean is the reference (references at ±100 kHz, say). The result
has `y`'s shape, image j's MTR where image j was (a reference's own MTR is 0, or near 0 for
several); NaN as for `mtr(S, Sref)`, and outside `mask` (the images' spatial size). Every image
against one reference: with references per MT power, one call per reference.

```julia
S = signal(m, θ)                              # a protocol's images, its MT-off reference last
mtr(S; reference = length(S))                 # each image's MTR
M = mtr(data; reference = 13, mask = brain)   # maps: M[:, :, :, j] is image j's MTR
```
"""
function mtr(y::AbstractArray{<:Real}; reference, mask = nothing)
    d, n = ndims(y), size(y, ndims(y))
    refs = reference isa Integer ? [reference] : collect(reference)
    !isempty(refs) && all(k -> k isa Integer && 1 <= k <= n, refs) ||
        throw(ArgumentError("mtr: `reference` is an image's index, or several, 1 to $n; got $(repr(reference))"))
    Sref = sum(k -> selectdim(y, d, k), refs) ./ length(refs)     # the references' mean, one image
    # every image against it, by mtr(S, Sref)'s broadcast; for one voxel's images (a vector) the
    # mean is a number (broadcasting over 0-dimensional views gives one), so `fill` makes it a
    # 0-dimensional array for that method
    return mtr(y, Sref isa Real ? fill(Sref) : Sref; mask)
end

# --- B1 corrections of MTR --------------------------------------------------------------------------
# MTR depends on B1 through the MT pulse's power (the bound pool's saturation rate scales as B1²)
# and, less, through the readout's flip angle. Two published corrections, chosen by `method`:
#
#   :yarnykh   analytical (Yarnykh, Proc ISMRM 2009;17:4482), from the pulsed-MT SPGR equations
#              with the bound pool selectively saturated and a short TR: with c the relative B1,
#                  MTR_cor = A(c)·B(c)·MTR / (1 − (1 − A(c)·B(c))·MTR)
#                  A(c) = (R·TR + c²·tm·W) / (c²·(R·TR + tm·W))
#                  B(c) = (R1·TR − ln cos(c·α)) / (R1·TR − ln cos(α))
#              W = π·ω1²·g(Δ) the bound pool's saturation rate at nominal B1 (ω1 the MT pulse's
#              power-equivalent amplitude, g the super-Lorentzian of T2m), R = kfm·(1 − f)/f = kmf
#              the exchange rate from the bound pool (EQUIP's kmf), R1 the observed rate, α the
#              readout's flip angle; his constants for brain, kmf = 30 s⁻¹, T2m = 11 µs and R1 = 1 s⁻¹
#              (3T), vary little across tissues: under 1% tissue-dependent bias over c = 50-140% in
#              his simulations. His example, ω1rms/2π = 167.1 Hz at 2 kHz, gives W = 35.85 s⁻¹, as
#              EQUIP's super-Lorentzian does (35.86; the tests).
#   :ropele    empirical (Ropele et al., Proc ISMRM 2004;11:2329; Magn Reson Med 2005;53:134): MTR
#              linear in B1 over ±20%, with a slope largely independent of the tissue,
#                  MTR_cor = MTR − slope·(B1 − 1)
#              the slope by linear regression of MTR on B1 − 1 over a mask of the same images
#              (theirs, white matter eroded by a voxel), or given (a scanner's and sequence's: the
#              slope depends strongly on the coil)

"""
    b1correctedmtr(MTR, B1; method = :yarnykh, offset, B1e, tm, TR, FA, kmf = 30, T2m = 11e-6, R1 = 1)
    b1correctedmtr(MTR, B1; method = :ropele, mask)
    b1correctedmtr(MTR, B1; method = :ropele, slope)

MTR corrected for B1 (`B1`, the actual flip angle over the nominal; a number or a map), `MTR` a
fraction as `mtr` gives it, a number or a map. `method`:

- `:yarnykh`: analytical (Yarnykh, Proc ISMRM 2009), from the MT image's acquisition: the MT
  pulse's `offset` (Hz), power-equivalent amplitude `B1e` (µT) and duration `tm` (s), the
  sequence's `TR` (s) and readout flip angle `FA` (degrees). Its constants for brain at 3T, the
  bound pool's exchange rate `kmf` (Yarnykh's R, 1/s), its `T2m` (s) and the observed `R1` (1/s),
  vary little across tissues.
- `:ropele`: empirical (Ropele et al., Magn Reson Med 2005), MTR − slope·(B1 − 1), the slope by
  linear regression of MTR on B1 − 1 within `mask` (white matter, eroded by a voxel, as theirs),
  or a `slope` you give (one per scanner and sequence: it depends on the coil).

`NaN` where MTR or B1 is not finite, or B1 is not positive.

```julia
M = mtr(mt, ref)
Mc = b1correctedmtr(M, b1map; method = :yarnykh, offset = 2e3, B1e = 3.92, tm = 0.019, TR = 0.043, FA = 10)
Mc = b1correctedmtr(M, b1map; method = :ropele, mask = whitematter)
```
"""
function b1correctedmtr(MTR, B1; method = nothing, kw...)
    method === :yarnykh && return _mtryarnykh(MTR, B1; kw...)
    method === :ropele && return _mtrropele(MTR, B1; kw...)
    throw(ArgumentError("b1correctedmtr: `method = :yarnykh` (Yarnykh 2009: analytical, from the MT image's acquisition) or " *
                        "`method = :ropele` (Ropele et al. 2005: the slope from the data, in a mask); got $(repr(method))"))
end

function _mtryarnykh(MTR, B1; offset = nothing, B1e = nothing, tm = nothing, TR = nothing, FA = nothing,
                     kmf = 30.0, T2m = 11e-6, R1 = 1.0)
    acq = (; offset, B1e, tm, TR, FA)
    all(x -> x isa Real && isfinite(x), acq) ||
        throw(ArgumentError("b1correctedmtr(...; method = :yarnykh): give the MT image's acquisition, each a number: offset (Hz), " *
                            "B1e (µT), tm (s), TR (s), FA (degrees); got $(acq)"))
    ω1 = _GAMMA_H * B1e                                     # the MT pulse's power-equivalent amplitude (rad/s)
    W = π * ω1^2 * superlorentzian(T2m, offset)             # the bound pool's saturation rate at nominal B1
    p = (W = W, α = deg2rad(FA), tm = Float64(tm), TR = Float64(TR), kmf = Float64(kmf), R1 = Float64(R1))
    return MTR isa Real && B1 isa Real ? _yarnykhmtr(MTR, B1, p) : _yarnykhmtr.(MTR, B1, Ref(p))
end

# One voxel (Yarnykh 2009, Eq. 2): in the precision of MTR and B1
@inline function _yarnykhmtr(M::Real, B1::Real, p)
    m, c = promote(float(M), float(B1))
    T = typeof(m)
    (isfinite(m) && isfinite(c) && c > 0) || return T(NaN)
    W, α, tm, TR, R, R1 = T(p.W), T(p.α), T(p.tm), T(p.TR), T(p.kmf), T(p.R1)
    A = (R * TR + c^2 * tm * W) / (c^2 * (R * TR + tm * W))   # the MT pulse's saturation, c² in W
    B = (R1 * TR - log(cos(c * α))) / (R1 * TR - log(cos(α)))  # the readout's flip angle
    AB = A * B
    return AB * m / (1 - (1 - AB) * m)
end

function _mtrropele(MTR, B1; mask = nothing, slope = nothing)
    if slope === nothing
        mask === nothing && throw(ArgumentError("b1correctedmtr(...; method = :ropele): give `mask` (white matter: MTR's slope " *
                                                "against B1 regressed there, Ropele et al. 2005) or a `slope`"))
        size(mask) == size(MTR) == size(B1) ||
            throw(DimensionMismatch("b1correctedmtr: the mask, MTR and B1 have sizes $(size(mask)), $(size(MTR)), $(size(B1))"))
        keep = [!iszero(mask[i]) && isfinite(MTR[i]) && isfinite(B1[i]) && B1[i] > 0 for i in eachindex(MTR)]
        x, y = Float64.(B1[keep]) .- 1, Float64.(MTR[keep])
        xm, ym = sum(x) / max(length(x), 1), sum(y) / max(length(y), 1)
        sxx = sum(abs2, x .- xm)
        sxx > 0 || throw(ArgumentError("b1correctedmtr(...; method = :ropele): the mask needs voxels with at least two B1 values " *
                                       "(found $(length(x)) voxels)"))
        slope = sum((x .- xm) .* (y .- ym)) / sxx
    end
    slope isa Real && isfinite(slope) || throw(ArgumentError("b1correctedmtr: `slope` is a number, got $(repr(slope))"))
    corr(m, b) = (mf = float(m); (isfinite(mf) && isfinite(b) && b > 0) ? mf - oftype(mf, slope) * (oftype(mf, b) - 1) : oftype(mf, NaN))
    return MTR isa Real && B1 isa Real ? corr(MTR, B1) : corr.(MTR, B1)
end
