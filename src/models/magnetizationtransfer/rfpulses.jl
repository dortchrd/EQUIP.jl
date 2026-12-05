# =================================================================================================
# RF pulses, and what one does to each pool of a two-pool (qMT) system
#
#   the free pool (f):            rotated, segment by segment, about the pulse's effective field:
#                                 B1 scales the amplitude, an offset Δ (B0) tilts the axis toward
#                                 z. Its Mz/M0 after the pulse, from Mz = M0, is SIR's Sf, the
#                                 inversion efficiency (−1: a perfect inversion).
#   the macromolecular pool (m):  saturated at the rate W(t) = π·ω1(t)²·g(Δ) (lineshapes.jl), its
#                                 transverse magnetization not followed (T2m ≈ 10–15 µs, far
#                                 shorter than the pulse): Mz/M0 = exp(−π·g(Δ)·∫ω1² dt), SIR's
#                                 Sm (1: untouched).
#
# Both neglect relaxation and exchange during the pulse (the pulse, about a millisecond, short
# against T1 and 1/kmf). On resonance the macromolecular pool's lineshape is the Gaussian by
# default, finite there (g(0) = T2m/√(2π)); the super-Lorentzian diverges on resonance
# (lineshapes.jl). As Dortch et al., Magn Reson Med 2018 (calcSm_blockPulse.m,
# calcSm_compPulse.m): the 1-ms block inversion gives Sm = 0.83 at T2m = 15 µs, the paper's
# value. The same saturation rate W, off resonance, is what an MT pulse does in pulsed MT.
#
# A pulse is a list of segments of constant amplitude and phase (a block: one; the composite
# 90x-180y-90x: three; a shaped pulse from the scanner: its samples), each a flip angle (degrees,
# as EQUIP's flip angles elsewhere), a phase (degrees: 0 along x, 90 along y) and a duration (s).
# Segment k's amplitude is ω1 = B1·α_k/τ_k (rad/s), so ∫ω1² dt = B1²·Σ α_k²/τ_k.
# =================================================================================================

"""
    RFPulse(flip, phase, duration)
    blockpulse(flip, duration; phase = 0)

An RF pulse as segments of constant amplitude: per segment, its flip angle (degrees, at B1 = 1),
its phase (degrees: 0 along x, 90 along y) and its duration (s). `duration` is a vector (per
segment) or a number (the whole pulse's, split evenly: a shaped pulse's samples).

```julia
blockpulse(180, 1e-3)                                            # SIR's 1-ms inversion
RFPulse([90, 180, 90], [0, 90, 0], [0.5e-3, 1e-3, 0.5e-3])       # the composite 90x-180y-90x
RFPulse(flips, phases, 4e-3)                                     # a shaped pulse's samples, 4 ms
```

What it does to each pool: [`inversionefficiency`](@ref) (the free pool's Sf) and
[`saturationefficiency`](@ref) (the macromolecular pool's Sm).
"""
struct RFPulse
    flip::Vector{Float64}       # degrees, per segment (at B1 = 1)
    phase::Vector{Float64}      # degrees
    duration::Vector{Float64}   # s
    function RFPulse(flip::AbstractVector{<:Real}, phase::AbstractVector{<:Real},
                     duration::AbstractVector{<:Real})
        length(flip) == length(phase) == length(duration) ||
            throw(ArgumentError("RFPulse: flip ($(length(flip))), phase ($(length(phase))) " *
                                "and duration ($(length(duration))) need one value per segment"))
        isempty(flip) && throw(ArgumentError("RFPulse: no segments"))
        all(τ -> isfinite(τ) && τ > 0, duration) ||
            throw(ArgumentError("RFPulse: every duration must be > 0 (s); got $(duration)"))
        return new(Float64.(flip), Float64.(phase), Float64.(duration))
    end
end
RFPulse(flip::AbstractVector{<:Real}, phase::AbstractVector{<:Real}, duration::Real) =
    RFPulse(flip, phase, fill(duration / length(flip), length(flip)))
blockpulse(flip::Real, duration::Real; phase::Real = 0) = RFPulse([flip], [phase], [duration])
@doc (@doc RFPulse) blockpulse

Base.show(io::IO, p::RFPulse) =
    print(io, "RFPulse(", length(p.flip), length(p.flip) == 1 ? " segment, " : " segments, ",
          round(sum(p.duration) * 1e3; sigdigits = 4), " ms)")

# ∫ω1² dt at B1 = 1 (rad²/s): Σ α_k²/τ_k
_rfenergy(p::RFPulse) = sum(((α, τ),) -> deg2rad(α)^2 / τ, zip(p.flip, p.duration))

# --- Stock shapes ---------------------------------------------------------------------------------
# As qMRLab defines them (src/Common/pulse/gaussian_pulse.m, gausshann_pulse.m, sinc_pulse.m,
# sinchann_pulse.m), from Bernstein, King and Zhou, Handbook of MRI Pulse Sequences (2004): the
# Gaussian, Eq. 4.10, truncated at 60 dB by default (σ = T/7.434: exp(−(T/2)²/2σ²) = 1e-3 at the
# ends) or set by its bandwidth, the FWHM of its spectrum (σ² = 2 ln 2/(π·bw)²); the sinc,
# Eqs. 2.2-2.4, sinc(TBW·(t − T/2)/T) with sinc(x) = sin(πx)/(πx), TBW the time-bandwidth product
# (4 by default: for an even TBW, the number of zero crossings, the ends included); either times
# a Hann window, 0.5·(1 − cos(2πt/T)), Eq. 2.6. Sampled on a raster, the midpoint of each
# segment, scaled as qMRLab scales them, so that the net flip angle (∫ω1 dt) is the one asked; a
# negative lobe as phase 180°. The raster is the segments a model plays (one exponential each,
# nothing merged behind the user's back): by default 25 µs for the Gaussian, an MT pulse, and
# 20 µs for the sinc, an excitation (the spectrometer's own, about 5 µs, with `raster = 5e-6`;
# the choice and its accuracy: design.md item 6).

"""
    gaussianpulse(flip, duration; bw = nothing, hann = false, raster = 25e-6)
    sincpulse(flip, duration; tbw = 4, hann = false, raster = 20e-6)

Stock RF pulse shapes, as [`RFPulse`](@ref)s, as qMRLab defines them (Bernstein et al., Handbook
of MRI Pulse Sequences, 2004): `flip` the net flip angle (degrees, ∫ω1 dt), `duration` (s).

- `gaussianpulse`: exp(−(t − T/2)²/2σ²), truncated at 60 dB (σ = T/7.434) or set by `bw`, its
  spectrum's FWHM (Hz). The MT pulse's usual shape.
- `sincpulse`: sinc(tbw·(t − T/2)/T), `tbw` its time-bandwidth product (for an even `tbw`, its
  zero crossings, the ends included). An excitation's usual shape.
- `hann = true`: times a Hann window, 0.5·(1 − cos 2πt/T) (qMRLab's `gausshann`, `sinchann`).
- `raster`: the segments' duration, 25 µs for `gaussianpulse` and 20 µs for `sincpulse` by
  default (a spectrometer's own is about 5 µs: `raster = 5e-6`). A model that plays the pulse
  (`QMTMAMT`; `QMTSledPike` for its Sf) takes one matrix exponential a segment, so the raster sets
  its cost (480 segments for a 12-ms pulse at 25 µs) and its accuracy: segments of constant
  amplitude put copies of the pulse's spectrum at multiples of 1/raster, so for an MT pulse keep
  1/raster at least twice the largest offset (within 1e-6; 25 µs: offsets to 20 kHz), or, for a
  narrow-band pulse, every offset more than its bandwidth from a multiple of 1/raster. An
  excitation, on resonance, is not limited by it. [`mamtsegments`](@ref) checks a protocol.

```julia
p = gaussianpulse(500, 12e-3)                      # a 12-ms Gaussian MT pulse, 480 segments
m = QMTMAMT(offset = [1e3, 2e3, 0.0], mtpulse = p, mtflip = [500, 500, 0], ts = 0.002,
            TR = 0.030, FA = 10)
sincpulse(10, 1e-3; tbw = 4, hann = true)          # a Hann-windowed sinc excitation
```
"""
function gaussianpulse(flip::Real, duration::Real;
                       bw = nothing, hann::Bool = false, raster::Real = 25e-6)
    T = Float64(duration)
    σ² = bw === nothing ? (T / 7.434)^2 : 2 * log(2) / (π * bw)^2
    envelope(t) = exp(-(t - T / 2)^2 / (2σ²)) * (hann ? 0.5 * (1 - cos(2π * t / T)) : 1.0)
    return _stockpulse(envelope, flip, T, raster, :gaussianpulse)
end
function sincpulse(flip::Real, duration::Real;
                   tbw::Real = 4, hann::Bool = false, raster::Real = 20e-6)
    T = Float64(duration)
    envelope(t) = sinc(tbw * (t - T / 2) / T) * (hann ? 0.5 * (1 - cos(2π * t / T)) : 1.0)
    return _stockpulse(envelope, flip, T, raster, :sincpulse)
end
@doc (@doc gaussianpulse) sincpulse

# The envelope sampled at the segments' midpoints and scaled so the net flip angle is `flip`:
# each segment's flip its |amplitude|, its phase 0 or 180° by the amplitude's sign. Both stock
# envelopes are symmetric about T/2, so the second half is the first's mirror image, exactly (its
# own samples differ from it only by rounding): a symmetric pulse's mirror segments then share
# their exponential in QMTMAMT (`_playedpulse`, blochmcconnell.jl)
function _stockpulse(envelope, flip, T, raster, name)
    T > 0 && raster > 0 ||
        throw(ArgumentError("$name: duration and raster must be > 0 (s); got $T, $raster"))
    K = max(1, round(Int, T / raster))
    τ = T / K
    a = [envelope((min(k, K + 1 - k) - 0.5) * τ) for k in 1:K]
    net = sum(a)                     # > 0: a Gaussian's or a sinc's area over its window
    return RFPulse(abs.(a) .* (flip / net), [x < 0 ? 180.0 : 0.0 for x in a], T)
end

"""
    saturationefficiency(pulse, T2m; B1 = 1, Δ = 0, lineshape = gaussian)

The fraction of the macromolecular pool's Mz left after `pulse` (an [`RFPulse`](@ref)), Mz/M0
from Mz = M0 (1: untouched; 0: fully saturated): SIR's `Sm`, as [`inversionefficiency`](@ref)
is its `Sf`.
Saturated at the rate π·ω1²·g(Δ), so Sm = exp(−π·g(Δ)·B1²·∫ω1² dt), with g the pool's
lineshape (`gaussian`, finite on resonance; [`lorentzian`](@ref); `superlorentzian` off
resonance only) for its T2, `T2m` (s), at the pulse's offset `Δ` (Hz) from the pool's resonance
(a B0 map). `B1` scales the pulse's amplitude (a B1 map's relative value). Relaxation and
exchange during the pulse are neglected. Dortch et al., Magn Reson Med 2018: the 1-ms block
inversion gives Sm = 0.83 at T2m = 15 µs.

```julia
saturationefficiency(blockpulse(180, 1e-3), 15e-6)                 # 0.831
Sm = [saturationefficiency(p, 15e-6; B1 = b) for b in b1map]      # a map, for fit(...; Sm = Sm)
```
"""
saturationefficiency(p::RFPulse, T2m; B1 = 1, Δ = 0, lineshape = gaussian) =
    exp(-π * lineshape(T2m, Δ) * B1^2 * _rfenergy(p))

"""
    inversionefficiency(pulse; B1 = 1, Δ = 0)

The free pool's Mz/M0 after `pulse` (an [`RFPulse`](@ref)), from Mz = M0: SIR's `Sf` (−1: a
perfect inversion). Each segment rotates the magnetization about its effective field,
(ω1·cos φ, ω1·sin φ, 2πΔ) with ω1 = B1·α/τ, by its magnitude times τ: `B1` scales the amplitude
(a B1 map's relative value) and `Δ` is the offset (Hz) of the pool's resonance from the pulse's
frequency (a B0 map). Relaxation and exchange during the pulse are neglected.

```julia
inversionefficiency(blockpulse(180, 1e-3); B1 = 0.9)          # cos(162°) = −0.951
composite = RFPulse([90, 180, 90], [0, 90, 0], [0.5e-3, 1e-3, 0.5e-3])
inversionefficiency(composite; B1 = 0.9)                      # −0.999
```
"""
function inversionefficiency(p::RFPulse; B1 = 1, Δ = 0)
    T = float(promote_type(typeof(B1), typeof(Δ)))
    M = SVector{3,T}(0, 0, 1)
    @inbounds for k in eachindex(p.flip)
        τ, φ = p.duration[k], deg2rad(p.phase[k])
        ω1 = B1 * deg2rad(p.flip[k]) / τ
        Ω = SVector(ω1 * cos(φ), ω1 * sin(φ), 2π * Δ)       # the effective field (rad/s)
        ω = sqrt(inner(Ω, Ω))
        ω == 0 && continue                                   # no field: no rotation
        n, θ = Ω / ω, ω * τ
        # a rotation about n by θ (Rodrigues): M cos θ + (n × M) sin θ + n (n·M)(1 − cos θ)
        M = M * cos(θ) + cross(n, M) * sin(θ) + n * (inner(n, M) * (1 - cos(θ)))
    end
    return M[3]
end

# --- A pulse's power spectrum, and Graham's saturation rate from it -------------------------------
# For a pulse that reaches the macromolecular pool near resonance, where the super-Lorentzian is
# infinite (an excitation, played by QMTMAMT): Graham's spectral rate (Graham & Henkelman,
# J Magn Reson Imaging 1997;7:903), the pulse's power spectrum against the lineshape, a constant
# rate over the pulse,
#
#   ⟨W⟩ = (π/T)·∫ |Ω(f)|²·g(Δ + f) df,   Ω(f) = ∫ ω1(t)·e^(−2πift) dt
#
# (for a long block, its CW rate π·ω1²·g(Δ): Parseval, ∫|Ω|² df = ∫ω1² dt).
#
# The spectrum S = |Ω|² of the segments as given (each held for its duration: its exact Fourier
# transform, ω1ₖ·τ·sinc(fτ)·e^(−2πif·tₖ), tₖ its midpoint), on a uniform grid's midpoints f (Hz),
# step h = 1/(16·T), out to ±(100 kHz + 16/T): past where the macromolecular pool's lineshape and
# the pulse's spectrum have both fallen away; kept where the pulse has power (S above 1e-14 of its
# peak) and within ±16/T, where the singularity's correction below lies. Held in a struct, not as
# vectors of a model (whose vector fields are one value per image).
#
# The integral, the singularity subtracted: the super-Lorentzian is log-singular where Δ + f = 0,
# so the grid's plain sum converges only as h (0.22% low at h = 1/(32·T)). With
# φ(x) = exp(−x²/2w²), w = 1/T, a bump at the singularity,
#
#   ∫ S(f)·g(Δ + f) df = ∫ [S(f) − (S(−Δ) + S′(−Δ)·x)·φ(x)]·g(x) df + S(−Δ)·∫ φ(x)·g(x) dx,
#   x = Δ + f
#
# (the slope's term integrates to zero: x·φ·g is odd, for a symmetric lineshape). The first
# integrand vanishes at the singularity as x²·ln|x|, so its sum converges fast (1/(16·T): 4e-7
# at B0 = 0; without the slope's term, only the value's, 2e-5 at B0 = 500 Hz, where S′ ≠ 0); the
# second is the lineshape's alone, by Gauss–Legendre (any symmetric lineshape; 8e-11 for the
# super-Lorentzian, rounding for the others).
struct _PowerSpectrum
    f::Vector{Float64}      # Hz
    S::Vector{Float64}      # |Ω(f)|², rad²
    h::Float64              # the grid's step (Hz)
    T::Float64              # the pulse's duration (s)
    a::Vector{Float64}      # its segments' ω1 (rad/s), signed: S anywhere (at the singularity)
    τ::Float64              # their duration (s)
end
function _PowerSpectrum(p::RFPulse)
    τ, K = p.duration[1], length(p.flip)
    T = K * τ
    a = deg2rad.(p.flip) .* cosd.(p.phase) ./ τ             # each segment's ω1 (rad/s), signed
    h = 1 / (16T)
    F = 100e3 + 16 / T
    f = collect(range(-F + h / 2, F - h / 2; step = h))
    # Σₖ ω1ₖ·e^(−2πif·tₖ) with tₖ = (k − ½)·τ: up to a phase, a polynomial in r = e^(−2πifτ), by
    # Horner's rule (one complex exponential a frequency, not one a segment)
    S = map(f) do fi
        r = cis(-2π * fi * τ)
        acc = complex(a[K])
        for k in K-1:-1:1
            acc = acc * r + a[k]
        end
        abs2(τ * sinc(fi * τ)) * abs2(acc)
    end
    keep = (S .> 1e-14 * maximum(S)) .| (abs.(f) .<= 16 / T)
    return _PowerSpectrum(f[keep], S[keep], h, T, a, τ)
end

# The spectrum and its slope at one frequency f (Hz), from the segments:
# S = (τ·sinc(fτ))²·(C² + D²), C, D = Σₖ ω1ₖ·(cos, sin)(2πf·tₖ) (dual numbers pass: a B0 fitted)
function _spectrumandslope(sp::_PowerSpectrum, f)
    τ = sp.τ
    C = D = Cp = Dp = zero(float(f))
    for k in eachindex(sp.a)
        t = (k - 0.5) * τ
        sn, cs = sincos(2π * f * t)
        C += sp.a[k] * cs
        D += sp.a[k] * sn
        Cp -= sp.a[k] * 2π * t * sn
        Dp += sp.a[k] * 2π * t * cs
    end
    A = (τ * sinc(f * τ))^2
    Ap = 2τ^2 * sinc(f * τ) * cosc(f * τ) * τ               # cosc: sinc's derivative
    return A * (C^2 + D^2), Ap * (C^2 + D^2) + 2A * (C * Cp + D * Dp)
end

const _GL64_Z, _GL64_W = _gausslegendre01(64)                  # (src/numerics/quadrature.jl)

# Graham's spectral rate ⟨W⟩ of the pulse as given, for a pool of lineshape g and T2 at the offset
# Δ (Hz), the singularity subtracted (above); a pulse scaled by s saturates at s²·⟨W⟩
function _grahamrate(sp::_PowerSpectrum, lineshape, T2, Δ)
    w = 1 / sp.T
    φ(x) = exp(-x^2 / (2 * w^2))
    S0, S1 = _spectrumandslope(sp, -Δ)                      # where Δ + f = 0
    grid = sp.h * sum(i -> (x = Δ + sp.f[i]; (sp.S[i] - (S0 + S1 * x) * φ(x)) * lineshape(T2, x)),
                      eachindex(sp.f))
    # ∫φ·g = 2∫ from 0 to 8w (φ there e^−32), x = 8w·u³: g's log singularity at 0 becomes u²·ln u
    X = 8w
    Iφ = 2 * sum(i -> _GL64_W[i] * φ(X * _GL64_Z[i]^3) * lineshape(T2, X * _GL64_Z[i]^3) *
                      3X * _GL64_Z[i]^2,
                 eachindex(_GL64_Z))
    return π / sp.T * (grid + S0 * Iφ)
end

# Graham's rate as a table, for one pulse and lineshape (a model's excitation): a Chebyshev series
# in log T2 over 1-50 µs (T2m's bounds) and in Δ over ±500 Hz (a B0 map's usual range), degrees
# 16 and 8, from 153 rates computed when the model is made; within 1e-6 of the sum above (itself
# within 1e-6), and far faster to evaluate: the sum took half of a played excitation's signal.
# Outside its range, the sum. Called as `g(T2, Δ)`; dual numbers pass through the polynomial.
struct _GrahamTable{L}
    sp::_PowerSpectrum      # the pulse's spectrum (for the sum, outside the range)
    lineshape::L
    c::Matrix{Float64}      # the coefficients, (17, 9): log T2 by row, Δ by column
end
const _GT_LOGT2 = (log(1e-6), log(50e-6))
const _GT_DELTA = (-500.0, 500.0)
const _GT_DEG = (16, 8)
function _GrahamTable(sp::_PowerSpectrum, lineshape)
    (nx, ny), (xlo, xhi), (ylo, yhi) = _GT_DEG, _GT_LOGT2, _GT_DELTA
    F = [_grahamrate(sp, lineshape, exp(_fromunit(a, xlo, xhi)), _fromunit(b, ylo, yhi))
         for a in _chebnodes(nx), b in _chebnodes(ny)]
    return _GrahamTable(sp, lineshape, _chebcoefficients(F))         # (src/numerics/tables.jl)
end
function (g::_GrahamTable)(T2, Δ)
    x, y = _tounit(log(T2), _GT_LOGT2...), _tounit(Δ, _GT_DELTA...)
    (abs(_plain(x)) <= 1 && abs(_plain(y)) <= 1) || return _grahamrate(g.sp, g.lineshape, T2, Δ)
    # the offset is B0's, a map in a fit (a plain number), so it goes innermost: only the outer
    # sum, 17 terms, in dual numbers (T2m fitted)
    return _chebeval(g.c, (x, y))
end

# Whether a pulse is symmetric in time, its samples the same backwards (its segments' durations
# equal: `_checkpulse`, below): its mirror segments then share their exponential when it is played
# (`_playedpulse`, blochmcconnell.jl), half the work
_symmetricpulse(p::RFPulse) =
    all(k -> p.flip[k] == p.flip[end+1-k] && p.phase[k] == p.phase[end+1-k], 1:length(p.flip)÷2)

# A pulse played as its samples (QMTMAMT's pulses, QMTSledPike's MT pulse and excitation): an
# RFPulse of equal segments with real amplitudes (phases 0 or 180°)
function _checkpulse(p, what, name)
    p isa RFPulse || throw(ArgumentError("$name: the $what is an RFPulse, got $(typeof(p))"))
    all(≈(p.duration[1]), p.duration) ||
        throw(ArgumentError("$name: the $what's segments must be of equal duration"))
    all(φ -> isapprox(mod(φ, 180), 0; atol = 1e-9), p.phase) ||
        throw(ArgumentError("$name: the $what's phases must be 0 or 180° (a real amplitude)"))
    return nothing
end
