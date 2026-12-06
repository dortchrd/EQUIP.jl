# =================================================================================================
# RF and the two pools of qMT: how strongly RF saturates a pool, the pulses, and what a pulse does
# to each pool's Mz
#
#   1. Lineshapes: how strongly RF at an offset Δ saturates a pool, g(Δ)
#   2. RF pulses: a pulse as segments of constant amplitude and phase; the stock shapes (2a); the
#      checks of a pulse played as its samples
#   3. Saturation and inversion: the saturation rate W = π·ω1²·g(Δ), ω1 from a B1 in µT by `γH`;
#      what a pulse leaves of each pool's Mz, SIR's Sm and Sf
#   4. Numerics: the super-Lorentzian's G, by quadrature (4a) and from its table (4b); a pulse's
#      power spectrum and Graham's saturation rate from it, for a pulse near resonance (4c)
# =================================================================================================

# --- 1. Lineshapes -------------------------------------------------------------------------------
# Absorption lineshapes: how strongly RF at an offset Δ saturates a pool
#
#   W = π·ω1²·g(Δ)      the saturation rate (1/s) of a pool under RF of amplitude ω1 = γ·B1 (rad/s)
#                       at an offset Δ (Hz) from the pool's resonance (Henkelman et al., Magn Reson
#                       Med 1993)
#
# g(Δ) is in seconds, normalized over the angular offset, ∫ g d(2πΔ) = 1:
#
#   Lorentzian        g = (T2/π) / (1 + (2πΔ·T2)²)             the free pool (liquid)
#   Gaussian          g = (T2/√(2π))·exp(−(2πΔ·T2)²/2)         a solid; finite on resonance
#   super-Lorentzian  g = √(2/π) ∫₀¹ T2/|3u² − 1| · exp(−2(2πΔ·T2/|3u² − 1|)²) du
#                                                              the macromolecular pool of tissue:
#                                                              Gaussians averaged over the
#                                                              orientations u = cos θ of a
#                                                              liquid crystal (Morrison &
#                                                              Henkelman, Magn Reson Med 1995)
#
# The pulse that inverts the free pool in SIR is on resonance, so SIR's Sm needs the lineshape at
# Δ = 0 (section 3): the Gaussian there, as Dortch et al. 2018 (g(0) = T2m/√(2π); Sm = 0.83 for
# a 1-ms block at T2m = 15 µs). The super-Lorentzian diverges on resonance (at the magic angle,
# |3u² − 1| → 0, as ln(1/Δ)); it is for the MT pulses of pulsed MT, kHz off resonance. For a
# pulse that reaches the macromolecular pool near resonance, `superlorentzianextrapolated` (below)
# gives a finite value, as qMRLab does.

"""
    lorentzian(T2, Δ)
    gaussian(T2, Δ)
    superlorentzian(T2, Δ)

A pool's absorption lineshape g(Δ) (s), at an offset `Δ` (Hz) from its resonance, for its `T2`
(s); normalized over the angular offset (∫ g d(2πΔ) = 1). RF of amplitude ω1 = γ·B1 (rad/s)
saturates the pool at the rate W = π·ω1²·g(Δ) (1/s).

- `lorentzian`: (T2/π)/(1 + (2πΔT2)²), a liquid (the free pool)
- `gaussian`: (T2/√(2π))·exp(−(2πΔT2)²/2), a solid; finite on resonance (SIR's Sm)
- `superlorentzian`: the Gaussian averaged over the orientations of a liquid crystal, the
  macromolecular pool of tissue (Morrison & Henkelman, Magn Reson Med 1995); infinite on
  resonance (Δ = 0), so for MT pulses off resonance

They take dual numbers (a fitted T2m; a B0 map's offsets), and are what a model's `lineshape`
holds: `saturationefficiency(pulse, T2m; lineshape = superlorentzian)`.

```julia
gaussian(15e-6, 0.0)               # 5.98e-6 s: T2m/√(2π)
superlorentzian(12e-6, 2000.0)     # the bound pool 2 kHz from its resonance
```
"""
@inline lorentzian(T2, Δ) = T2 / π / (1 + (2π * Δ * T2)^2)
@inline gaussian(T2, Δ) = T2 / sqrt(2π) * exp(-(2π * Δ * T2)^2 / 2)
@inline superlorentzian(T2, Δ) = T2 * _slG(2π * abs(Δ) * T2)
@doc (@doc lorentzian) gaussian
@doc (@doc lorentzian) superlorentzian

# qMRLab's superlorentzianLineshape.m, as it does by default (chosen over the lab's MATLAB
# option: design.md item 6), with one difference: qMRLab tests `delta <= 1500` with the sign
# kept, so it moves every negative offset; here |Δ|, as the lineshape is symmetric.
"""
    superlorentzianextrapolated(T2, Δ)

The super-Lorentzian lineshape (`superlorentzian`) extrapolated to a finite value near
resonance, as qMRLab's `superlorentzianLineshape` does by default: within 1.5 kHz of resonance it
takes its value at the offset 0.00016·Δ² + 1140 Hz (equal to Δ at 1.5 kHz; 1140 Hz on resonance).
For a pulse that reaches the macromolecular pool on resonance (an excitation; MT offsets inside
1.5 kHz); off resonance beyond 1.5 kHz it is `superlorentzian`. Mind: its value is continuous at
1.5 kHz but its slope in Δ is not (the substituted offset's slope is 0.00032·Δ, 0.48 at 1.5 kHz,
against 1 beyond), which a derivative in B0 sees; and the thresholds are fixed in Hz whatever T2
(qMRLab's numbers, for T2 near 12 µs). A 1-kHz MT image falls inside: its saturation then uses
the lineshape at 1.3 kHz.
"""
@inline function superlorentzianextrapolated(T2, Δ)
    a = abs(Δ)
    return superlorentzian(T2, a <= 1500 ? 0.00016 * a^2 + 1140 : a)
end

# --- 2. RF pulses --------------------------------------------------------------------------------
# A pulse is a list of segments of constant amplitude and phase (a block: one; the composite
# 90x-180y-90x: three; a shaped pulse from the scanner: its samples), each a flip angle (degrees,
# as EQUIP's flip angles elsewhere), a phase (degrees: 0 along x, 90 along y) and a duration (s).
# Segment k's amplitude is ω1 = B1·α_k/τ_k (rad/s), so ∫ω1² dt = B1²·Σ α_k²/τ_k.

"""
    RFPulse(flip, phase, duration)

An RF pulse as segments of constant amplitude: per segment, its flip angle (degrees, at B1 = 1),
its phase (degrees: 0 along x, 90 along y) and its duration (s). `duration` is a vector (per
segment) or a number (the whole pulse's, split evenly: a shaped pulse's samples). The stock
shapes: [`blockpulse`](@ref), [`gaussianpulse`](@ref), [`sincpulse`](@ref).

```julia
RFPulse([90, 180, 90], [0, 90, 0], [0.5e-3, 1e-3, 0.5e-3])       # the composite 90x-180y-90x
RFPulse(flips, phases, 4e-3)                                     # a shaped pulse's samples, 4 ms
```

What it does to each pool: [`inversionefficiency`](@ref) (the free pool's Sf) and
[`saturationefficiency`](@ref) (the macromolecular pool's Sm).
"""
struct RFPulse
    # Float64, whatever was given: a pulse is stored data (CONTRIBUTING.md, "Precision"), and a
    # Float32 fit computes with it in Float64. One concrete type, so the models that hold a pulse
    # can type a field `::RFPulse` (QMTMAMT's `mtpulse`) and stay fast without a type parameter
    flip::Vector{Float64}       # each segment's flip angle (degrees) at nominal B1
    phase::Vector{Float64}      # degrees
    duration::Vector{Float64}   # s

    # The inner constructor checks: one flip angle, phase and duration per segment;
    # at least one segment; every duration finite and > 0
    function RFPulse(flip::AbstractVector{<:Real}, phase::AbstractVector{<:Real},
                     duration::AbstractVector{<:Real})
        length(flip) == length(phase) == length(duration) ||
            throw(ArgumentError("RFPulse: flip ($(length(flip))), phase ($(length(phase))) " *
                                "and duration ($(length(duration))) need one value per segment"))
        isempty(flip) && throw(ArgumentError("RFPulse: no segments"))
        all(τ -> isfinite(τ) && τ > 0, duration) ||
            throw(ArgumentError("RFPulse: every duration must be > 0 (s); got $(duration)"))

        # as Float64, copied: a later change to the vectors given leaves the pulse as it was
        return new(Float64.(flip), Float64.(phase), Float64.(duration))
    end
end

# `duration` a number: the whole pulse's, split evenly over the segments
RFPulse(flip::AbstractVector{<:Real}, phase::AbstractVector{<:Real}, duration::Real) =
    RFPulse(flip, phase, fill(duration / length(flip), length(flip)))

# Printed as RFPulse(3 segments, 2.0 ms)
Base.show(io::IO, p::RFPulse) =
    print(io, "RFPulse(", length(p.flip), length(p.flip) == 1 ? " segment, " : " segments, ",
          round(sum(p.duration) * 1e3; sigdigits = 4), " ms)")

# ∫ω1² dt at B1 = 1 (rad²/s): Σ α_k²/τ_k
_rfenergy(p::RFPulse) = sum(deg2rad(α)^2 / τ for (α, τ) in zip(p.flip, p.duration))

# --- 2a. Stock shapes ----------------------------------------------------------------------------
# The block: one segment of constant amplitude. The Gaussian and the sinc as qMRLab defines them
# (src/Common/pulse/gaussian_pulse.m, gausshann_pulse.m, sinc_pulse.m, sinchann_pulse.m), from
# Bernstein, King and Zhou, Handbook of MRI Pulse Sequences (2004): the Gaussian, Eq. 4.10,
# truncated at 60 dB by default (σ = T/7.434: exp(−(T/2)²/2σ²) = 1e-3 at the ends) or set by its
# bandwidth, the FWHM of its spectrum (σ² = 2 ln 2/(π·bw)²); the sinc, Eqs. 2.2-2.4,
# sinc(TBW·(t − T/2)/T) with sinc(x) = sin(πx)/(πx), TBW the time-bandwidth product (4 by default:
# for an even TBW, the number of zero crossings, the ends included); either times a Hann window,
# 0.5·(1 − cos(2πt/T)), Eq. 2.6. Sampled on a raster, the midpoint of each segment, scaled as qMRLab
# scales them, so that the net flip angle (∫ω1 dt) is the one asked; a negative lobe as phase 180°.
# The raster is the segments a model plays (one exponential each, nothing merged behind the user's
# back): by default 25 µs for the Gaussian, an MT pulse, and 20 µs for the sinc, an excitation (the
# spectrometer's own, about 5 µs, with `raster = 5e-6`; the choice and its accuracy:
# design.md item 6).

"""
    blockpulse(flip, duration; phase = 0)
    gaussianpulse(flip, duration; bw = nothing, hann = false, raster = 25e-6)
    sincpulse(flip, duration; tbw = 4, hann = false, raster = 20e-6)

Stock RF pulse shapes, as [`RFPulse`](@ref)s: `flip` the net flip angle (degrees, ∫ω1 dt),
`duration` (s). The Gaussian and the sinc as qMRLab defines them (Bernstein et al., Handbook of
MRI Pulse Sequences, 2004).

- `blockpulse`: constant amplitude, one segment, at `phase` (degrees). SIR's inversion's usual
  shape.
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
blockpulse(180, 1e-3)                              # SIR's 1-ms inversion
p = gaussianpulse(500, 12e-3)                      # a 12-ms Gaussian MT pulse, 480 segments
m = QMTMAMT(offset = [1e3, 2e3, 0.0], mtpulse = p, mtflip = [500, 500, 0], ts = 0.002,
            TR = 0.030, FA = 10)
sincpulse(10, 1e-3; tbw = 4, hann = true)          # a Hann-windowed sinc excitation
```
"""
blockpulse(flip::Real, duration::Real; phase::Real = 0) = RFPulse([flip], [phase], [duration])

function gaussianpulse(flip::Real, duration::Real;
                       bw = nothing, hann::Bool = false, raster::Real = 25e-6)
    T = duration                    # the pulse's duration, T in the formulas
    σ² = bw === nothing ? (T / 7.434)^2 : 2 * log(2) / (π * bw)^2
    envelope(t) = exp(-(t - T / 2)^2 / (2σ²))
    return _stockpulse(envelope, flip, T, raster, hann, :gaussianpulse)
end

function sincpulse(flip::Real, duration::Real;
                   tbw::Real = 4, hann::Bool = false, raster::Real = 20e-6)
    T = duration                    # the pulse's duration, T in the formulas
    envelope(t) = sinc(tbw * (t - T / 2) / T)
    return _stockpulse(envelope, flip, T, raster, hann, :sincpulse)
end

@doc (@doc blockpulse) gaussianpulse
@doc (@doc blockpulse) sincpulse

# The envelope, times a Hann window if `hann`, sampled at the segments' midpoints and scaled so the
# net flip angle is `flip`: each segment's flip its |amplitude|, its phase 0 or 180° by the
# amplitude's sign. Both stock envelopes are symmetric about T/2, so the second half is the
# first's mirror image, exactly (its own samples differ from it only by rounding): a symmetric
# pulse's mirror segments then share their exponential in QMTMAMT (`_playedpulse`,
# blochmcconnell.jl)
function _stockpulse(envelope, flip, T, raster, hann, name)
    valid = T > 0 && raster > 0
    valid || throw(ArgumentError("$name: duration and raster must be > 0 (s); got $T, $raster"))

    K = max(1, round(Int, T / raster))
    τ = T / K
    window(t) = hann ? 0.5 * (1 - cos(2π * t / T)) : 1.0
    shape(t) = envelope(t) * window(t)
    a = [shape((min(k, K + 1 - k) - 0.5) * τ) for k in 1:K]
    net = sum(a)                     # > 0: a Gaussian's or a sinc's area over its window
    return RFPulse(abs.(a) .* (flip / net), [x < 0 ? 180.0 : 0.0 for x in a], T)
end

# Whether a pulse is symmetric in time, its samples the same backwards (its segments' durations
# equal: `_checkpulse`, spgr.jl): its mirror segments then share their exponential when it is played
# (`_playedpulse`, blochmcconnell.jl), half the work
_symmetricpulse(p::RFPulse) =
    all(k -> p.flip[k] == p.flip[end+1-k] && p.phase[k] == p.phase[end+1-k], 1:length(p.flip)÷2)

# --- 2b. The 7 T composite inversion pulse -------------------------------------------------------
# Dortch et al., NeuroImage 2013;64:640-649: 64 segments of equal duration, designed to invert the
# free pool uniformly over the B1 and B0 of the human brain at 7 T, its RF power constrained to
# limit the macromolecular pool's saturation. Each segment's flip angle (degrees, at B1 = 1) and
# phase (degrees), in the order played, as calcSm_compPulse.m lists them (row by row). Three
# segments are near zero (18, 19, 49): the power constraint's, kept as designed.
const _COMPOSITE7T_FLIP = [
       13.402,   11.5127,   10.9016,   10.2936,   10.6975,   12.2491,   14.3559,   16.2912,
      18.1403,   19.1458,   19.5985,   19.6136,   19.3275,   18.8735,   18.4199,   18.3555,
      18.3904, 0.0438277, 0.0410242,   19.7832,   20.6567,   21.6633,   22.6939,   23.5855,
      24.2485,   24.5967,   24.4735,   23.9955,   23.2564,   22.6117,   22.0894,   21.6416,
      21.4135,   21.6053,   22.0667,   22.9694,   23.8643,   24.6755,   25.6727,   26.0248,
      25.9332,   25.2734,   24.2958,   22.7786,    21.546,   20.3494,   19.3594,   19.0169,
    0.0439204,   18.9474,   19.3957,   20.0943,   20.9302,   21.7482,   22.2219,   22.0159,
      20.9151,   19.0366,   16.6266,   13.7381,   11.8496,   11.6415,   12.7614,   14.8433]
const _COMPOSITE7T_PHASE = [
      -164.4, -174.654,  158.519,  135.825,  112.792,  91.8596,  73.0292,  54.6285,
     38.6675,  24.6251,  12.2792,  1.73148,  -7.5045, -16.0175, -24.2155, -32.1668,
    -39.4829,  143.545,  137.607, -50.0594, -56.8837, -63.2923,  -69.261,  -74.757,
     -79.739, -84.1907, -88.1259, -91.6031,   -94.32, -96.5891, -98.4867, -99.7875,
     -100.65, -101.081,  -100.68, -99.8525, -98.6924, -97.2153,  -95.245, -92.9061,
     -90.005, -86.5152, -82.3649, -77.5482, -72.0741, -65.9375, -59.0529, -52.0762,
     124.347,  -42.601, -35.5392, -28.3555,  -20.711,  -12.201, -1.99576,  10.7172,
     26.3764,  45.2246,  67.3821,  91.0792,  116.404,  143.011,  164.707,  175.883]

"""
    composite7tpulse(duration = 5.5e-3)

The composite inversion pulse of Dortch et al. for SIR at 7 T (NeuroImage 2013;64:640-649), as an
[`RFPulse`](@ref): 64 segments of equal duration, `duration`/64 (s), each with its flip angle and
phase from the paper's design: the free pool inverted over a wide range of B1 and B0, the RF
power constrained to limit the macromolecular pool's saturation. Its phases are not 0 or 180°,
so it is an inversion pulse (`QMTSIR`'s `pulse`, [`inversionefficiency`](@ref),
[`saturationefficiency`](@ref)), not one that `QMTMAMT` or `QMTSledPike` plays. Their `B1`
keyword scales its flip angles (`sf` in the paper's calcSm_compPulse.m). Off resonance its Sf
depends on the sign of `Δ`, a B0 map's value.

It inverts best well below its nominal B1, as at 7 T, where B1 was about half the nominal
value over most of the brain: Sf −0.999 to −1.000 from B1 = 0.4 to 0.7. The paper's duration is
5.5 ms; at another the flip angles stay and ω1 scales as 1/duration, so a longer pulse saturates
the macromolecular pool less and inverts less well off resonance (at B1 = 0.5 and T2m = 10 µs:
Sm 0.61, 0.76 and 0.87 at 3, 5.5 and 11 ms; Sf at ±150 Hz −0.99, −0.95 and −0.48 to −0.58).

```julia
p = composite7tpulse()                       # 5.5 ms, the paper's
inversionefficiency(p; B1 = 0.5)             # Sf = −0.999, where a 1-ms block gives 0.000
saturationefficiency(p, 10e-6; B1 = 0.5)     # Sm = 0.760 (the paper's T2m, 10 µs; Gaussian)

# SIR with Sm made from the pulse in every voxel, from the maps (T2m: the default is 15 µs)
m = QMTSIR(; TI, TD, pulse = composite7tpulse())
r = fit(m, data; T2m = 10e-6, B1 = b1map, B0 = b0map)
derived(r).Sm                                # the Sm map, beside MPF
```
"""
composite7tpulse(duration::Real = 5.5e-3) =
    RFPulse(_COMPOSITE7T_FLIP, _COMPOSITE7T_PHASE, duration)

# --- 3. Saturation and inversion -----------------------------------------------------------------
# What a pulse does to each pool of a two-pool (qMT) system:
#
#   the free pool (f):            rotated, segment by segment, about the pulse's effective field:
#                                 B1 scales the amplitude, an offset Δ (B0) tilts the axis toward
#                                 z. Its Mz/M0 after the pulse, from Mz = M0, is SIR's Sf, the
#                                 inversion efficiency (−1: a perfect inversion).
#   the macromolecular pool (m):  saturated at the rate W(t) = π·ω1(t)²·g(Δ) (section 1), its
#                                 transverse magnetization not followed (T2m ≈ 10–15 µs, far
#                                 shorter than the pulse): Mz/M0 = exp(−π·g(Δ)·∫ω1² dt), SIR's
#                                 Sm (1: untouched).
#
# Both neglect relaxation and exchange during the pulse (the pulse, about a millisecond, short
# against T1 and 1/kmf). On resonance the macromolecular pool's lineshape is the Gaussian by
# default, finite there (g(0) = T2m/√(2π)); the super-Lorentzian diverges on resonance
# (section 1). As Dortch et al., Magn Reson Med 2018 (calcSm_blockPulse.m,
# calcSm_compPulse.m): the 1-ms block inversion gives Sm = 0.83 at T2m = 15 µs, the paper's
# value. The same saturation rate W, off resonance, is what an MT pulse does in pulsed MT.

# γH, the proton's gyromagnetic ratio, in rad/s per µT, to make ω1 from a B1 in µT:
# γ/2π = 42.577478518 MHz/T (CODATA 2018). A constant like π: it takes the precision of the
# number it multiplies, so a Float32 fit stays in Float32. Made by IrrationalConstants, as
# packages make such constants: its own type, `_GyromagneticRatio`, not Base's
IrrationalConstants.@irrational(γH, 267.5221874410521, 2 * big(π) * big"42.577478518",
                                _GyromagneticRatio)

"""
    saturationrate(ω1, lineshape, T2, Δ)

The saturation rate W = π·ω1²·g(Δ) (1/s) of a pool under RF of amplitude `ω1` (rad/s), from its
`lineshape` (`lorentzian`, `gaussian`, `superlorentzian`, ...) at its `T2` (s) and the offset `Δ`
(Hz) from its resonance (Henkelman et al., Magn Reson Med 1993). Zero without RF where the
lineshape is infinite (the super-Lorentzian on resonance), the one place 0·∞ would give NaN;
elsewhere the expression as it is, with its derivatives (crlb's Hessians take them). Every
pulsed-MT model's rates, and Yarnykh's MTR correction's.

```julia
saturationrate(2π * 42.577 * 6.0, superlorentzian, 12e-6, 2000.0)   # 6 µT at 2 kHz
```
"""
@inline function saturationrate(ω1, lineshape, T2, Δ)
    W = π * ω1^2 * lineshape(T2, Δ)
    return iszero(ω1) && !isfinite(W) ? zero(W) : W
end

"""
    saturationefficiency(pulse, T2m; B1 = 1, Δ = 0, lineshape = gaussian)

The fraction of the macromolecular pool's Mz left after `pulse` (an [`RFPulse`](@ref)), Mz/M0
from Mz = M0 (1: untouched; 0: fully saturated): SIR's `Sm`, as [`inversionefficiency`](@ref)
is its `Sf`. Saturated at the rate π·ω1²·g(Δ), so Sm = exp(−π·g(Δ)·B1²·∫ω1² dt), with g the
pool's lineshape (`gaussian`, finite on resonance; [`lorentzian`](@ref); `superlorentzian` off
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
perfect inversion). Each segment rotates the magnetization clockwise (the Bloch equation's sense
for protons) about its effective field, (ω1·cos φ, ω1·sin φ, 2πΔ) with ω1 = B1·α/τ, by its
magnitude times τ: `B1` scales the amplitude (a B1 map's relative value) and `Δ` is how far the
pool resonates above the pulse's frequency (Hz: a B0 map's value). The sense and the sign of `Δ`
matter off resonance for a pulse whose phases are not all 0 or 180°. Relaxation and exchange
during the pulse are neglected.

```julia
inversionefficiency(blockpulse(180, 1e-3); B1 = 0.9)          # cos(162°) = −0.951
composite = RFPulse([90, 180, 90], [0, 90, 0], [0.5e-3, 1e-3, 0.5e-3])
inversionefficiency(composite; B1 = 0.9)                      # −0.999
```
"""
function inversionefficiency(p::RFPulse; B1 = 1, Δ = 0)
    T = float(promote_type(typeof(B1), typeof(Δ), eltype(p.flip)))  # B1's, B0's and the pulse's
    M = SVector{3,T}(0, 0, 1)

    @inbounds for k in eachindex(p.flip)
        τ, φ = p.duration[k], deg2rad(p.phase[k])
        ω1 = B1 * deg2rad(p.flip[k]) / τ
        Ω = SVector(ω1 * cos(φ), ω1 * sin(φ), 2π * Δ)       # the effective field (rad/s)
        ω = sqrt(inner(Ω, Ω))
        ω == 0 && continue                                  # no field: no rotation
        n, θ = Ω / ω, ω * τ
        # clockwise about n by θ, as the Bloch equation turns protons (blochmcconnell.jl, section
        # 1), by Rodrigues' formula: M cos θ − (n × M) sin θ + n (n·M)(1 − cos θ)
        M = M * cos(θ) - cross(n, M) * sin(θ) + n * (inner(n, M) * (1 - cos(θ)))
    end
    return M[3]
end

# --- 4. Numerics ---------------------------------------------------------------------------------
# The super-Lorentzian has no closed form. It is T2 times a function of one variable,
#
#   g(Δ) = T2·G(x),   x = 2π·|Δ|·T2,   G(x) = √(2/π) ∫₀¹ exp(−2x²/s²)/s du,   s = |3u² − 1|,
#
# so G is tabulated once (src/numerics/tables.jl), as ln(G·e^(x²/2)) against ln x (close to a
# line at both ends: G grows as ln(1/x) at small x and falls as e^(−x²/2)/x² at large x), with
# its first two derivatives, at spacing 0.01 from x = e^(−14) ≈ 8e-7 to e^(3.5) ≈ 33: from 13 Hz
# at T2 = 10 µs, to G ≈ 1e-237 (no saturation). The table is within 1e-13 of the quadrature, its
# first derivative 6e-12 and its second 1e-9 (relative), and gives the derivatives in T2 and Δ
# (a fitted T2m; a B0 map) by the chain rule, much faster than the integral.
#
# Outside the table, G by quadrature: on each side of the magic angle u₀ = 1/√3, in
# w = ln|u − u₀| (the integrand e^(−2x²/s²)/(3(2u₀ ± d)) is then smooth and bounded, where in u it
# has a peak of width x near u₀), by 128-point Gauss–Legendre, from where the integrand has
# fallen e^(−80) below its largest. Within 1e-15 of a 25-digit adaptive quadrature (BigFloat,
# QuadGK) from x = 1e-6 to 20.

# --- 4a. The super-Lorentzian's G(x) by quadrature -----------------------------------------------
const _MAGIC_U = 1 / sqrt(3)                                    # cos of the magic angle, u₀
const _SL_Z, _SL_W = _gausslegendre01(128)                      # (src/numerics/quadrature.jl)
# G(x)·e^(x²/2) = √(2/π)·Σ over the two sides of u₀ of ∫ e^(−2x²(1/s² − 1/4))·d/s dw, with
# d = |u − u₀| = e^w, s = 3d(2u₀ − d) below u₀ (to u = 0, d = u₀, s = 1) and 3d(2u₀ + d) above
# (to u = 1, s = 2); d/s = 1/(3(2u₀ ± d)), written so. Scaled by e^(x²/2), G's fall at large x
# (s = 2, u = 1), so that nothing underflows (G is 1e-152 at x = 26, and the table's second
# derivative of ln G, made through G², would overflow): the scaled G falls as 1/x² there. The
# nodes depend on x's plain value only (the range), so a dual x carries its partials through the
# exponentials alone. x = 0: +Inf (the divergence).
function _slGscaled(x)
    px = _plain(x)
    # the result's type: x's promoted with the Float64 nodes (Float32 becomes Float64, a dual
    # stays dual); not float(x), which would start the sum in Float32 and change type inside
    T = typeof(exp(-2 * (x / 1.0)^2))
    px == 0 && return T(Inf)

    tot = zero(T)
    # below u₀ (to u = 0: d = u₀, s = 1), then above it (to u = 1: s = 2)
    for (side, dmax, smax) in ((-1, _MAGIC_U, 1.0), (1, 1 - _MAGIC_U, 2.0))
        # the smallest s that matters: where e^(−2x²/s²) is e^(−80) below its largest,
        # e^(−2x²/smax²); then the d that gives it, s = 3d(2u₀ ± d) solved
        slo = 1 / sqrt(40 / px^2 + 1 / smax^2)
        dlo = (slo / 3) / (_MAGIC_U + sqrt(_MAGIC_U^2 + side * slo / 3))
        a = log(min(dlo, dmax))
        L = log(dmax) - a

        # Gauss–Legendre in w = ln d, from a to ln dmax
        acc = zero(T)
        @inbounds for k in eachindex(_SL_Z)
            d = exp(a + L * _SL_Z[k])
            s = 3d * (2 * _MAGIC_U + side * d)
            acc += _SL_W[k] * exp(-2 * x^2 * (1 / s^2 - 0.25)) / (3 * (2 * _MAGIC_U + side * d))
        end
        tot += L * acc
    end
    return sqrt(2 / π) * tot
end
# G itself, by quadrature: the table's fallback outside its range
_slGexact(x) = _slGscaled(x) * exp(-x^2 / 2)

# --- 4b. G(x) from the table ---------------------------------------------------------------------
# ln(G·e^(x²/2)) against t = ln x, with its derivatives in t (nested dual numbers through the
# quadrature), at t = −14, −13.99, ..., 3.5 (1751 points, 42 kB): close to a line at both ends
# (ln ln(1/x) at small x, −2t at large)
function _slnode(t)
    f(t) = log(_slGscaled(exp(t)))
    f1(t) = ForwardDiff.derivative(f, t)
    return (f(t), f1(t), ForwardDiff.derivative(f1, t))
end

const _SL_TABLE = _QuinticTable(_slnode, -14.0, 0.01, 1751)
const _SL_TTOP = _tabletop(_SL_TABLE)                           # 3.5

# G from the table inside it, by quadrature outside (x < 8e-7, x ≥ 33, x = 0, NaN), so the table
# is never read outside its range
@inline function _slG(x)
    px = _plain(x)
    intable = px > 0 && _SL_TABLE.x0 <= log(px) < _SL_TTOP
    return intable ? exp(_interp(_SL_TABLE, log(x)) - x^2 / 2) : _slGexact(x)
end

# --- 4c. A pulse's power spectrum, and Graham's saturation rate from it --------------------------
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
    τ, K = p.duration[1], length(p.flip)                    # equal segments: `_checkpulse`, spgr.jl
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

    keep = (S .> 1e-14 * maximum(S)) .| (abs.(f) .<= 16 / T)  # where the pulse has power; ±16/T
    return _PowerSpectrum(f[keep], S[keep], h, T, a, τ)
end

# The spectrum and its slope at one frequency f (Hz), from the segments:
# S = (τ·sinc(fτ))²·(C² + D²), C, D = Σₖ ω1ₖ·(cos, sin)(2πf·tₖ) (dual numbers pass: a B0 fitted)
function _spectrumandslope(sp::_PowerSpectrum, f)
    τ = sp.τ
    C = D = Cp = Dp = zero(f * sp.a[1])         # f times the stored ω1: a dual B0 passes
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

const _GL64_Z, _GL64_W = _gausslegendre01(64)               # (src/numerics/quadrature.jl)

# Graham's spectral rate ⟨W⟩ of the pulse as given, for a pool of lineshape g and T2 at the offset
# Δ (Hz), the singularity subtracted (above); a pulse scaled by s saturates at s²·⟨W⟩
function _grahamrate(sp::_PowerSpectrum, lineshape, T2, Δ)
    w = 1 / sp.T
    φ(x) = exp(-x^2 / (2 * w^2))                            # the bump at the singularity
    S0, S1 = _spectrumandslope(sp, -Δ)                      # where Δ + f = 0

    # the grid's sum, with the bump times S's value and slope at the singularity subtracted
    function subtracted(i)
        x = Δ + sp.f[i]
        return (sp.S[i] - (S0 + S1 * x) * φ(x)) * lineshape(T2, x)
    end
    grid = sp.h * sum(subtracted, eachindex(sp.f))

    # ∫φ·g = 2∫ from 0 to 8w (φ there e^−32), x = 8w·u³: g's log singularity at 0 becomes u²·ln u
    X = 8w
    function bump(i)
        u = _GL64_Z[i]
        return _GL64_W[i] * φ(X * u^3) * lineshape(T2, X * u^3) * 3X * u^2
    end
    Iφ = 2 * sum(bump, eachindex(_GL64_Z))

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

const _GT_LOGT2 = (log(1e-6), log(50e-6))      # its range in log T2: 1-50 µs
const _GT_DELTA = (-500.0, 500.0)              # in Δ (Hz)
const _GT_DEG = (16, 8)                        # its degrees in each

function _GrahamTable(sp::_PowerSpectrum, lineshape)
    (nx, ny), (xlo, xhi), (ylo, yhi) = _GT_DEG, _GT_LOGT2, _GT_DELTA
    F = [_grahamrate(sp, lineshape, exp(_fromunit(a, xlo, xhi)), _fromunit(b, ylo, yhi))
         for a in _chebnodes(nx), b in _chebnodes(ny)]
    return _GrahamTable(sp, lineshape, _chebcoefficients(F))         # (src/numerics/tables.jl)
end

function (g::_GrahamTable)(T2, Δ)
    x, y = _tounit(log(T2), _GT_LOGT2...), _tounit(Δ, _GT_DELTA...)
    intable = abs(_plain(x)) <= 1 && abs(_plain(y)) <= 1
    # the offset is B0's, a map in a fit (a plain number), so it goes innermost: only the outer
    # sum, 17 terms, in dual numbers (T2m fitted)
    return intable ? _chebeval(g.c, (x, y)) : _grahamrate(g.sp, g.lineshape, T2, Δ)
end
