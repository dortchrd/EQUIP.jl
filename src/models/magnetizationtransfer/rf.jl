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
using EQUIP: gaussian, superlorentzian   # public, not exported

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

```julia
using EQUIP: superlorentzian, superlorentzianextrapolated   # public, not exported

superlorentzianextrapolated(12e-6, 0.0)     # 1.4e-5 s: finite on resonance
superlorentzian(12e-6, 0.0)                 # Inf
superlorentzianextrapolated(12e-6, 2000.0) == superlorentzian(12e-6, 2000.0)   # beyond 1.5 kHz
```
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
using EQUIP: RFPulse   # public, not exported

RFPulse([90, 180, 90], [0, 90, 0], [0.5e-3, 1e-3, 0.5e-3])       # the composite 90x-180y-90x
flips = 4 .* sin.(range(0, π; length = 160))                     # a half-sine's samples (°)
RFPulse(flips, zeros(160), 4e-3)                                 # in 4 ms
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
function _rfenergy(p::RFPulse)
    e = 0.0
    for (α, τ) in zip(p.flip, p.duration)
        e += deg2rad(α)^2 / τ
    end
    return e
end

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

# A Gaussian envelope: σ from the bandwidth, or T/7.434 (truncated at ±3.717σ)
function gaussianpulse(flip::Real, duration::Real;
                       bw = nothing, hann::Bool = false, raster::Real = 25e-6)
    T = duration                    # the pulse's duration, T in the formulas
    σ² = bw === nothing ? (T / 7.434)^2 : 2 * log(2) / (π * bw)^2
    envelope(t) = exp(-(t - T / 2)^2 / (2σ²))
    return _stockpulse(envelope, flip, T, raster, hann, :gaussianpulse)
end

# A sinc envelope, tbw zero crossings over the pulse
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
# equal: `_checkpulse`, pulsedmt.jl): its mirror segments then share their exponential when it is
# played (`_playedpulse`, blochmcconnell.jl), half the work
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
using EQUIP: inversionefficiency, saturationefficiency   # public, not exported

p = composite7tpulse()                       # 5.5 ms, the paper's
inversionefficiency(p; B1 = 0.5)             # Sf = −0.999, where a 1-ms block gives 0.000
saturationefficiency(p, 10e-6; B1 = 0.5)     # Sm = 0.760 (the paper's T2m, 10 µs; Gaussian)

# SIR with Sm made from the pulse in every voxel, from the maps (T2m: the default is 15 µs)
m = QMTSIR(; SIR_4POINT..., pulse = composite7tpulse())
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

# Made by IrrationalConstants, as packages make such constants: its own type,
# `_GyromagneticRatio`, not Base's
IrrationalConstants.@irrational(γH, 267.5221874410521, 2 * big(π) * big"42.577478518",
                                _GyromagneticRatio)

"""
    γH

The proton's gyromagnetic ratio in rad/s per µT, to make an RF amplitude ω1 = γH·B1 from a B1
in µT: γ/2π = 42.577478518 MHz/T (CODATA 2018). A constant like π: it takes the precision of the
number it multiplies, so a Float32 fit stays in Float32.

```julia
EQUIP.saturationrate(EQUIP.γH * 6.0, EQUIP.superlorentzian, 12e-6, 2000.0)   # 6 µT at 2 kHz
```
"""
γH

"""
    saturationrate(ω1, lineshape, T2, Δ)

The saturation rate W = π·ω1²·g(Δ) (1/s) of a pool under RF of amplitude `ω1` (rad/s), from its
`lineshape` (`lorentzian`, `gaussian`, `superlorentzian`, ...) at its `T2` (s) and the offset `Δ`
(Hz) from its resonance (Henkelman et al., Magn Reson Med 1993). Zero without RF where the
lineshape is infinite (the super-Lorentzian on resonance), the one place 0·∞ would give NaN;
elsewhere the expression as it is, with its derivatives (crlb's Hessians take them). Every
pulsed-MT model's rates, and Yarnykh's MTR correction's.

```julia
EQUIP.saturationrate(EQUIP.γH * 6.0, EQUIP.superlorentzian, 12e-6, 2000.0)   # 6 µT at 2 kHz
```
"""
@inline saturationrate(ω1, lineshape, T2, Δ) = _saturationrate(ω1, lineshape(T2, Δ))

# The rate from the lineshape's value g, for a pulse whose amplitude changes and whose offset does
# not (QMTMAMT's segments: g once per image); zero without RF where g is infinite
@inline function _saturationrate(ω1, g)
    W = π * ω1^2 * g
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
using EQUIP: saturationefficiency   # public, not exported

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
using EQUIP: RFPulse, inversionefficiency   # public, not exported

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
# computed by quadrature (4a) and, for speed, read from a table made once from the quadrature
# (4b). A pulse that reaches the macromolecular pool near resonance, where G is infinite, saturates
# it at Graham's rate, the lineshape weighted by the pulse's power spectrum (4c).

# --- 4a. The super-Lorentzian's G(x) by quadrature -----------------------------------------------
const _MAGIC_U = 1 / sqrt(3)                                    # u₀ = cos θ at the magic angle
const _SL_Z, _SL_W = _gausslegendre01(128)                      # nodes and weights on [0, 1]

# G(x)·e^(x²/2) by quadrature: G scaled so that nothing underflows at large x (G is 1e-152 at
# x = 26). The integral is taken in four steps:
#
# 1. Split at the magic angle. Near u₀ = 1/√3, where s = 0, the integrand exp(−2x²/s²)/s has a
#    narrow peak (of width about x), so the integral is taken on each side of u₀: below, from
#    u = 0 to u₀, and above, from u₀ to u = 1.
# 2. Change the variable to w = ln d, with d = |u − u₀| the distance from the magic angle. Then
#    s = 3d·(2u₀ − d) below and s = 3d·(2u₀ + d) above, du = d·dw, and the integrand in w is
#    exp(−2x²/s²)·d/s, where d/s = 1/(3(2u₀ ∓ d)) is bounded: smooth in w.
# 3. Scale by e^(x²/2): exp(−2x²/s²)·e^(x²/2) = exp(−2x²·(1/s² − 1/4)), at most 1, as s ≤ 2.
# 4. Integrate in w by 128-point Gauss–Legendre, from where the integrand has fallen e^(−80) below
#    its largest value (closer to u₀ it adds nothing) out to u = 0 or u = 1.
#
# The limits are computed from x's plain value: for a dual x, the derivative is then the integral
# of the integrand's derivative (the limit's own term is e^(−80) smaller). At x = 0, +Inf: the
# integral diverges.
function _slGscaled(x)
    T = promote_type(typeof(x), Float64)        # with the Float64 nodes: Float32 to Float64; duals
    xplain = _plain(x)
    xplain == 0 && return T(Inf)

    total = zero(T)
    # step 1: below u₀ (side −1: d reaches u₀ at u = 0, where s = 1), then above (side +1: d reaches
    # 1 − u₀ at u = 1, where s = 2)
    for (side, dmax, smax) in ((-1, _MAGIC_U, 1.0), (1, 1 - _MAGIC_U, 2.0))
        # step 4's limits in w. The lower: scut, the s where exp(−2x²/s²) is e^(−80) below its
        # value at smax (2x²/s² − 2x²/smax² = 80), and dcut, the d where 3d·(2u₀ ± d) = scut,
        # d = (s/3)/(u₀ + √(u₀² ± s/3)): the quadratic's root, arranged so as not to subtract
        # nearly equal numbers. The upper: dmax.
        scut = 1 / sqrt(40 / xplain^2 + 1 / smax^2)
        dcut = (scut / 3) / (_MAGIC_U + sqrt(_MAGIC_U^2 + side * scut / 3))
        wlo = log(min(dcut, dmax))
        whi = log(dmax)
        wspan = whi - wlo

        # steps 2 to 4: Gauss–Legendre in w, the nodes on [0, 1] mapped to w = wlo + wspan·z
        weighted = zero(T)
        @inbounds for k in eachindex(_SL_Z)
            w = wlo + wspan * _SL_Z[k]
            d = exp(w)                                      # |u − u₀|
            s = 3d * (2 * _MAGIC_U + side * d)              # |3u² − 1|
            s_over_d = 3 * (2 * _MAGIC_U + side * d)        # s/d, at least 3u₀
            scaledgaussian = exp(-2 * x^2 * (1 / s^2 - 0.25))   # exp(−2x²/s²)·e^(x²/2)
            weighted += _SL_W[k] * scaledgaussian / s_over_d    # weight × integrand
        end
        total += wspan * weighted
    end
    return sqrt(2 / π) * total
end

# G itself, by quadrature (the table's fallback outside its range): the scaling undone
_slGexact(x) = _slGscaled(x) * exp(-x^2 / 2)

# --- 4b. G(x) from the table ---------------------------------------------------------------------
# The table holds ln(G·e^(x²/2)) against t = ln x, with its first two derivatives in t, read by
# quintic Hermite interpolation (src/numerics/tables.jl), which also gives G's first and second
# derivatives (a fit's in T2m and B0; crlb's second). In t the function is close to a straight
# line at both ends (it grows as ln(−t) at small x, where G ~ ln(1/x), and falls as −2t at large
# x, where G ~ e^(−x²/2)/x²), so one uniform spacing serves: 0.01, from t = −14 to 3.5 (1751
# points; x from 8e-7, 13 Hz at T2 = 10 µs, to 33, where G ≈ 1e-237: no saturation). G from the
# table is within 1e-12 of the quadrature, its first derivative 1e-10, its second 1e-8 (tested).

# one point of the table: ln(G·e^(x²/2)) at x = e^t and its first two derivatives in t, by dual
# numbers (nested for the second) through the quadrature
function _slnode(t)
    lnGscaled(t) = log(_slGscaled(exp(t)))
    slope(t) = ForwardDiff.derivative(lnGscaled, t)
    curvature = ForwardDiff.derivative(slope, t)
    return (lnGscaled(t), slope(t), curvature)
end

# the table, made when EQUIP is precompiled
const _SL_TABLE = _QuinticTable(_slnode, -14.0, 0.01, 1751)

# G from the table inside its range, by quadrature outside it (x < 8e-7, x ≥ 33, x = 0, NaN)
@inline function _slG(x)
    intable = _plain(x) > 0 && _intable(_SL_TABLE, log(_plain(x)))
    intable || return _slGexact(x)

    t = log(x)
    lnGscaled = _interp(_SL_TABLE, t)
    return exp(lnGscaled - x^2 / 2)                 # the scaling undone
end

# --- 4c. A pulse's power spectrum, and Graham's saturation rate from it --------------------------
# For a pulse that reaches the macromolecular pool near resonance, where the super-Lorentzian is
# infinite (an excitation, played by QMTMAMT), the saturation rate is Graham's spectral rate
# (Graham & Henkelman, J Magn Reson Imaging 1997;7:903): the lineshape weighted by the pulse's
# power spectrum, a constant rate over the pulse,
#
#   ⟨W⟩ = (π/T)·∫ S(f)·g(Δ + f) df,   S(f) = |Ω(f)|²,   Ω(f) = ∫ ω1(t)·e^(−2πift) dt
#
# (for a long block, its CW rate π·ω1²·g(Δ): by Parseval, ∫ S df = ∫ ω1² dt). In three steps:
# S on a grid, once for a pulse (`_PowerSpectrum`); the integral, with the lineshape's singularity
# subtracted (`_grahamrate`); and ⟨W⟩ tabulated in T2 and Δ, once for a model, and read at every
# signal (`_GrahamTable`).

# A pulse's power spectrum on a grid, and its segments, to compute S anywhere (at the singularity,
# `_grahamrate`). A struct, not vectors held by a model, whose vector fields are one value per
# image.
struct _PowerSpectrum
    f::Vector{Float64}      # the grid's frequencies (Hz)
    S::Vector{Float64}      # S = |Ω(f)|² there (rad²)
    h::Float64              # the grid's step (Hz)
    T::Float64              # the pulse's duration (s)
    ω1::Vector{Float64}     # its segments' amplitudes (rad/s), signed by their phase, 0 or 180°
    τ::Float64              # their duration (s)
end

# Step 1: the power spectrum of the pulse as played, each segment held for its duration τ.
# Segment k, of amplitude ω1ₖ and centred at tₖ = (k − ½)·τ, has the Fourier transform
# ω1ₖ·τ·sinc(fτ)·e^(−2πif·tₖ) (Julia's sinc(x) = sin(πx)/(πx)), so
#
#   Ω(f) = τ·sinc(fτ)·Σₖ ω1ₖ·e^(−2πif·tₖ),   S(f) = |Ω(f)|²
function _PowerSpectrum(p::RFPulse)
    # equal segments, phases 0 or 180° (`_checkpulse`, pulsedmt.jl): each ω1 real, signed by its
    # phase
    τ = p.duration[1]
    K = length(p.flip)
    T = K * τ
    ω1 = deg2rad.(p.flip) .* cosd.(p.phase) ./ τ

    # the grid: the midpoints of cells of width h, out to ±fmax, past where the macromolecular
    # pool's lineshape and the pulse's spectrum have both fallen away
    h = 1 / (16T)
    fmax = 100e3 + 16 / T
    f = collect(range(-fmax + h / 2, fmax - h / 2; step = h))

    # S at one frequency. The sum is, up to a phase that |·|² removes, a polynomial in
    # r = e^(−2πifτ), Σₖ ω1ₖ·r^(k−1), evaluated by Horner's rule from the last segment: one
    # complex exponential for each frequency, not one for each segment
    function powerspectrum(fi)
        r = cis(-2π * fi * τ)
        polynomial = complex(ω1[K])
        for k in K-1:-1:1
            polynomial = polynomial * r + ω1[k]
        end
        return abs2(τ * sinc(fi * τ)) * abs2(polynomial)
    end
    S = powerspectrum.(f)

    # kept: where the pulse has power, and every frequency within ±16/T, where `_grahamrate`
    # subtracts its correction whatever S is there
    haspower = S .> 1e-14 * maximum(S)
    nearcentre = abs.(f) .<= 16 / T
    keep = haspower .| nearcentre
    return _PowerSpectrum(f[keep], S[keep], h, T, ω1, τ)
end

# S and its slope dS/df at one frequency f (Hz), from the segments rather than the grid: needed
# at the singularity, f = −Δ, which moves with B0 (a dual number when B0 is fitted). With the
# sum's real and imaginary parts C and D, and A the segment's factor,
#
#   S = A·(C² + D²),             dS/df = A′·(C² + D²) + 2A·(C·C′ + D·D′)
#   C = Σₖ ω1ₖ·cos(2πf·tₖ),       C′ = −Σₖ ω1ₖ·2πtₖ·sin(2πf·tₖ)
#   D = Σₖ ω1ₖ·sin(2πf·tₖ),       D′ = Σₖ ω1ₖ·2πtₖ·cos(2πf·tₖ)
#   A = (τ·sinc(fτ))²,           A′ = 2τ²·sinc(fτ)·cosc(fτ)·τ   (Julia's cosc: sinc's derivative)
function _spectrumandslope(sp::_PowerSpectrum, f)
    τ = sp.τ
    C = D = dC = dD = zero(f * sp.ω1[1])        # f's type times ω1's: a dual f passes
    for k in eachindex(sp.ω1)
        tk = (k - 0.5) * τ
        sn, cs = sincos(2π * f * tk)
        C += sp.ω1[k] * cs
        D += sp.ω1[k] * sn
        dC -= sp.ω1[k] * 2π * tk * sn
        dD += sp.ω1[k] * 2π * tk * cs
    end

    A = (τ * sinc(f * τ))^2
    dA = 2τ^2 * sinc(f * τ) * cosc(f * τ) * τ
    S = A * (C^2 + D^2)
    dS = dA * (C^2 + D^2) + 2A * (C * dC + D * dD)
    return S, dS
end

const _GL64_Z, _GL64_W = _gausslegendre01(64)               # nodes and weights on [0, 1]

# Step 2: Graham's rate ⟨W⟩ of the pulse as given (scaled by s, it saturates at s²·⟨W⟩), for a
# pool of lineshape g and T2, at the offset Δ (Hz). In x = Δ + f, the lineshape's offset, the
# super-Lorentzian is singular at x = 0 (as ln|x|), so the grid's plain sum would converge only as
# h. Instead S's value and slope there, times a bump φ, are subtracted from S, and the bump's
# integral is added back:
#
#   ∫ S(f)·g(x) df = ∫ [S(f) − (S₀ + S₁·x)·φ(x)]·g(x) df + S₀·∫ φ(x)·g(x) dx,
#   S₀ = S(−Δ),   S₁ = S′(−Δ),   φ(x) = exp(−x²/(2w²)),   w = 1/T
#
# The slope's term integrates to zero (x·φ·g is odd, for a symmetric lineshape); subtracting it as
# well makes the first integrand vanish at x = 0 as x²·ln|x|, not x·ln|x|, and the grid's sum then
# converges fast. The second integral holds the lineshape alone: by Gauss–Legendre, after a change
# of variable that removes its singularity.
function _grahamrate(sp::_PowerSpectrum, lineshape, T2, Δ)
    w = 1 / sp.T
    bump(x) = exp(-x^2 / (2 * w^2))                         # φ
    S0, S1 = _spectrumandslope(sp, -Δ)                      # S₀ and S₁, at the singularity

    # the first integral: the grid's midpoint sum. At the singularity itself, x = 0 (an offset Δ
    # on the grid, ±(k + ½)·h: a B0 of 531.25 Hz with a 1-ms pulse), the integrand's limit is 0,
    # as x²·ln|x|, but the expression is (S's rounding)·∞: so 0 there, its derivatives too
    function subtractedintegrand(i)
        x = Δ + sp.f[i]
        difference = sp.S[i] - (S0 + S1 * x) * bump(x)
        integrand = difference * lineshape(T2, x)
        atsingularity = _plain(x) == 0
        return atsingularity ? zero(integrand) : integrand
    end
    gridintegral = sp.h * sum(subtractedintegrand, eachindex(sp.f))

    # the second, ∫ φ·g dx: twice the integral from 0 to xmax = 8w (where φ is e^(−32)), in
    # u ∈ [0, 1] with x = xmax·u³, dx = 3·xmax·u² du: g's singularity, ln x, becomes u²·ln u
    xmax = 8w
    function bumpintegrand(i)
        u = _GL64_Z[i]
        x = xmax * u^3
        dxdu = 3xmax * u^2
        return _GL64_W[i] * bump(x) * lineshape(T2, x) * dxdu
    end
    bumpintegral = 2 * sum(bumpintegrand, eachindex(_GL64_Z))

    return π / sp.T * (gridintegral + S0 * bumpintegral)
end

# Step 3: Graham's rate as a table, for one pulse and lineshape (a model's excitation), since the
# sum above is too slow for every signal: a Chebyshev series (src/numerics/tables.jl) in ln T2
# over 1–50 µs (T2m's bounds) and in Δ over ±500 Hz (a B0 map's usual range), of degrees 16 and 8,
# from the rate at the series' 17 × 9 nodes, computed when the model is made; within the sum's
# own accuracy, about 1e-6. Outside its range, the sum. Called as `g(T2, Δ)`; dual numbers pass
# through the polynomial.
struct _GrahamTable{L}
    sp::_PowerSpectrum      # the pulse's spectrum (for the sum, outside the range)
    lineshape::L
    c::Matrix{Float64}      # the series' coefficients, 17 × 9: ln T2 by row, Δ by column
end

const _GT_LOGT2 = (log(1e-6), log(50e-6))      # its range in ln T2: 1–50 µs
const _GT_DELTA = (-500.0, 500.0)              # in Δ (Hz)
const _GT_DEG = (16, 8)                        # its degrees in each

# Made from the pulse's spectrum: the rate at the nodes, then the series' coefficients
function _GrahamTable(sp::_PowerSpectrum, lineshape)
    lnT2lo, lnT2hi = _GT_LOGT2
    Δlo, Δhi = _GT_DELTA
    nodesT2 = _chebnodes(_GT_DEG[1])            # the nodes, on [−1, 1]
    nodesΔ = _chebnodes(_GT_DEG[2])

    rates = zeros(length(nodesT2), length(nodesΔ))
    for i in eachindex(nodesT2), j in eachindex(nodesΔ)
        T2 = exp(_fromunit(nodesT2[i], lnT2lo, lnT2hi))
        Δ = _fromunit(nodesΔ[j], Δlo, Δhi)
        rates[i, j] = _grahamrate(sp, lineshape, T2, Δ)
    end
    return _GrahamTable(sp, lineshape, _chebcoefficients(rates))
end

# Graham's rate at (T2, Δ): the series inside its range, the sum outside it
function (g::_GrahamTable)(T2, Δ)
    lnT2lo, lnT2hi = _GT_LOGT2
    Δlo, Δhi = _GT_DELTA
    uT2 = _tounit(log(T2), lnT2lo, lnT2hi)      # ln T2 and Δ mapped to [−1, 1]
    uΔ = _tounit(Δ, Δlo, Δhi)
    intable = abs(_plain(uT2)) <= 1 && abs(_plain(uΔ)) <= 1
    intable || return _grahamrate(g.sp, g.lineshape, T2, Δ)

    # T2 first, the outer sum: Δ is B0's, a map in a fit (a plain number), so only the outer sum,
    # 17 terms, runs in dual numbers (T2m fitted)
    return _chebeval(g.c, (uT2, uΔ))
end
