# =================================================================================================
# Pulsed MT with a spoiled gradient echo (SPGR): two-pool qMT from off-resonance MT pulses, by
# approximations of the two-pool Bloch–McConnell equations
#
#   QMTYarnykh     Yarnykh's model: the MT pulse as a rectangular pulse of the same energy over
#                  its duration (its power-equivalent amplitude B1e), each pool saturated at a
#                  constant rate during it; the sequence's steady state in closed form
#   QMTRamani      Ramani's: the MT pulse replaced by continuous-wave saturation of the same
#                  power averaged over TR (its continuous-wave power equivalent, CWPE), the
#                  excitations neglected (Ramani et al., Magn Reson Imaging 2002;20:721-731):
#                  Henkelman's CW steady state (cw.jl) at that amplitude
#   QMTSledPike    Sled & Pike's: the longitudinal magnetizations alone, the MT pulse's effect on
#                  the free pool an instantaneous saturation Sf (from the pulse's samples), on the
#                  macromolecular pool a rectangular pulse of the same energy over its FWHM
#
# The same sequence without these approximations, the reference for all three: QMTMAMT
# (mamt.jl). Each model's TR is written with blochmcconnell.jl's operators. All four take one
# acquisition (a shared constructor, `_pulsedspgr`), so they compare on one protocol, and the
# parameters of the two-pool model under saturation, QMTCW's (cw.jl).
# =================================================================================================

# --- Yarnykh's model ---------------------------------------------------------------------------
# References:
#   Yarnykh, Magn Reson Med 2002;47:929-939             the model (pulsed Z-spectroscopy)
#   Yarnykh & Yuan, NeuroImage 2004;23:409-424          cross-relaxation imaging with it
#   Henkelman et al., Magn Reson Med 1993;29:759-766    the two pools, saturation rates W = π·ω1²·g
#   Morrison & Henkelman, Magn Reson Med 1995;33:475-482  the super-Lorentzian lineshape
# Written from the lab's MATLAB, yarnykh_pulseMT.m (A. Smith, 2013), and checked against it
# (test/unit/models.jl). Differences from it: the exponentials in closed form (blochmcconnell.jl),
# not by `eig`; the MT-off image fitted as one more observation, with M0f, not divided into the
# others (its noise would be in every point); B1 and B0 as parameters (maps); R1f from an observed
# R1 as a tie; the excitation's flip angle in degrees (the MATLAB's comment says degrees, its code
# takes radians).
#
# One TR, in the order the sequence plays it, from just before the excitation:
#
#   1. excitation, α = B1·FA: the free pool's Mz → cos α·Mz; the macromolecular pool untouched
#      (its saturation by the short excitation neglected): C = diag(cos α, 1)
#   2. free recovery for tr = TR − tm − ts:                  Er = exp(A·tr)
#   3. the MT pulse, tm long, both pools saturated:           Em = exp((A − W)·tm), toward Mss
#   4. free recovery for ts, until the next excitation:       Es = exp(A·ts)
#
# with A, W and Mss as in blochmcconnell.jl, W = π·(γ·B1·B1e)²·diag(gf, gm), gf the free pool's
# Lorentzian (T2f) and gm the macromolecular pool's lineshape (T2m; the super-Lorentzian by
# default), at the MT pulse's offset from the local water resonance, offset − B0. The steady
# state just before the excitation, M = Es·[Em·(Er·C·M + (I − Er)·M0) + (I − Em)·Mss] + (I − Es)·M0
# solved for M (the MATLAB's form, and Yarnykh 2002's):
#
#   M = (I − Es·Em·Er·C)⁻¹·{[Es·Em·(I − Er) + I − Es]·M0 + Es·(I − Em)·Mss}
#
# computed as the fixed point of the four steps' 3×3 operators' product (blochmcconnell.jl), the
# same equation; and the signal is the free pool's Mz excited: S = M0f·sin α·Mzf (M in units of
# M0f).

"""
    QMTYarnykh(; offset, B1e, tm, ts, TR, FA, lineshape = superlorentzian)
    QMTYarnykh(; offset, mtpulse, mtflip, ts, TR, FA, lineshape = superlorentzian)

Pulsed magnetization transfer with a spoiled gradient echo (SPGR), Yarnykh's two-pool model
(Yarnykh, Magn Reson Med 2002; Yarnykh & Yuan, NeuroImage 2004): free water (f) and
macromolecules (m) exchanging magnetization; each TR an excitation, then an off-resonance MT
pulse that saturates both pools (the macromolecular one far more), its energy spread evenly over
its duration `tm`. The steady state in closed form, per image:

    M = (I − Es·Em·Er·C)⁻¹·{[Es·Em·(I − Er) + I − Es]·M0 + Es·(I − Em)·Mss}
    S = M0f·sin(B1·FA)·Mzf

with Er, Em, Es the pools' relaxation and exchange over the TR's three parts (Em with the MT
pulse's saturation, π·ω1²·g per pool), C the excitation (the free pool only) and Mss the steady
state under saturation (Henkelman et al., MRM 1993).

- acquisition, one number for all images or one per image:
  - `offset` (Hz): the MT pulse's frequency offset from water, per image
  - the MT pulse, in either form:
    - `B1e` (µT), its power-equivalent amplitude √(∫B1²dt/tm), and `tm` (s), its duration;
    - or `mtpulse`, its shape as an [`RFPulse`](@ref) (its duration is tm), and `mtflip`
      (degrees), its nominal flip angle per image (the scanner's), which scales the shape
  - `ts` (s): from the MT pulse's end to the excitation; `TR` (s), at least tm + ts
  - `FA` (degrees): the excitation's flip angle
- an image without the MT pulse: `B1e = 0` (or `mtflip = 0`), its offset anything. Include
  one: it fixes M0f, and is fitted as any other image (not divided into the others)
- option: `lineshape`, the macromolecular pool's, as [`QMTCW`](@ref)'s
  (`superlorentzian` by default)
- the parameters: `QMTCW`'s, the two-pool model under saturation. Free by default:
  `PSR` (pool size ratio M0m/M0f), `kmf` (1/s, exchange m→f; kfm = kmf·PSR), `T2f` (s), `T2m`
  (s), `M0f`. Fixed by default: `R1m = 1` 1/s; `R1f` tied to `R1obs`, the R1 a separate
  (single-pool) R1 map measures (`fit(m, data; R1obs = r1map)`), or fitted,
  `R1f = Free(start = 1.0)` (images at several flip angles or TRs determine it); `B1 = 1`
  (relative: scales the excitation and the MT pulse), `B0 = 0` (Hz: the local water
  resonance's shift, which moves every offset)

```julia
offsets = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3]
m = QMTYarnykh(offset = [offsets; offsets; 0], B1e = [fill(4.0, 6); fill(8.0, 6); 0],
               tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
p = RFPulse(fill(1.0, 64), fill(0.0, 64), 0.012)                       # a 12-ms MT pulse's shape
m = QMTYarnykh(offset = [offsets; 0], mtpulse = p, mtflip = [fill(600, 6); 0],
               ts = 0.002, TR = 0.030, FA = 10)
```
"""
struct QMTYarnykh{O<:AbstractVector,B<:AbstractVector,M<:AbstractVector,S<:AbstractVector,
                  R<:AbstractVector,F<:AbstractVector,L} <: MRIModel
    offset::O           # the MT pulse's offset from water (Hz)
    B1e::B              # its power-equivalent amplitude (µT): √(∫B1²dt/tm); 0, no MT pulse
    tm::M               # its duration (s)
    ts::S               # from its end to the excitation (s)
    TR::R               # repetition time (s)
    FA::F               # the excitation's flip angle (degrees)
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
end

QMTYarnykh(; kw...) = QMTYarnykh(_pulsedspgr(QMTYarnykh; kw...)...)

# A pulsed-MT SPGR acquisition from its keywords, checked, as the fields in order (offset, B1e,
# tm, ts, TR, FA, lineshape): the MT pulse as B1e and tm, or as its shape and flip angle; each
# field one number for every image or one per image. Shared by QMTYarnykh and QMTRamani
# (below), `M` naming the model in the messages.
function _pulsedspgr(M; offset, ts, TR, FA, B1e = nothing, tm = nothing, mtpulse = nothing,
                     mtflip = nothing, lineshape = superlorentzian)
    name = nameof(M)
    n = length(offset)

    # one number for every image, or one per image, kept as given (a fit converts the model to
    # its precision)
    function per(x, k)
        v = x isa Real ? fill(x, n) : x
        length(v) == n || throw(DimensionMismatch("$name: $k has $(length(v)) values for $n " *
                                                  "offsets (one number, or one per image)"))
        return v
    end

    # the checks: the MT pulse in one of its two forms, complete, and not in both
    asamplitude = mtpulse === nothing                       # as B1e and tm
    if asamplitude && (B1e === nothing || tm === nothing)
        throw(ArgumentError("$name: give the MT pulse as `B1e` and `tm`, or as `mtpulse` " *
                            "and `mtflip`"))
    end
    if asamplitude && mtflip !== nothing
        throw(ArgumentError("$name: `mtflip` goes with `mtpulse`; with `B1e` and `tm`, " *
                            "leave it out"))
    end
    if !asamplitude && (B1e !== nothing || tm !== nothing)
        throw(ArgumentError("$name: the MT pulse as `mtpulse` and `mtflip`, or as `B1e` " *
                            "and `tm`, not both"))
    end
    if !asamplitude && mtflip === nothing
        throw(ArgumentError("$name: `mtpulse` needs `mtflip`, its flip angle per image " *
                            "(degrees)"))
    end

    # the MT pulse's amplitude and duration per image: as given, or from its shape
    if asamplitude
        B1ev, tmv = per(B1e, :B1e), per(tm, :tm)
    else
        tmv = fill(sum(mtpulse.duration), n)
        B1ev = per(mtflip, :mtflip) .* _b1eperdegree(mtpulse, name)
    end
    tsv, TRv = per(ts, :ts), per(TR, :TR)

    # the checks per image: TR holds the MT pulse and ts; each value in its range
    for j in 1:n
        TRv[j] >= tmv[j] + tsv[j] ||
            throw(ArgumentError("$name: TR must hold the MT pulse and ts, TR ≥ tm + ts; " *
                                "image $j: TR = $(TRv[j]), tm + ts = $(tmv[j] + tsv[j])"))
        inrange = tmv[j] > 0 && tsv[j] >= 0 && B1ev[j] >= 0
        inrange || throw(ArgumentError("$name: image $j needs tm > 0, ts ≥ 0 and B1e ≥ 0"))
    end

    return (offset, B1ev, tmv, tsv, TRv, per(FA, :FA), lineshape)
end

# A pulse played as its samples (QMTMAMT's pulses, QMTSledPike's MT pulse and excitation): an
# RFPulse of equal segments with real amplitudes (phases 0 or 180°), as `_playedpulse`
# (blochmcconnell.jl) and `_PowerSpectrum` (rf.jl) assume
function _checkpulse(p, what, name)
    p isa RFPulse || throw(ArgumentError("$name: the $what is an RFPulse, got $(typeof(p))"))
    all(≈(p.duration[1]), p.duration) ||
        throw(ArgumentError("$name: the $what's segments must be of equal duration"))
    all(φ -> isapprox(mod(φ, 180), 0; atol = 1e-9), p.phase) ||
        throw(ArgumentError("$name: the $what's phases must be 0 or 180° (a real amplitude)"))
    return nothing
end

# The acquisition of a model that plays its pulses (QMTMAMT, QMTSledPike): `_pulsedspgr`'s fields;
# the MT pulse's shape (the pulse given, or for B1e and tm a block: one segment, scaled to B1e, its
# flip angle here only setting the shape; held as an RFPulse, one for every image, as QMTSIR holds
# its inversion pulse); both pulses checked; and Graham's rate for the excitation's saturation of
# the macromolecular pool, or nothing without an excitation shape
function _playedpulses(M; mtpulse, excitation, kw...)
    f = _pulsedspgr(M; mtpulse, kw...)
    shape = mtpulse === nothing ? blockpulse(90, 1e-3) : mtpulse
    _checkpulse(shape, "MT pulse", nameof(M))
    excitation === nothing || _checkpulse(excitation, "excitation", nameof(M))
    graham = excitation === nothing ? nothing : _GrahamTable(_PowerSpectrum(excitation), f[7])
    return f, shape, graham
end

# An MT pulse's power-equivalent amplitude per degree of its nominal flip angle (µT/degree): its
# shape, as given, has ∫ω1²dt = Σ αₖ²/τₖ over its duration tm (rf.jl) and the net flip angle
# |Σ αₖ·e^(iφₖ)| (its rotation on resonance); scaled to flip angle θ, ω1e = (θ/net)·√(∫ω1²dt/tm),
# and B1e = ω1e/γ (`name`, the model's, for the message). A shape whose segments cancel (a 1-1̄
# binomial, 90° at 0° then 90° at 180°) has no net flip angle; in floating point its sum is not
# exactly 0 (cis(π) = −1 + 1.2e-16i), so the test is relative to the flip angles' total
function _b1eperdegree(p::RFPulse, name)
    # the net flip angle, |Σ αₖ·e^(iφₖ)|
    rotation = zero(ComplexF64)
    for k in eachindex(p.flip)
        rotation += p.flip[k] * cis(deg2rad(p.phase[k]))
    end
    net = abs(rotation)

    net > sqrt(eps()) * sum(abs, p.flip) ||
        throw(ArgumentError("$name: the MT pulse's shape has no net flip angle, so `mtflip` " *
                            "cannot scale it; give B1e and tm"))

    return sqrt(_rfenergy(p) / sum(p.duration)) / γH / net
end

# The parameters, their roles and the R1f tie: QMTCW's (cw.jl), the two-pool model under
# saturation that the pulsed models approximate (the method delegates: Julia's way to share a
# definition between concrete types)
parameters(::Type{<:QMTYarnykh}) = parameters(QMTCW)

function signal!(out, m::QMTYarnykh, p)
    (; offset, B1e, tm, ts, TR, FA, lineshape) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    kfm = kmf * PSR                                         # exchange f→m (mass balance)
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))  # relaxation and exchange, by column
    M0 = SVector(one(PSR), PSR)                             # equilibrium, in units of M0f
    r = SVector(R1f, R1m * PSR)                             # R1·M0
    isempty(out) && return out

    # The free recoveries, Er (tr) and Es (ts), depend on the parameters and the timings alone,
    # not on the MT pulse's offset or power: made for the first image, and again only where an
    # image's tr or ts differs from the one before (once per signal for a protocol with one TR,
    # tm and ts, as usual). Each image then makes only its MT pulse's operator, Em.
    j1 = firstindex(out)
    trp, tsp = TR[j1] - tm[j1] - ts[j1], ts[j1]
    Er, Es = _recovery(A, M0, trp), _recovery(A, M0, tsp)

    @inbounds for j in eachindex(out, offset, B1e, tm, ts, TR, FA)
        trj = TR[j] - tm[j] - ts[j]
        if trj != trp
            Er, trp = _recovery(A, M0, trj), trj
        end
        if ts[j] != tsp
            Es, tsp = _recovery(A, M0, ts[j]), ts[j]
        end

        α = B1 * deg2rad(FA[j])
        ω1 = γH * B1 * B1e[j]                               # the MT pulse's amplitude (rad/s)
        Δ = offset[j] - B0

        # Yarnykh's approximation: each pool saturated at a constant rate over the pulse, the free
        # pool's direct saturation as a Lorentzian rate (none without the MT pulse)
        Wf = saturationrate(ω1, lorentzian, T2f, Δ)
        Wm = saturationrate(ω1, lineshape, T2m, Δ)
        Em = _saturation(A, SMatrix{2,2}(Wf, 0, 0, Wm), r, tm[j])   # the MT pulse

        C = _instantpulse(cos(α), one(α))                   # the excitation: the free pool only

        # one TR, played right to left; z just before the excitation
        z = _steadystate(Es * Em * Er * C)
        out[j] = M0f * sin(α) * z[1]
    end
    return out
end

# --- Ramani's approximation ---------------------------------------------------------------------
# The CWPE amplitude: ω1,CWPE² = (1/TR)·∫ω1²dt over the MT pulse = (tm/TR)·ω1e², with ω1e the
# pulse's power-equivalent amplitude over its own duration (Yarnykh's B1e). Its approximations
# against Yarnykh's model (the same acquisition): the saturation spread over the whole TR (exact
# only for TR short against the exchange and relaxation), and the excitations' effect on the free
# pool left out (small for small flip angles; the MT-off image then gives M0f). So its images are
# all at one flip angle and TR: VFA images in the same fit (as QMTYarnykh takes) are not for it.

"""
    QMTRamani(; offset, B1e, tm, ts, TR, FA, lineshape = superlorentzian)
    QMTRamani(; offset, mtpulse, mtflip, ts, TR, FA, lineshape = superlorentzian)

Pulsed MT with a spoiled gradient echo, Ramani et al.'s approximation (Magn Reson Imaging 2002):
the MT pulse replaced by continuous-wave saturation of the same power averaged over TR, its
continuous-wave power equivalent ω1,CWPE² = (tm/TR)·(γ·B1·B1e)², and the excitations neglected,
so the signal is [`QMTCW`](@ref)'s steady state at that amplitude: S = M0f·Mzf. The
acquisition as [`QMTYarnykh`](@ref)'s (the same keywords; `ts` and `FA` taken and unused:
the approximation leaves them out), so the two compare on one protocol. Its images are at one
flip angle and TR, with an image without the MT pulse (`B1e = 0`) for M0f; VFA images in the
same fit, as `QMTYarnykh` takes them, are not for it. The parameters: `QMTCW`'s.
No exponentials: a 2×2 solve an image.
"""
struct QMTRamani{O<:AbstractVector,B<:AbstractVector,M<:AbstractVector,S<:AbstractVector,
                 R<:AbstractVector,F<:AbstractVector,L} <: MRIModel
    offset::O           # the MT pulse's offset from water (Hz)
    B1e::B              # its power-equivalent amplitude over its duration (µT); 0, no MT pulse
    tm::M               # its duration (s)
    ts::S               # from its end to the excitation (s): not used (Ramani's approximation)
    TR::R               # repetition time (s)
    FA::F               # the excitation's flip angle (degrees): not used
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
end

QMTRamani(; kw...) = QMTRamani(_pulsedspgr(QMTRamani; kw...)...)

# The parameters: QMTCW's, as QMTYarnykh's
parameters(::Type{<:QMTRamani}) = parameters(QMTCW)

# Henkelman's steady state (QMTCW's, cw.jl) at the continuous-wave power equivalent,
# ω1² = (tm/TR)·ω1e²: the MT pulse's power spread over TR
function signal!(out, m::QMTRamani, p)
    (; offset, B1e, tm, TR, lineshape) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    kfm = kmf * PSR                                         # exchange f→m

    @inbounds for j in eachindex(out, offset, B1e, tm, TR)
        # the CWPE amplitude: the MT pulse's power spread over TR
        ω1 = sqrt(tm[j] / TR[j]) * γH * B1 * B1e[j]
        Δ = offset[j] - B0
        Wf = saturationrate(ω1, lorentzian, T2f, Δ)         # each pool's saturation rate
        Wm = saturationrate(ω1, lineshape, T2m, Δ)

        # the steady state (cw.jl), in units of M0f:
        #   Mzf = [kfm·R1m + R1f·(R1m + kmf + Wm)] / [kfm·(R1m + Wm) + (R1f + Wf)·(R1m + kmf + Wm)]
        numerator = kfm * R1m + R1f * (R1m + kmf + Wm)
        denominator = kfm * (R1m + Wm) + (R1f + Wf) * (R1m + kmf + Wm)
        Mzf = numerator / denominator
        out[j] = M0f * Mzf
    end
    return out
end

# --- Sled & Pike's approximation -----------------------------------------------------------------
# Sled & Pike (J Magn Reson 2000;145:24; Magn Reson Med 2001;46:923), as Portnoy & Stanisz describe
# it (Magn Reson Med 2007;58:144, Theory, "Sled and Pike's Approximation"): the longitudinal
# magnetizations alone, (Mzf, Mzm), the TR cut into periods with constant coefficients, each solved
# in closed form (the 2×2 exponential, blochmcconnell.jl); "transverse components are assumed to
# disappear through relaxation and spoiling":
#   - the MT pulse on the free pool: "an instantaneous fractional saturation of longitudinal
#     magnetization", Mzf → Sf·Mzf, Sf "obtained by solving Eqs. [1a]-[1c] numerically, taking into
#     account the time-varying pulse amplitude but neglecting T1 recovery and magnetization
#     exchange": the pulse's samples with R1f, kfm and kmf zero, its rotation and T2f alone (the
#     shared pulse map, `_playedpulse`); applied at the pulse's centre (a choice: the paper does not
#     say where), recovery and exchange acting in the periods around it
#   - the MT pulse on the macromolecular pool: "a rectangular pulse with equivalent average power",
#     lasting "the full width at half maximum (FWHM) of the square of the original, shaped pulse",
#     the same ∫ω1²dt: W = π·ω1r²·g(Δ) over τr = FWHM, ω1r² = ω1e²·tm/τr; centred in tm
#   - the excitation instantaneous: the free pool rotated by α and the macromolecular pool
#     saturated by its integrated rate, Sm = exp(−s²·W̄·Te) (as QMTMAMT's `instant = true`), or
#     the free pool alone (`excitation = nothing`)
# One TR from just before the excitation, each step a 3×3 operator on (Mzf, Mzm, 1)
# (blochmcconnell.jl): the excitation, free recovery tr = TR − tm − ts, the MT pulse [free
# (tm − τr)/2, saturation τr/2, Sf, saturation τr/2, free (tm − τr)/2], free recovery ts; the
# steady state the fixed point of their product, one 2×2 solve; S = M0f·sin α·Mzf. Portnoy &
# Stanisz: the closest of the three approximations to MAMT.
#
# Sf depends on the fitted parameters through T2f alone (B1 and B0 are maps), so it is tabulated
# for a shaped MT pulse, and the pulse's samples are not played in a fit: per image a Chebyshev
# series in (log T2f, B1, B0) over 1 ms-0.5 s, 0.5-1.5, ±500 Hz (what a fit's T2f, B1 and B0 maps
# span), degrees 10 each, built when the model is made and checked then against Sf computed
# directly (within 1e-4, else that image's Sf is computed directly; a smooth shape's tables pass,
# as measured in test/unit/models.jl, while a block's Sf oscillates with B0 and B1 past any degree,
# but a block is one exponential: no table under 16 samples). A table holds the image's offset,
# B1e and tm it was built for: an image that differs (a protocol search rebuilds models without
# the keyword constructor), or values outside its ranges, take Sf computed directly.

# Sf's table for one image (above): built for its offset, B1e and tm; `ok` when built and checked
struct _SfTable
    offset::Float64
    B1e::Float64
    tm::Float64
    ok::Bool
    c::Array{Float64,3}     # Chebyshev coefficients in (log T2f, B1, B0)
end
const _SF_LO = (log(1e-3), 0.5, -500.0)
const _SF_HI = (log(0.5), 1.5, 500.0)
const _SF_DEG = 10
# the tables of a model's images, held in a struct, not as a vector field of the model (whose vector
# fields are one number per image: the protocol search and the length checks read them)
struct _SfTables
    t::Vector{_SfTable}
end
Base.getindex(s::_SfTables, j) = s.t[j]

"""
    QMTSledPike(; offset, B1e, tm, ts, TR, FA, excitation, lineshape = superlorentzian)
    QMTSledPike(; offset, mtpulse, mtflip, ts, TR, FA, excitation, lineshape = superlorentzian)

Pulsed MT with a spoiled gradient echo, Sled & Pike's approximation (J Magn Reson 2000; Magn
Reson Med 2001): the longitudinal magnetizations alone; the MT pulse saturates the free pool
instantaneously at its centre, by Sf, the fraction of its Mz left by the pulse's rotation and T2f
(from the pulse's samples, R1 and exchange neglected), and the macromolecular pool as a rectangular
pulse of the same energy lasting the FWHM of ω1(t)². The excitation instantaneous, saturating the
macromolecular pool by its integrated rate (`excitation`, its shape, by default a 1-ms Hann sinc),
or the free pool alone (`excitation = nothing`). The acquisition as [`QMTMAMT`](@ref)'s (the MT
pulse as `B1e` and `tm`, or `mtpulse` and `mtflip`), TR ≥ tm + ts; the parameters, `QMTCW`'s.

For a shaped MT pulse, Sf is tabulated per image when the model is made (seconds; on Julia's
threads), so a fit never plays the pulse; `tables = false` builds none (made at once, every signal
computing Sf from the pulse's samples: for a script that makes many models, or a protocol search,
whose candidates differ from the tables' images anyway).
"""
struct QMTSledPike{O<:AbstractVector,B<:AbstractVector,M<:AbstractVector,S<:AbstractVector,
                   R<:AbstractVector,F<:AbstractVector,L,E,G} <: MRIModel
    offset::O           # the MT pulse's offset from water (Hz)
    B1e::B              # its power-equivalent amplitude (µT); 0, no MT pulse
    tm::M               # its duration (s)
    ts::S               # from its end to the excitation (s)
    TR::R               # repetition time (s)
    FA::F               # the excitation's flip angle (degrees)
    mtpulse::RFPulse    # its shape: equal segments, real amplitudes (one segment for a block)
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
    excitation::E       # its shape, saturating the macromolecular pool; or nothing
    graham::G           # Graham's rate for the excitation (a table, rf.jl), or nothing
    τfrac::Float64      # the rectangular pulse's duration over tm: the FWHM of ω1(t)², over tm
    sf::_SfTables       # per image, Sf's table, for the image it was built for (none: `ok` false)
end

function QMTSledPike(; mtpulse = nothing, excitation = sincpulse(1, 1e-3; tbw = 4, hann = true),
                     tables::Bool = true, kw...)
    # the acquisition, checked, the MT pulse's shape and the excitation's Graham rate
    (offset, B1e, tm, ts, TR, FA, lineshape), shape, graham =
        _playedpulses(QMTSledPike; mtpulse, excitation, kw...)
    J = eachindex(offset)

    # the images' tables built on every thread (independent; seconds for a shaped pulse), or none
    sf = tables ?
        _SfTables(fetch.([Threads.@spawn _SfTable(shape, offset[j], B1e[j], tm[j]) for j in J])) :
        _SfTables([_SfTable(offset[j], B1e[j], tm[j], false, zeros(0, 0, 0)) for j in J])

    # a table that failed its check leaves its image's Sf to the pulse's samples in every signal:
    # said once, here, not found later as a slow fit. A table is tried where tables are asked
    # for, the image has an MT pulse and its shape has 16 samples or more (`_SfTable`)
    tried(j) = tables && !iszero(B1e[j]) && length(shape.flip) >= 16
    failed = [j for j in J if tried(j) && !sf[j].ok]
    isempty(failed) || @warn "QMTSledPike: Sf's table for image(s) $(join(failed, ", ")) did " *
        "not pass its check (within 1e-4 of Sf from the pulse's samples); their Sf is computed " *
        "from the samples in every signal, slower"

    return QMTSledPike(offset, B1e, tm, ts, TR, FA, shape, lineshape, excitation, graham,
                       _fwhmfraction(shape), sf)
end

# Sf, the free pool's Mz left by the MT pulse from Mz = 1 (its rotation and T2f alone): the pulse's
# samples, amplitudes ω1e·aₖ/rms (ω1e = γ·B1·B1e), at Δ from the free pool (which resonates −Δ above
# it: blochmcconnell.jl), through the shared pulse map with R1f and exchange zero; its samples as
# the segments (the raster the pulse was made on)
function _sledpikesf(p::RFPulse, ω1e, tm, Δ, T2f)
    K = length(p.flip)

    # the samples' amplitudes relative to their rms (signed: phase 0 or 180°), and segment k's
    # amplitude in rad/s, in the number type of ω1e
    rms = sqrt(sum(abs2, p.flip) / K)
    amplitude(k) = p.flip[k] * cosd(p.phase[k]) / rms
    ω1(k) = ω1e * oftype(ω1e, amplitude(k))

    # the free pool alone: its T2, no recovery, no exchange, no macromolecular saturation
    rates = (R2f = 1 / T2f, R1f = zero(T2f), kfm = zero(T2f), kmf = zero(T2f), R1m = zero(T2f),
             PSR = zero(T2f))
    nosaturation(_) = zero(T2f)
    Δω = -2 * oftype(Δ, π) * Δ                              # the free pool's offset (rad/s)

    # the pulse map (piecewise: `tol` unused) and Sf, its Mzf from Mzf = 1: row 3 of column 1
    G = _playedpulse(Val(:piecewise), 0.0, ω1, nosaturation, K, tm / K, Δω, rates,
                     _symmetricpulse(p))
    return G[3, 1]
end

# Sf's table for one image: none without a pulse or for one of fewer than 16 samples (computed
# directly: cheap); else the Chebyshev coefficients from Sf at the nodes (from the pulse's samples,
# as a signal computes it without a table), checked at points between the nodes
function _SfTable(p::RFPulse, offset, B1e, tm)
    K = length(p.flip)
    none = _SfTable(offset, B1e, tm, false, zeros(0, 0, 0))
    (iszero(B1e) || K < 16) && return none

    γB1e = γH * B1e
    # a place u on [−1, 1] as a value in the range of variable i (1: log T2f, 2: B1, 3: B0)
    onrange(i, u) = _fromunit(u, _SF_LO[i], _SF_HI[i])

    # 1. Sf at the nodes, from the pulse's samples
    nodes = _chebnodes(_SF_DEG)
    F = [_sledpikesf(p, γB1e * onrange(2, u2), tm, offset - onrange(3, u3), exp(onrange(1, u1)))
         for u1 in nodes, u2 in nodes, u3 in nodes]

    # 2. the series' coefficients (src/numerics/tables.jl)
    c = _chebcoefficients(F)

    # 3. the check: the series against Sf from the samples, at points between the nodes
    err = 0.0
    for (u1, u2, u3) in ((0.31, -0.52, 0.77), (-0.83, 0.11, -0.29), (0.67, 0.89, -0.91),
                         (-0.17, -0.71, 0.43), (0.92, 0.37, 0.06), (-0.58, -0.95, -0.66))
        T2f, B1, B0 = exp(onrange(1, u1)), onrange(2, u2), onrange(3, u3)
        direct = _sledpikesf(p, γB1e * B1, tm, offset - B0, T2f)
        err = max(err, abs(_sfeval(c, T2f, B1, B0) - direct))
    end

    return err <= 1e-4 ? _SfTable(offset, B1e, tm, true, c) : none
end

# The table's Sf at (T2f, B1, B0), T2f outermost: B1 and B0 are maps in a fit (plain numbers), so
# the inner sums run in plain numbers and only the outermost, 11 terms, in dual numbers (with B0
# outermost, 121 sums would be in dual numbers)
_sfeval(c, T2f, B1, B0) =
    _chebeval(c, (_tounit(log(T2f), _SF_LO[1], _SF_HI[1]), _tounit(B1, _SF_LO[2], _SF_HI[2]),
                  _tounit(B0, _SF_LO[3], _SF_HI[3])))
_sfinside(T2f, B1, B0) = _SF_LO[1] <= log(_plain(T2f)) <= _SF_HI[1] &&
                         _SF_LO[2] <= _plain(B1) <= _SF_HI[2] &&
                         _SF_LO[3] <= _plain(B0) <= _SF_HI[3]

parameters(::Type{<:QMTSledPike}) = parameters(QMTCW)

# How far a pulsed-MT SPGR protocol is from one the sequence can play, for the protocol search
# (design.jl, `_acquisitionviolation`): `_pulsedspgr`'s rule that relates fields, TR ≥ tm + ts,
# as how much each image's TR falls short (s), summed; 0 when every image can be played. The
# search builds its candidates without the keyword constructor, so this keeps the rule there
# (without it, a candidate with TR < tm + ts would have a negative free recovery, yet finite
# signals and a rank). The single-field rules (tm > 0, ts ≥ 0, B1e ≥ 0) are the search's bounds'
# to keep.
function _acquisitionviolation(m::Union{QMTYarnykh,QMTRamani,QMTSledPike})
    total = 0.0
    for j in eachindex(m.TR)
        shortfall = Float64(m.tm[j] + m.ts[j] - m.TR[j])    # ≤ 0 when the image can be played
        total += max(0.0, shortfall)
    end
    return total
end

# The FWHM of a pulse's ω1(t)², over its duration: from where its samples' squares first reach half
# their peak to where they last do, linearly between the samples (segment midpoints); a pulse that
# starts or ends above half its peak, from its start or to its end (a block: 1). The truncated
# Gaussian, σ = T/7.434: 2σ·√(ln 2)/T = 0.2240
function _fwhmfraction(p::RFPulse)
    squares = [(p.flip[k] * cosd(p.phase[k]))^2 for k in eachindex(p.flip)]
    K = length(squares)
    half = maximum(squares) / 2

    # the first and last samples at or above half the peak
    kfirst, klast = findfirst(≥(half), squares), findlast(≥(half), squares)

    # where the line from sample i to sample j crosses half the peak (in segments from the start;
    # sample i at the middle of its segment, i − ½)
    crossing(i, j) = (i - 0.5) + (half - squares[i]) / (squares[j] - squares[i]) * (j - i)
    rise = kfirst == 1 ? 0.0 : crossing(kfirst - 1, kfirst)
    fall = klast == K ? Float64(K) : crossing(klast, klast + 1)
    return (fall - rise) / K
end

function signal!(out, m::QMTSledPike, p)
    (; offset, B1e, tm, ts, TR, FA, mtpulse, lineshape, excitation, graham, τfrac, sf) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    isempty(out) && return out
    # the signal's number type (the parameters' and the acquisition's, promoted: Float64, Float32,
    # or a dual when a fit differentiates), so that Sf, Sm and Wm have one type however computed
    T = typeof(PSR * kmf * T2f * T2m * M0f * R1f * R1m * B1 * B0 * one(eltype(offset)))
    kfm = kmf * PSR                                         # exchange f→m
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))  # relaxation and exchange, by column
    M0 = SVector(one(PSR), PSR)                             # equilibrium, in units of M0f
    r = SVector(R1f, R1m * PSR)                             # R1·M0

    # the excitation's saturation of the macromolecular pool (as QMTMAMT's instant one): its
    # Graham rate, its net flip angle and its duration; none without an excitation shape
    if excitation === nothing
        W̄, nete, Tp = zero(T2m), 1.0, 0.0
    else
        W̄, nete, Tp = graham(T2m, -B0), _netflip(excitation), sum(excitation.duration)
    end

    # a table's key (its image's offset, B1e or tm, in Float64 as built) against an image's
    # value, compared in the value's floating-point type: a Float32 fit converts the acquisition
    # (0.012 to Float32(0.012), no longer equal to 0.012) and must still find the tables built
    # for it
    matches(key, value) = oftype(float(value), key) == value

    # the free recoveries depend on the parameters and the timings alone: made for the first image,
    # again where an image's differ from the one before (as QMTYarnykh's)
    j1 = firstindex(out)
    trp, tsp, tfp = TR[j1] - tm[j1] - ts[j1], ts[j1], tm[j1] * (1 - τfrac) / 2
    Er, Es, Ef = _recovery(A, M0, trp), _recovery(A, M0, tsp), _recovery(A, M0, tfp)

    @inbounds for j in eachindex(out, offset, B1e, tm, ts, TR, FA)
        trj, tfj = TR[j] - tm[j] - ts[j], tm[j] * (1 - τfrac) / 2
        if trj != trp
            Er, trp = _recovery(A, M0, trj), trj
        end
        if ts[j] != tsp
            Es, tsp = _recovery(A, M0, ts[j]), ts[j]
        end
        if tfj != tfp
            Ef, tfp = _recovery(A, M0, tfj), tfj
        end

        α = B1 * deg2rad(FA[j])
        Sm = excitation === nothing ? one(T) : exp(-(B1 * FA[j] / nete)^2 * W̄ * Tp)
        C = _instantpulse(cos(α), Sm)                       # the excitation, instantaneous

        Δ = offset[j] - B0
        # the MT pulse's power-equivalent amplitude (rad/s)
        ω1e = γH * B1 * B1e[j]

        # the free pool's saturation by the MT pulse (none without it): its table where the table
        # was built for this image and holds these values, else from the pulse's samples
        tab = sf[j]
        builtforimage = matches(tab.offset, offset[j]) && matches(tab.B1e, B1e[j]) &&
                        matches(tab.tm, tm[j])
        if iszero(B1e[j])
            Sf = one(T)
        elseif tab.ok && builtforimage && _sfinside(T2f, B1, B0)
            Sf = convert(T, _sfeval(tab.c, T2f, B1, B0))
        else
            Sf = convert(T, _sledpikesf(mtpulse, ω1e, tm[j], Δ, T2f))
        end
        Pf = _instantpulse(Sf, one(Sf))                     # Mzf → Sf·Mzf, at the pulse's centre

        # the macromolecular pool's: the rectangular pulse, τr = τfrac·tm, ω1r = ω1e/√τfrac,
        # each half of it a constant saturation
        Wm = convert(T, saturationrate(ω1e / sqrt(τfrac), lineshape, T2m, Δ))
        Eh = _saturation(A, SMatrix{2,2}(zero(Wm), zero(Wm), zero(Wm), Wm), r, τfrac * tm[j] / 2)

        # one TR, played right to left: the excitation, free recovery tr, the MT pulse (free until
        # its rectangular part, its first half, the free pool's saturation at its centre, its second
        # half, free to its end), free recovery ts
        z = _steadystate(Es * Ef * Eh * Pf * Eh * Ef * Er * C)
        out[j] = M0f * sin(α) * z[1]
    end
    return out
end
