# =================================================================================================
# QMTYarnykh: interleaved pulsed MT, Yarnykh's model: the MT pulse as a rectangular pulse of the
# same energy over its duration, each pool saturated at a constant rate during it; the sequence's
# steady state in closed form. The family, and what its models share: pulsedmt.jl
# =================================================================================================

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
using EQUIP: RFPulse   # public, not exported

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

# Made by keyword: the acquisition checked, a field given as one number filled (pulsedmt.jl)
QMTYarnykh(; kw...) = QMTYarnykh(_interleavedacquisition(QMTYarnykh; kw...)...)

# The parameters, their roles and the R1f tie: QMTCW's (cw.jl), the two-pool model under
# saturation that the pulsed models approximate (the method delegates: Julia's way to share a
# definition between concrete types)
parameters(::Type{<:QMTYarnykh}) = parameters(QMTCW)

# The protocol search's rule TR ≥ tm + ts (pulsedmt.jl)
_acquisitionviolation(m::QMTYarnykh) = _interleavedviolation(m)

# Each image's signal: the steady state of its TR, the four steps' operators (the header)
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
