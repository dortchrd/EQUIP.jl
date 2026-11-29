# =================================================================================================
# Pulsed MT with a spoiled gradient echo (SPGR): two-pool qMT from off-resonance MT pulses
#
#   QMTYarnykh   Yarnykh's model: the MT pulse as a rectangular pulse of the same energy over
#                    its duration (its power-equivalent amplitude B1e), each pool saturated at a
#                    constant rate during it; the sequence's steady state in closed form
#   QMTRamani    Ramani's: the MT pulse replaced by continuous-wave saturation of the same
#                    power averaged over TR (its continuous-wave power equivalent, CWPE), the
#                    excitations neglected (Ramani et al., Magn Reson Imaging 2002;20:721-731):
#                    Henkelman's CW steady state (qmt_cw.jl) at that amplitude
#
# Both approximate the two-pool model under saturation, QMTCW (qmt_cw.jl), and take its
# parameters. Their acquisition is one (a shared constructor, `_pulsedspgr`), so they compare on
# one protocol.
#
# References:
#   Yarnykh, Magn Reson Med 2002;47:929-939             the model (pulsed Z-spectroscopy)
#   Yarnykh & Yuan, NeuroImage 2004;23:409-424          cross-relaxation imaging with it
#   Henkelman et al., Magn Reson Med 1993;29:759-766    the two pools, saturation rates W = π·ω1²·g
#   Morrison & Henkelman, Magn Reson Med 1995;33:475-482  the super-Lorentzian lineshape
# Written from the lab's MATLAB, yarnykh_pulseMT.m (A. Smith, 2013), and checked against it
# (test/unit/models.jl). Differences from it: the exponentials in closed form (twopool.jl), not
# by `eig`; the MT-off image fitted as one more observation, with M0f, not divided into the
# others (its noise would be in every point); B1 and B0 as parameters (maps); R1f from an
# observed R1 as a tie; the excitation's flip angle in degrees (the MATLAB's comment says
# degrees, its code takes radians).
#
# One TR, in the order the sequence plays it, from just before the excitation:
#
#   1. excitation, α = B1·FA: the free pool's Mz → cos α·Mz; the macromolecular pool untouched
#      (its saturation by the short excitation neglected): C = diag(cos α, 1)
#   2. free recovery for tr = TR − tm − ts:                  Er = exp(A·tr)
#   3. the MT pulse, tm long, both pools saturated:           Em = exp((A − W)·tm), toward Mss
#   4. free recovery for ts, until the next excitation:       Es = exp(A·ts)
#
# with A, W and Mss as in twopool.jl, W = π·(γ·B1·B1e)²·diag(gf, gm), gf the free pool's
# Lorentzian (T2f) and gm the macromolecular pool's lineshape (T2m; the super-Lorentzian by
# default), at the MT pulse's offset from the local water resonance, offset − B0. The steady
# state just before the excitation, M = Es·[Em·(Er·C·M + (I − Er)·M0) + (I − Em)·Mss] + (I − Es)·M0
# solved for M (the MATLAB's form, and Yarnykh 2002's):
#
#   M = (I − Es·Em·Er·C)⁻¹·{[Es·Em·(I − Er) + I − Es]·M0 + Es·(I − Em)·Mss}
#
# and the signal is the free pool's Mz excited: S = M0f·sin α·Mzf (M in units of M0f).
# =================================================================================================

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
m = QMTYarnykh(offset = [offsets; 0], mtpulse = p, mtflip = [fill(600, 6); 0], ts = 0.002, TR = 0.030, FA = 10)
```
"""
struct QMTYarnykh{A<:AbstractVector,L} <: MRIModel
    offset::A           # the MT pulse's offset from water (Hz)
    B1e::A              # its power-equivalent amplitude (µT): √(∫B1²dt/tm); 0, no MT pulse
    tm::A               # its duration (s)
    ts::A               # from its end to the excitation (s)
    TR::A               # repetition time (s)
    FA::A               # the excitation's flip angle (degrees)
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
end

QMTYarnykh(; kw...) = QMTYarnykh(_pulsedspgr(QMTYarnykh; kw...)...)

# A pulsed-MT SPGR acquisition from its keywords, checked, as the fields in order (offset, B1e,
# tm, ts, TR, FA, lineshape): the MT pulse as B1e and tm, or as its shape and flip angle; each
# field one number for every image or one per image. Shared by QMTYarnykh and QMTRamani
# (below), `M` naming the model in the messages.
function _pulsedspgr(M; offset, ts, TR, FA, B1e = nothing, tm = nothing, mtpulse = nothing, mtflip = nothing,
                     lineshape = superlorentzian)
    name = nameof(M)
    n = length(offset)
    # one number for every image, or one per image
    per(x, k) = x isa Real ? fill(Float64(x), n) : length(x) == n ? Float64.(collect(x)) :
        throw(DimensionMismatch("$name: $k has $(length(x)) values for $n offsets (one number, or one per image)"))
    if mtpulse === nothing
        (B1e === nothing || tm === nothing) &&
            throw(ArgumentError("$name: give the MT pulse as `B1e` and `tm`, or as `mtpulse` and `mtflip`"))
        mtflip === nothing || throw(ArgumentError("$name: `mtflip` goes with `mtpulse`; with `B1e` and `tm`, leave it out"))
        b, t = per(B1e, :B1e), per(tm, :tm)
    else
        (B1e === nothing && tm === nothing) ||
            throw(ArgumentError("$name: the MT pulse as `mtpulse` and `mtflip`, or as `B1e` and `tm`, not both"))
        mtflip === nothing && throw(ArgumentError("$name: `mtpulse` needs `mtflip`, its flip angle per image (degrees)"))
        t = fill(sum(mtpulse.duration), n)
        b = per(mtflip, :mtflip) .* _b1eperdegree(mtpulse, name)
    end
    tsv, TRv = per(ts, :ts), per(TR, :TR)
    for j in 1:n
        TRv[j] >= t[j] + tsv[j] ||
            throw(ArgumentError("$name: TR must hold the MT pulse and ts, TR ≥ tm + ts; image $j: " *
                                "TR = $(TRv[j]), tm + ts = $(t[j] + tsv[j])"))
        t[j] > 0 && tsv[j] >= 0 && b[j] >= 0 ||
            throw(ArgumentError("$name: image $j needs tm > 0, ts ≥ 0 and B1e ≥ 0"))
    end
    return (Float64.(collect(offset)), b, t, tsv, TRv, per(FA, :FA), lineshape)
end

# An MT pulse's power-equivalent amplitude per degree of its nominal flip angle (µT/degree): its
# shape, as given, has ∫ω1²dt = Σ αₖ²/τₖ over its duration tm (pulses.jl) and the net flip angle
# |Σ αₖ·e^(iφₖ)| (its rotation on resonance); scaled to flip angle θ, ω1e = (θ/net)·√(∫ω1²dt/tm),
# and B1e = ω1e/γ (`name`, the model's, for the message). A shape whose segments cancel (a 1-1̄
# binomial, 90° at 0° then 90° at 180°) has no net flip angle; in floating point its sum is not
# exactly 0 (cis(π) = −1 + 1.2e-16i), so the test is relative to the flip angles' total
function _b1eperdegree(p::RFPulse, name)
    net = abs(sum(((α, φ),) -> α * cis(deg2rad(φ)), zip(p.flip, p.phase)))
    net > sqrt(eps()) * sum(abs, p.flip) ||
        throw(ArgumentError("$name: the MT pulse's shape has no net flip angle, so `mtflip` cannot scale it; give B1e and tm"))
    return sqrt(_rfenergy(p) / sum(p.duration)) / _GAMMA_H / net
end

# The parameters, their roles and the R1f tie: QMTCW's (qmt_cw.jl), the two-pool model
# under saturation that the pulsed models approximate (the method delegates: Julia's way to share
# a definition between concrete types)
parameters(::Type{<:QMTYarnykh}) = parameters(QMTCW)

function signal!(out, m::QMTYarnykh, p)
    (; offset, B1e, tm, ts, TR, FA, lineshape) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    kfm = kmf * PSR                                         # exchange f→m (mass balance)
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))  # relaxation and exchange, by column (twopool.jl)
    M0 = SVector(one(PSR), PSR)                             # equilibrium, in units of M0f
    r = SVector(R1f, R1m * PSR)                             # R1·M0
    isempty(out) && return out
    # The free recoveries, Er = exp(A·tr) and Es = exp(A·ts), depend on the parameters and the
    # timings alone, not on the MT pulse's offset or power: made for the first image, and again
    # only where an image's tr or ts differs from the one before (once per signal for a protocol
    # with one TR, tm and ts, as usual; per change for several). Each image then makes only its
    # MT pulse's exponential, Em. The same numbers as made per image, to rounding (1e-15:
    # StaticArrays' 2×2 products are muladds, which the compiler fuses or not as the code around
    # them allows).
    j1 = firstindex(out)
    trp, tsp = TR[j1] - tm[j1] - ts[j1], ts[j1]
    Er, Es = _expm2(A * trp), _expm2(A * tsp)
    @inbounds for j in eachindex(out, offset, B1e, tm, ts, TR, FA)
        trj = TR[j] - tm[j] - ts[j]
        if trj != trp
            Er, trp = _expm2(A * trj), trj
        end
        if ts[j] != tsp
            Es, tsp = _expm2(A * ts[j]), ts[j]
        end
        α = B1 * deg2rad(FA[j])
        ω1² = (oftype(B1e[j], _GAMMA_H) * B1 * B1e[j])^2   # the MT pulse's, rad²/s² (γ in the acquisition's precision)
        Δ = offset[j] - B0
        gf, gm = lorentzian(T2f, Δ), lineshape(T2m, Δ)
        # no MT pulse (B1e = 0): no saturation, whatever the lineshape gives at its offset
        Wf = iszero(B1e[j]) ? zero(gf) * ω1² : π * ω1² * gf
        Wm = iszero(B1e[j]) ? zero(gm) * ω1² : π * ω1² * gm
        Em = _expm2((A - SMatrix{2,2}(Wf, 0, 0, Wm)) * tm[j])
        Mss = (SMatrix{2,2}(Wf, 0, 0, Wm) - A) \ r           # the steady state under the MT pulse, (W − A)·Mss = R1·M0
        C = SMatrix{2,2}(cos(α), 0, 0, 1)                   # the excitation: the free pool only
        EsEm = Es * Em
        rhs = (EsEm * (I - Er) + I - Es) * M0 + Es * ((I - Em) * Mss)
        Mz = (I - EsEm * Er * C) \ rhs                      # just before the excitation
        out[j] = M0f * sin(α) * Mz[1]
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
struct QMTRamani{A<:AbstractVector,L} <: MRIModel
    offset::A           # the MT pulse's offset from water (Hz)
    B1e::A              # its power-equivalent amplitude over its duration (µT); 0, no MT pulse
    tm::A               # its duration (s)
    ts::A               # from its end to the excitation (s): not used (Ramani's approximation)
    TR::A               # repetition time (s)
    FA::A               # the excitation's flip angle (degrees): not used
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
end
QMTRamani(; kw...) = QMTRamani(_pulsedspgr(QMTRamani; kw...)...)

# The parameters: QMTCW's, as QMTYarnykh's
parameters(::Type{<:QMTRamani}) = parameters(QMTCW)

# Henkelman's steady state (QMTCW's, qmt_cw.jl) at the continuous-wave power equivalent,
# ω1² = (tm/TR)·ω1e²: the MT pulse's power spread over TR
function signal!(out, m::QMTRamani, p)
    (; offset, B1e, tm, TR, lineshape) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    kfm = kmf * PSR                                         # exchange f→m
    @inbounds for j in eachindex(out, offset, B1e, tm, TR)
        ω1² = (tm[j] / TR[j]) * (oftype(B1e[j], _GAMMA_H) * B1 * B1e[j])^2   # the CWPE: the power over TR
        Δ = offset[j] - B0
        gf, gm = lorentzian(T2f, Δ), lineshape(T2m, Δ)
        Wf = iszero(ω1²) ? zero(gf) * ω1² : π * ω1² * gf     # each pool's saturation rate
        Wm = iszero(ω1²) ? zero(gm) * ω1² : π * ω1² * gm
        Mzf = (kfm * R1m + R1f * (R1m + kmf + Wm)) / (kfm * (R1m + Wm) + (R1f + Wf) * (R1m + kmf + Wm))
        out[j] = M0f * Mzf
    end
    return out
end

# --- Portnoy & Stanisz's minimal approximation (MAMT) ----------------------------------------------
# The two-pool Bloch equations with no approximation but the two pools (Portnoy & Stanisz, Magn
# Reson Med 2007;58:144-155, Eqs. 1a-1d, in EQUIP's notation: A the free pool, B the
# macromolecular; their R = kmf with M0A = 1, M0B = PSR, so R·M0B = kfm), written once, as the
# generator `_twopoolgenerator` (twopool.jl):
#
#   dMx/dt  = −Δω·My − R2f·Mx                                   (1a)
#   dMy/dt  =  Δω·Mx − ω1·Mzf − R2f·My                           (1b)
#   dMzf/dt =  ω1·My + R1f·(1 − Mzf) − kfm·Mzf + kmf·Mzm         (1c)
#   dMzm/dt =  R1m·(PSR − Mzm) − (Wm + kmf)·Mzm + kfm·Mzf        (1d)
#
# Wm = π·ω1²·gm(Δ) (Eq. 2), Δω = 2π·Δ. The free pool's direct saturation is its own rotation and
# relaxation (Yarnykh's model has it as a rate, π·ω1²·gf: right only far from resonance; the
# paper: Yarnykh's overestimates MAMT below about 2 kHz).
#
# One TR, ideal spoiling (the transverse magnetization gone before each excitation and after the
# MT pulse), in Yarnykh's order: the excitation, free recovery tr, the MT pulse, free recovery ts.
# Each pulse is an affine map from a spoiled state (`_pulsemap`, twopool.jl): the MT pulse's on
# (Mzf, Mzm), Gzz·Mz + g; the excitation's, C·Mz + c, with the transverse magnetization at its
# end, the signal. The free recoveries the 2×2 closed form, Er = exp(A·tr), Es = exp(A·ts). The
# TR is then an affine map on (Mzf, Mzm), and the steady state its fixed point, one 2×2 solve:
#
#   Mz = (I − Es·Gzz·Er·C)⁻¹ · {Es·[Gzz·((I − Er)·M0 + Er·c) + g] + (I − Es)·M0}
#
# just before the excitation (instant: C = diag(cos α, 1), c = 0, Yarnykh's formula with Gzz = Em
# and g = (I − Em)·Mss); played TR by TR it would take 30-300 TRs (bench/qmt/mamt_excitation.jl).
#
# The pulses, played (the owner, 2026-11-29: "MAMT and ODE are fundamentally the same physical
# model, just different numerical solvers for RF propagation"), by `solver`:
#   - MatrixExponential() (the default): each pulse as its constant-amplitude segments, each an exact 5×5
#     exponential (the paper's method, its 50-µs segments; the stock pulses' 5 µs), exact for the
#     pulse as its samples; allocation-free, either precision
#   - an ODE solver (SciML's, the extension: `using OrdinaryDiffEqTsit5`, `solver = Tsit5()`): the
#     pulse as a continuous function, its samples interpolated linearly, at tolerance `tol` (1e-10:
#     the signals within about 2e-9; the steady state amplifies a pulse's error by 1/(1 − λ), about
#     20). The independent check of the segments, by another numerical method; Float64
# The excitation played by default (`excitation`, an RFPulse; a 1-ms Hann sinc unless given),
# scaled to each image's flip angle, on resonance (Δω = −2π·B0), the macromolecular pool
# saturated meanwhile at Graham's spectral rate (pulses.jl; the super-Lorentzian is infinite on
# resonance); the signal M0f·|Mxy| at its end. `instant = true`: the same excitation taken as
# instantaneous (the owner, 2026-11-29), the free pool rotated by α and the macromolecular pool
# saturated by its integrated rate, Sm = exp(−s²·W̄·Te), relaxation and exchange during it
# neglected (SIR's Sf, Sm approximation): C = diag(cos α, Sm), c = 0, S = M0f·sin α·Mzf.
# `excitation = nothing`: an instant hard pulse on the free pool alone, Sm = 1 (Yarnykh's SPGR). Either way, the excitation every TR is
# Yarnykh's SPGR, not the paper's: its sequence had none inside the TR, a 7.5-s train of 150
# Gaussian MT pulses (15 ms, TR 50 ms) and then one 90° readout of Mzf (Materials and Methods;
# its simulations the same, Figs. 3-5).

# The excitation taken as instantaneous (`instant = true`): its shape, for its saturation of the
# macromolecular pool; a type of its own, so the branch is known when compiling
struct _InstantPulse
    pulse::RFPulse
end

"""
    QMTMAMT(; offset, B1e, tm, ts, TR, FA, excitation, instant = false, solver = MatrixExponential(), lineshape = superlorentzian)
    QMTMAMT(; offset, mtpulse, mtflip, ts, TR, FA, excitation, instant = false, solver = MatrixExponential(), lineshape = superlorentzian)

Pulsed MT with a spoiled gradient echo, by the two-pool Bloch equations with no further
approximation: Portnoy & Stanisz's minimal approximation (MAMT; Magn Reson Med 2007). The free
pool's magnetization (Mx, My, Mz) follows each pulse exactly, its direct saturation included; the
macromolecular pool's Mz is saturated at π·ω1²·g(Δ). Ideal spoiling. The reference for
[`QMTYarnykh`](@ref) and [`QMTRamani`](@ref), whose acquisition it takes, the MT pulse given
either way: a block, by its power-equivalent amplitude `B1e` and duration `tm`; or its shape,
`mtpulse`, an [`RFPulse`](@ref) of equal segments with real amplitudes (phases 0 or 180°), and its
nominal flip angle per image, `mtflip`, as the scanner gives them. The parameters: `QMTCW`'s.

The excitation is played too: `excitation`, an [`RFPulse`](@ref) scaled to each image's `FA`, by
default a 1-ms Hann-windowed sinc, time-bandwidth 4 (`sincpulse(1, 1e-3; tbw = 4, hann = true)`);
the free pool follows it, the macromolecular pool is saturated by it at Graham's spectral rate,
and the signal is the transverse magnetization at its end. TR must hold it, the MT pulse and ts.
`instant = true`: the excitation taken as instantaneous, the free pool rotated by the flip angle
and the macromolecular pool saturated by the excitation's integrated rate (relaxation and
exchange during it neglected), S = M0f·sin α·Mzf: most of what playing it changes, at about the
instant one's cost. `excitation = nothing`: an instant hard pulse on the free pool alone
(Yarnykh's SPGR).

How the pulses are played, `solver`:
- `MatrixExponential()` (the default): as their segments, each an exact 5×5 matrix exponential: one an image
  for a block MT pulse, one a segment for a shape, the excitation's once for images at one flip
  angle (about 0.05 ms an image with the default excitation; a microsecond with it instant)
- an ODE solver of SciML's (`using OrdinaryDiffEqTsit5`, then `solver = Tsit5()`), at tolerance
  `tol` (1e-10): each pulse as a continuous function, its samples interpolated linearly. The same
  model by another numerical method, the check of the segments; milliseconds an image, Float64

```julia
m = QMTMAMT(offset = [1e3, 2e3, 0.0], mtpulse = gaussianpulse(500, 12e-3), mtflip = [500, 500, 0],
            ts = 0.002, TR = 0.030, FA = 10)
using OrdinaryDiffEqTsit5
mo = QMTMAMT(offset = [1e3, 2e3, 0.0], mtpulse = gaussianpulse(500, 12e-3), mtflip = [500, 500, 0],
             ts = 0.002, TR = 0.030, FA = 10, solver = Tsit5())
```
"""
struct QMTMAMT{A<:AbstractVector,L,E,S,V} <: MRIModel
    offset::A           # the MT pulse's offset from water (Hz)
    B1e::A              # its power-equivalent amplitude (µT): √(∫B1²dt/tm); 0, no MT pulse
    tm::A               # its duration (s)
    ts::A               # from its end to the excitation (s)
    TR::A               # repetition time (s)
    FA::A               # the excitation's flip angle (degrees)
    mtpulse::RFPulse    # its shape: equal segments, real amplitudes (one segment for a block)
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
    excitation::E       # its shape, an RFPulse, scaled to FA (played); _InstantPulse (instant, Sm); nothing (instant, the free pool alone)
    graham::S           # nothing, or Graham's rate for the excitation as given, a table in (T2m, −B0) (pulses.jl)
    solver::V           # how the pulses are played: MatrixExponential() (segments), or an ODE solver (SciML's)
    tol::Float64        # the ODE solver's relative and absolute tolerance
end
function QMTMAMT(; mtpulse = nothing, excitation = sincpulse(1, 1e-3; tbw = 4, hann = true), instant::Bool = false,
                 solver = MatrixExponential(), tol::Real = 1e-10, kw...)
    f = _pulsedspgr(QMTMAMT; mtpulse, kw...)                 # B1e from mtpulse and mtflip, or given
    # the shape played: the pulse given, or for B1e and tm a block (one segment, scaled to B1e:
    # its flip angle here only sets the shape); held as an RFPulse, one for every image, as
    # QMTSIR holds its inversion pulse
    shape = mtpulse === nothing ? blockpulse(90, 1e-3) : mtpulse
    _checkpulse(shape, "MT pulse", :QMTMAMT)
    excitation === nothing || _checkpulse(excitation, "excitation", :QMTMAMT)
    excitation === nothing && return QMTMAMT(f[1:6]..., shape, f[7], nothing, nothing, solver, Float64(tol))
    instant && return QMTMAMT(f[1:6]..., shape, f[7], _InstantPulse(excitation), _GrahamTable(_PowerSpectrum(excitation), f[7]),
                              solver, Float64(tol))
    Te = sum(excitation.duration)
    t, tsv, TRv = f[3], f[4], f[5]
    for j in eachindex(TRv)
        TRv[j] >= Te + t[j] + tsv[j] ||
            throw(ArgumentError("QMTMAMT: TR must hold the excitation, the MT pulse and ts; image $j: " *
                                "TR = $(TRv[j]), Te + tm + ts = $(Te + t[j] + tsv[j])"))
    end
    return QMTMAMT(f[1:6]..., shape, f[7], excitation, _GrahamTable(_PowerSpectrum(excitation), f[7]), solver, Float64(tol))
end

# The parameters: QMTCW's, as the other pulsed models
parameters(::Type{<:QMTMAMT}) = parameters(QMTCW)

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

# How far a pulsed-MT SPGR protocol is from one the sequence can play, for the protocol search
# (design.jl, `_acquisitionviolation`): `_pulsedspgr`'s rule that relates fields, TR ≥ tm + ts,
# as how much each image's TR falls short (s), summed; 0 when every image can be played. The
# search builds its candidates without the keyword constructor, so this keeps the rule there
# (without it a candidate with TR < tm + ts had a negative free recovery, finite signals and a
# rank). The single-field rules (tm > 0, ts ≥ 0, B1e ≥ 0) are the search's bounds' to keep.
_acquisitionviolation(m::Union{QMTYarnykh,QMTRamani}) =
    sum(j -> max(0.0, Float64(m.tm[j] + m.ts[j] - m.TR[j])), eachindex(m.TR); init = 0.0)
# QMTMAMT's TR holds its excitation too, when it is played
_acquisitionviolation(m::QMTMAMT) = (Te = m.excitation isa RFPulse ? sum(m.excitation.duration) : 0.0;
    sum(j -> max(0.0, Float64(Te + m.tm[j] + m.ts[j] - m.TR[j])), eachindex(m.TR); init = 0.0))

# The largest group of a pulse's K samples, of duration τ each, that divides K and lasts at most
# 20 µs (QMTMAMT's played excitation, by its segments)
_mergefactor(K, τ) = maximum(m for m in 1:K if K % m == 0 && m * τ <= 20e-6 * (1 + 1e-9); init = 1)

function signal!(out, m::QMTMAMT, p)
    (; offset, B1e, tm, ts, TR, FA, mtpulse, lineshape, excitation, graham, solver, tol) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    isempty(out) && return out
    kfm = kmf * PSR                                         # exchange f→m
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))  # longitudinal relaxation and exchange, by column
    M0 = SVector(one(PSR), PSR)                             # equilibrium, in units of M0f
    rates = (R2f = 1 / T2f, R1f, kfm, kmf, R1m, PSR)        # the generator's (twopool.jl)
    K = length(mtpulse.flip)
    # each segment's amplitude relative to the pulse's root mean square, so that ω1 = γ·B1·B1e·aₖ
    # keeps the power equivalent B1e: aₖ = flipₖ·cos(phaseₖ)/rms(flip) (equal durations cancel)
    rms = sqrt(sum(abs2, mtpulse.flip) / K)
    # The excitation played (`excitation` given; `nothing` is known from the type, so the instant
    # case compiles without this): its samples' amplitudes as given (rad/s), scaled by s to the
    # image's flip angle (B1·FA over the shape's own net flip); the macromolecular pool saturated
    # meanwhile at Graham's rate, s²·W̄ (W̄ the shape's as given), on resonance (−B0 from the free
    # pool). Its map from a spoiled state, for one flip angle
    W̄ = excitation === nothing ? zero(T2m) : graham(T2m, -B0)
    shape = excitation isa _InstantPulse ? excitation.pulse : excitation            # nothing, or the RFPulse
    nete = shape === nothing ? 1.0 : sum(k -> shape.flip[k] * cosd(shape.phase[k]), eachindex(shape.flip))
    function excitationmap(fa)
        τe = excitation.duration[1]
        s = B1 * fa / nete
        W0 = s^2 * W̄
        # the segments solver plays the samples merged in groups of me, their mean, each group at
        # most 20 µs: the free pool's part within 1e-6 of the samples' own at 10° (the excitation
        # on resonance: the merged segments' spectral copies, at multiples of 50 kHz, reach only
        # the macromolecular pool, whose rate is the samples' own, Graham's), 4× fewer exponentials
        # for the default; the ODE solver plays the samples themselves
        Ke = length(excitation.flip)
        me = solver isa MatrixExponential ? _mergefactor(Ke, τe) : 1
        ω1(k) = s * deg2rad(sum(i -> excitation.flip[i] * cosd(excitation.phase[i]), (k-1)*me+1:k*me)) / (me * τe)
        return _pulsemap(solver, tol, ω1, _ -> W0, Ke ÷ me, me * τe, -2 * oftype(s, π) * B0, rates)
    end
    played = excitation isa RFPulse                         # known when compiling, from the type
    Te = played ? eltype(TR)(sum(excitation.duration)) : zero(eltype(TR))   # its time in the TR (the acquisition's precision)
    Tp = shape === nothing ? 0.0 : sum(shape.duration)      # its duration, for its saturation when instant
    FAX = first(FA)                                         # the flip angle X was made for
    X = played ? excitationmap(FAX) : nothing
    # The free recoveries depend on the parameters and the timings alone: made for the first
    # image, again only where an image's tr or ts differs from the one before (QMTYarnykh's way)
    j1 = firstindex(out)
    trp, tsp = TR[j1] - Te - tm[j1] - ts[j1], ts[j1]
    Er, Es = _expm2(A * trp), _expm2(A * tsp)
    @inbounds for j in eachindex(out, offset, B1e, tm, ts, TR, FA)
        trj = TR[j] - Te - tm[j] - ts[j]
        if trj != trp
            Er, trp = _expm2(A * trj), trj
        end
        if ts[j] != tsp
            Es, tsp = _expm2(A * ts[j]), ts[j]
        end
        Δ = offset[j] - B0
        ω1e = oftype(B1e[j], _GAMMA_H) * B1 * B1e[j]        # the MT pulse's power-equivalent amplitude (rad/s)
        gm = lineshape(T2m, Δ)
        # the MT pulse's map from a spoiled state, its segments' amplitudes ω1e·aₖ, the
        # macromolecular pool saturated at π·ω1²·gm (none without the MT pulse, whatever gm)
        G = _pulsemap(solver, tol, k -> ω1e * oftype(ω1e, mtpulse.flip[k] * cosd(mtpulse.phase[k]) / rms),
                      ω1 -> iszero(B1e[j]) ? zero(gm) * ω1 : π * ω1^2 * gm, K, tm[j] / K,
                      2 * oftype(B1e[j], π) * Δ, rates)
        Gzz = SMatrix{2,2}(G[3, 1], G[4, 1], G[3, 2], G[4, 2])   # its map on (Mzf, Mzm) ...
        g = SVector(G[3, 3], G[4, 3])                            # ... and its offset
        q = Es * (Gzz * ((I - Er) * M0) + g) + (I - Es) * M0
        if excitation === nothing
            α = B1 * deg2rad(FA[j])
            C = SMatrix{2,2}(cos(α), 0, 0, 1)                # the excitation: the free pool only
            Mz = (I - Es * Gzz * Er * C) \ q                 # just before the excitation
            out[j] = M0f * sin(α) * Mz[1]
        elseif !played
            # instantaneous: the free pool rotated by α, the macromolecular pool saturated by the
            # excitation's integrated rate, s²·W̄ over its duration (s = B1·FA over its net flip)
            α = B1 * deg2rad(FA[j])
            Sm = exp(-(B1 * FA[j] / nete)^2 * W̄ * Tp)
            C = SMatrix{2,2}(cos(α), 0, 0, Sm)
            Mz = (I - Es * Gzz * Er * C) \ q
            out[j] = M0f * sin(α) * Mz[1]
        else
            FA[j] == FAX || (FAX = FA[j]; X = excitationmap(FAX))
            C = SMatrix{2,2}(X[3, 1], X[4, 1], X[3, 2], X[4, 2])   # its map on (Mzf, Mzm) ...
            c = SVector(X[3, 3], X[4, 3])                          # ... and its offset
            Mz = (I - Es * Gzz * Er * C) \ (q + Es * Gzz * (Er * c))
            x = X * SVector(Mz[1], Mz[2], one(Mz[1]))         # at the excitation's end
            out[j] = M0f * sqrt(x[1]^2 + x[2]^2)
        end
    end
    return out
end

# --- Sled & Pike's approximation -----------------------------------------------------------------
# Sled & Pike (J Magn Reson 2000;145:24; Magn Reson Med 2001;46:923), as Portnoy & Stanisz describe
# it (Magn Reson Med 2007;58:144, Theory, "Sled and Pike's Approximation"): the longitudinal
# magnetizations alone, (Mzf, Mzm), the TR cut into periods with constant coefficients, each solved
# in closed form (the 2×2 exponential, twopool.jl); "transverse components are assumed to disappear
# through relaxation and spoiling":
#   - the MT pulse on the free pool: "an instantaneous fractional saturation of longitudinal
#     magnetization", Mzf → Sf·Mzf, Sf "obtained by solving Eqs. [1a]-[1c] numerically, taking into
#     account the time-varying pulse amplitude but neglecting T1 recovery and magnetization
#     exchange": the pulse's samples with R1f, kfm and kmf zero, its rotation and T2f alone (the
#     shared pulse map, `_pulsemap`); applied at the pulse's centre (the owner, 2026-11-29; the
#     paper does not say where), recovery and exchange acting in the periods around it
#   - the MT pulse on the macromolecular pool: "a rectangular pulse with equivalent average power",
#     lasting "the full width at half maximum (FWHM) of the square of the original, shaped pulse",
#     the same ∫ω1²dt: W = π·ω1r²·g(Δ) over τr = FWHM, ω1r² = ω1e²·tm/τr; centred in tm
#   - the excitation instantaneous: the free pool rotated by α and the macromolecular pool
#     saturated by its integrated rate, Sm = exp(−s²·W̄·Te) (as QMTMAMT's `instant = true`; the
#     owner's choice), or the free pool alone (`excitation = nothing`)
# One TR from just before the excitation, each step an affine map z ↦ M·z + v of z = (Mzf, Mzm):
# the excitation, free recovery tr = TR − tm − ts, the MT pulse [free (tm − τr)/2, saturation τr/2,
# Sf, saturation τr/2, free (tm − τr)/2], free recovery ts; the steady state the fixed point of
# their product, one 2×2 solve; S = M0f·sin α·Mzf. Portnoy & Stanisz: the closest of the three
# approximations to MAMT. Sf depends on the fitted parameters through T2f alone (B1 and B0 are
# maps), so it is tabulated for a shaped MT pulse, and the pulse's samples are not played in a fit:
# per image a Chebyshev series in (log T2f, B1, B0) over 1 ms-0.5 s, 0.5-1.5, ±500 Hz (the owner's
# ranges, 2026-11-29), degrees 10 each, built when the model is made and checked then against Sf
# computed directly (within 1e-4, else that image's Sf is computed directly; a smooth shape's
# tables 1e-6-2e-5 at 1-10 kHz, while a block's Sf oscillates with B0 and B1 past any degree, but a
# block is one exponential: no table under 16 samples). A table holds the image's offset, B1e and
# tm it was built for: an image that differs (a protocol search rebuilds models without the
# keyword constructor), or values outside its ranges, take Sf computed directly.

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
"""
struct QMTSledPike{A<:AbstractVector,L,E,G} <: MRIModel
    offset::A           # the MT pulse's offset from water (Hz)
    B1e::A              # its power-equivalent amplitude (µT); 0, no MT pulse
    tm::A               # its duration (s)
    ts::A               # from its end to the excitation (s)
    TR::A               # repetition time (s)
    FA::A               # the excitation's flip angle (degrees)
    mtpulse::RFPulse    # its shape: equal segments, real amplitudes (one segment for a block)
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
    excitation::E       # its shape (its saturation of the macromolecular pool), or nothing (the free pool alone)
    graham::G           # nothing, or Graham's rate for the excitation as given (a table, pulses.jl)
    τfrac::Float64      # the rectangular pulse's duration over tm: the FWHM of the MT pulse's ω1², over its duration
    sf::_SfTables       # per image, Sf's table (or none: `ok` false), for the image it was built for
end

function QMTSledPike(; mtpulse = nothing, excitation = sincpulse(1, 1e-3; tbw = 4, hann = true), kw...)
    f = _pulsedspgr(QMTSledPike; mtpulse, kw...)             # offset, B1e, tm, ts, TR, FA, lineshape
    shape = mtpulse === nothing ? blockpulse(90, 1e-3) : mtpulse
    _checkpulse(shape, "MT pulse", :QMTSledPike)
    excitation === nothing || _checkpulse(excitation, "excitation", :QMTSledPike)
    graham = excitation === nothing ? nothing : _GrahamTable(_PowerSpectrum(excitation), f[7])
    # the images' tables built on every thread (independent; a 5000-sample pulse's ten in about 20 s on one)
    sf = _SfTables(fetch.([Threads.@spawn _SfTable(shape, f[1][j], f[2][j], f[3][j]) for j in eachindex(f[1])]))
    return QMTSledPike(f[1:6]..., shape, f[7], excitation, graham, _fwhmfraction(shape), sf)
end

# Sf, the free pool's Mz left by the MT pulse from Mz = 1 (its rotation and T2f alone): the pulse's
# samples, amplitudes ω1e·aₖ/rms (ω1e = γ·B1·B1e), at Δ from the free pool, through the shared pulse
# map with R1f and exchange zero; samples merged in groups of m (their mean; m = 1, the samples)
function _sledpikesf(p::RFPulse, ω1e, tm, Δ, T2f; m = 1)
    K = length(p.flip)
    rms = sqrt(sum(abs2, p.flip) / K)
    a(k) = p.flip[k] * cosd(p.phase[k]) / rms
    alone = (R2f = 1 / T2f, R1f = zero(T2f), kfm = zero(T2f), kmf = zero(T2f), R1m = zero(T2f), PSR = zero(T2f))
    G = _pulsemap(MatrixExponential(), 0.0, k -> ω1e * oftype(ω1e, sum(a, (k-1)*m+1:k*m) / m), _ -> zero(T2f), K ÷ m,
                  m * tm / K, 2 * oftype(Δ, π) * Δ, alone)
    return G[3, 1]
end

# Sf's table for one image: none without a pulse or for one of fewer than 16 samples (computed
# directly: cheap); else the Chebyshev coefficients from Sf at the nodes, the samples merged as far
# as the merged segments' rate stays 8 times the offset and B0's 500 Hz (merging's error in Sf
# about (τ·Δ)²: at 8×, 4e-5 at 1 kHz, 1e-5 at 2 kHz, 4e-7 at 5 kHz, a 12-ms Gaussian; at 2×,
# bench/qmt/mamt_ode.jl's rule for a whole signal, 5e-4 at 1 kHz), checked at points between the
# nodes against Sf from the samples themselves
function _SfTable(p::RFPulse, offset, B1e, tm)
    K, n = length(p.flip), _SF_DEG
    none = _SfTable(offset, B1e, tm, false, zeros(0, 0, 0))
    (iszero(B1e) || K < 16) && return none
    m = maximum(q for q in 1:K if K % q == 0 && q * tm / K <= 1 / (8 * (abs(offset) + 500)); init = 1)
    γB1e = _GAMMA_H * B1e
    at(i, u) = (_SF_LO[i] + _SF_HI[i]) / 2 + (_SF_HI[i] - _SF_LO[i]) / 2 * u
    t = [cos(π * (k + 0.5) / (n + 1)) for k in 0:n]
    F = [_sledpikesf(p, γB1e * at(2, b), tm, offset - at(3, c), exp(at(1, a)); m) for a in t, b in t, c in t]
    w(i, k) = cos(i * π * (k + 0.5) / (n + 1))
    c = [(2 / (n + 1))^3 * sum(F[a+1, b+1, d+1] * w(i, a) * w(j, b) * w(l, d) for a in 0:n, b in 0:n, d in 0:n)
         for i in 0:n, j in 0:n, l in 0:n]
    c[1, :, :] ./= 2
    c[:, 1, :] ./= 2
    c[:, :, 1] ./= 2
    # the check: Sf from all the samples at points between the nodes
    err = maximum(abs(_sfeval(c, exp(at(1, u1)), at(2, u2), at(3, u3)) - _sledpikesf(p, γB1e * at(2, u2), tm, offset - at(3, u3), exp(at(1, u1))))
                  for (u1, u2, u3) in ((0.31, -0.52, 0.77), (-0.83, 0.11, -0.29), (0.67, 0.89, -0.91), (-0.17, -0.71, 0.43),
                                       (0.92, 0.37, 0.06), (-0.58, -0.95, -0.66)))
    return err <= 1e-4 ? _SfTable(offset, B1e, tm, true, c) : none
end

# The table's Sf at (T2f, B1, B0): Clenshaw's recurrence in each variable in turn, T2f outermost:
# B1 and B0 are maps in a fit (plain numbers), so the inner sums run in plain numbers and only the
# outermost, 11 terms, in dual numbers (with B0 outermost, 121 sums in dual numbers: QMTSledPike's
# whole-brain fit 0.85 ms a voxel, bench/qmt/brain_pulsed.jl)
function _sfeval(c, T2f, B1, B0)
    u = ((2 * log(T2f) - _SF_LO[1] - _SF_HI[1]) / (_SF_HI[1] - _SF_LO[1]),
         (2 * B1 - _SF_LO[2] - _SF_HI[2]) / (_SF_HI[2] - _SF_LO[2]),
         (2 * B0 - _SF_LO[3] - _SF_HI[3]) / (_SF_HI[3] - _SF_LO[3]))
    n = size(c, 1) - 1
    function clen(f, x)                                     # Σₖ fₖ·Tₖ(x), k = 0..n
        b1 = b2 = zero(f(0) * x)
        for k in n:-1:1
            b1, b2 = 2x * b1 - b2 + f(k), b1
        end
        return x * b1 - b2 + f(0)
    end
    return clen(i -> clen(j -> clen(l -> c[i+1, j+1, l+1], u[3]), u[2]), u[1])
end
_sfinside(T2f, B1, B0) = _SF_LO[1] <= log(_plain(T2f)) <= _SF_HI[1] && _SF_LO[2] <= _plain(B1) <= _SF_HI[2] &&
                         _SF_LO[3] <= _plain(B0) <= _SF_HI[3]

parameters(::Type{<:QMTSledPike}) = parameters(QMTCW)

# The protocol search's rule between fields (as QMTYarnykh's: the excitation instantaneous), TR ≥ tm + ts
_acquisitionviolation(m::QMTSledPike) =
    sum(j -> max(0.0, Float64(m.tm[j] + m.ts[j] - m.TR[j])), eachindex(m.TR); init = 0.0)

# The FWHM of a pulse's ω1(t)², over its duration: from where its samples' squares first reach half
# their peak to where they last do, linearly between the samples (segment midpoints); a pulse that
# starts or ends above half its peak, from its start or to its end (a block: 1). The truncated
# Gaussian, σ = T/7.434: 2σ·√(ln 2)/T = 0.2240
function _fwhmfraction(p::RFPulse)
    a2 = [(α * cosd(φ))^2 for (α, φ) in zip(p.flip, p.phase)]
    K, h = length(a2), maximum(a2) / 2
    i1, i2 = findfirst(≥(h), a2), findlast(≥(h), a2)
    cross(i, j) = (i - 0.5) + (h - a2[i]) / (a2[j] - a2[i]) * (j - i)      # in segments
    lo = i1 == 1 ? 0.0 : cross(i1 - 1, i1)
    hi = i2 == K ? Float64(K) : cross(i2, i2 + 1)
    return (hi - lo) / K
end

function signal!(out, m::QMTSledPike, p)
    (; offset, B1e, tm, ts, TR, FA, mtpulse, lineshape, excitation, graham, τfrac, sf) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    isempty(out) && return out
    T = typeof(PSR * kmf * T2f * T2m * M0f * R1f * R1m * B1 * B0 * one(eltype(offset)))
    kfm = kmf * PSR                                         # exchange f→m
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))  # longitudinal relaxation and exchange, by column
    M0 = SVector(one(PSR), PSR)                             # equilibrium, in units of M0f
    r = SVector(R1f, R1m * PSR)                             # R1·M0
    # the excitation's saturation of the macromolecular pool (as QMTMAMT's instant one)
    W̄ = excitation === nothing ? zero(T2m) : graham(T2m, -B0)
    nete = excitation === nothing ? 1.0 : sum(k -> excitation.flip[k] * cosd(excitation.phase[k]), eachindex(excitation.flip))
    Tp = excitation === nothing ? 0.0 : sum(excitation.duration)
    # each step an affine map z ↦ M·z + v, appended to those before it
    step(M, v, (Mp, vp)) = (M * Mp, M * vp + v)
    # the free recoveries depend on the parameters and the timings alone: made for the first image,
    # again where an image's differ from the one before (as QMTYarnykh's)
    j1 = firstindex(out)
    trp, tsp, tfp = TR[j1] - tm[j1] - ts[j1], ts[j1], tm[j1] * (1 - τfrac) / 2
    Er, Es, Ef = _expm2(A * trp), _expm2(A * tsp), _expm2(A * tfp)
    @inbounds for j in eachindex(out, offset, B1e, tm, ts, TR, FA)
        trj, tfj = TR[j] - tm[j] - ts[j], tm[j] * (1 - τfrac) / 2
        trj != trp && ((Er, trp) = (_expm2(A * trj), trj))
        ts[j] != tsp && ((Es, tsp) = (_expm2(A * ts[j]), ts[j]))
        tfj != tfp && ((Ef, tfp) = (_expm2(A * tfj), tfj))
        α = B1 * deg2rad(FA[j])
        Sm = excitation === nothing ? one(T) : exp(-(B1 * FA[j] / nete)^2 * W̄ * Tp)
        C = SMatrix{2,2}(cos(α), 0, 0, Sm)                  # the excitation, instantaneous
        Δ = offset[j] - B0
        ω1e = oftype(B1e[j], _GAMMA_H) * B1 * B1e[j]        # the MT pulse's power-equivalent amplitude (rad/s)
        # the free pool's saturation by the MT pulse (none without it): its table, where it holds
        # for this image and these values, else from the pulse's samples
        tab = sf[j]
        Sf = iszero(B1e[j]) ? one(T) :
             tab.ok && tab.offset == offset[j] && tab.B1e == B1e[j] && tab.tm == tm[j] && _sfinside(T2f, B1, B0) ?
             convert(T, _sfeval(tab.c, T2f, B1, B0)) : convert(T, _sledpikesf(mtpulse, ω1e, tm[j], Δ, T2f))
        # the macromolecular pool's: the rectangular pulse, τr = τfrac·tm, ω1r² = ω1e²/τfrac
        Wm = iszero(B1e[j]) ? zero(T) : convert(T, π * ω1e^2 / τfrac * lineshape(T2m, Δ))
        W = SMatrix{2,2}(zero(Wm), zero(Wm), zero(Wm), Wm)
        Mss = (W - A) \ r                                   # the steady state under it, (W − A)·Mss = R1·M0
        Eh = _expm2((A - W) * (τfrac * tm[j] / 2))
        P, b = C, zero(M0)                                  # the excitation
        P, b = step(Er, (I - Er) * M0, (P, b))              # free recovery, tr
        P, b = step(Ef, (I - Ef) * M0, (P, b))              # the MT pulse: free until its rectangular part,
        P, b = step(Eh, (I - Eh) * Mss, (P, b))             # ... its first half,
        P, b = step(SMatrix{2,2}(Sf, 0, 0, 1), zero(M0), (P, b))   # ... the free pool's saturation at its centre,
        P, b = step(Eh, (I - Eh) * Mss, (P, b))             # ... its second half,
        P, b = step(Ef, (I - Ef) * M0, (P, b))              # ... free again to its end
        P, b = step(Es, (I - Es) * M0, (P, b))              # free recovery, ts
        Mz = (I - P) \ b                                    # just before the excitation
        out[j] = M0f * sin(α) * Mz[1]
    end
    return out
end
