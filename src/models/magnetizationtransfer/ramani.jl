# =================================================================================================
# QMTRamani: interleaved pulsed MT, Ramani's approximation: the MT pulse replaced by
# continuous-wave saturation of the same power averaged over TR, the excitations neglected:
# Henkelman's CW steady state (cw.jl) at that amplitude. The family: pulsedmt.jl
# =================================================================================================

# Reference: Ramani et al., Magn Reson Imaging 2002;20:721-731.
#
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

For a train of MT pulses before the readout (an MT preparation), the same model, its `TR` the
pulses' period (a pulse and its gap) and `ts = 0`: the train's steady state, for a train long
enough to reach it (`FA` unused).

```julia
offsets = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3]
m = QMTRamani(offset = [offsets; 0], B1e = [fill(4.0, 6); 0], tm = 0.012, ts = 0.002,
              TR = 0.030, FA = 10)
```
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

# Made by keyword: the acquisition checked, a field given as one number filled (pulsedmt.jl)
QMTRamani(; kw...) = QMTRamani(_interleavedacquisition(QMTRamani; kw...)...)

# The parameters: QMTCW's, as QMTYarnykh's
parameters(::Type{<:QMTRamani}) = parameters(QMTCW)

# The protocol search's rule TR ≥ tm + ts (pulsedmt.jl)
_acquisitionviolation(m::QMTRamani) = _interleavedviolation(m)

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
