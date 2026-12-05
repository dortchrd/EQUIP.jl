# =================================================================================================
# What the qMT models derive from their parameters: MPF, every one; Sm, SIR's with its inversion
# pulse; and back from MPF for `nominal`. And the qMT models' one set of names
#
# The field writes the same few quantities under many names. EQUIP's MT models all use one set,
# QMTSIR's: the free pool f and the macromolecular pool m,
#
#   PSR = M0m/M0f          the pool size ratio (per free-water proton: as a molality)
#   kmf                    the exchange rate from m to f (1/s); k_xy is always from x to y
#   R1f, R1m, T2f, T2m     each pool's relaxation; M0f the free pool's equilibrium magnetization
#
# The derived quantities, reported after the parameters, with their errors from crlb and
# montecarlo by the delta method:
#
#   MPF = M0m/(M0f + M0m) = PSR/(1 + PSR)  the macromolecular proton fraction, of all protons (as
#                                          a mole fraction): linear in the macromolecular
#                                          concentration with no offset, so what a gel series is
#                                          plotted against; Yarnykh's MPF, others' f or BPF. Also
#                                          `nominal`'s keyword (`fromderived`)
#   Sm                                     QMTSIR and QMTSIREqualR1 with their inversion pulse
#                                          (sir.jl): the pulse's saturation of the macromolecular
#                                          pool, made from T2m, B1 and B0 as the signal makes it
#                                          (rfpulses.jl); with a B1 map, an Sm map
#
# Not derived: kfm = kmf·PSR, the rate from f to m, and Henkelman's R (Magn Reson Med 1993; not
# directional: kfm = R·M0m, kmf = R·M0f, so with M0f = 1, R is kmf). Other conventions' names are
# listed in the guide ("qMT's names"). The choices of names and of what is derived, with their
# reasons: design.md item 6.
# =================================================================================================

const _MTMODELS = Union{QMTSIR,QMTSIREqualR1,QMTYarnykh,QMTRamani,QMTMAMT,QMTSledPike,QMTCW}

# `derived`'s rules: no allocation, any number type. Julia calls the most specific method alone,
# so SIR's methods, which add Sm, report MPF too: its formula once, `_mpf`, for the three.
_mpf(p) = p.PSR / (1 + p.PSR)
derived(::_MTMODELS, p) = (MPF = _mpf(p),)
derived(m::QMTSIR{<:AbstractVector,<:AbstractVector,RFPulse}, p) =
    (MPF = _mpf(p), Sm = saturationefficiency(m.pulse, p.T2m; B1 = p.B1, Δ = p.B0))
derived(m::QMTSIREqualR1{<:AbstractVector,<:AbstractVector,RFPulse}, p) =
    (MPF = _mpf(p), Sm = saturationefficiency(m.pulse, p.T2m; B1 = p.B1, Δ = p.B0))

# ... and back, for `nominal(m; MPF = 0.12)`: PSR = MPF/(1 − MPF)
fromderived(::Type{<:_MTMODELS}) = (:MPF,)
function fromderived(::Type{M}, q::NamedTuple) where {M<:_MTMODELS}
    for n in keys(q)                                 # the call's names that are not parameters
        n === :MPF || throw(ArgumentError(
            "nominal($(nameof(M)); ...): `$n` is neither a parameter " *
            "($(join(keys(parameters(M)), ", "))) nor the derived quantity it takes (MPF)"))
    end
    0 <= q.MPF < 1 ||
        throw(ArgumentError("nominal($(nameof(M)); ...): MPF = $(q.MPF) is a fraction, in [0, 1)"))
    return (PSR = q.MPF / (1 - q.MPF),)
end
