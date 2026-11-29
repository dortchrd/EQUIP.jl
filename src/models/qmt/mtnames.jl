# =================================================================================================
# The qMT models' names: one set for every model, and MPF derived
#
# The field writes the same few quantities under many names (the owner, 2026-11-26: "different
# terminology ... henkelman R - directional exchange. And lots of names for PSR and MPF").
# EQUIP's MT models all use one set, QMTSIR's: the free pool f and the macromolecular pool m,
#
#   PSR = M0m/M0f          the pool size ratio (per free-water proton: as a molality)
#   kmf                    the exchange rate from m to f (1/s); k_xy is always from x to y
#   R1f, R1m, T2f, T2m     each pool's relaxation; M0f the free pool's equilibrium magnetization
#
# and one derived quantity, with its errors from crlb and montecarlo by the delta method, and as
# `nominal`'s keyword (`fromderived`):
#
#   MPF = M0m/(M0f + M0m) = PSR/(1 + PSR)  the macromolecular proton fraction, of all protons (as
#                                          a mole fraction): linear in the macromolecular
#                                          concentration with no offset, so what a gel series is
#                                          plotted against (the owner, 2026-11-27: "it helps to look
#                                          at things like variation with gel concentration where we
#                                          assume linear with f with zero offset"); Yarnykh's MPF,
#                                          the owner's f, others' BPF. Named MPF after f, fm and
#                                          PSF (point spread function's) were weighed: the name the
#                                          literature knows (the owner: "MPF is fine")
#
# Not derived (the owner: "we really dont ever care [about] kfm or R"): kfm = kmf·PSR, the rate
# from f to m, and Henkelman's R (Magn Reson Med 1993; not directional: kfm = R·M0m, kmf = R·M0f,
# so with M0f = 1, R is kmf). Other conventions' names for these are listed in the guide ("qMT's
# names"); until 2026-11-28 a fit given one also said so in its message (`_MT_NAMEHINTS`, dropped:
# the owner, "drop it - can just put this in the readme").
# =================================================================================================

const _MTMODELS = Union{QMTSIR,QMTSIREqualR1,QMTYarnykh,QMTRamani,QMTMAMT,QMTSledPike,QMTCW}

# MPF, from the parameters (`derived`'s rules: no allocation, any number type)
derived(::_MTMODELS, p) = (MPF = p.PSR / (1 + p.PSR),)

# ... and back, for `nominal(m; MPF = 0.12)`: PSR = MPF/(1 − MPF)
fromderived(::Type{<:_MTMODELS}) = (:MPF,)
function fromderived(::Type{M}, q::NamedTuple) where {M<:_MTMODELS}
    for n in keys(q)                                 # the call's names that are not parameters
        n === :MPF || throw(ArgumentError("nominal($(nameof(M)); ...): `$n` is neither a parameter " *
            "($(join(keys(parameters(M)), ", "))) nor the derived quantity it takes (MPF)"))
    end
    0 <= q.MPF < 1 || throw(ArgumentError("nominal($(nameof(M)); ...): MPF = $(q.MPF) is a fraction, in [0, 1)"))
    return (PSR = q.MPF / (1 - q.MPF),)
end
