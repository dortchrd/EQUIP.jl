# =================================================================================================
# MPF: what every MT model derives (written once, `_mpfderived`), and back from it for `nominal`;
# and the qMT models' one set of names
#
# The field writes the same few quantities under many names. EQUIP's MT models all use one set,
# QMTSIR's: the free pool f and the macromolecular pool m,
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
#                                          plotted against; Yarnykh's MPF, others' f or BPF
#
# Not derived: kfm = kmf·PSR, the rate from f to m, and Henkelman's R (Magn Reson Med 1993; not
# directional: kfm = R·M0m, kmf = R·M0f, so with M0f = 1, R is kmf). Other conventions' names are
# listed in the guide ("qMT's names"). The choices of names and of what is derived, with their
# reasons: design.md item 6.
# =================================================================================================

const _MTMODELS = Union{QMTSIR,QMTSIREqualR1,QMTYarnykh,QMTRamani,QMTMAMT,QMTSledPike,QMTCW}

# MPF, from the parameters (`derived`'s rules: no allocation, any number type): written once, here;
# a model that derives more of its own merges it in (SIR with its pulse, Sm: sir.jl)
_mpfderived(p) = (MPF = p.PSR / (1 + p.PSR),)
derived(::_MTMODELS, p) = _mpfderived(p)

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
