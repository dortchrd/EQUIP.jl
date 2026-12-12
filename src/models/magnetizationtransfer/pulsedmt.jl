# =================================================================================================
# Pulsed MT: two-pool qMT from off-resonance MT pulses; what the interleaved models share
#
# Two sequences:
#   interleaved   an MT pulse before every excitation of a spoiled gradient echo, the steady state
#                 over TRs (Yarnykh's, Ramani's and Sled & Pike's experiments): the four models
#                 below
#   train         a train of MT pulses, then the readout, then recovery (an MT preparation;
#                 Portnoy & Stanisz's own experiment): QMTRamani, its TR the pulses' period (a
#                 pulse and its gap), for a train long enough to reach its steady state
#
# The interleaved models, each an approximation of the MT pulse in the two-pool Bloch–McConnell
# equations, a file each:
#   QMTYarnykh     yarnykh.jl    the MT pulse as a rectangular pulse of the same energy over its
#                                duration (its power-equivalent amplitude B1e), each pool saturated
#                                at a constant rate during it; the steady state in closed form
#   QMTRamani      ramani.jl     the MT pulse replaced by continuous-wave saturation of the same
#                                power averaged over TR (its continuous-wave power equivalent,
#                                CWPE), the excitations neglected: Henkelman's CW steady state
#                                (cw.jl) at that amplitude
#   QMTSledPike    sledpike.jl   the longitudinal magnetizations alone, the MT pulse's effect on
#                                the free pool an instantaneous saturation Sf (from the pulse's
#                                samples), on the macromolecular pool a rectangular pulse of the
#                                same energy over its FWHM
#   QMTMAMT        mamt.jl       the pulses played through the equations (Portnoy & Stanisz's
#                                minimal approximation): the reference for the other three
# Each model's TR is written with blochmcconnell.jl's operators. All four take one acquisition
# (`_interleavedacquisition`, below), so they compare on one protocol, and the parameters of the
# two-pool model under saturation, QMTCW's (cw.jl).
#
# Here, what they share: the acquisition from its keywords; the pulses a model plays, checked; the
# MT pulse's amplitude from its shape and flip angle; a pulse's net flip angle; and the rule
# TR ≥ tm + ts for the protocol search.
# =================================================================================================

# An interleaved acquisition from its keywords, checked, as the fields in order (offset, B1e,
# tm, ts, TR, FA, lineshape): the MT pulse as B1e and tm, or as its shape and flip angle; each
# field one number for every image or one per image. Shared by the four interleaved models, `M`
# naming the model in the messages.
function _interleavedacquisition(M; offset, ts, TR, FA, B1e = nothing, tm = nothing,
                                 mtpulse = nothing, mtflip = nothing, lineshape = superlorentzian)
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
    bothgiven = B1e !== nothing && tm !== nothing           # B1e and tm, both
    eithergiven = B1e !== nothing || tm !== nothing         # B1e or tm, either
    if asamplitude && !bothgiven
        throw(ArgumentError("$name: give the MT pulse as `B1e` and `tm`, or as `mtpulse` " *
                            "and `mtflip`"))
    end
    if asamplitude && mtflip !== nothing
        throw(ArgumentError("$name: `mtflip` goes with `mtpulse`; with `B1e` and `tm`, " *
                            "leave it out"))
    end
    if !asamplitude && eithergiven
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

# The pulses of a model that plays them (QMTMAMT, QMTSledPike), after its acquisition
# (`_interleavedacquisition`): the MT pulse's shape (the pulse given, or for B1e and tm a block:
# one segment, scaled to B1e, its flip angle here only setting the shape; held as an RFPulse, one
# for every image, as QMTSIR holds its inversion pulse); both pulses checked; and Graham's rate for
# the excitation's saturation of the macromolecular pool, or nothing without an excitation shape
function _playedpulses(M, mtpulse, excitation, lineshape)
    shape = mtpulse === nothing ? blockpulse(90, 1e-3) : mtpulse
    _checkpulse(shape, "MT pulse", nameof(M))
    excitation === nothing || _checkpulse(excitation, "excitation", nameof(M))
    graham = excitation === nothing ? nothing : _GrahamTable(_PowerSpectrum(excitation), lineshape)
    return shape, graham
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

# A pulse's net flip angle, Σ αₖ·cos φₖ (degrees; its amplitudes real, phases 0 or 180°)
_netflip(p::RFPulse) = sum(k -> p.flip[k] * cosd(p.phase[k]), eachindex(p.flip))

# How far an interleaved protocol is from one the sequence can play, for the protocol search
# (design.jl, `_acquisitionviolation`, each model's method one line): `_interleavedacquisition`'s
# rule that relates fields, TR ≥ Te + tm + ts (Te the excitation's time where a model plays it,
# QMTMAMT's; else 0), as how much each image's TR falls short (s), summed; 0 when every image can
# be played. The search builds its candidates without the keyword constructor, so this keeps the
# rule there (without it, a candidate with TR < tm + ts would have a negative free recovery, yet
# finite signals and a rank). The single-field rules (tm > 0, ts ≥ 0, B1e ≥ 0) are the search's
# bounds' to keep.
function _interleavedviolation(m, Te = 0)
    total = 0.0
    for j in eachindex(m.TR)
        shortfall = Float64(Te + m.tm[j] + m.ts[j] - m.TR[j])   # ≤ 0 when the image can be played
        total += max(0.0, shortfall)
    end
    return total
end
