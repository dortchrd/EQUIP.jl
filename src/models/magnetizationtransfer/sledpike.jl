# =================================================================================================
# QMTSledPike: interleaved pulsed MT, Sled & Pike's approximation: the longitudinal
# magnetizations alone, the MT pulse's effect on the free pool an instantaneous saturation Sf
# (from the pulse's samples; tabulated for a shaped pulse), on the macromolecular pool a
# rectangular pulse of the same energy over its FWHM. The family: pulsedmt.jl
# =================================================================================================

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

# image j's table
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

```julia
offsets = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3]
m = QMTSledPike(offset = [offsets; 0], mtpulse = gaussianpulse(1, 12e-3),
                mtflip = [fill(600, 6); 0], ts = 0.002, TR = 0.030, FA = 10)
```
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

# Made by keyword: the acquisition, the MT pulse's shape and the excitation's Graham rate checked
# (pulsedmt.jl); Sf's table built for each image
function QMTSledPike(; mtpulse = nothing, excitation = sincpulse(1, 1e-3; tbw = 4, hann = true),
                     tables::Bool = true, kw...)
    # the acquisition, the MT pulse's shape and the excitation's Graham rate, checked (pulsedmt.jl)
    (offset, B1e, tm, ts, TR, FA, lineshape) = _interleavedacquisition(QMTSledPike; mtpulse, kw...)
    shape, graham = _playedpulses(QMTSledPike, mtpulse, excitation, lineshape)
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
    direct = iszero(B1e) || K < 16                          # no pulse, or a short one
    direct && return none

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

# The parameters: QMTCW's, as the other pulsed models
parameters(::Type{<:QMTSledPike}) = parameters(QMTCW)

# The protocol search's rule TR ≥ tm + ts (pulsedmt.jl)
_acquisitionviolation(m::QMTSledPike) = _interleavedviolation(m)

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

# Each image's signal: the steady state of its TR (the header's sequence), Sf from its table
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

        # the MT pulse's offset from the water resonance (Hz, after B0) and its power-equivalent
        # amplitude (rad/s)
        Δ = offset[j] - B0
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
