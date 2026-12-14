# =================================================================================================
# QMTMAMT: interleaved pulsed MT by the two-pool Bloch–McConnell equations in Portnoy & Stanisz's
# minimal approximation (MAMT; Magn Reson Med 2007;58:144-155); and `mamtsegments`, the MT
# pulse's segments for fitting
#
# The reference for the other interleaved models' approximations of the same sequence
# (QMTYarnykh, QMTRamani, QMTSledPike: pulsedmt.jl), whose acquisition it takes
# (`_interleavedacquisition`). Written with blochmcconnell.jl's operators: each pulse played
# through the equations (`_playedpulse`, then `_spoil`), the free recoveries in closed form
# (`_recovery`), the TR's steady state (`_steadystate`).
#
# Its assumptions, the same whichever way the pulses are played (`rf`, piecewise or continuous:
# how the waveform between samples is read, not the physics):
#   1. two pools, exchanging longitudinal magnetization only;
#   2. the macromolecular pool's transverse magnetization not followed: its Mz saturated at the
#      rate W(t) = π·ω1(t)²·g(Δ) through the MT pulse (the minimal approximation itself);
#   3. its saturation by the excitation at Graham's constant spectral rate (rf.jl; EQUIP's
#      addition: the paper had no excitation inside the TR);
#   4. ideal spoiling;
# and the free pool's Bloch equations solved exactly (Mx, My, Mz: rotation, relaxation, exchange).
# Against the generalized Bloch model (Assländer et al., Magn Reson Med 2022; design.md item 6):
# within 0.01-0.10 σ of its signals, PSR within 0.22%, for MT pulses of 10 ms or more beyond about
# 250 Hz from resonance after B0 and excitations up to 30°; no rate form holds for strong pulses
# within about 100 Hz of resonance or short intense ones (2 ms or less at about 8 µT or more):
# 0.03-0.25 off in Mzm.
# =================================================================================================

# --- The sequence --------------------------------------------------------------------------------
# The equations: blochmcconnell.jl, section 1 (Portnoy & Stanisz's Eqs. 1a-1d and 2). The free
# pool's direct saturation is its own rotation and relaxation (Yarnykh's model has it as a rate,
# π·ω1²·gf: right only far from resonance; the paper: Yarnykh's overestimates MAMT below about
# 2 kHz).
#
# One TR, ideal spoiling (the transverse magnetization gone before each excitation and after the
# MT pulse), in Yarnykh's order: the excitation, free recovery tr, the MT pulse, free recovery ts.
# Each pulse is an affine map from a spoiled state (`_playedpulse`, blochmcconnell.jl): the MT
# pulse's on (Mzf, Mzm), G; the excitation's, C, with the transverse magnetization at its end, the
# signal. The free recoveries in closed form, Er and Es. Each a 3×3 operator on (Mzf, Mzm, 1)
# (blochmcconnell.jl), the TR is their product and the steady state its fixed point, one 2×2 solve:
#
#   L = Es·G·Er·C,   Mz = (I − P)⁻¹·b   (L = [P b; 0 1])
#
# just before the excitation (instant, the free pool alone: C = diag(cos α, 1), Yarnykh's formula
# with G as Yarnykh's Em); played TR by TR, the steady state would take 30-300 TRs to reach.
#
# The pulses, played by either of two numerical methods for the one physical model (design.md
# item 6), `rf`, held as a type parameter (`Val(rf)`) so that each compiles alone:
#   - :piecewise (the default): each pulse as its constant-amplitude segments, each an exact 5×5
#     exponential (the paper's method, its 50-µs segments; the stock pulses' 25 µs for the
#     Gaussian, 20 µs for the sinc), exact for the pulse as its samples; allocation-free, either
#     precision
#   - :continuous (an ODE solver, Tsit5, the extension: `using OrdinaryDiffEqTsit5`): the
#     pulse as a continuous function, its samples interpolated linearly, at tolerance `tol` (1e-10:
#     the signals within about 2e-9; the steady state amplifies a pulse's error by 1/(1 − λ), about
#     20). The independent check of the segments, by another numerical method; Float64
# The excitation played by default (`excitation`, an RFPulse; a 1-ms Hann sinc unless given),
# scaled to each image's flip angle, on resonance (Δω = 2π·B0), the macromolecular pool
# saturated meanwhile at Graham's spectral rate (rf.jl; the super-Lorentzian is infinite on
# resonance); the signal M0f·|Mxy| at its end. `instant = true`: the same excitation taken as
# instantaneous, the free pool rotated by α and the macromolecular pool saturated by its
# integrated rate, Sm = exp(−s²·W̄·Te), relaxation and exchange during it neglected (SIR's Sf, Sm
# approximation): C = diag(cos α, Sm), c = 0, S = M0f·sin α·Mzf. `excitation = nothing`: an
# instant hard pulse on the free pool alone, Sm = 1 (Yarnykh's SPGR). Either way, the excitation
# every TR is Yarnykh's SPGR, not the paper's: its sequence had none inside the TR, a 7.5-s train
# of 150 Gaussian MT pulses (15 ms, TR 50 ms) and then one 90° readout of Mzf (Materials and
# Methods; its simulations the same, Figs. 3-5).

# The excitation taken as instantaneous (`instant = true`): its shape, for its saturation of the
# macromolecular pool; a type of its own, so the branch is known when compiling
struct _InstantPulse
    pulse::RFPulse
end

"""
    QMTMAMT(; offset, B1e, tm, ts, TR, FA, excitation, instant = false, rf = :piecewise,
            lineshape = superlorentzian)
    QMTMAMT(; offset, mtpulse, mtflip, ts, TR, FA, excitation, instant = false,
            rf = :piecewise, lineshape = superlorentzian)

Pulsed MT with a spoiled gradient echo, by the two-pool Bloch–McConnell equations in Portnoy &
Stanisz's minimal approximation (MAMT; Magn Reson Med 2007). The free pool's magnetization (Mx,
My, Mz) follows each pulse exactly, its direct saturation included; the macromolecular pool's
transverse magnetization is not followed, its Mz saturated at the rate π·ω1²·g(Δ); exchange
longitudinal; ideal spoiling. The rate holds for MT pulses of 10 ms or more beyond about 250 Hz
from resonance (after B0) and excitations up to 30° (within 0.1 σ of the generalized Bloch
model's signals); not for strong pulses within about 100 Hz of resonance, or short intense ones
(2 ms or less at about 8 µT or more). The reference for [`QMTYarnykh`](@ref),
[`QMTRamani`](@ref) and [`QMTSledPike`](@ref), whose acquisition it takes, the MT pulse given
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

How the pulses are played, `rf` (the same model either way):
- `:piecewise` (the default): as their segments, each an exact 5×5 matrix exponential: one an
  image for a block MT pulse, one a segment for a shape, the excitation's once for images at one
  flip angle
- `:continuous`: each pulse as a continuous function, its samples interpolated linearly, by an
  ODE solver (Tsit5, at tolerance `tol`, 1e-10; `using OrdinaryDiffEqTsit5` first: EQUIP does not
  depend on it). The check of the segments by another numerical method; much slower, Float64

```julia
m = QMTMAMT(offset = [1e3, 2e3, 0.0], mtpulse = gaussianpulse(500, 12e-3), mtflip = [500, 500, 0],
            ts = 0.002, TR = 0.030, FA = 10)
using OrdinaryDiffEqTsit5
mo = QMTMAMT(offset = [1e3, 2e3, 0.0], mtpulse = gaussianpulse(500, 12e-3), mtflip = [500, 500, 0],
             ts = 0.002, TR = 0.030, FA = 10, rf = :continuous)
```
"""
struct QMTMAMT{O<:AbstractVector,B<:AbstractVector,M<:AbstractVector,S<:AbstractVector,
               R<:AbstractVector,F<:AbstractVector,L,E,G,V} <: MRIModel
    offset::O           # the MT pulse's offset from water (Hz)
    B1e::B              # its power-equivalent amplitude (µT): √(∫B1²dt/tm); 0, no MT pulse
    tm::M               # its duration (s)
    ts::S               # from its end to the excitation (s)
    TR::R               # repetition time (s)
    FA::F               # the excitation's flip angle (degrees)
    mtpulse::RFPulse    # its shape: equal segments, real amplitudes (one segment for a block)
    lineshape::L        # the macromolecular pool's lineshape, (T2, Δ) -> g
    excitation::E       # RFPulse (played, scaled to FA), _InstantPulse (instant) or nothing
    graham::G           # Graham's rate for the excitation, in (T2m, −B0) (rf.jl), or nothing
    rf::V               # how the pulses are played: Val(:piecewise) or Val(:continuous)
    tol::Float64        # the ODE solver's relative and absolute tolerance
end

# Made by keyword: the method and its solver checked; the acquisition, the MT pulse's shape and
# the excitation's Graham rate checked (pulsedmt.jl); the excitation by its kind
function QMTMAMT(; mtpulse = nothing, excitation = sincpulse(1, 1e-3; tbw = 4, hann = true),
                 instant::Bool = false, rf = :piecewise, tol::Real = 1e-10, kw...)
    # the checks: the method known, and the ODE solver loaded for :continuous
    rf in (:piecewise, :continuous) ||
        throw(ArgumentError("QMTMAMT: rf = :piecewise (each pulse as its segments' exact " *
                            "exponentials) or :continuous (an ODE solver); got $(repr(rf))"))
    if rf === :continuous && Base.get_extension(EQUIP, :EQUIPOrdinaryDiffEqTsit5Ext) === nothing
        throw(ArgumentError("QMTMAMT: rf = :continuous solves each pulse with Tsit5: " *
                            "`using OrdinaryDiffEqTsit5` first (EQUIP does not depend on it)"))
    end

    # the acquisition, the MT pulse's shape and the excitation's Graham rate, checked (pulsedmt.jl)
    (offset, B1e, tm, ts, TR, FA, lineshape) = _interleavedacquisition(QMTMAMT; mtpulse, kw...)
    shape, graham = _playedpulses(QMTMAMT, mtpulse, excitation, lineshape)

    # the excitation by its kind: none, instantaneous (its shape kept for its saturation of the
    # macromolecular pool) or played
    if excitation === nothing
        exc = nothing
    elseif instant
        exc = _InstantPulse(excitation)
    else
        exc = excitation
    end

    # a played excitation takes time in the TR: TR must hold it, the MT pulse and ts
    if exc isa RFPulse
        Te = sum(exc.duration)
        for j in eachindex(TR)
            TR[j] >= Te + tm[j] + ts[j] ||
                throw(ArgumentError("QMTMAMT: TR must hold the excitation, the MT pulse and " *
                                    "ts; image $j: TR = $(TR[j]), " *
                                    "Te + tm + ts = $(Te + tm[j] + ts[j])"))
        end
    end

    return QMTMAMT(offset, B1e, tm, ts, TR, FA, shape, lineshape, exc, graham, Val(rf),
                   Float64(tol))
end

# The parameters: QMTCW's, as the other pulsed models
parameters(::Type{<:QMTMAMT}) = parameters(QMTCW)

# The protocol search's rule (pulsedmt.jl), with the excitation's time in the TR when it is
# played: TR ≥ Te + tm + ts
function _acquisitionviolation(m::QMTMAMT)
    Te = m.excitation isa RFPulse ? sum(m.excitation.duration) : 0.0
    return _interleavedviolation(m, Te)
end

# The excitation's map from a spoiled state (4×3: to Mx, My, Mzf, Mzm), at the flip angle fa, by
# its kind, the type of the model's `excitation` (Julia picks the method from the type, so each
# kind compiles alone):
#   nothing         an instant hard pulse on the free pool: rotated by α = B1·fa
#                   (Mzf → My = sin α·Mzf, Mzf → cos α·Mzf), the macromolecular pool untouched
#                   (Yarnykh's SPGR)
#   _InstantPulse   the same, the macromolecular pool saturated by the pulse's integrated rate,
#                   Sm = exp(−s²·W̄·Tp) (relaxation and exchange during it neglected: SIR's Sf, Sm)
#   RFPulse         the pulse played, its samples' amplitudes scaled by s, through `_playedpulse`
#                   (by the model's `rf`), on resonance (−B0 from the free pool), the
#                   macromolecular pool saturated meanwhile at s²·W̄
# with W̄ the excitation's Graham rate as given (rf.jl) and s = B1·fa over its own net flip;
# the instant ones' map is blochmcconnell.jl's `_instantexcitation`
_excitationmap(::Nothing, m, fa, B1, B0, W̄, rates) = _instantexcitation(B1 * deg2rad(fa), one(W̄))

# Instant, its shape's saturation kept: Sm from its integrated rate
function _excitationmap(e::_InstantPulse, m, fa, B1, B0, W̄, rates)
    α = B1 * deg2rad(fa)

    # the pulse scaled to the flip angle, its integrated rate s²·W̄·Tp
    s = B1 * fa / _netflip(e.pulse)
    Tp = sum(e.pulse.duration)
    Sm = exp(-s^2 * W̄ * Tp)
    return _instantexcitation(α, Sm)
end

# Played: its samples as the segments, through the pulse map
function _excitationmap(e::RFPulse, m, fa, B1, B0, W̄, rates)
    K, τe = length(e.flip), e.duration[1]

    # the pulse scaled to the flip angle: its amplitudes by s, the macromolecular pool's rate by s²
    s = B1 * fa / _netflip(e)
    W0 = s^2 * W̄

    # its samples as the segments (the raster the pulse was made on: rf.jl), in rad/s
    ω1(k) = s * deg2rad(e.flip[k] * cosd(e.phase[k])) / τe
    saturation(_) = W0                                  # constant through the pulse
    Δω = 2 * oftype(s, π) * B0                          # on resonance: the free pool −B0 from it

    return _playedpulse(m.rf, m.tol, ω1, saturation, K, τe, Δω, rates, _symmetricpulse(e))
end

# the signal, the transverse magnetization's magnitude at the excitation's end (an instant
# excitation's lies along y alone: its magnitude without the square root, so its derivative holds
# at α = 0 as sin α·Mzf's does)
_transverse(x) = iszero(x[1]) ? abs(x[2]) : sqrt(x[1]^2 + x[2]^2)

# Each image's signal: the steady state of its TR, the pulses played (the header's sequence)
function signal!(out, m::QMTMAMT, p)
    (; offset, B1e, tm, ts, TR, FA, mtpulse, lineshape, excitation, graham, rf, tol) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    isempty(out) && return out
    kfm = kmf * PSR                                         # exchange f→m
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))  # relaxation and exchange, by column
    M0 = SVector(one(PSR), PSR)                             # equilibrium, in units of M0f
    rates = (R2f = 1 / T2f, R1f, kfm, kmf, R1m, PSR)        # the equations' (blochmcconnell.jl)

    # each segment's amplitude relative to the pulse's root mean square, so that ω1 = γ·B1·B1e·aₖ
    # keeps the power equivalent B1e: aₖ = flipₖ·cos(phaseₖ)/rms(flip) (equal durations cancel)
    K = length(mtpulse.flip)
    rms = sqrt(sum(abs2, mtpulse.flip) / K)
    mirrored = _symmetricpulse(mtpulse)     # a symmetric pulse: half the exponentials

    # the excitation: its Graham rate (rf.jl), and its time in the TR when played, in TR's
    # floating-point type (Float64 for a TR given as integers)
    W̄ = excitation === nothing ? zero(T2m) : graham(T2m, -B0)
    TRfloat = float(eltype(TR))
    Te = excitation isa RFPulse ? TRfloat(sum(excitation.duration)) : zero(TRfloat)

    # the excitation's map: made for the first image's flip angle, again where an image's differs
    FAX = first(FA)
    X = _excitationmap(excitation, m, FAX, B1, B0, W̄, rates)

    # the free recoveries depend on the parameters and the timings alone: made for the first
    # image, again only where an image's tr or ts differs from the one before (QMTYarnykh's way)
    j1 = firstindex(out)
    trp, tsp = TR[j1] - Te - tm[j1] - ts[j1], ts[j1]
    Er, Es = _recovery(A, M0, trp), _recovery(A, M0, tsp)

    @inbounds for j in eachindex(out, offset, B1e, tm, ts, TR, FA)
        # the recoveries and the excitation's map, again where they differ from the image before
        trj = TR[j] - Te - tm[j] - ts[j]
        if trj != trp
            Er, trp = _recovery(A, M0, trj), trj
        end
        if ts[j] != tsp
            Es, tsp = _recovery(A, M0, ts[j]), ts[j]
        end
        if FA[j] != FAX
            FAX = FA[j]
            X = _excitationmap(excitation, m, FAX, B1, B0, W̄, rates)
        end

        # the MT pulse's offset from the water resonance (Hz, after B0) and its power-equivalent
        # amplitude (rad/s)
        Δ = offset[j] - B0
        ω1e = γH * B1 * B1e[j]

        # the MT pulse: its segments' amplitudes ω1e·aₖ (rad/s), the macromolecular pool saturated
        # at π·ω1²·g(Δ) (none without the MT pulse), the free pool resonating −Δ above it
        # (blochmcconnell.jl); played, then spoiled
        ω1(k) = ω1e * oftype(ω1e, mtpulse.flip[k] * cosd(mtpulse.phase[k]) / rms)
        g = lineshape(T2m, Δ)                               # g(Δ): the same for every segment
        Wm(ω) = _saturationrate(ω, g)
        Δω = -2 * oftype(Δ, π) * Δ
        G = _spoil(_playedpulse(rf, tol, ω1, Wm, K, tm[j] / K, Δω, rates, mirrored))

        # one TR, played right to left: the excitation (spoiled), free recovery tr, the MT pulse,
        # free recovery ts; z just before the excitation
        z = _steadystate(Es * G * Er * _spoil(X))

        # the signal: the excitation's map on z (and 1, its affine part), its transverse
        # magnetization at the excitation's end
        xe = X * SVector(z[1], z[2], one(z[1]))
        out[j] = M0f * _transverse(xe)
    end
    return out
end

# --- The MT pulse's segments for fitting: mamtsegments -------------------------------------------
"""
    mamtsegments(m::QMTMAMT; B0 = 200, tol = 1e-4) -> QMTMAMT

`m` with its MT pulse on the fewest segments that keep its signals within `tol` of the pulse as
given, in units of M0f (the change's norm over the images), for B0 within ±`B0` Hz (the largest
|B0| in your map) and any tissue in a wide range. `QMTMAMT` plays the MT pulse segment by
segment, one 5×5 exponential each, so their number sets a fit's speed; how few will do depends on
the pulse, the offsets, B0, T2f and the sequence, so it is measured, not guessed. Give the pulse
as precisely as you have it, your scanner's samples or a stock pulse on a fine raster: that is
the reference, played segment by segment (on the lab's protocol within 2e-7 of M0f of the
pulse integrated through, `rf = :continuous`, so the segments chosen are within `tol` of that
too). Takes seconds; says what it chose. The excitation is left as it is.

```julia
using EQUIP: mamtsegments   # public, not exported

fine = QMTMAMT(; offset = [1e3, 2e3, 4e3, 8e3, 16e3, 0.0], mtflip = [fill(500, 5); 0],
               mtpulse = gaussianpulse(500, 25e-3; raster = 5e-6),
               ts = 0.003, TR = 0.050, FA = 10)
m = mamtsegments(fine)                  # B0 within ±200 Hz
m = mamtsegments(fine; B0 = 400)        # a wider B0 map
```

`tol`: by Cauchy–Schwarz no fitted parameter moves by more than `tol·M0f/σ` of its SD (σ the
images' noise SD), whichever are fitted; so for a tenth of an SD, `tol ≈ 0.1·S/(M0f·SNR)`, S and
SNR the reference image's signal and SNR. The default 1e-4 is 0.08 SD for a reference image of
SNR 100 in a typical protocol (S ≈ 0.125·M0f at 10°, TR 50 ms), less at lower SNR.

How (fixed, not options): the candidates are the given samples averaged over each new segment
(their areas kept, so each image's flip angle; a symmetric pulse kept exactly symmetric); a count
must pass on every tissue, with B0 over ±(`B0` + 100 Hz), on a grid (a count fails only for the B0
values that put a copy of the pulse's spectrum near water, a narrow band), crossed with T2f at
10 and 100 ms, B1 1.3 and R1obs 0.4 (where the error is largest), and 100 tissues at random over
PSR 0.02–0.3, kmf 5–50 /s, T2f 10–100 ms, T2m 6–20 µs, R1obs 0.4–2 /s, B1 0.7–1.3; the chosen
count is the coarsest from which the next two finer counts also pass (between failures a count
can pass alone, where the copies happen to miss water), checked on tissues it was not chosen on,
and a finer one taken if that check fails (the rule set on nine protocols from the lab and the
literature). A tissue whose MT pulse falls exactly on resonance is left out (the super-Lorentzian
is infinite there) and counted.
"""
function mamtsegments(m::QMTMAMT; B0::Real = 200, tol::Real = 1e-4)
    m.rf isa Val{:piecewise} ||
        throw(ArgumentError("mamtsegments: segments matter to rf = :piecewise alone; this " *
                            "model's is rf = :continuous"))

    K0, T = length(m.mtpulse.flip), sum(m.mtpulse.duration)
    Bmax = Float64(B0) + 100                                 # B0's range, 100 Hz wider

    # the tissues: the corners on B0's grid and some at random; fresh ones for the check (fixed
    # seeds, so the same model gets the same answer)
    function tissues(seed, nb, nr)
        rng = Xoshiro(seed)
        u(a, b) = a + (b - a) * rand(rng)                    # uniform on [a, b]
        θ0 = nominal(m)

        # the corners: T2f at 10 and 100 ms, B1 1.3 and R1obs 0.4 (where the error is largest),
        # on B0's grid
        corners = [merge(θ0, (PSR = u(0.02, 0.3), kmf = u(5, 50), T2f = t2, T2m = 1e-6 * u(6, 20),
                              M0f = 1.0, R1obs = 0.4, B1 = 1.3, B0 = b0))
                   for b0 in range(-Bmax, Bmax; length = nb) for t2 in (0.01, 0.1)]

        # the others: every parameter at random over its range
        others = [merge(θ0, (PSR = u(0.02, 0.3), kmf = u(5, 50), T2f = u(0.01, 0.1),
                             T2m = 1e-6 * u(6, 20), M0f = 1.0, R1obs = u(0.4, 2.0),
                             B1 = u(0.7, 1.3), B0 = u(-Bmax, Bmax))) for _ in 1:nr]

        return Random.shuffle(rng, vcat(corners, others))   # the screening's first 50 sample both
    end
    calib, fresh = tissues(1, 201, 100), tissues(2, 200, 200)

    # each tissue's signals, on Julia's threads: the reference, the pulse as given
    function signals(mk, θs)
        S = Vector{Vector{Float64}}(undef, length(θs))
        Threads.@threads for i in eachindex(θs)
            S[i] = signal(mk, θs[i])
        end
        return S
    end
    S0, F0 = signals(m, calib), signals(m, fresh)

    # the worst ‖δS‖ over the tissues (the first n) whose reference is finite
    function worst(mk, S, θs, n = length(θs))
        e = zeros(n)
        Threads.@threads for i in 1:n
            all(isfinite, S[i]) || continue
            d = norm(S[i] .- signal(mk, θs[i]))
            e[i] = isnan(d) ? Inf : d
        end
        return maximum(e)
    end

    # a count passes on the calibration tissues: a screen on the first 50, then all of them
    model(K) = _withmtpulse(m, _resegmented(m.mtpulse, K))
    passed = Dict{Int,Bool}()                                # each count tried once
    passes(K) = get!(passed, K) do
        mk = model(K)
        worst(mk, S0, calib, 50) <= tol && worst(mk, S0, calib) <= tol
    end

    # the coarsest count from which the next two finer counts also pass, checked on the fresh
    # tissues; none, the pulse as given
    K = K0
    for k in 4:K0-3
        if all(passes, k:k+2) && worst(model(k), F0, fresh) <= tol
            K = k
            break
        end
    end

    skipped = count(s -> !all(isfinite, s), S0)
    mk = model(K)
    @info "mamtsegments: the MT pulse in $K segments of $K0 " *
          "($(round(1e6 * T / K; digits = 1)) µs each); the signals within " *
          "$(round(worst(mk, F0, fresh); sigdigits = 2)) of M0f on fresh tissues (tol $tol), " *
          "B0 within ±$(round(Int, Bmax)) Hz" *
          (skipped > 0 ? "; $skipped tissue(s) left out, their MT pulse on resonance" : "")
    return mk
end

# The pulse's samples averaged over K equal segments: each new segment's flip angle is the area of
# the samples it covers (signed, phase 0 or 180°), so the total area, the net flip angle, is kept;
# a symmetric pulse's second half made the first's exact mirror (so `_playedpulse` shares their
# exponentials)
function _resegmented(p::RFPulse, K)
    K0 = length(p.flip)
    K == K0 && return p

    # the samples' signed flip angles; each new segment's, the area of those it covers (in part
    # at its ends)
    a = p.flip .* cosd.(p.phase)
    b = zeros(K)
    for k in 1:K
        lo, hi = (k - 1) * K0 / K, k * K0 / K    # the new segment, in the old segments' units
        for i in floor(Int, lo)+1:min(K0, ceil(Int, hi))
            overlap = min(hi, i) - max(lo, i - 1)   # of old segment i, from i − 1 to i
            b[k] += a[i] * overlap
        end
    end

    # a symmetric pulse kept exactly symmetric
    if _symmetricpulse(p)
        for k in 1:K÷2
            b[K+1-k] = b[k]
        end
    end

    # as a pulse: each segment's magnitude, its sign as the phase (0 or 180°)
    flips = abs.(b)
    phases = [x < 0 ? 180.0 : 0.0 for x in b]
    return RFPulse(flips, phases, sum(p.duration))
end

# m with another MT pulse shape: each image's flip angle kept, so its power-equivalent amplitude
# B1e follows the new shape's (`_b1eperdegree`, pulsedmt.jl)
function _withmtpulse(m::QMTMAMT, p::RFPulse)
    ratio = _b1eperdegree(p, "mamtsegments") / _b1eperdegree(m.mtpulse, "mamtsegments")
    B1e = m.B1e .* ratio
    return QMTMAMT(m.offset, B1e, m.tm, m.ts, m.TR, m.FA, p, m.lineshape, m.excitation, m.graham,
                   m.rf, m.tol)
end
