# =================================================================================================
# QMTODE: pulsed MT with SPGR, every pulse of the sequence played, by an ODE solver
#
# The two-pool Bloch equations of Portnoy & Stanisz (Magn Reson Med 2007;58:144, Eqs. 1a-1d, in
# EQUIP's notation as QMTMAMT's, qmt_spgr.jl), through a TR as played, the excitation included.
# The excitation is played as a shape: the free pool follows the Bloch equations through it
# (relaxation and exchange as it goes) and the macromolecular pool is saturated by it (the owner,
# 2026-11-28: "The point of the ode model is that it models the excitation pulse completely. And
# we can see where the approx models break down"). QMTMAMT plays the same equations as held
# segments, each an exact matrix exponential (its `excitation`, by default the same sinc), so
# QMTODE is its independent check, by another numerical method; with `excitation = nothing`
# QMTMAMT takes the excitation as instant, on the free pool alone, as QMTYarnykh does.
#
#   dMx/dt  = −Δω·My − R2f·Mx                                    (1a)
#   dMy/dt  =  Δω·Mx − ω1(t)·Mzf − R2f·My                         (1b)
#   dMzf/dt =  ω1(t)·My + R1f·(1 − Mzf) − kfm·Mzf + kmf·Mzm       (1c)
#   dMzm/dt =  R1m·(PSR − Mzm) − (W(t) + kmf)·Mzm + kfm·Mzf       (1d)
#
# in units of M0f, Δω = 2π·Δ the pulse's offset from the free pool's resonance (offset − B0; the
# excitation's, −B0). The macromolecular pool's saturation W(t):
#   - during the MT pulse, π·ω1(t)²·g(Δ) (Eq. 2), as QMTMAMT, kHz off resonance
#   - during the excitation, on resonance, where the super-Lorentzian is infinite: Graham's
#     spectral rate (Graham & Henkelman, J Magn Reson Imaging 1997;7:903; the owner's choice,
#     2026-11-28), the pulse's power spectrum against the lineshape, constant over the pulse:
#
#       ⟨W⟩ = (π/Te)·∫ |Ω(f)|²·g(Δ + f) df,   Ω(f) = ∫ ω1(t)·e^(−2πift) dt
#
#     (for a long block, its CW rate π·ω1²·g(Δ): Parseval, ∫|Ω|² df = ∫ω1² dt). |Ω(f)|² is the
#     acquisition's alone, so it is computed once, on a grid, when the model is made
#     (`_PowerSpectrum`, pulses.jl, shared with QMTMAMT's played excitation); the lineshape's
#     ln-singularity on resonance (the super-Lorentzian's) is integrable, and subtracted before
#     the grid's sum (pulses.jl). `superlorentzianextrapolated` is the finite alternative.
#
# One TR, from just before the excitation (its duration Te): the excitation, whose end gives the
# signal (the free pool's transverse magnetization |Mxy|, times M0f); spoiled (ideal: the
# transverse magnetization gone); free recovery for TR − Te − tm − ts; the MT pulse; spoiled; free
# recovery for ts. The TR's map on (Mzf, Mzm) is affine, and its fixed point, from three passes,
# the steady state; one more excitation from it gives the signal. Between a pulse's samples (a
# 5-µs raster) its amplitude is interpolated linearly, so the solver chooses its own steps (the
# owner: "there are smart step sizes for ode solvers so maybe interpolate beyond that"), told to
# step on the samples, where the interpolation has kinks (`_odekinks`). Tolerance 1e-10 by
# default: the signals within 2e-9 (bench/qmt/qmtode.jl; 1e-8 gave 3e-7, the steady state
# amplifying the solver's error by 1/(1 − λ), about 20).
#
# The solver is SciML's, through EQUIP's extension for SciMLBase (ext/EQUIPSciMLBaseExt.jl), so
# EQUIP does not depend on it: `using OrdinaryDiffEqTsit5` (or OrdinaryDiffEq, any of its
# solvers), then `QMTODE(...; solver = Tsit5())`. Milliseconds a signal: for simulation, protocol
# design and validation, not for whole-brain fits, where QMTMAMT is the engine
# (bench/qmt/mamt_ode.jl: the same equations, 37-870× faster than an ODE solver).
# =================================================================================================

# A pulse's amplitude as a function of time over [0, T] (rad/s): its samples (segment midpoints)
# interpolated linearly, held at the first and last, times `scale`; the samples a pulse's
# segments' signed flip angles over their duration (equal durations)
struct _Waveform{T}
    a::Vector{Float64}      # the samples' amplitudes (signed), before the scale
    τ::Float64              # the samples' spacing (s)
    scale::T
end
function (w::_Waveform)(t)
    u = t / w.τ + 0.5                                      # sample k at u = k
    K = length(w.a)
    u <= 1 && return w.scale * w.a[1]
    u >= K && return w.scale * w.a[K]
    k = floor(Int, u)
    r = u - k
    return w.scale * ((1 - r) * w.a[k] + r * w.a[k+1])
end

"""
    QMTODE(; offset, B1e, tm, ts, TR, FA, excitation, solver, tol = 1e-10, lineshape = superlorentzian)
    QMTODE(; offset, mtpulse, mtflip, ts, TR, FA, excitation, solver, tol = 1e-10, lineshape = superlorentzian)

Pulsed MT with a spoiled gradient echo, every pulse played: the two-pool Bloch equations
(Portnoy & Stanisz, Magn Reson Med 2007) through each TR, the excitation's shape included, by an
ODE solver. As [`QMTMAMT`](@ref) (its acquisition, its MT pulse given as a block, `B1e` and
`tm`, or as `mtpulse` and `mtflip`; its parameters, `QMTCW`'s), but the excitation is a pulse,
not an instant rotation of the free pool: the free pool follows the Bloch equations through it,
and the macromolecular pool is saturated by it at Graham's spectral rate (its power spectrum
against the lineshape; Graham & Henkelman, J Magn Reson Imaging 1997). The independent check of
`QMTMAMT`, which plays the same excitation as held segments (exact matrix exponentials), and the
reference for where the models that take the excitation as instant (`QMTYarnykh`, `QMTRamani`,
`QMTMAMT` with `excitation = nothing`) break down.

- `excitation`: its shape, an [`RFPulse`](@ref) of equal segments with real amplitudes, scaled
  to each image's flip angle `FA`; by default a 1-ms Hann-windowed sinc, time-bandwidth 4
  (`sincpulse(1, 1e-3; tbw = 4, hann = true)`). TR must hold it, the MT pulse and ts
- `solver`: an ODE solver of SciML's: `using OrdinaryDiffEqTsit5`, then `solver = Tsit5()`;
  `tol`, its relative and absolute tolerance (1e-10: the signals within about 2e-9)
- the signal: the free pool's transverse magnetization at the excitation's end, times M0f
  (for an instant excitation, QMTMAMT's M0f·sin α·Mzf). Ideal spoiling

Milliseconds an image: for validation; `QMTMAMT` is the same physics about 40× faster.

```julia
using OrdinaryDiffEqTsit5
m = QMTODE(offset = [1e3, 2e3, 0.0], mtpulse = gaussianpulse(500, 12e-3), mtflip = [500, 500, 0],
           ts = 0.002, TR = 0.030, FA = 10, solver = Tsit5())
```
"""
struct QMTODE{A<:AbstractVector,L,S} <: MRIModel
    offset::A               # the MT pulse's offset from water (Hz)
    B1e::A                  # its power-equivalent amplitude (µT); 0, no MT pulse
    tm::A                   # its duration (s)
    ts::A                   # from its end to the excitation (s)
    TR::A                   # repetition time (s)
    FA::A                   # the excitation's flip angle (degrees)
    mtpulse::RFPulse        # the MT pulse's shape (one segment for a block)
    excitation::RFPulse     # the excitation's shape, scaled to FA
    lineshape::L            # the macromolecular pool's lineshape, (T2, Δ) -> g
    solver::S               # an ODE solver (SciML's), or nothing
    tol::Float64            # its tolerances
    spectrum::_PowerSpectrum    # the excitation's power spectrum, as given (for Graham's rate)
end

function QMTODE(; mtpulse = nothing, excitation = sincpulse(1, 1e-3; tbw = 4, hann = true), solver = nothing,
                tol::Real = 1e-10, kw...)
    f = _pulsedspgr(QMTODE; mtpulse, kw...)                 # offset, B1e, tm, ts, TR, FA, lineshape
    shape = mtpulse === nothing ? blockpulse(90, 1e-3) : mtpulse
    for (p, what) in ((shape, "MT pulse"), (excitation, "excitation"))
        p isa RFPulse || throw(ArgumentError("QMTODE: the $what is an RFPulse, got $(typeof(p))"))
        all(≈(p.duration[1]), p.duration) ||
            throw(ArgumentError("QMTODE: the $what's segments must be of equal duration"))
        all(φ -> isapprox(mod(φ, 180), 0; atol = 1e-9), p.phase) ||
            throw(ArgumentError("QMTODE: the $what's phases must be 0 or 180° (a real amplitude)"))
    end
    Te = sum(excitation.duration)
    t, tsv, TRv = f[3], f[4], f[5]
    for j in eachindex(TRv)
        TRv[j] >= Te + t[j] + tsv[j] ||
            throw(ArgumentError("QMTODE: TR must hold the excitation, the MT pulse and ts; image $j: " *
                                "TR = $(TRv[j]), Te + tm + ts = $(Te + t[j] + tsv[j])"))
    end
    return QMTODE(f[1:6]..., shape, excitation, f[7], solver, Float64(tol), _PowerSpectrum(excitation))
end

# The parameters: QMTCW's, as the other pulsed models
parameters(::Type{<:QMTODE}) = parameters(QMTCW)

# The protocol search's rule between fields (design.jl): TR holds the excitation, the MT pulse and ts
_acquisitionviolation(m::QMTODE) = (Te = sum(m.excitation.duration);
    sum(j -> max(0.0, Float64(Te + m.tm[j] + m.ts[j] - m.TR[j])), eachindex(m.TR); init = 0.0))

# Eqs. 1a-1d, the state x = (Mx, My, Mzf, Mzm); `q` the pools' rates, the pulse's offset and
# amplitude ω1(t) (a _Waveform, or 0 between pulses), and W = W0 + πg·ω1(t)²: the MT pulse's
# saturation (W0 = 0) or Graham's for the excitation (πg = 0)
function _qmtode_rhs(x, q, t)
    (; R2f, Δω, R1f, kfm, kmf, R1m, PSR, ω1, W0, πg) = q
    w = ω1 isa _Waveform ? ω1(t) : ω1
    W = W0 + πg * w^2
    return SVector(-Δω * x[2] - R2f * x[1],
                   Δω * x[1] - w * x[3] - R2f * x[2],
                   w * x[2] + R1f * (1 - x[3]) - kfm * x[3] + kmf * x[4],
                   R1m * (PSR - x[4]) - (W + kmf) * x[4] + kfm * x[3])
end

# Where a pulse's amplitude has kinks (its samples, between which it is interpolated linearly):
# the solver is told to step there (`tstops`), so its error estimate sees a smooth function
# between them (without, it stalls near tolerance 1e-10: 4e-6 at 1e-10, as at 1e-9)
_odekinks(q) = q isa NamedTuple && haskey(q, :ω1) && q.ω1 isa _Waveform && length(q.ω1.a) > 1 ?
    ((1:length(q.ω1.a)) .- 0.5) .* q.ω1.τ : Float64[]

# The state after `T` seconds of the ODE from `x` (the extension's method, for SciML's solvers)
function _odestep end
_odestep(::Nothing, f, x, T, q, tol) =
    throw(ArgumentError("QMTODE needs an ODE solver: `using OrdinaryDiffEqTsit5` (or OrdinaryDiffEq), " *
                        "then `QMTODE(...; solver = Tsit5())`"))

function signal!(out, m::QMTODE, p)
    (; offset, B1e, tm, ts, TR, FA, mtpulse, excitation, lineshape, solver, tol, spectrum) = m
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = p
    kfm = kmf * PSR
    T = typeof(PSR * kmf * T2f * T2m * M0f * R1f * R1m * B1 * B0 * one(eltype(offset)))
    z0 = zero(T)
    rates = (R2f = 1 / T2f, R1f, kfm, kmf, R1m, PSR)
    # the excitation: its samples' amplitudes (rad/s) as given, scaled to each image's flip angle
    # (its net flip angle the shape's own), and Graham's rate for it as given, scaled by the square
    τe = excitation.duration[1]
    ae = deg2rad.(excitation.flip) .* cosd.(excitation.phase) ./ τe
    nete = sum(excitation.flip .* cosd.(excitation.phase))
    Te = sum(excitation.duration)
    W̄ = _grahamrate(spectrum, lineshape, T2m, -B0)          # on resonance: −B0 from the free pool
    # the MT pulse: its segments' amplitudes over their root mean square, so ω1 = γ·B1·B1e·aₖ keeps
    # the power equivalent B1e (as QMTMAMT's)
    am = mtpulse.flip .* cosd.(mtpulse.phase)
    am = am ./ sqrt(sum(abs2, am) / length(am))
    @inbounds for j in eachindex(out, offset, B1e, tm, ts, TR, FA)
        s = B1 * FA[j] / nete
        exc = merge(rates, (Δω = 2π * (-B0), ω1 = _Waveform(ae, τe, s), W0 = s^2 * W̄, πg = z0))
        Δ = offset[j] - B0
        ω1e = oftype(B1e[j], _GAMMA_H) * B1 * B1e[j]
        mt = merge(rates, (Δω = 2π * Δ, ω1 = _Waveform(am, tm[j] / length(am), ω1e), W0 = z0,
                           πg = iszero(B1e[j]) ? z0 : π * lineshape(T2m, Δ)))
        free = merge(rates, (Δω = z0, ω1 = z0, W0 = z0, πg = z0))
        tr = TR[j] - Te - tm[j] - ts[j]
        excite(z) = _odestep(solver, _qmtode_rhs, SVector(z0, z0, z[1], z[2]), Te, exc, tol)
        function trmap(z)
            x = excite(z)
            x = SVector(z0, z0, x[3], x[4])                                   # spoiled
            x = _odestep(solver, _qmtode_rhs, x, tr, free, tol)
            x = _odestep(solver, _qmtode_rhs, x, tm[j], mt, tol)
            x = SVector(z0, z0, x[3], x[4])                                   # spoiled
            x = _odestep(solver, _qmtode_rhs, x, ts[j], free, tol)
            return SVector(x[3], x[4])
        end
        c = trmap(SVector(z0, z0))
        P = hcat(trmap(SVector(one(T), z0)) - c, trmap(SVector(z0, one(T))) - c)
        zss = (I - P) \ c                                                     # the steady state
        x = excite(zss)
        out[j] = M0f * sqrt(x[1]^2 + x[2]^2)
    end
    return out
end
