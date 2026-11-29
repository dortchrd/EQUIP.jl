# =================================================================================================
# The two pools through RF pulses: the Bloch–McConnell equations with the free pool's transverse
# magnetization, how a pulse is played (by either of two numerical methods), and QMTMAMT, the
# exact model built on them
#
#   _twopoolgenerator    the equations as a 5×5 generator (Portnoy & Stanisz 2007, Eqs. 1a-1d)
#   _pulsemap            a pulse's map from a spoiled state: MatrixExponential(), its segments'
#                        exact exponentials, or an ODE solver (SciML's, the extension)
#   QMTMAMT              pulsed MT with SPGR by these equations: the reference for spgr.jl's
#                        approximations (QMTYarnykh, QMTRamani, QMTSledPike)
#
# Shared: QMTSledPike plays its MT pulse through `_pulsemap` for its Sf; the free recoveries
# between pulses are longitudinal.jl's.
# =================================================================================================

# --- An RF pulse on the two pools: the Bloch–McConnell generator ---------------------------------
# Portnoy & Stanisz, Magn Reson Med 2007;58:144, Eqs. 1a-1d, with the RF's phase: the free pool's
# (Mx, My, Mzf) and the macromolecular pool's Mzm, in units of M0f, with 1 as a fifth coordinate
# carrying the recovery terms, so that d/dt [M; 1] = H·[M; 1] is homogeneous and every operation on
# the state is a 5×5 matrix (an affine map of M):
#
#   dMx/dt  = −Δω·My + ω1y·Mzf − R2f·Mx
#   dMy/dt  =  Δω·Mx − ω1x·Mzf − R2f·My
#   dMzf/dt =  ω1x·My − ω1y·Mx + R1f·(1 − Mzf) − kfm·Mzf + kmf·Mzm
#   dMzm/dt =  R1m·(PSR − Mzm) − (W + kmf)·Mzm + kfm·Mzf
#
# the free pool's precession dM/dt = Ω × M about Ω = (ω1x, ω1y, Δω) (ω1x = ω1·cos φ, ω1y = ω1·sin φ
# for the RF's phase φ, 0 along x, as `inversionefficiency`'s rotation), Δω = 2π·Δ the RF's offset
# from the free pool's resonance, W the macromolecular pool's saturation rate (π·ω1²·g(Δ) off
# resonance, Eq. 2; Graham's spectral rate on resonance, pulses.jl). `r` the rates: R2f, R1f,
# kfm, kmf, R1m, PSR.
@inline function _twopoolgenerator(ω1x, ω1y, Δω, W, r)
    (; R2f, R1f, kfm, kmf, R1m, PSR) = r
    return @SMatrix [-R2f -Δω    ω1y           0                 0
                      Δω  -R2f  -ω1x           0                 0
                     -ω1y  ω1x  -(R1f + kfm)   kmf               R1f
                      0    0     kfm          -(R1m + kmf + W)   R1m * PSR
                      0    0     0             0                 0]
end

# --- A pulse's map from a spoiled state, by either numerical method -------------------------------
# Every pulse in a spoiled sequence starts with no transverse magnetization, so its effect is the
# affine map from (Mzf, Mzm) to (Mx, My, Mzf, Mzm): three columns of its propagator, from Mzf = 1,
# from Mzm = 1 (the linear part) and from zero (the offset: recovery and exchange during it), a
# static 4×3 matrix. The pulse as K samples of its amplitude, `ω1(k)` (rad/s, signed: a real
# amplitude, phase 0 or 180°), each held for τ, at the offset Δω from the free pool, the
# macromolecular pool saturated at `W(ω1)`; `r` the rates.
#
#   solver = MatrixExponential(): each segment exactly, exp(H·τ) (StaticArrays' 5×5 exponential), their product
#     in the order played: exact for the pulse as its samples (Portnoy & Stanisz's method; 3.8e-13
#     against Vern9, bench/magnetizationtransfer/mamt_ode.jl)
#   solver = an ODE solver (SciML's, the extension): the pulse as a continuous function, its samples
#     interpolated linearly (held at the ends), d/dt V = H(t)·V for the three columns at once (12
#     states), relative and absolute tolerance `tol`, the solver told to step on the samples, where
#     the interpolation has kinks (without, it stalls near 1e-10)
"""
    MatrixExponential()

QMTMAMT's RF solver by default (`solver = MatrixExponential()`): each pulse as its segments of
constant amplitude, each one exact 5×5 matrix exponential of the two-pool Bloch–McConnell
equations, their product in the order played: exact for the pulse as its samples (Portnoy &
Stanisz's method). The other is any ODE solver of SciML's (`using OrdinaryDiffEqTsit5`, then
`solver = Tsit5()`), which plays the pulse as a continuous function.
"""
struct MatrixExponential end

@inline function _pulsemap(::MatrixExponential, tol, ω1, W, K, τ, Δω, r)
    segment(k) = (w = ω1(k); exp(_twopoolgenerator(w, zero(w), Δω, W(w), r) * τ))
    G = segment(1)
    for k in 2:K
        G = segment(k) * G
    end
    return G[SOneTo(4), SVector(3, 4, 5)]
end
function _pulsemap(solver, tol, ω1, W, K, τ, Δω, r)
    function ω1at(t)                                        # the samples (segment midpoints) interpolated
        u = t / τ + 0.5                                     # sample k at u = k
        u <= 1 && return ω1(1)
        u >= K && return ω1(K)
        k = floor(Int, u)
        return (1 - (u - k)) * ω1(k) + (u - k) * ω1(k + 1)
    end
    # the three columns side by side; the third from zero, so the generator's recovery column
    # (its fifth) drives it alone
    function rhs(V, _, t)
        w = ω1at(t)
        H = _twopoolgenerator(w, zero(w), Δω, W(w), r)
        X = SMatrix{4,3}(Tuple(V))
        dX = H[SOneTo(4), SOneTo(4)] * X + hcat(zero(H[SOneTo(4), 5]), zero(H[SOneTo(4), 5]), H[SOneTo(4), 5])
        return SVector{12}(Tuple(dX))
    end
    T = eltype(_twopoolgenerator(ω1(1), zero(ω1(1)), Δω, W(ω1(1)), r))
    o, z = one(T), zero(T)
    V0 = SVector(z, z, o, z, z, z, z, o, z, z, z, z)
    kinks = K > 1 ? ((1:K) .- 0.5) .* τ : Float64[]
    return SMatrix{4,3}(Tuple(_odesolve(solver, rhs, V0, K * τ, kinks, tol)))
end

# The state after T seconds of dV/dt = f(V, nothing, t) from V0, stepping on `tstops`: the
# extension's method, for SciML's ODE algorithms (ext/EQUIPSciMLBaseExt.jl)
_odesolve(solver, f, V0, T, tstops, tol) =
    throw(ArgumentError("QMTMAMT's `solver`: MatrixExponential() (the pulses as their segments' exponentials), or an ODE " *
                        "solver of SciML's (`using OrdinaryDiffEqTsit5`, then `solver = Tsit5()`); got $(repr(solver))"))

# --- Portnoy & Stanisz's minimal approximation (MAMT) ----------------------------------------------
# The two-pool Bloch equations with no approximation but the two pools (Portnoy & Stanisz, Magn
# Reson Med 2007;58:144-155, Eqs. 1a-1d, in EQUIP's notation: A the free pool, B the
# macromolecular; their R = kmf with M0A = 1, M0B = PSR, so R·M0B = kfm), written once, as the
# generator `_twopoolgenerator` (above):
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
# Each pulse is an affine map from a spoiled state (`_pulsemap`, above): the MT pulse's on
# (Mzf, Mzm), Gzz·Mz + g; the excitation's, C·Mz + c, with the transverse magnetization at its
# end, the signal. The free recoveries the 2×2 closed form, Er = exp(A·tr), Es = exp(A·ts). The
# TR is then an affine map on (Mzf, Mzm), and the steady state its fixed point, one 2×2 solve:
#
#   Mz = (I − Es·Gzz·Er·C)⁻¹ · {Es·[Gzz·((I − Er)·M0 + Er·c) + g] + (I − Es)·M0}
#
# just before the excitation (instant: C = diag(cos α, 1), c = 0, Yarnykh's formula with Gzz = Em
# and g = (I − Em)·Mss); played TR by TR it would take 30-300 TRs (bench/magnetizationtransfer/mamt_excitation.jl).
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
    rates = (R2f = 1 / T2f, R1f, kfm, kmf, R1m, PSR)        # the generator's (above)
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
