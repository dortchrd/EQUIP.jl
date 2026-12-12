# =================================================================================================
# bench/magnetizationtransfer/mamt_gbloch.jl: the macromolecular pool's saturation by a shaped MT
# pulse, four ways, against the generalized Bloch model
#
#     julia -t 4 --project=bench/gbloch bench/magnetizationtransfer/mamt_gbloch.jl    (minutes)
#     (its environment once: julia --project=bench/gbloch -e 'using Pkg; Pkg.instantiate()')
#
# The question (the owner, 2026-11-30): QMTMAMT saturates the macromolecular pool during the MT pulse
# at W(t) = π·ω1(t)²·g(Δ), g the lineshape at the one offset Δ (Portnoy & Stanisz, MRM 2007), which
# on resonance is infinite for the super-Lorentzian; the excitation is saturated at Graham's
# spectral rate instead (Graham & Henkelman, JMRI 1997), the pulse's power spectrum averaged over
# the lineshape, ⟨W⟩ = (π/T)∫|Ω(f)|²·g(Δ + f) df, constant over the pulse. Which is right near
# resonance, and does it matter? Four treatments of the macromolecular pool, the free pool the same
# in all (its Bloch equations through the pulse, with exchange and relaxation):
#   single    W(t) = π·ω1(t)²·g(Δ)                 QMTMAMT's, Portnoy & Stanisz's
#   Graham    W = ⟨W⟩, constant over the pulse     QMTMAMT's for the excitation
#   hybrid    W(t) = π·ω1(t)²·g_eff(Δ), g_eff = ⟨W⟩/(π·mean ω1²): Graham's average, the pulse's
#             time course (proposed; the time average Graham's, the far-off-resonance limit single's)
#   gBloch    the generalized Bloch model (Assländer et al., MRM 2022; MRIgeneralizedBloch.jl, its
#             authors' package): the macromolecular pool's transverse magnetization through the
#             lineshape's Green's function, a memory integral over the pulse, solved as a delay
#             differential equation; no rate at all, so the reference for the three
# The RF the same in all: an analytic Gaussian (the stock shape, σ = T/7.434), EQUIP's segments its
# samples every 5 µs (their discretization's error about 1e-6, mamt_step.jl), gBloch's the function.
# The two models' units: EQUIP's pools M0f = 1 and PSR; the package's m0s = PSR/(1 + PSR) of the
# total and one exchange rate Rex = kmf·(1 + PSR) (kfm = Rex·m0s, kmf = Rex·(1 − m0s)); compared as
# Mzf/M0f and Mzm/M0m. White matter: PSR 0.15, kmf 20 /s, T2f 40 ms, R1f = R1m = 1 /s, T2m 12 µs.
#
# Measured 2026-11-30 (MRIgeneralizedBloch 0.11.1; its lineshape EQUIP's to 7 digits):
# 1. EQUIP's Graham rate (its spectral sum) within 1.1e-6 of the package's at 0, 150, 1000, 4000 Hz.
# 2. One MT pulse (10.24, 15, 25 ms; 500° and 1000°; 0-8 kHz), Mzm/M0m after it minus gBloch's:
#    - from 400 Hz, single within 1.1e-3 (1000°; 2e-4 at 500°), Mzf within 1e-5: QMTMAMT's form
#      holds; the hybrid the same; Graham's constant rate off by 0.005-0.03 (worst at 1000°: the
#      saturation's time course matters for strong pulses, which ω1(t)² follows and a constant
#      rate does not), Mzf by up to 0.004.
#    - at 150 Hz and under, all three off by 0.02-0.09 (the macromolecular pool's memory, spins
#      near the magic angle with a long T2, which no rate has; the hybrid no better than single);
#      at 0 Hz single infinite (NaN: QMTMAMT's guard), Graham and hybrid finite but 0.03-0.10 off.
# 3, 4. Whole protocols (gBloch to 4 kHz, single's map above; QMTMAMT's signal reproduced within
#    1e-8), the largest |δS| against gBloch's in σ (reference image SNR 100), and PSR (kmf) fitted
#    to gBloch's signals, to first order:
#      the lab's (1-16 kHz)          single 0.01 σ, +0.01% (kmf −0.1%); Graham 0.93 σ, +1.7% (−12%); hybrid as single
#      Battiston's (400 Hz-20 kHz)   single 0.01 σ, +0.03% (−0.1%);     Graham 0.78 σ, +2.9% (−8.7%); hybrid as single
#      Sled & Pike 1 (234 Hz-80 kHz) single 0.10 σ, +0.22% (−0.5%);    Graham 0.47 σ, +1.0% (−4.6%); hybrid 0.03 σ, +0.02%
#    So QMTMAMT's single-frequency form is what gBloch gives for these protocols, to 0.1 σ and PSR
#    to 0.22% (0.06 SD); the hybrid would gain at most 0.07 σ at 234-318 Hz; a constant rate costs
#    up to 0.9 σ and kmf 5-12%.
# The cost of one 25-ms pulse map (1 kHz, one thread): EQUIP's segments 0.54 ms at 5 µs, 0.011 ms
# at 71 (mamtsegments); gBloch 2.4 s (three solves: 4400× and 216,000×), minutes at 16 kHz, its
# memory integral over the whole pulse at every step; Graham's spectral sum 0.85 s a pulse and
# tissue (a table, if it were used in a fit).
# 5. The excitation (the default 1-ms Hann sinc, 5-30°, B0 0-300 Hz; the owner: "have you measured
#    this for the excitation pulse against generalized Bloch"), against gBloch:
#    - QMTMAMT's Graham constant rate: Mzm within 1e-6 (5°), 8e-6 (10°), 9e-5 (20°), 4e-4 (30°),
#      |Mxy| within 1.4e-5; in whole protocols (the MT pulse the same in all) within 0.01 σ, PSR
#      within 0.05%. The constant rate's trouble with MT pulses (exchange and recovery over 10-25
#      ms) does not arise in a weak 1-ms pulse. The hybrid the same.
#    - single-frequency π·ω1²·g(−B0) (off resonance only): Mzm 3e-4 to 2.5e-2 off; protocols 0.6-1.8 σ,
#      PSR +1.2 to +6.0%: on resonance the spectral average is needed.
#    - none (no saturation by the excitation): Mzm 1.3e-3 to 4.7e-2; protocols 2.2-4.6 σ, PSR −2.1
#      to −12% (0.27-1.3 SD), T2f up to 0.7 SD: the excitation's saturation matters, so QMTMAMT
#      plays it.
#    - instant (`instant = true`): |Mxy| 1.3% high (2% at 300 Hz), Mzm up to 1.1e-3. The played
#      pulse's free pool decays with T2f while it is being tipped (and off resonance dephases); a
#      scale common to every image at one flip angle, so M0f takes it: protocols 1.1-1.3 σ in the
#      signals, M0f −1.5 to −2.0 SD, PSR +0.05 to +0.22% (0.01-0.02 SD), kmf and T2m 0.00, T2f
#      ≤ 0.05 SD. Fine for all but M0f, as mamt_step.jl found (M0f 3.7 SD, PSR 0.035 SD at SNR
#      800). (The first run, 2026-11-30, reported PSR −1.2 to −3.7%: this bench's error, the instant
#      map's 1 ms of TR left without recovery, where QMTMAMT gives it to the recovery; fixed, the
#      owner having doubted the size: "I'm surprised we see that big of a diff for the free pool".)
# 6. Pulses in between (the owner: "what about pulses in between", "we often are not exactly on
#    resonance bc of B0 variation"): Gaussians of 0.5-20 ms at 30°, 180°, 600° (B1rms 0.1-113 µT),
#    offsets 0-4 kHz dense below 300 Hz; Mzm/M0m after one pulse, each form minus gBloch (162 cases,
#    105 s on 4 threads). Three regimes:
#    - weak pulses (30°, any duration, any offset, the B0 band included): Graham and the hybrid
#      within 7e-4 (0.5 ms), 2e-4 (1 ms), 1e-4 from 2 ms; single fails near resonance when short
#      (−0.05 at 0.5 ms and 50 Hz, −0.02 at 1 ms, −0.007 at 2 ms), fine from 5 ms. QMTMAMT's
#      excitation is in this regime.
#    - long pulses (5-20 ms, B1rms ≤ 11 µT) from about 200-300 Hz off resonance: single within 2e-3
#      from 10 ms (5 ms, 600°: up to 0.017 at 300-500 Hz), the hybrid about the same, Graham
#      0.003-0.03 off. QMTMAMT's MT pulses are in this regime.
#    - strong pulses within about 100 Hz of resonance, or short and intense ones (≤ 2 ms at B1rms
#      ≳ 8 µT: 180° in 1 ms, 17 µT): no rate form holds, errors 0.03-0.25 in Mzm (Graham +0.13 for a
#      1-ms 180° on resonance: Mzm 0.28 against gBloch's 0.15). Only gBloch.
#    The hybrid is never much worse than the better of the other two (best of the three for weak
#    pulses on resonance and for moderate long pulses near it, e.g. 5 ms 180° within 100 Hz: 0.013
#    against single's 0.016 and Graham's 0.018), but where the two validated choices apply it
#    gains nothing measurable.
# 7. SIR's inversion (the owner: "what would gBloch give us for a SIR inversion pulse, the 1
#    millisecond block pulse? our approximation is 0.83"): Sm after blockpulse(180, 1e-3) from
#    equilibrium (28 s). With the Gaussian lineshape the rate holds: gBloch 0.832 against
#    saturationefficiency's 0.831 at T2m 15 µs (0.906-0.781 over 8-20 µs, within 0.002; B0 0-300
#    Hz no matter). With the super-Lorentzian gBloch's Sm is about half: 0.46 at 12 µs, 0.39 at 15
#    µs (0.58-0.29 over 8-20 µs; white matter's exchange during the 1 ms another −0.01), so 3-4×
#    the saturation 1 − Sm. Graham's spectral rate 0.02-0.07 above gBloch's on resonance (the
#    pool's memory, at 180°); the single-frequency rate infinite there, within 0.04 at 100-300 Hz.
#    So here the lineshape matters, not the rate: the block's spectrum (main lobe ±1 kHz) sits on
#    the super-Lorentzian's cusp, which the Gaussian lacks (gBloch's effective g about 5× the
#    Gaussian's g(0) at the same T2m). B1 moves it more too: 0.62 to 0.30 over B1 0.8-1.2 at 12 µs
#    (the Gaussian's 0.91 to 0.81). The 4-point SIR fitted as designed (Sm 0.83, kmf 12.5) to
#    noise-free data made with Sm 0.45 or 0.38: PSR −23 to −28% (SIR_WM_I and II), R1f, Sf, M0f
#    unmoved: PSR goes as 1/(Sf − Sm). Which lineshape tissue has on resonance is the open
#    question: the super-Lorentzian is established off resonance, and infinite on it (an
#    idealization; gBloch is finite with it, the pulse's duration cutting the memory).
# =================================================================================================

using EQUIP, MRIgeneralizedBloch, DelayDiffEq, OrdinaryDiffEq, QuadGK, StaticArrays, Printf, Statistics, LinearAlgebra
using EQUIP: jacobian, RFPulse, saturationefficiency, superlorentzian
using EQUIP: _playedpulse, _PowerSpectrum, _grahamrate, _blochmcconnell

const WM = (PSR = 0.15, kmf = 20.0, T2f = 0.04, R1f = 1.0, R1m = 1.0, T2m = 12e-6)
const T2M = WM.T2m
rates(tis) = (R2f = 1 / tis.T2f, R1f = tis.R1f, kfm = tis.kmf * tis.PSR, kmf = tis.kmf, R1m = tis.R1m, PSR = tis.PSR)
const PARTS = get(ENV, "PARTS", "1234")

# the RF: a Gaussian of duration T and flip angle θ (rad), the function and its 5-µs samples
function gaussianrf(T, θ)
    σ = T / 7.434
    env(t) = exp(-(t - T / 2)^2 / (2σ^2))
    A = θ / quadgk(env, 0, T)[1]
    K = round(Int, T / 5e-6)
    τ = T / K
    a = [A * env((k - 0.5) * τ) for k in 1:K]
    for k in 1:K÷2                                       # exactly symmetric: the mirrored product
        a[K+1-k] = a[k]
    end
    return (ω1 = t -> A * env(t), a = a, τ = τ, K = K, T = T)
end
# Graham's mean rate for it (EQUIP's sum), and g_eff
grahamW(rf, Δ) = _grahamrate(_PowerSpectrum(RFPulse(rad2deg.(rf.a .* rf.τ), zeros(rf.K), rf.T)), superlorentzian, T2M, Δ)

# The pulse's map from a spoiled state, (Mzf, Mzm, 1) → (Mzf, Mzm), in EQUIP's units, each way
function equipmap(rf, Δ, how; tis = WM)
    Wbar = how === :single ? 0.0 : grahamW(rf, Δ)
    W = how === :single ? (w -> π * w^2 * superlorentzian(T2M, Δ)) :
        how === :graham ? (_ -> Wbar) :
        (w -> π * w^2 * Wbar / (π * mean(abs2, rf.a)))       # :hybrid
    G = _playedpulse(Val(:piecewise), 0.0, k -> rf.a[k], W, rf.K, rf.τ, 2π * Δ, rates(tis), true)
    return SMatrix{2,3}(G[3, 1], G[4, 1], G[3, 2], G[4, 2], G[3, 3], G[4, 3])
end
const GREENS = Dict{Float64,Any}()
function gblochmap(rf, Δ; tol = 1e-7, tis = WM)
    G = get!(() -> interpolate_greens_function(greens_superlorentzian, 0, rf.T / T2M), GREENS, rf.T)
    mfun(p, t; idxs = nothing) = typeof(idxs) <: Real ? 0.0 : zeros(5)
    M0S, REX = tis.PSR / (1 + tis.PSR), tis.kmf * (1 + tis.PSR)
    p = (rf.ω1, 1.0, 2π * Δ, M0S, tis.R1f, 1 / tis.T2f, REX, tis.R1m, T2M, G)
    final(zf, zs) = (sol = solve(DDEProblem(apply_hamiltonian_gbloch!, [0.0, 0, zf, zs, 1], mfun, (0.0, rf.T), p),
                                 MethodOfSteps(Tsit5()); reltol = tol, abstol = tol, save_everystep = false);
                     sol.u[end][3:4])
    # affine in the starting state: columns from Mzf, Mzm alone, the offset from zero; the package's
    # units (free pool 1 − m0s at equilibrium) to EQUIP's (1), for what goes in and what comes out
    s = 1 - M0S
    c = final(0.0, 0.0)
    f = (final(s, 0.0) .- c) ./ s
    m = (final(0.0, s) .- c) ./ s
    return SMatrix{2,3}(f[1], f[2], m[1], m[2], c[1] / s, c[2] / s)
end
afterpulse(G) = G * SVector(1.0, WM.PSR, 1.0) ./ SVector(1.0, WM.PSR)    # from equilibrium: Mzf/M0f, Mzm/M0m

if occursin('1', PARTS)
println("== 1. Graham's mean rate ⟨W⟩ (1/s), EQUIP's sum against the package's (a 10.24-ms Gaussian, 500°)")
rf1 = gaussianrf(10.24e-3, deg2rad(500))
for Δ in (0.0, 150.0, 1e3, 4e3)
    wp = graham_saturation_rate_spectral(ω0 -> lineshape_superlorentzian(ω0, T2M), rf1.ω1, rf1.T, 2π * Δ)
    @printf("   %6.0f Hz: EQUIP %.6e, package %.6e, relative %.1e\n", Δ, grahamW(rf1, Δ), wp, grahamW(rf1, Δ) / wp - 1)
end
end

if occursin('2', PARTS)
println("\n== 2. one MT pulse from equilibrium: Mzm/M0m (and Mzf/M0f) after it; the three rate forms minus gBloch")
offsets = (0.0, 50.0, 150.0, 400.0, 1e3, 2e3, 4e3, 8e3)
times = Dict(:equip => 0.0, :gbloch => 0.0, :ne => 0, :ng => 0)
gbloch1 = Dict{Any,Any}()
for (T, flip) in ((10.24e-3, 500), (10.24e-3, 1000), (15e-3, 500), (15e-3, 1000), (25e-3, 500), (25e-3, 1000))
    local rf = gaussianrf(T, deg2rad(flip))
    @printf("   %.2f ms, %4d°:  Δ (Hz)   gBloch Mzm  Mzf       single − gBloch  Mzm      Mzf     Graham − gBloch  Mzm      Mzf     hybrid − gBloch  Mzm      Mzf\n", 1e3T, flip)
    for Δ in offsets
        tg = @elapsed (zg = afterpulse(gblochmap(rf, Δ)))
        times[:gbloch] += tg; times[:ng] += 1
        gbloch1[(T, flip, Δ)] = zg
        z = Dict{Symbol,Any}()
        for how in (:single, :graham, :hybrid)
            te = @elapsed (z[how] = afterpulse(equipmap(rf, Δ, how)))
            times[:equip] += te; times[:ne] += 1
        end
        @printf("            %6.0f   %8.5f  %8.5f   %s   %s   %s\n", Δ, zg[2], zg[1],
                join((@sprintf("%+9.5f %+8.5f", (z[h] .- zg)[2], (z[h] .- zg)[1]) for h in (:single,)), ""),
                join((@sprintf("%+9.5f %+8.5f", (z[h] .- zg)[2], (z[h] .- zg)[1]) for h in (:graham,)), ""),
                join((@sprintf("%+9.5f %+8.5f", (z[h] .- zg)[2], (z[h] .- zg)[1]) for h in (:hybrid,)), ""))
        flush(stdout)
    end
end
@printf("   time a pulse map: EQUIP's segments %.1f ms (5 µs, the three rate forms alike, Graham's sum included), gBloch %.1f s (three solves)\n",
        1e3 * times[:equip] / times[:ne], times[:gbloch] / times[:ng])
end

# --- 3, 4: whole protocols. Each image's MT pulse map four ways in EQUIP's own sequence (the played
# excitation, relaxation, spoiling, the steady state, as QMTMAMT's signal!); the reference image
# (no MT pulse) the same in all. The signals against gBloch's in units of the noise (the reference
# image's SNR 100), and what fitting gBloch's signals with each rate form does to the parameters,
# to first order, δθ ≈ (JᵀJ)⁻¹Jᵀ·δS (QMTMAMT's Jacobian; mamt_step.jl checked this against fits).
# Offsets above 4 kHz take the single-frequency map for gBloch too (part 2: within 1.1e-3 of it in
# Mzm at 4 and 8 kHz, 1e-5 in Mzf): a gBloch solve's memory integral spans the pulse at every step,
# so a 25-ms pulse at 16 kHz took minutes (one thread: none of the lab's 30 done in 21 minutes).
# The gBloch solves run on the threads, an image each. The tissue white matter, R1f from R1obs = 1
# through QMTMAMT's tie, as a fit has it.
# Te: the excitation's time in the TR, which its map holds (an instant excitation's map holds none:
# Te = 0 gives the whole TR to the recovery, as QMTMAMT with `instant = true` does)
function steadysignals(m, q, maps; xmap = nothing, Te = sum(m.excitation.duration))   # xmap: the excitation's map in place of QMTMAMT's (part 5)
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = q
    kfm = kmf * PSR
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))
    M0 = SVector(1.0, PSR)
    r = (R2f = 1 / T2f, R1f, kfm, kmf, R1m, PSR)
    W̄ = m.graham(T2m, -B0)
    return map(eachindex(m.offset)) do j
        X = xmap === nothing ? EQUIP._excitationmap(m.excitation, m, m.FA[j], B1, B0, W̄, r) : xmap
        Er, Es = EQUIP._recovery(A, M0, m.TR[j] - Te - m.tm[j] - m.ts[j]), EQUIP._recovery(A, M0, m.ts[j])
        G = EQUIP._affine(maps[j][:, SVector(1, 2)], maps[j][:, 3])
        z = EQUIP._steadystate(Es * G * Er * EQUIP._spoil(X))
        M0f * EQUIP._transverse(X * SVector(z[1], z[2], 1.0))
    end
end
if occursin('3', PARTS)
    protocols = [(name = "the lab's", T = 25e-3, offsets = [1e3, 2e3, 4e3, 8e3, 16e3], flips = [500, 1000], ts = 0.003, TR = 0.050, FA = 10),
                 (name = "Battiston et al.'s, as SPGR", T = 15e-3, offsets = [400.0, 768, 1474, 2828, 5429, 10420, 20000], flips = [601, 1100],
                  ts = 0.002, TR = 0.025, FA = 7),
                 (name = "Sled & Pike's protocol 1", T = 10.24e-3, offsets = exp.(range(log(234), log(80e3); length = 20)), flips = [142, 710],
                  ts = 0.002, TR = 0.025, FA = 7)]
    println("\n== 3, 4. whole protocols, white matter: the signals against gBloch's (σ: the reference image's SNR 100), and PSR fitted to gBloch's")
    for p in protocols
        n = length(p.offsets)
        m = QMTMAMT(; offset = [repeat(p.offsets, length(p.flips)); 0.0], mtflip = [repeat(p.flips; inner = n); 0],
                    mtpulse = gaussianpulse(1, p.T; raster = 5e-6), ts = p.ts, TR = p.TR, FA = p.FA)
        θ = merge(nominal(m), (PSR = WM.PSR, kmf = WM.kmf, T2f = WM.T2f, T2m = WM.T2m, M0f = 1.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0))
        q = EQUIP.resolve(m, θ)
        tis = (PSR = q.PSR, kmf = q.kmf, T2f = q.T2f, R1f = q.R1f, R1m = q.R1m, T2m = q.T2m)
        maps = Dict(h => Vector{SMatrix{2,3,Float64,6}}(undef, length(m.offset)) for h in (:single, :graham, :hybrid, :gbloch))
        t0 = time()
        GREENS[p.T] = get(GREENS, p.T, interpolate_greens_function(greens_superlorentzian, 0, p.T / T2M))   # before the threads
        for j in eachindex(m.offset)
            rf = gaussianrf(p.T, deg2rad(m.B1e[j] == 0 ? 0.0 : (j <= length(m.offset) - 1 ? p.flips[cld(j, n)] : 0)))
            if iszero(m.B1e[j])
                G0 = equipmap(rf, 1e3, :single; tis)                     # no MT pulse (zero amplitude; any offset but 0, where g is infinite): relaxation alone, all alike
                for h in keys(maps); maps[h][j] = G0; end
                continue
            end
            for h in (:single, :graham, :hybrid)
                maps[h][j] = equipmap(rf, m.offset[j], h; tis)
            end
            maps[:gbloch][j] = maps[:single][j]                       # replaced below at 4 kHz and under
        end
        low = [j for j in eachindex(m.offset) if !iszero(m.B1e[j]) && m.offset[j] <= 4e3]
        Threads.@threads for j in low
            maps[:gbloch][j] = gblochmap(gaussianrf(p.T, deg2rad(p.flips[cld(j, n)])), m.offset[j]; tis)
        end
        S = Dict(h => steadysignals(m, q, maps[h]) for h in keys(maps))
        check = maximum(abs.(S[:single] .- signal(m, θ)) ./ abs.(signal(m, θ)))
        σ = S[:single][end] / 100
        J = jacobian(m, θ; R1obs = 1.0, B1 = 1.0, B0 = 0.0)
        Am = Symmetric(J' * J)
        sdPSR = σ * sqrt(inv(Am)[1, 1])
        @printf("\n   %s (%d MT images, %.2f-ms Gaussian, TR %.0f ms; gBloch maps in %.0f s; QMTMAMT's signal reproduced within %.1e):\n",
                p.name, count(!iszero, m.B1e), 1e3p.T, 1e3p.TR, time() - t0, check)
        for h in (:single, :graham, :hybrid)
            d = S[:gbloch] .- S[h]
            j = argmax(abs.(d))
            δ = Am \ (J' * d)
            @printf("     %-7s − gBloch: largest |δS| %.2f σ (at %.0f Hz, %d°);  PSR fitted to gBloch's: %+.2f%% (%+.2f SD), kmf %+.1f%%\n",
                    h, abs(d[j]) / σ, m.offset[j], j < length(m.offset) ? p.flips[cld(j, n)] : 0, 100δ[1] / q.PSR, δ[1] / sdPSR, 100δ[2] / q.kmf)
        end
        flush(stdout)
    end
end

# --- the cost of each: one pulse map (from a spoiled state, three columns), one thread
if occursin('4', PARTS)
    rf = gaussianrf(25e-3, deg2rad(500))
    best(f, n = 5) = (f(); minimum(@elapsed(f()) for _ in 1:n))
    Wsingle = w -> π * w^2 * superlorentzian(T2M, 1e3)
    seg(K) = (a = EQUIP._resegmented(RFPulse(rad2deg.(rf.a .* rf.τ), zeros(rf.K), rf.T), K);
              ω = deg2rad.(a.flip .* cosd.(a.phase)) ./ a.duration[1];
              () -> _playedpulse(Val(:piecewise), 0.0, k -> ω[k], Wsingle, K, rf.T / K, 2π * 1e3, rates(WM), true))
    t5, t71 = best(seg(5000)), best(seg(71))
    tg = best(() -> grahamW(rf, 1e3), 2)
    tb = best(() -> gblochmap(rf, 1e3), 1)
    @printf("\n== the cost of one 25-ms MT pulse's map at 1 kHz, one thread: EQUIP's segments %.2f ms at 5 µs (5000), %.3f ms at 71 (mamtsegments);\n", 1e3t5, 1e3t71)
    @printf("   Graham's mean rate (the spectral sum, once a pulse and tissue) %.1f ms; gBloch %.1f s (its three solves): %.0f× the 5-µs segments, %.0f× the 71\n",
            1e3tg, tb, tb / t5, tb / t71)
end

# --- 5: the excitation. QMTMAMT saturates the macromolecular pool through its played excitation at
# Graham's constant rate s²·⟨W⟩ (rf.jl: the excitation's power spectrum against the lineshape,
# its singularity subtracted, tabulated in T2m and −B0); is that right? The default 1-ms Hann sinc
# (tbw 4), at 5-30°, B0 0-300 Hz (its offset −B0: on resonance at 0), its macromolecular pool:
#   graham    QMTMAMT's: the free pool played, the macromolecular pool at s²·⟨W⟩ throughout
#   instant   QMTMAMT's `instant = true`: an instant rotation, Sm = exp(−s²·⟨W⟩·Te)
#   hybrid    the free pool played, π·ω1(t)²·g_eff, g_eff = s²·⟨W⟩/(π·mean ω1²)
#   single    π·ω1(t)²·g(−B0) (finite only off resonance)
#   none      `excitation = nothing`: the free pool alone, instantly (the size of the whole effect)
#   gBloch    the reference
# The RF the same: an analytic Hann sinc, EQUIP's samples every 2.5 µs; the sequence's timing the
# same for all (the 1-ms excitation inside TR).
if occursin('5', PARTS)
    Te, tbw = 1e-3, 4
    envx(t) = sinc(tbw * (t - Te / 2) / Te) * 0.5 * (1 - cos(2π * t / Te))
    ex = sincpulse(1, Te; tbw, hann = true, raster = 2.5e-6)           # its samples (EQUIP's), 400
    netx = sum(ex.flip .* cosd.(ex.phase))
    function excmaps(mm, q, fa, B0)                                     # each method's 4×3 map (Mx, My, Mzf, Mzm)
        r = rates(q)
        W̄ = mm.graham(q.T2m, -B0)
        s = fa / netx
        ω = s .* deg2rad.(ex.flip .* cosd.(ex.phase)) ./ ex.duration[1]
        K, τ = length(ω), ex.duration[1]
        W0 = s^2 * W̄
        geff = W0 / (π * mean(abs2, ω))
        maps = Dict{Symbol,Any}()
        maps[:graham] = EQUIP._excitationmap(ex, mm, fa, 1.0, B0, W̄, r)
        maps[:instant] = EQUIP._excitationmap(EQUIP._InstantPulse(ex), mm, fa, 1.0, B0, W̄, r)
        maps[:none] = EQUIP._excitationmap(nothing, mm, fa, 1.0, B0, W̄, r)
        maps[:hybrid] = _playedpulse(Val(:piecewise), 0.0, k -> ω[k], w -> π * w^2 * geff, K, τ, -2π * B0, r, true)
        maps[:single] = iszero(B0) ? nothing :
                        _playedpulse(Val(:piecewise), 0.0, k -> ω[k], w -> π * w^2 * superlorentzian(q.T2m, -B0), K, τ, -2π * B0, r, true)
        # gBloch, three solves (affine in the starting state), the package's units to EQUIP's
        A = deg2rad(fa) / quadgk(envx, 0, Te)[1]
        G = get!(() -> interpolate_greens_function(greens_superlorentzian, 0, Te / T2M), GREENS, Te)
        M0S, REX = q.PSR / (1 + q.PSR), q.kmf * (1 + q.PSR)
        mfun(p, t; idxs = nothing) = typeof(idxs) <: Real ? 0.0 : zeros(5)
        p = (t -> A * envx(t), 1.0, -2π * B0, M0S, q.R1f, 1 / q.T2f, REX, q.R1m, q.T2m, G)
        final(zf, zs) = (sol = solve(DDEProblem(apply_hamiltonian_gbloch!, [0.0, 0, zf, zs, 1], mfun, (0.0, Te), p),
                                     MethodOfSteps(Tsit5()); reltol = 1e-8, abstol = 1e-8, save_everystep = false); sol.u[end][1:4])
        sc = 1 - M0S
        c = final(0.0, 0.0)
        cf, cm = (final(sc, 0.0) .- c) ./ sc, (final(0.0, sc) .- c) ./ sc
        maps[:gbloch] = SMatrix{4,3}(cf..., cm..., (c ./ sc)...)
        return maps
    end
    mx = QMTMAMT(; offset = [2e3, 0.0], mtflip = [500, 0], mtpulse = gaussianpulse(1, 12e-3), ts = 0.002, TR = 0.030, FA = 10, excitation = ex)
    θx = merge(nominal(mx), (PSR = WM.PSR, kmf = WM.kmf, T2f = WM.T2f, T2m = WM.T2m, M0f = 1.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0))
    qx = EQUIP.resolve(mx, θx)
    println("\n== 5. the excitation (1-ms Hann sinc) from equilibrium: |Mxy| after it relative to gBloch's, and Mzm/M0m minus gBloch's")
    println("   flip   B0 (Hz)  gBloch |Mxy|  Mzm/M0m   graham: |Mxy|  Mzm      instant: |Mxy|  Mzm     hybrid: |Mxy|  Mzm      single: |Mxy|  Mzm      none: Mzm")
    for fa in (5.0, 10.0, 20.0, 30.0), B0 in (0.0, 100.0, 300.0)
        mp = excmaps(mx, qx, fa, B0)
        z0 = SVector(1.0, qx.PSR, 1.0)
        out(X) = (v = X * z0; (hypot(v[1], v[2]), v[4] / qx.PSR))
        g = out(mp[:gbloch])
        d(h) = mp[h] === nothing ? "      —        —   " : (o = out(mp[h]); @sprintf("%+9.1e %+8.1e", o[1] / g[1] - 1, o[2] - g[2]))
        @printf("   %4.0f°  %5.0f     %.6f    %.6f   %s   %s   %s   %s   %+8.1e\n", fa, B0, g[1], g[2], d(:graham), d(:instant), d(:hybrid), d(:single),
                out(mp[:none])[2] - g[2])
        flush(stdout)
    end
    # whole protocols: each method's excitation in the sequence, the MT pulse the same (single) in all
    println("\n   whole protocols (the MT pulse the same in all): the largest |δS| against gBloch's excitation (σ: reference SNR 100), PSR fitted to gBloch's")
    for (name, T, offs, flips, ts, TR, FA) in (("the lab's, 10°", 25e-3, [1e3, 2e3, 4e3, 8e3, 16e3], [500, 1000], 0.003, 0.050, 10),
                                               ("Battiston's, 7°", 15e-3, [400.0, 768, 1474, 2828, 5429, 10420, 20000], [601, 1100], 0.002, 0.025, 7),
                                               ("Battiston's at 20°", 15e-3, [400.0, 768, 1474, 2828, 5429, 10420, 20000], [601, 1100], 0.002, 0.025, 20))
        n = length(offs)
        m = QMTMAMT(; offset = [repeat(offs, length(flips)); 0.0], mtflip = [repeat(flips; inner = n); 0], mtpulse = gaussianpulse(1, T; raster = 5e-6),
                    ts, TR, FA, excitation = ex)
        for B0 in (0.0, 100.0)
            θ = merge(nominal(m), (PSR = WM.PSR, kmf = WM.kmf, T2f = WM.T2f, T2m = WM.T2m, M0f = 1.0, R1obs = 1.0, B1 = 1.0, B0 = B0))
            q = EQUIP.resolve(m, θ)
            tis = (PSR = q.PSR, kmf = q.kmf, T2f = q.T2f, R1f = q.R1f, R1m = q.R1m, T2m = q.T2m)
            mts = [iszero(m.B1e[j]) ? equipmap(gaussianrf(T, 0.0), 1e3, :single; tis) :
                   equipmap(gaussianrf(T, deg2rad(flips[cld(j, n)])), m.offset[j] - B0, :single; tis) for j in eachindex(m.offset)]
            mp = excmaps(m, q, FA, B0)
            # an instant excitation's map holds no time: its TR's recovery the whole TR, as QMTMAMT's own
            S = Dict(h => steadysignals(m, q, mts; xmap = X, Te = h in (:instant, :none) ? 0.0 : Te) for (h, X) in mp if X !== nothing)
            σ = S[:gbloch][end] / 100
            J = jacobian(m, θ; R1obs = 1.0, B1 = 1.0, B0 = B0)
            Am = Symmetric(J' * J)
            sd = σ .* sqrt.(diag(inv(Am)))                          # PSR, kmf, T2f, T2m, M0f
            line = String[]
            for h in (:graham, :instant, :hybrid, :single, :none)
                haskey(S, h) || (push!(line, @sprintf("%-8s —", h)); continue)
                dS = S[:gbloch] .- S[h]
                δ = Am \ (J' * dS)
                push!(line, @sprintf("%-8s %.2f σ, PSR %+.2f%% (%+.2f SD), kmf %+.2f, T2f %+.2f, T2m %+.2f, M0f %+.2f SD", h, maximum(abs, dS) / σ,
                                     100δ[1] / q.PSR, δ[1] / sd[1], δ[2] / sd[2], δ[3] / sd[3], δ[4] / sd[4], δ[5] / sd[5]))
            end
            @printf("   %-20s B0 %3.0f Hz:  %s\n", name, B0, join(line, ";  "))
            flush(stdout)
        end
    end
end

# --- 6: pulses in between (the owner: "what about pulses in between", "we often are not exactly on
# resonance bc of B0 variation"). The MT pulses (10-25 ms, strong, ≥ 400 Hz) want the instantaneous
# rate, the excitation (1 ms, weak, on resonance) the constant one; in between? Gaussians of
# 0.5-20 ms at 30°, 180° and 600° (their rms B1 printed), offsets 0-4 kHz, dense below 300 Hz,
# where B0 alone puts an excitation or a near-resonance pulse. Mzm/M0m after one pulse from
# equilibrium (one gBloch solve each), each rate form minus gBloch.
function gblochfrom(rf, Δ; tol = 1e-7, tis = WM)
    G = GREENS[rf.T]
    mfun(p, t; idxs = nothing) = typeof(idxs) <: Real ? 0.0 : zeros(5)
    M0S, REX = tis.PSR / (1 + tis.PSR), tis.kmf * (1 + tis.PSR)
    p = (rf.ω1, 1.0, 2π * Δ, M0S, tis.R1f, 1 / tis.T2f, REX, tis.R1m, T2M, G)
    sol = solve(DDEProblem(apply_hamiltonian_gbloch!, [0.0, 0, 1 - M0S, M0S, 1], mfun, (0.0, rf.T), p), MethodOfSteps(Tsit5());
                reltol = tol, abstol = tol, save_everystep = false)
    return sol.u[end][4] / M0S
end
if occursin('6', PARTS)
    Ts, flips6 = (0.5e-3, 1e-3, 2e-3, 5e-3, 10e-3, 20e-3), (30, 180, 600)
    Δs = (0.0, 50.0, 100.0, 200.0, 300.0, 500.0, 1e3, 1.5e3, 4e3)
    for T in Ts
        haskey(GREENS, T) || (GREENS[T] = interpolate_greens_function(greens_superlorentzian, 0, T / T2M))
    end
    cases = [(T, f, Δ) for T in Ts for f in flips6 for Δ in Δs]
    res = Vector{NTuple{4,Float64}}(undef, length(cases))
    t6 = @elapsed Threads.@threads for i in eachindex(cases)
        T, f, Δ = cases[i]
        rf = gaussianrf(T, deg2rad(f))
        g = gblochfrom(rf, Δ)
        e(h) = (h === :single && iszero(Δ)) ? NaN : afterpulse(equipmap(rf, Δ, h))[2] - g
        res[i] = (g, e(:single), e(:graham), e(:hybrid))
    end
    γ = 2π * 42.577478518e6
    rows = [(T, f) for T in Ts for f in flips6]
    for (k, title) in ((1, "gBloch's Mzm/M0m"), (2, "single − gBloch"), (3, "Graham (constant) − gBloch"), (4, "hybrid − gBloch"))
        println("\n== 6. pulses in between: $title, after one Gaussian pulse from equilibrium")
        println("   T (ms)  flip  B1rms (µT)  ", join((@sprintf("%9.0f", Δ) for Δ in Δs), ""), "   Hz")
        for (T, f) in rows
            rf = gaussianrf(T, deg2rad(f))
            b1 = 1e6 * sqrt(mean(abs2, rf.a)) / γ
            vals = [res[findfirst(c -> c == (T, f, Δ), cases)][k] for Δ in Δs]
            @printf("   %5.1f  %4d°  %8.1f    %s\n", 1e3T, f, b1, join((isnan(v) ? "        —" : k == 1 ? @sprintf("%9.4f", v) : @sprintf("%+9.4f", v) for v in vals), ""))
        end
    end
    @printf("\n   (%d cases in %.0f s on %d threads)\n", length(cases), t6, Threads.nthreads())
end

# --- 7: SIR's inversion pulse (the owner: "what would gBloch give us for a SIR inversion pulse, the
# 1 millisecond block pulse? our approximation is 0.83"). Sm = Mzm/M0m after blockpulse(180, 1e-3)
# from equilibrium, against QMTSIR's `saturationefficiency` (the single-frequency rate with the
# Gaussian lineshape, relaxation and exchange neglected: 0.831 at T2m = 15 µs, Dortch 2018's 0.83):
#   rate G      saturationefficiency, the Gaussian lineshape (QMTSIR's)
#   gBloch G    gBloch with the Gaussian lineshape: the same lineshape, so whether its rate holds
#   rate SL     the single-frequency rate with the super-Lorentzian (infinite on resonance: Sm 0)
#   Graham SL   exp(−⟨W⟩·T), the block's power spectrum over the super-Lorentzian (= the hybrid, a
#               block's ω1 being constant)
#   gBloch SL   gBloch with the super-Lorentzian, tissue's lineshape
# each the pool alone (no exchange or relaxation, as the formulas), and gBloch SL with white
# matter's exchange and relaxation (+ex).
if occursin('7', PARTS)
    Tb = 1e-3
    blk = blockpulse(180, Tb)
    spb = _PowerSpectrum(blk)
    T2ms = (8e-6, 10e-6, 12e-6, 15e-6, 20e-6)
    Gsl = interpolate_greens_function(greens_superlorentzian, 0, Tb / minimum(T2ms))
    function gblochsm(T2m, Δ, G; B1 = 1.0, pool = true)
        tis = pool ? (PSR = WM.PSR, kmf = 0.0, T2f = WM.T2f, R1f = 0.0, R1m = 0.0) : WM
        M0S, REX = tis.PSR / (1 + tis.PSR), tis.kmf * (1 + tis.PSR)
        mfun(p, t; idxs = nothing) = typeof(idxs) <: Real ? 0.0 : zeros(5)
        p = (t -> π / Tb, B1, 2π * Δ, M0S, tis.R1f, 1 / tis.T2f, REX, tis.R1m, T2m, G)
        sol = solve(DDEProblem(apply_hamiltonian_gbloch!, [0.0, 0, 1 - M0S, M0S, 1], mfun, (0.0, Tb), p), MethodOfSteps(Tsit5());
                    reltol = 1e-9, abstol = 1e-9, save_everystep = false)
        return sol.u[end][4] / M0S
    end
    # the units checked where both must agree, a weak block (B1 0.1: 18°), the Gaussian lineshape
    @printf("\n== 7. SIR's 1-ms block inversion: Sm = Mzm/M0m after it\n   check, B1 0.1 (18°), T2m 15 µs: rate G %.8f, gBloch G %.8f\n",
            saturationefficiency(blk, 15e-6; B1 = 0.1), gblochsm(15e-6, 0.0, greens_gaussian; B1 = 0.1))
    println("   T2m (µs)  B0 (Hz)   rate G   gBloch G    rate SL  Graham SL  gBloch SL  gBloch SL+ex")
    for T2m in T2ms, Δ in (0.0, 100.0, 300.0)
        rsl = iszero(Δ) ? 0.0 : saturationefficiency(blk, T2m; Δ, lineshape = superlorentzian)
        @printf("   %5.0f     %5.0f     %.3f    %.3f      %.3f    %.3f      %.3f      %.3f\n", 1e6T2m, Δ,
                saturationefficiency(blk, T2m; Δ), gblochsm(T2m, Δ, greens_gaussian), rsl,
                exp(-_grahamrate(spb, superlorentzian, T2m, Δ) * Tb), gblochsm(T2m, Δ, Gsl), gblochsm(T2m, Δ, Gsl; pool = false))
        flush(stdout)
    end
    println("   B1 (on resonance, T2m 12 and 15 µs): B1   rate G (12, 15)   gBloch SL (12, 15)")
    for B1 in (0.8, 0.9, 1.0, 1.1, 1.2)
        @printf("                                       %.1f   %.3f  %.3f      %.3f  %.3f\n", B1,
                saturationefficiency(blk, 12e-6; B1), saturationefficiency(blk, 15e-6; B1),
                gblochsm(12e-6, 0.0, Gsl; B1), gblochsm(15e-6, 0.0, Gsl; B1))
    end
    # what Sm does to SIR's PSR: the 4-point scheme fitted as designed (Sm fixed at 0.83, kmf at
    # 12.5 /s) to noise-free data made with gBloch's Sm (kmf true at 12.5: Sm the only error)
    println("   the 4-point SIR fitted with Sm 0.83 to data made with gBloch's Sm:")
    msir = QMTSIR(; SIR_4POINT...)
    for tissue in (:SIR_WM_I, :SIR_WM_II), Smtrue in (0.45, 0.38)
        θs = merge(nominal(msir, tissue), (Sm = Smtrue, kmf = 12.5))
        p = fit(msir, simulate(msir, θs; noise = :gaussian, snr = 1e9, n = 1)).params
        @printf("   %-10s Sm %.2f:  PSR %.4f (true %.2f, %+.1f%%), R1f %+.2f%%, Sf %.3f (true %.2f), M0f %+.2f%%\n", tissue, Smtrue,
                p.PSR[1], θs.PSR, 100(p.PSR[1] / θs.PSR - 1), 100(p.R1f[1] / θs.R1f - 1), p.Sf[1], θs.Sf, 100(p.M0f[1] / θs.M0f - 1))
    end
end
