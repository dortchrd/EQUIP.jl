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
# =================================================================================================

using EQUIP, MRIgeneralizedBloch, DelayDiffEq, OrdinaryDiffEq, QuadGK, StaticArrays, Printf, Statistics, LinearAlgebra
using EQUIP: _pulsemap, _PowerSpectrum, _grahamrate, _twopoolgenerator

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
    G = _pulsemap(MatrixExponential(), 0.0, k -> rf.a[k], W, rf.K, rf.τ, 2π * Δ, rates(tis), true)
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
function steadysignals(m, q, maps)
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = q
    kfm = kmf * PSR
    A = SMatrix{2,2}(-(R1f + kfm), kfm, kmf, -(R1m + kmf))
    M0 = SVector(1.0, PSR)
    r = (R2f = 1 / T2f, R1f, kfm, kmf, R1m, PSR)
    W̄, Te = m.graham(T2m, -B0), sum(m.excitation.duration)
    return map(eachindex(m.offset)) do j
        X = EQUIP._excitationmap(m.excitation, m, m.FA[j], B1, B0, W̄, r)
        Er, Es = EQUIP._relax(A, M0, m.TR[j] - Te - m.tm[j] - m.ts[j]), EQUIP._relax(A, M0, m.ts[j])
        G = EQUIP._affine(maps[j][:, SVector(1, 2)], maps[j][:, 3])
        z = EQUIP._steadystate(Es * G * Er * EQUIP._spoiled(X))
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
              () -> _pulsemap(MatrixExponential(), 0.0, k -> ω[k], Wsingle, K, rf.T / K, 2π * 1e3, rates(WM), true))
    t5, t71 = best(seg(5000)), best(seg(71))
    tg = best(() -> grahamW(rf, 1e3), 2)
    tb = best(() -> gblochmap(rf, 1e3), 1)
    @printf("\n== the cost of one 25-ms MT pulse's map at 1 kHz, one thread: EQUIP's segments %.2f ms at 5 µs (5000), %.3f ms at 71 (mamtsegments);\n", 1e3t5, 1e3t71)
    @printf("   Graham's mean rate (the spectral sum, once a pulse and tissue) %.1f ms; gBloch %.1f s (its three solves): %.0f× the 5-µs segments, %.0f× the 71\n",
            1e3tg, tb, tb / t5, tb / t71)
end
