# =================================================================================================
# bench/magnetizationtransfer/mamt_step.jl: QMTMAMT's step through the MT pulse, chosen by the error it
# leaves in the fitted parameters
#
#     julia -t 4 --project=test bench/magnetizationtransfer/mamt_step.jl          (about two minutes)
#
# The question (the owner, 2026-11-30: "config mamt based on some tolerance of the fitted
# parameters to maximize step size and speed for a given pulse sequence"): QMTMAMT plays the MT
# pulse as segments of constant amplitude, one 5×5 exponential each, so its cost is proportional
# to their number. How coarse can they be, for a given protocol, before the fitted parameters
# move by a set fraction of their noise?
#
# The method, first order: a model whose signal is off by δS fits data from the true signal with
# parameters off by δθ ≈ (JᵀJ)⁻¹Jᵀ·δS (J the fit's Jacobian, the free parameters' columns), the
# same algebra as crlb's bias. In units of each parameter's SD at the protocol's noise,
# SDⱼ = σ·√[(JᵀJ)⁻¹]ⱼⱼ: zⱼ = δθⱼ/SDⱼ. By Cauchy-Schwarz |zⱼ| ≤ ‖δS‖/σ, so the signal's error in
# units of the noise bounds every parameter's; the parameters can be looser still, where the
# fitted M0f and the others absorb the error. δS against a fine reference (the MT pulse at 2.5 µs,
# itself checked against the ODE solver), for each candidate raster, over the protocol's range
# of tissues; the linear prediction checked against fits of noise-free reference data.
#
# The protocol and tissues: mamt_starts.jl's (the lab's: offsets 1-16 kHz at 500° and 1000° and a
# reference, the stock 25-ms Gaussian MT pulse, the played 1-ms sinc excitation at its default
# 20 µs, 10°, TR 50 ms; PSR 0.05-0.25, kmf 10-40 /s, T2f 20-80 ms, T2m 8-16 µs, R1obs 0.6-1.4 /s,
# B1 0.8-1.2, B0 ±100 Hz, the last three fixed); SNR 800 against M0f (σ = 1.25), the five free
# parameters PSR, kmf, T2f, T2m, M0f. z scales with the SNR: at SNR 400, half these values.
#
# Measured 2026-11-30 (500 tissues, 4 threads; the reference's MT pulse within 9.6e-7 σ of the ODE
# solver's): the raster, segments, one Jacobian (one thread), the largest |z| over the tissues
# and the five parameters (and ‖δS‖/σ):
#     5 µs  5000  138 ms  7.7e-7          50 µs  500  14.4 ms  1.0e-4 (1.6e-4)
#    25 µs  1000   24 ms  2.5e-5 (4.0e-5) 62.5 µs 400  11.8 ms  0.61 (1.0): a copy at water, 16 kHz
#    83 µs   300  9.3 ms  2.8e-4          100 µs  250   7.9 ms  4.2e-4 (6.5e-4)
#   125 µs   200  6.7 ms  2.4 (3.1): 8 kHz  167 µs 150   5.3 ms  1.3e-3 (1.8e-3)
#   200 µs   125  4.5 ms  2.2e-3 (2.8e-3) 250 µs  100   3.8 ms  3.5 (9.8): 4, 8, 16 kHz
# Not monotone in the step, as the copies predict: the rasters that pass are those whose copies
# stay at least 1 kHz from water for every offset (with B0 ±100 Hz); below them the error grows
# as the step squared (4× a doubling). The first-order prediction against fits of noise-free
# data: to a few percent at 50 µs, to three digits at 100 µs, within about 10% at 62.5 µs (0.2 SD).
# End to end on 1000 noisy voxels (4 threads), the recipe (QMTSledPike first, QMTMAMT from its
# maps at ftol 1e-5) against the default fit at 25 µs (288 ms a voxel, 10.0 iterations, the brain
# 5.2 h on 4 threads, 39 min on 32): at 25 µs 110 ms, 3.1, 2.0 h, 15 min; at 167 µs 22 ms, 3.1,
# 24 min, 3.0 min; at 200 µs 19 ms, 3.1, 20 min, 2.6 min (15×), the answers within 1.2e-3 SD of
# the default fit's in 99% of voxels, 8.2e-3 at most. For another protocol (offsets, the pulse,
# the B0 range, the SNR), edit `lab` and the tissues and run this again.
# Again after the mirrored segments and `_expaffine` (2026-11-30; the errors unchanged): one
# Jacobian 24 → 7.0 ms at 25 µs, 4.5 → 1.3 ms at 200 µs; end to end, the default fit 79 ms a
# voxel (the brain 86 min on 4 threads, 11 on 32), the recipe at 25 µs 30 ms, at 167 µs 6.4 ms,
# at 200 µs 5.4 ms (5.9 min on 4 threads, 44 s on 32: 53× the default fit before both).
# The excitation the same way (the owner: "Same for excitation?"; the MT pulse at 200 µs, 500
# tissues, SNR 800), its largest |z| (PSR's): 5 µs 1.6e-4 (4.7e-5), 10 µs 8.2e-4 (2.3e-4), 20 µs
# 3.5e-3 (9.8e-4; the default), 40 µs 1.4e-2, 100 µs 8.0e-2: as the step squared, on resonance no
# copy near water; mostly M0f's, the signal's scale. A finer one costs little (one excitation for
# the 11 images, about 25 exponentials against the MT pulse's 630: about 6% more at 5 µs). The
# instant one (`instant = true`): the signal 7.6 σ off, M0f 3.7 SD, PSR 0.035 SD. The recipe's
# whole sampling error, both pulses coarse against both fine (2.5 µs): 3.1e-3 SD (200 µs and
# 20 µs), 2.2e-3 with the excitation at 10 µs, 3.5e-3 at the defaults (25 µs, 20 µs); the end-
# to-end comparison above shares the 20-µs excitation with its reference, so it leaves this out.
# The scan (the owner: "Try it"; every segment count, the first of a run of five that pass):
#   tolerance 0.1 SD: the MT pulse 59 segments (424 µs; 37 and 38 passed alone, not chosen), the
#     excitation 13 (77 µs); the pair 0.045 SD from both pulses at 2.5 µs; a Jacobian 0.70 ms
#     against the defaults' 7.05 (307 exponentials an evaluation, 5025)
#   tolerance 0.01 SD: 114 (219 µs) and 42 (24 µs); 4.7e-3 SD; 1.23 ms
# End to end with the recipe (1000 noisy voxels): the 0.1-SD pair 3.0 ms a voxel, the brain
# 3.3 min on 4 threads, 25 s on 32, the answers within 0.032 SD of the default fit's in 99% of
# voxels, 0.062 at most; the 0.01-SD pair 5.5 ms (as 200/20 µs), 2.6e-3 and 8.7e-3 SD.
# =================================================================================================

using EQUIP, LinearAlgebra, Printf, Random, Statistics
using EQUIP: jacobian, LM
using OrdinaryDiffEqTsit5: Tsit5

const NT = parse(Int, get(ENV, "NT", "500"))         # tissues (NT=8 for a quick check)
const FREE = (:PSR, :kmf, :T2f, :T2m, :M0f)
const σ = 1000 / 800
off = [1e3, 2e3, 4e3, 8e3, 16e3]
lab(τ) = (offset = [off; off; 0.0], mtpulse = gaussianpulse(500, 25e-3; raster = τ), mtflip = [fill(500, 5); fill(1000, 5); 0],
          ts = 0.003, TR = 0.050, FA = 10)
rng = MersenneTwister(1)
u(a, b) = a + (b - a) * rand(rng)
mamt = QMTMAMT(; lab(25e-6)...)
θs = [merge(nominal(mamt), (PSR = u(0.05, 0.25), kmf = u(10, 40), T2f = u(0.02, 0.08), T2m = 1e-6 * u(8, 16), M0f = 1000.0,
                            R1obs = u(0.6, 1.4), B1 = u(0.8, 1.2), B0 = u(-100, 100))) for _ in 1:NT]
fixedof(θ) = (R1obs = θ.R1obs, B1 = θ.B1, B0 = θ.B0)

# the reference, its MT pulse checked against the ODE solver (each pulse a continuous function of
# its samples), with the excitation instantaneous in both so that only the MT pulse differs (the
# ODE plays the 20-µs excitation as a continuous function too, the segments hold it: 3e-4 σ apart
# from that alone; the candidates share the reference's excitation, so it cancels in δS)
ref = QMTMAMT(; lab(2.5e-6)...)
refi = QMTMAMT(; lab(2.5e-6)..., instant = true)
odei = QMTMAMT(; lab(2.5e-6)..., instant = true, rf = :continuous)
dref = maximum(maximum(abs.(signal(odei, θ) .- signal(refi, θ))) / σ for θ in θs[1:3])
@printf("== %d tissues, %d threads; the reference (MT pulse at 2.5 µs, 10,000 segments) against the ODE solver: %.1e σ\n",
        NT, Threads.nthreads(), dref)

S0 = Vector{Vector{Float64}}(undef, NT)
Js = Vector{Matrix{Float64}}(undef, NT)
Threads.@threads for i in 1:NT
    S0[i] = signal(ref, θs[i])
    Js[i] = jacobian(mamt, θs[i]; fixedof(θs[i])...)                    # the fit's columns, in FREE's order
end
@assert keys(fit(mamt, S0[1]; fixedof(θs[1])...).params) == FREE      # the columns' order

best(f) = (f(); minimum(@elapsed(f()) for _ in 1:3))
# the candidates as segment counts of the 25-ms pulse (raster 25 ms / K): copies of the pulse's
# spectrum at multiples of 1/raster, so 62.5 µs (16 kHz), 125 µs (8 kHz) and 250 µs (4 kHz) put
# one at water for an offset of the protocol; 83.3 µs (12 kHz), 100 µs (10 kHz), 167 µs (6 kHz)
# and 200 µs (5 kHz) keep them 4, 2, 2 and 1 kHz from it
Ks = [5000, 2500, 2000, 1250, 1000, 800, 625, 500, 400, 300, 250, 200, 150, 125, 100]
rasters = 25e-3 ./ Ks
println("   raster    segments  signal  Jacobian   ‖δS‖/σ: median, largest   |z| largest: PSR      kmf      T2f      T2m      M0f   (99th pct, all five)")
zs = Matrix{Float64}[]
for τ in rasters
    m = QMTMAMT(; lab(τ)...)
    K = length(m.mtpulse.flip)
    ts = best(() -> signal(m, θs[1]))
    tj = best(() -> jacobian(m, θs[1]; fixedof(θs[1])...))
    e = zeros(NT); z = zeros(NT, length(FREE))
    Threads.@threads for i in 1:NT
        δS = S0[i] .- signal(m, θs[i])
        J = Js[i]
        A = Symmetric(J' * J)
        e[i] = norm(δS) / σ
        z[i, :] = (A \ (J' * δS)) ./ (σ .* sqrt.(diag(inv(A))))
    end
    push!(zs, z)
    zmax = vec(maximum(abs.(z); dims = 1))
    @printf("   %6.2f µs  %6d  %5.2f ms  %6.1f ms   %8.1e %8.1e        %8.1e %8.1e %8.1e %8.1e %8.1e   (%.1e)\n",
            1e6τ, K, 1e3ts, 1e3tj, median(e), maximum(e), zmax..., quantile(vec(abs.(z)), 0.99))
    flush(stdout)
end

# the first-order prediction against fits: noise-free reference data fitted with a coarse model, from the truth
println("\n== the prediction checked: fits of noise-free reference data, θ̂ − θ against δθ, in SDs (3 tissues)")
for k in findall(in((500, 400, 250)), Ks), i in 1:3                  # 50, 62.5 and 100 µs
    τ = rasters[k]
    m = QMTMAMT(; lab(τ)...)
    θ = θs[i]
    r = fit(m, S0[i]; fixedof(θ)..., (; (n => Free(start = θ[n]) for n in FREE)...)...)
    J = Js[i]
    sd = σ .* sqrt.(diag(inv(Symmetric(J' * J))))
    zfit = [(r.params[n] - θ[n]) for n in FREE] ./ sd
    @printf("   %5.1f µs, tissue %d: fitted %s   predicted %s\n", 1e6τ, i, join((@sprintf("%+.2e", x) for x in zfit), " "),
            join((@sprintf("%+.2e", x) for x in zs[k][i, :]), " "))
end

# End to end: the recipe (QMTSledPike first, then QMTMAMT from its maps at ftol 1e-5) with the MT
# pulse at the coarse rasters that passed, on noisy data (mamt_tolerance.jl's N voxels), against
# the default fit at 25 µs; |Δθ|/SD from the default fit's JᵀJ (σ known)
const NF = parse(Int, get(ENV, "NF", "1000"))
if NF > 0
    rngf = MersenneTwister(1)
    uf(a, b) = a .+ (b - a) .* rand(rngf, NF)
    tissue = (PSR = uf(0.05, 0.25), kmf = uf(10, 40), T2f = uf(0.02, 0.08), T2m = 1e-6 .* uf(8, 16), M0f = fill(1000.0, NF),
              R1obs = uf(0.6, 1.4), B1 = uf(0.8, 1.2), B0 = uf(-100, 100))
    maps = (R1obs = tissue.R1obs, B1 = tissue.B1, B0 = tissue.B0)
    Y = simulate(mamt, merge(map(x -> x isa Real ? fill(x, NF) : x, nominal(mamt)), tissue); snr = 800, noise = :rician,
                 rng = MersenneTwister(2))
    sp = QMTSledPike(; lab(25e-6)...)
    small = map(x -> x[1:4], maps)
    fit(mamt, Y[1:4, :]; small...); fit(sp, Y[1:4, :]; small...)          # compile
    tsp = @elapsed (rs = fit(sp, Y; maps...))
    st = (; (n => Free(start = rs.params[n]) for n in FREE)...)
    t0 = @elapsed (r0 = fit(mamt, Y; maps...))
    sd = stderror(r0; σ)
    nt = Threads.nthreads()
    println("\n== end to end, $NF noisy voxels (SNR 800), $nt threads: QMTSledPike first ($(round(1e6 * tsp * nt / NF; digits = 0)) µs a voxel), then QMTMAMT")
    println("   QMTMAMT                                 CPU a voxel   iterations   brain: 4 / 32 threads (min)   |Δθ|/SD 99th pct, largest (over the five)")
    @printf("   %-38s %8.1f ms   %8.1f   %8.1f %8.2f\n", "default start and tolerances, 25 µs", 1e3 * t0 * nt / NF,
            mean(r0.iterations), t0 * 262_144 / NF * nt / 4 / 60, t0 * 262_144 / NF * nt / 32 / 60)
    # the MT pulse's segments and the excitation's: 25, 167, 200 µs with the default 20-µs
    # excitation, then the scan's choices below (0.01 SD: 114 and 42; 0.1 SD: 59 and 13)
    for (K, Ke) in ((1000, 50), (150, 50), (125, 50), (114, 42), (59, 13))
        m = QMTMAMT(; lab(25e-3 / K)..., excitation = sincpulse(1, 1e-3; tbw = 4, hann = true, raster = 1e-3 / Ke))
        fit(m, Y[1:4, :]; small..., map(x -> Free(start = x.start[1:4]), st)..., solver = LM(ftol = 1e-5))
        t = @elapsed (r = fit(m, Y; maps..., st..., solver = LM(ftol = 1e-5)))
        z = reduce(vcat, [filter(isfinite, abs.(r.params[n] .- r0.params[n]) ./ sd[n]) for n in FREE])
        @printf("   %-38s %8.1f ms   %8.1f   %8.1f %8.2f          %.1e %.1e\n", @sprintf("from QMTSledPike, ftol 1e-5, %.0f/%.0f µs", 25e3 / K, 1e3 / Ke),
                1e3 * t * nt / NF, mean(r.iterations), t * 262_144 / NF * nt / 4 / 60, t * 262_144 / NF * nt / 32 / 60,
                quantile(z, 0.99), maximum(z))
        flush(stdout)
    end
end

# The excitation's raster, the same way: the MT pulse at 200 µs, the excitation (the default
# 1-ms Hann sinc, tbw 4, 10°) on candidate rasters against it at 2.5 µs, and instantaneous
# (`instant = true`, the macromolecular pool saturated by its integrated rate). Then the recipe's
# whole error, both pulses coarse (200 µs, 20 µs) against both fine (2.5 µs): the MT pulse's study
# above leaves the excitation's part out (its reference shares the candidates' 20-µs excitation).
if get(ENV, "EXC", "1") == "1"
    exc(τe) = sincpulse(1, 1e-3; tbw = 4, hann = true, raster = τe)
    mexc(τ, τe) = QMTMAMT(; lab(τ)..., excitation = exc(τe))
    ref2, fine = mexc(200e-6, 2.5e-6), mexc(2.5e-6, 2.5e-6)
    S2, SF = Vector{Vector{Float64}}(undef, NT), Vector{Vector{Float64}}(undef, NT)
    Threads.@threads for i in 1:NT
        S2[i], SF[i] = signal(ref2, θs[i]), signal(fine, θs[i])
    end
    zof(i, δS) = (A = Symmetric(Js[i]' * Js[i]); (A \ (Js[i]' * δS)) ./ (σ .* sqrt.(diag(inv(A)))))
    function study(m, S)
        e, z = zeros(NT), zeros(NT, length(FREE))
        Threads.@threads for i in 1:NT
            δS = S[i] .- signal(m, θs[i])
            e[i], z[i, :] = norm(δS) / σ, zof(i, δS)
        end
        zmax = vec(maximum(abs.(z); dims = 1))
        return maximum(e), zmax
    end
    println("\n== the excitation's raster, the MT pulse at 200 µs, against the excitation at 2.5 µs (", NT, " tissues)")
    println("   excitation          Jacobian   ‖δS‖/σ largest   |z| largest: PSR      kmf      T2f      T2m      M0f")
    for (name, m) in ((@sprintf("%5.1f µs, %4d segments", 1e6 * 5e-6, 200), mexc(200e-6, 5e-6)),
                      ("  10 µs,  100 segments", mexc(200e-6, 10e-6)), ("  20 µs,   50 segments (default)", mexc(200e-6, 20e-6)),
                      ("  40 µs,   25 segments", mexc(200e-6, 40e-6)), ("  50 µs,   20 segments", mexc(200e-6, 50e-6)),
                      (" 100 µs,   10 segments", mexc(200e-6, 100e-6)), ("instant (+ its saturation)", QMTMAMT(; lab(200e-6)..., instant = true)))
        tj = best(() -> jacobian(m, θs[1]; fixedof(θs[1])...))
        emax, zmax = study(m, S2)
        @printf("   %-31s %5.2f ms   %8.1e       %8.1e %8.1e %8.1e %8.1e %8.1e\n", name, 1e3tj, emax, zmax...)
        flush(stdout)
    end
    println("\n== the recipe's whole error from the pulses' sampling: both coarse against both fine (2.5 µs)")
    for (name, m) in (("MT 200 µs, excitation 20 µs (the recipe)", mexc(200e-6, 20e-6)), ("MT 200 µs, excitation 10 µs", mexc(200e-6, 10e-6)),
                      ("MT 25 µs, excitation 20 µs (the defaults)", mexc(25e-6, 20e-6)))
        emax, zmax = study(m, SF)
        @printf("   %-42s ‖δS‖/σ %8.1e   |z| largest %8.1e (%s)\n", name, emax, maximum(zmax), FREE[argmax(zmax)])
    end
end

# The scan (the owner: "Try it"): every segment count of each pulse, the coarsest within a
# tolerance in SDs (TOL, a list: "0.1,0.01"). Each pulse gets half of it, so the pair, its two z's
# adding to first order, stays within it: the MT pulse first (from coarse to fine, the first count
# that passes over every tissue; its excitation the default 20 µs, as S0's), then the excitation
# with the MT pulse at its choice, then the pair against both pulses at 2.5 µs. Each candidate is
# screened on the first 50 tissues before all NT. The choice: the first count of a run of five in
# a row that pass. Changing the count by one moves the k-th copy of the pulse's spectrum by k/T
# (k/T = 40·k Hz for the 25-ms pulse; k ≈ Δ·T/K the copy nearest water), so between failures a
# count can pass alone where the copies happen to fall between water and the offsets (the first
# scan, 2026-11-30: 37 and 38 segments at 0.025 SD, 36 and 39 at 0.53 and 0.18): such a count is
# listed, not chosen, and a run of five keeps a margin of about ±2 counts in offset and B0 (for
# k ≈ 11, ±900 Hz) beyond the range tested.
if get(ENV, "SCAN", "1") == "1"
    zw(i, δS) = (A = Symmetric(Js[i]' * Js[i]); maximum(abs, (A \ (Js[i]' * δS)) ./ (σ .* sqrt.(diag(inv(A))))))
    function worst(m, S, n = NT)
        z = zeros(n)
        Threads.@threads for i in 1:n
            z[i] = zw(i, S[i] .- signal(m, θs[i]))
        end
        return maximum(z)
    end
    screened(m, S, lim) = (z = worst(m, S, min(50, NT)); z > lim ? z : worst(m, S))
    excK(Ke) = sincpulse(1, 1e-3; tbw = 4, hann = true, raster = 1e-3 / Ke)
    mtK(K, Ke) = QMTMAMT(; lab(25e-3 / K)..., excitation = excK(Ke))
    fine = mtK(10_000, 400)                                                   # both at 2.5 µs
    SF2 = Vector{Vector{Float64}}(undef, NT)
    Threads.@threads for i in 1:NT
        SF2[i] = signal(fine, θs[i])
    end
    nexp(K, Ke) = 10 * cld(K, 2) + cld(Ke, 2)                                # exponentials an evaluation (mirrored)
    for tol in parse.(Float64, split(get(ENV, "TOL", "0.1,0.01"), ","))
        println("\n== the scan, tolerance $tol SD (each pulse $(tol / 2)), $NT tissues, SNR 800")
        # the first count starting a run of R in a row that pass; the lone passes before it
        function firstrun(pass, Ks; R = 5)
            run, lone = 0, Int[]
            for K in Ks
                if pass(K)
                    run += 1
                    run == R && return K - R + 1, lone
                else
                    run > 0 && append!(lone, K-run:K-1)
                    run = 0
                end
            end
            return 0, lone
        end
        # the MT pulse: counts from 10 (2.5 ms segments) up, against S0 (MT at 2.5 µs, excitation 20 µs)
        Kmt, lone = firstrun(K -> screened(mtK(K, 50), S0, tol / 2) <= tol / 2, 10:10_000)
        nb = [(K, screened(mtK(K, 50), S0, Inf)) for K in max(10, Kmt - 3):Kmt+5]
        @printf("   MT pulse: %d segments (%.1f µs); passing alone before it, not chosen: %s; its neighbours:\n", Kmt, 25e3 / Kmt,
                isempty(lone) ? "none" : join(lone, ", "))
        println("     ", join((@sprintf("%d (%.0f µs) %.1e", K, 25e3 / K, z) for (K, z) in nb), ",  "))
        # the excitation: counts from 2 up, the MT pulse at Kmt, against the excitation at 2.5 µs
        mref = mtK(Kmt, 400)
        SE = Vector{Vector{Float64}}(undef, NT)
        Threads.@threads for i in 1:NT
            SE[i] = signal(mref, θs[i])
        end
        Ke, lonee = firstrun(k -> screened(mtK(Kmt, k), SE, tol / 2) <= tol / 2, 2:400)
        nbe = [(k, screened(mtK(Kmt, k), SE, Inf)) for k in max(2, Ke - 3):Ke+3]
        @printf("   excitation: %d segments (%.1f µs); passing alone before it: %s; its neighbours:\n", Ke, 1e3 / Ke,
                isempty(lonee) ? "none" : join(lonee, ", "))
        println("     ", join((@sprintf("%d (%.0f µs) %.1e", k, 1e3 / k, z) for (k, z) in nbe), ",  "))
        # the pair against both fine, and its cost against the defaults' (1000 and 50 segments)
        m = mtK(Kmt, Ke)
        zt = worst(m, SF2)
        tj = best(() -> jacobian(m, θs[1]; fixedof(θs[1])...))
        md = mtK(1000, 50)
        td = best(() -> jacobian(md, θs[1]; fixedof(θs[1])...))
        @printf("   the pair against both pulses at 2.5 µs: |z| largest %.1e SD; a Jacobian %.2f ms (the defaults' %.2f), %d exponentials an evaluation (%d)\n",
                zt, 1e3tj, 1e3td, nexp(Kmt, Ke), nexp(1000, 50))
        flush(stdout)
    end
end
