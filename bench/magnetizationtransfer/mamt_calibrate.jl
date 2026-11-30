# =================================================================================================
# bench/magnetizationtransfer/mamt_calibrate.jl: QMTMAMT's pulses' segment counts calibrated for a
# protocol, the coarsest that keep its signals within a tolerance of the noise
#
#     julia -t 4 --project=test bench/magnetizationtransfer/mamt_calibrate.jl     (about ten minutes)
#
# The question (the owner, 2026-11-30): QMTMAMT plays each pulse as segments, and how coarse they
# may be depends on the pulse, the offsets, B0, B1, T2f, the sequence and the SNR, so a user cannot
# choose them: "We need a good way to calibrate that makes sure accurate while maxing speed". A
# prototype of the calibration proposed for EQUIP (mamt_step.jl, its scans, came first):
#
#   - the criterion: the signals of every tissue in a range within tol/2 of a fine reference in
#     units of the noise, ‖δS‖/σ ≤ tol/2, for each pulse (the MT pulse, then the excitation), so
#     the pair stays within tol. By Cauchy-Schwarz every fitted parameter then moves by at most
#     tol of its SD, |δθⱼ|/SDⱼ ≤ ‖δS‖/σ, whichever parameters are fitted: no Jacobian, no choice
#     of free parameters. tol 0.1 by default: the sampling's error a tenth of the noise's at most.
#   - the margin: the tissues' B0 range twice what is expected (±200 Hz for ±100), so a count
#     whose spectral copies only just miss water within the range is not chosen.
#   - generous tissue ranges, a user's not needed: PSR 0.02-0.3, kmf 5-50 /s, T2f 10-100 ms, T2m
#     6-20 µs, R1obs 0.4-2 /s, B1 0.7-1.3, B0 ±200 Hz.
#   - the reference: each pulse at 2.5 µs, checked by halving its step.
#   - the choice: for each pulse the coarsest count that passes, from coarse to fine (screened
#     on the first 50 tissues, then all).
#
# Also measured: what a count per image would gain (each image's MT pulse its own coarsest count,
# with an equal share of the budget, (tol/2)/√N each, so their norm stays within tol/2): the
# exponentials an evaluation against one count for all. And for the lab's protocol and the
# 15-ms one, fits end to end: the guide's recipe (QMTSledPike's maps as the start, ftol 1e-5) at
# the calibrated counts against QMTMAMT's default fit, on 1000 noisy voxels (SNR 800 against M0f).
#
# The protocols (the lab's, and four from the literature; their sequences as SPGR with one MT
# pulse a TR and a reference image without one):
#   lab         the owner's: a 25-ms Gaussian, offsets 1, 2, 4, 8, 16 kHz at 500° and 1000°, a
#               3-ms crusher, the 1-ms Hann sinc excitation at 10°, TR 50 ms
#   qMRLab      qMRLab's qmt_spgr default (its demo data, Sled & Pike's model): a 10.2-ms
#               Gauss-Hann of 200-Hz bandwidth, offsets 443, 1088, 2732, 6862, 17235 Hz at 142°
#               and 426°, Ts 3 ms, a 1.8-ms excitation at 7°, TR 25 ms
#   15 ms       Battiston et al. (MRM 2017;79:2576) Table 1's uniform offsets and powers, 400 Hz to
#               20 kHz at 601° and 1100° (their 15-ms sinc-Gaussian here a 15-ms Gaussian; their
#               MT-prepared EPI here SPGR, TR 25 ms, 2-ms crusher, 1-ms excitation at 7°)
#   Yarnykh     the single-point MPF method (Yarnykh, MRM 2016;75:2100): 4 kHz at 560°, 12 ms
#               (his single-lobe sinc with Gaussian apodization here a Gaussian), TR 28 ms, 10°
#   rat 11.7 T  Naumova et al. (NeuroImage 2017;147:985): a 10-ms Gaussian, 12 offsets from
#               0.75 to 48 kHz (log-spaced here; the paper gives the range) at 500°, 1000° and
#               1500°, TR 25 ms, 9° (their references at 100 kHz here one image without MT)
#
# Measured 2026-11-30 (300 tissues, tolerance 0.1 SD, SNR 800, 4 threads; the reference within
# 7.4e-5 σ of its steps halved in every protocol): the MT pulse's segments, the excitation's, the
# pair against both fine (‖δS‖/σ), one Jacobian against the defaults' (MT 25 µs, excitation 20 µs),
# a count per image's saving, the time to calibrate:
#   lab          70 (357 µs)  21 (48 µs)  0.047  0.73 ms against 6.45 (8.8×)  1.60×  20 s
#   qMRLab       76 (134 µs)  27 (67 µs)  0.059  0.69 against 2.65 (3.8×)     1.69×  14 s
#   15 ms        56 (268 µs)  17 (59 µs)  0.050  0.80 against 5.37 (6.8×)     1.20×  12 s
#   Yarnykh      29 (414 µs)  17 (59 µs)  0.045  0.08 against 0.51 (6.7×)     1.00×   2 s
#   rat 11.7 T   85 (118 µs)  28 (36 µs)  0.045  2.78 against 9.84 (3.5×)     (not measured)  5 s
# Each choice sits at the edge of a failing band: one count coarser fails by 1-4 σ (the lab's 69
# and 68: 1.4 and 3.1), the counts finer pass with less error; the margin is the B0 range
# doubled. End to end (1000 noisy voxels, B0 ±100 Hz), the recipe at the calibrated counts
# against the default fit: the lab's 3.1 ms a voxel against 75.4 (24×), a brain in 3.4 min on 4
# threads, 26 s on 32, the answers within 0.011 SD (99%), 0.019 at most; the 15-ms protocol's
# 2.9 ms against 53.6 (18×), 0.015 and 0.022 SD. But its start, QMTSledPike, took 5.3 ms a voxel:
# its Sf tables failed their check for the 400-Hz images (601° and 1100°), whose Sf it then
# computes from the 600 samples in every signal.
# =================================================================================================

using EQUIP, LinearAlgebra, Printf, Random, Statistics

const NT = parse(Int, get(ENV, "NT", "300"))          # tissues (NT=20 for a quick check)
const NF = parse(Int, get(ENV, "NF", "1000"))         # voxels fitted end to end (0: none)
const TOL = parse(Float64, get(ENV, "TOL", "0.1"))    # in SDs
const σ = 1000 / 800                                  # SNR 800 against M0f
const FREE = (:PSR, :kmf, :T2f, :T2m, :M0f)
const REF = 2.5e-6                                    # the reference's step
best(f, n = 5) = (f(); minimum(@elapsed(f()) for _ in 1:n))

hann(K, T) = sincpulse(1, T; tbw = 4, hann = true, raster = T / K)
function protocol(name, offsets, flips, T, mt, Te, rest)
    off = [repeat(offsets, length(flips)); 0.0]
    fl = [repeat(flips; inner = length(offsets)); 0]
    return (; name, acq = (; offset = off, mtflip = fl, rest...), T, mt, Te, exc = K -> hann(K, Te))
end
lab = protocol("lab", [1e3, 2e3, 4e3, 8e3, 16e3], [500, 1000], 25e-3, K -> gaussianpulse(1, 25e-3; raster = 25e-3 / K),
               1e-3, (ts = 0.003, TR = 0.050, FA = 10))
qmrlab = protocol("qMRLab", [443.0, 1088, 2732, 6862, 17235], [142, 426], 10.2e-3,
                  K -> gaussianpulse(1, 10.2e-3; bw = 200, hann = true, raster = 10.2e-3 / K), 1.8e-3, (ts = 0.003, TR = 0.025, FA = 7))
fifteen = protocol("15 ms", [400.0, 768, 1474, 2828, 5429, 10420, 20000], [601, 1100], 15e-3,
                   K -> gaussianpulse(1, 15e-3; raster = 15e-3 / K), 1e-3, (ts = 0.002, TR = 0.025, FA = 7))
yarnykh = protocol("Yarnykh", [4e3], [560], 12e-3, K -> gaussianpulse(1, 12e-3; raster = 12e-3 / K), 1e-3,
                   (ts = 0.002, TR = 0.028, FA = 10))
rat = protocol("rat 11.7 T", exp.(range(log(750), log(48e3); length = 12)), [500, 1000, 1500], 10e-3,
               K -> gaussianpulse(1, 10e-3; raster = 10e-3 / K), 1e-3, (ts = 0.002, TR = 0.025, FA = 9))
PROTOCOLS = [lab, qmrlab, fifteen, yarnykh, rat]

model(p, K, Ke; acq = p.acq) = QMTMAMT(; acq..., mtpulse = p.mt(K), excitation = p.exc(Ke))
nmt(p) = count(!iszero, p.acq.mtflip)

# the tissues, generous ranges (B0 twice the expected ±100 Hz)
rng = MersenneTwister(1)
u(a, b) = a + (b - a) * rand(rng)
θs = [merge(nominal(model(lab, 10, 10)), (PSR = u(0.02, 0.3), kmf = u(5, 50), T2f = u(0.01, 0.1), T2m = 1e-6 * u(6, 20), M0f = 1000.0,
                                          R1obs = u(0.4, 2.0), B1 = u(0.7, 1.3), B0 = u(-200, 200))) for _ in 1:NT]

signals(m, n = NT) = (S = Vector{Vector{Float64}}(undef, n); Threads.@threads for i in 1:n; S[i] = signal(m, θs[i]); end; S)
# the worst ‖δS‖/σ over the tissues (the first n), and screened: on the first 50, all only if they pass
function worst(m, S, n = NT)
    e = zeros(n)
    Threads.@threads for i in 1:n
        e[i] = norm(S[i] .- signal(m, θs[i])) / σ
    end
    return maximum(e)
end
screened(m, S, lim) = (e = worst(m, S, min(50, NT)); e > lim ? e : worst(m, S))
# the first count from `from` up whose model passes
function coarsest(mk, S, lim, from, to)
    for K in from:to
        screened(mk(K), S, lim) <= lim && return K
    end
    return to
end

println("== QMTMAMT's segment counts calibrated: tolerance $TOL SD (each pulse $(TOL / 2)), $NT tissues, SNR 800 against M0f, $(Threads.nthreads()) threads")
results = Dict{String,Any}()
for p in PROTOCOLS
    t0 = time()
    Kref, Keref = round(Int, p.T / REF), round(Int, p.Te / REF)
    Kdef, Kedef = round(Int, p.T / 25e-6), round(Int, p.Te / 20e-6)            # the stock pulses' defaults
    S = signals(model(p, Kref, Keref))
    # the reference checked: its steps halved, five tissues
    Sh = signals(model(p, 2Kref, 2Keref), 5)
    eref = maximum(norm(Sh[i] .- S[i]) / σ for i in 1:5)
    # the MT pulse (the excitation as the reference's), then the excitation (the MT pulse as chosen)
    Kmt = coarsest(K -> model(p, K, Keref), S, TOL / 2, 4, Kref)
    nb = [(K, worst(model(p, K, Keref), S)) for K in max(4, Kmt - 2):Kmt+2]
    SE = signals(model(p, Kmt, Keref))
    Ke = coarsest(k -> model(p, Kmt, k), SE, TOL / 2, 2, Keref)
    etot = worst(model(p, Kmt, Ke), S)
    # each image alone: its own coarsest count, an equal share of the budget
    N = nmt(p)
    share = (TOL / 2) / sqrt(N)
    # (one image's steady state is its own, so a model of that image alone gives its signal; the
    # rat's 36 images left out: building their models alone would take minutes)
    Kj = Int[]
    if N <= 14
        for j in eachindex(p.acq.offset)
            iszero(p.acq.mtflip[j]) && continue
            acqj = merge(p.acq, (offset = [p.acq.offset[j]], mtflip = [p.acq.mtflip[j]]))
            push!(Kj, coarsest(K -> model(p, K, Keref; acq = acqj), [[S[i][j]] for i in 1:NT], share, 4, Kref))
        end
    end
    # the cost: exponentials an evaluation (a symmetric pulse's mirror pairs share one; one excitation)
    nexp(Kmt, Ke) = N * cld(Kmt, 2) + cld(Ke, 2)
    mc, md = model(p, Kmt, Ke), model(p, Kdef, Kedef)
    fx = (R1obs = 1.0, B1 = 1.0, B0 = 0.0)
    θ1 = merge(θs[1], fx)
    tc, td = best(() -> jacobian(mc, θ1; fx...)), best(() -> jacobian(md, θ1; fx...))
    @printf("\n-- %s (%d MT images, MT pulse %.1f ms, excitation %.1f ms): calibrated in %.0f s\n", p.name, N, 1e3p.T, 1e3p.Te, time() - t0)
    @printf("   the reference (2.5 µs) against its steps halved: %.1e σ\n", eref)
    @printf("   MT pulse: %d segments (%.1f µs); its neighbours' ‖δS‖/σ: %s\n", Kmt, 1e6p.T / Kmt,
            join((@sprintf("%d: %.1e", K, e) for (K, e) in nb), ", "))
    @printf("   excitation: %d segments (%.1f µs); the pair against both fine: ‖δS‖/σ %.1e (tolerance %.2f)\n", Ke, 1e6p.Te / Ke, etot, TOL)
    @printf("   cost: %d exponentials an evaluation, a Jacobian %.2f ms; the defaults (MT 25 µs, excitation 20 µs) %d, %.2f ms: %.1f×\n",
            nexp(Kmt, Ke), 1e3tc, nexp(Kdef, Kedef), 1e3td, td / tc)
    isempty(Kj) || @printf("   a count per image (each within %.1e σ): %s; exponentials %d against %d (%.2f×)\n", share, join(Kj, ", "),
                           sum(cld.(Kj, 2)) + cld(Ke, 2), nexp(Kmt, Ke), nexp(Kmt, Ke) / (sum(cld.(Kj, 2)) + cld(Ke, 2)))
    flush(stdout)
    results[p.name] = (Kmt, Ke)
end

# end to end: the guide's recipe at the calibrated counts against the default fit, noisy voxels
# from the expected ranges (B0 ±100 Hz)
if NF > 0
    println("\n== end to end, $NF noisy voxels (SNR 800), the recipe (QMTSledPike first, QMTMAMT from its maps, ftol 1e-5)")
    println("   protocol                     fit                                    CPU a voxel  iterations  brain: 4 / 32 threads (min)  |Δθ|/SD 99th pct, largest")
    for p in (lab, fifteen)
        Kmt, Ke = results[p.name]
        r = MersenneTwister(2)
        uf(a, b) = a .+ (b - a) .* rand(r, NF)
        tissue = (PSR = uf(0.05, 0.25), kmf = uf(10, 40), T2f = uf(0.02, 0.08), T2m = 1e-6 .* uf(8, 16), M0f = fill(1000.0, NF),
                  R1obs = uf(0.6, 1.4), B1 = uf(0.8, 1.2), B0 = uf(-100, 100))
        maps = (R1obs = tissue.R1obs, B1 = tissue.B1, B0 = tissue.B0)
        md = model(p, round(Int, p.T / 25e-6), round(Int, p.Te / 20e-6))
        mc = model(p, Kmt, Ke)
        Y = simulate(md, merge(map(x -> x isa Real ? fill(x, NF) : x, nominal(md)), tissue); snr = 800, noise = :rician,
                     rng = MersenneTwister(3))
        sp = QMTSledPike(; p.acq..., mtpulse = p.mt(round(Int, p.T / 25e-6)), excitation = p.exc(round(Int, p.Te / 20e-6)))
        small = map(x -> x[1:4], maps)
        fit(md, Y[1:4, :]; small...); fit(sp, Y[1:4, :]; small...)
        ts = @elapsed (rs = fit(sp, Y; maps...))
        st = (; (n => Free(start = rs.params[n]) for n in FREE)...)
        fit(mc, Y[1:4, :]; small..., map(x -> Free(start = x.start[1:4]), st)..., solver = LM(ftol = 1e-5))
        t0 = @elapsed (r0 = fit(md, Y; maps...))
        t1 = @elapsed (r1 = fit(mc, Y; maps..., st..., solver = LM(ftol = 1e-5)))
        sd = stderror(r0; σ)
        z = reduce(vcat, [filter(isfinite, abs.(r1.params[n] .- r0.params[n]) ./ sd[n]) for n in FREE])
        nt = Threads.nthreads()
        row(name, t, it, extra) = @printf("   %-28s %-38s %8.1f ms  %8.1f  %10.1f %8.2f   %s\n", p.name, name, 1e3 * t * nt / NF, it,
                                          t * 262_144 / NF * nt / 4 / 60, t * 262_144 / NF * nt / 32 / 60, extra)
        row("QMTSledPike (the start)", ts, mean(rs.iterations), "")
        row("QMTMAMT, default start and steps", t0, mean(r0.iterations), "")
        row(@sprintf("QMTMAMT, recipe, %d and %d segments", Kmt, Ke), t1, mean(r1.iterations), @sprintf("%.1e %.1e", quantile(z, 0.99), maximum(z)))
        flush(stdout)
    end
end
