# =================================================================================================
# bench/magnetizationtransfer/mamt_starts.jl: QMTMAMT's fits started from a fast model's maps
#
#     julia -t 4 --project=test bench/magnetizationtransfer/mamt_starts.jl        (about ten minutes)
#
# The question (the owner, 2026-11-30): QMTMAMT is the reference for shaped MT pulses but slow to
# fit a brain (7.5-9.3 h on 4 threads, brain_pulsed.jl), and most of a fit's iterations are spent
# getting near the answer. Started from the maps of a fast approximate model fitted first, how many
# iterations are left, and does it reach the same answer? Sled & Pike's model (made for shaped
# pulses: the free pool's saturation through the pulse itself) against Yarnykh's (a rectangular
# equivalent) and QMTMAMT's default start.
#
# The protocol and tissue: brain_pulsed.jl's (the lab's: offsets 1-16 kHz at 500° and 1000° and a
# reference, the stock 25-ms Gaussian MT pulse at 25 µs, the played 1-ms sinc excitation at 10°,
# TR 50 ms; R1obs, B1 and B0 maps fixed), N voxels drawn from its ranges. The data made by QMTMAMT
# (SNR 800 against M0f, Rician), so every start aims at the same minimum. Five free parameters
# (PSR, kmf, T2f, T2m, M0f). Each start model fitted first, then QMTMAMT from its maps
# (`Free(start = map)`); the brain's times scaled from N voxels to 262,144 (time ∝ voxels / threads).
#
# Measured 2026-11-30 (N = 1000, 4 threads, a cloud container): CPU a voxel, mean (median)
# iterations, converged, the brain on 4 and 32 threads:
#   QMTSledPike 0.19 ms, 9.2 (8), 99.9%, 12 s, 1.5 s; QMTYarnykh 0.04 ms, 8.7 (8), 100%, 2.4 s, 0.3 s
#   QMTMAMT, default start      280 ms, 10.0 (9), 99.9%, 5.1 h, 38 min
#   QMTMAMT from QMTSledPike    172 ms,  6.4 (6), 99.9%, 3.1 h, 23 min (1.6× faster)
#   QMTMAMT from QMTYarnykh     193 ms,  7.2 (6), 100%,  3.5 h, 26 min
# The same answer from every start (within 8e-6 at the 99th percentile in every parameter; one
# voxel in 1000 differs by more than 1e-3 for each start, a fit that did not converge in the
# default-start and Sled & Pike runs). The starts against QMTMAMT's answer, median: Sled & Pike
# PSR 0.07%, kmf 2%, T2f 4%, T2m 0.03%; Yarnykh 0.7%, 13%, 17%, 0.5%. Fewer iterations saved than
# the starts' closeness suggests: the solver's default tolerances (xtol 1e-8, ftol 1e-12) take
# the fit to 1e-8 of each parameter, against errors from the noise of about 5% in PSR and 17% in
# kmf (median, against the truth) at this SNR.
# =================================================================================================

using EQUIP, Printf, Random, Statistics

const N = parse(Int, get(ENV, "N", "2000"))          # voxels (N=8 for a quick check)
const NBRAIN = 262_144
const FREE = (:PSR, :kmf, :T2f, :T2m, :M0f)
off = [1e3, 2e3, 4e3, 8e3, 16e3]
lab = (offset = [off; off; 0.0], mtpulse = gaussianpulse(500, 25e-3; raster = 25e-6), mtflip = [fill(500, 5); fill(1000, 5); 0],
       ts = 0.003, TR = 0.050, FA = 10)
rng = MersenneTwister(1)
u(a, b) = a .+ (b - a) .* rand(rng, N)
tissue = (PSR = u(0.05, 0.25), kmf = u(10, 40), T2f = u(0.02, 0.08), T2m = 1e-6 .* u(8, 16), M0f = fill(1000.0, N),
          R1obs = u(0.6, 1.4), B1 = u(0.8, 1.2), B0 = u(-100, 100))
maps = (R1obs = tissue.R1obs, B1 = tissue.B1, B0 = tissue.B0)

mamt = QMTMAMT(; lab...)
tsp = @elapsed (sp = QMTSledPike(; lab...))
yk = QMTYarnykh(; lab...)
truth = merge(map(x -> x isa Real ? fill(x, N) : x, nominal(mamt)), tissue)
Y = simulate(mamt, truth; snr = 800, noise = :rician, rng = MersenneTwister(2))

starts(r) = (; (n => Free(start = r.params[n]) for n in FREE)...)          # every free parameter from r's maps
for m in (mamt, sp, yk)                                                    # compile
    r = fit(m, Y[1:4, :]; map(x -> x[1:4], maps)...)
    m === mamt || fit(mamt, Y[1:4, :]; map(x -> x[1:4], maps)..., starts(r)...)
end
timed(f) = (t = @elapsed (r = f()); (r, t))
span(s) = s < 120 ? @sprintf("%5.1f s  ", s) : s < 7200 ? @sprintf("%5.1f min", s / 60) : @sprintf("%5.2f h  ", s / 3600)
nt = Threads.nthreads()
@printf("== %d voxels, %d threads; QMTSledPike's model built in %.1f s\n", N, nt, tsp)
@printf("   %-34s %9s %9s %18s %8s %22s\n", "fit", "µs/voxel", "its mean", "its median, max", "conv.", "brain: 4 / 32 threads")
row(name, r, t) = @printf("   %-34s %9.0f %9.1f %10.0f %6d %8.1f%% %12s %10s\n", name, 1e6 * t * nt / N, mean(r.iterations),
                          median(r.iterations), maximum(r.iterations), 100 * mean(isconverged(r)),
                          span(t * NBRAIN / N * nt / 4), span(t * NBRAIN / N * nt / 32))

# relative differences, voxel by voxel, from QMTMAMT's answer from its default start
rel(a, b) = abs.(a .- b) ./ abs.(b)
function compare(name, r, ref)
    @printf("   %-34s", name)
    for n in FREE[1:4]
        d = rel(r.params[n], ref.params[n])
        @printf("  %s %8.1e %8.1e %8.1e", n, median(d), quantile(d, 0.99), maximum(d))
    end
    println()
end

results = []
rs, t = timed(() -> fit(sp, Y; maps...));                 row("QMTSledPike", rs, t); push!(results, ("QMTSledPike", rs, t))
r1, t = timed(() -> fit(mamt, Y; maps..., starts(rs)...)); row("QMTMAMT from QMTSledPike", r1, t); push!(results, ("QMTMAMT from QMTSledPike", r1, t))
ry, t = timed(() -> fit(yk, Y; maps...));                 row("QMTYarnykh", ry, t); push!(results, ("QMTYarnykh", ry, t))
r2, t = timed(() -> fit(mamt, Y; maps..., starts(ry)...)); row("QMTMAMT from QMTYarnykh", r2, t); push!(results, ("QMTMAMT from QMTYarnykh", r2, t))
flush(stdout)
r0, t = timed(() -> fit(mamt, Y; maps...));               row("QMTMAMT, default start", r0, t); push!(results, ("QMTMAMT, default start", r0, t))

println("\n== relative differences from QMTMAMT's answer from its default start: median, 99th percentile, largest")
for (name, r, _) in results[1:4]
    compare(name, r, r0)
end
n1 = count(i -> any(rel(r1.params[n][i], r0.params[n][i]) > 1e-3 for n in FREE), 1:N)
n2 = count(i -> any(rel(r2.params[n][i], r0.params[n][i]) > 1e-3 for n in FREE), 1:N)
@printf("   voxels where QMTMAMT's answer differs by more than 1e-3 in a parameter: from Sled & Pike %d, from Yarnykh %d\n", n1, n2)
println("\n== against the truth (QMTMAMT's data): median relative error, PSR and kmf")
for (name, r, _) in (results..., )
    @printf("   %-34s PSR %8.1e   kmf %8.1e\n", name, median(rel(r.params.PSR, tissue.PSR)), median(rel(r.params.kmf, tissue.kmf)))
end
