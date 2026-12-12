# =================================================================================================
# bench/magnetizationtransfer/mamt_tolerance.jl: QMTMAMT's fits stopped at a tolerance set by the noise
#
#     julia -t 4 --project=test bench/magnetizationtransfer/mamt_tolerance.jl     (about ten minutes)
#
# The question (the owner, 2026-11-30): mamt_starts.jl found the fits' last iterations spent on
# the solver's default tolerances (xtol 1e-8, ftol 1e-12: each parameter to 1e-8 of itself), far
# below the noise. How many iterations does a tolerance tied to the noise save, and how far do
# the answers move, in units of each voxel's SD?
#
# Why ftol measures the remaining error against the noise: the solver stops when the SSE's
# relative decrease, actual and predicted, is below ftol. Near the answer, a parameter error δ
# leaves an excess SSE of δᵀJᵀJδ = σ²·|δ|² with δ in units of the SDs (Cov = σ²(JᵀJ)⁻¹), while
# SSE ≈ (m − p)·σ² (here 11 images, 5 free parameters: 6σ²). So stopping at ftol leaves an error
# of about √(ftol·(m − p)) SDs: 1e-4 → 0.02 SD, 1e-5 → 0.008, 1e-6 → 0.002.
#
# mamt_starts.jl's protocol, tissue and data (the same N voxels), QMTMAMT from its default start
# and from QMTSledPike's maps, each at the default tolerances and at ftol 1e-4, 1e-5, 1e-6
# (`solver = LM(ftol = ...)`; xtol and gtol at their defaults, any test stops the fit). The
# answers against the default-start, default-tolerance one, |Δθ| / SD, the SD from that fit's
# JᵀJ with the noise known (σ = M0f / SNR = 1.25, `stderror(res; σ)`).
#
# Measured 2026-11-30 (N = 1000, 4 threads, a cloud container; QMTSledPike's fit, the start,
# 0.23 ms a voxel, the brain 15 s on 4 threads): CPU a voxel, mean iterations, the brain on 4 and
# 32 threads, |Δθ|/SD at the 99th percentile and largest over the five parameters:
#   default start, default tolerances   285 ms, 10.0, 5.2 h, 39 min   (the reference)
#   default start, ftol 1e-6            214 ms,  6.9, 3.9 h, 29 min   3e-4, 9e-4
#   default start, ftol 1e-5            209 ms,  6.5, 3.8 h, 29 min   1e-3, 3e-3
#   default start, ftol 1e-4            194 ms,  6.1, 3.5 h, 26 min   4e-3, 2e-2
#   from Sled & Pike, default tol.      181 ms,  6.4, 3.3 h, 25 min   8e-6, 7e-2 (one voxel)
#   from Sled & Pike, ftol 1e-6         113 ms,  3.3, 2.1 h, 16 min   4e-4, 7e-2 (the same voxel)
#   from Sled & Pike, ftol 1e-5         106 ms,  3.1, 1.9 h, 15 min   8e-4, 8e-3
#   from Sled & Pike, ftol 1e-4          91 ms,  2.5, 1.7 h, 13 min   2e-3, 1e-2
# For scale, the errors from the noise: median |θ̂ − θ|/SD 0.5-0.7 (as a normal's, 0.67). So
# Sled & Pike's start with ftol 1e-5 is 2.7× faster than the default fit and moves the answers by
# under 1e-3 SD in 99% of voxels, 8e-3 SD at most (√(ftol·(m − p)) = 8e-3 SD, the estimate
# above, as a bound). The one voxel moving 7e-2 SD at the tighter tolerances: the reference's
# fit there did not converge (99.9%), the looser ones from Sled & Pike did. In the data's own
# metric (the SSE above the reference's, which flat valleys cannot hide; the second run, the
# same numbers to 3%): from Sled & Pike at ftol 1e-5 the distance left is 2e-5 SD (median),
# 9e-4 (99th percentile), 4e-3 at most; at 1e-4, 9e-3 at most. So no voxel stops early in a
# valley here, the failure that kept the defaults tight for kurtosis (design.md, "Stopping
# tolerances against the noise"). T2f was on a bound (1 ms or 0.5 s; its SD then NaN) in 35 of
# the 1000 voxels, identical in every fit from every start: this protocol barely determines T2f.
# =================================================================================================

using EQUIP, Printf, Random, Statistics
using EQUIP: LM

const N = parse(Int, get(ENV, "N", "1000"))          # voxels (N=8 for a quick check)
const NBRAIN = 262_144
const FREE = (:PSR, :kmf, :T2f, :T2m, :M0f)
const σ = 1000 / 800
off = [1e3, 2e3, 4e3, 8e3, 16e3]
lab = (offset = [off; off; 0.0], mtpulse = gaussianpulse(500, 25e-3; raster = 25e-6), mtflip = [fill(500, 5); fill(1000, 5); 0],
       ts = 0.003, TR = 0.050, FA = 10)
rng = MersenneTwister(1)
u(a, b) = a .+ (b - a) .* rand(rng, N)
tissue = (PSR = u(0.05, 0.25), kmf = u(10, 40), T2f = u(0.02, 0.08), T2m = 1e-6 .* u(8, 16), M0f = fill(1000.0, N),
          R1obs = u(0.6, 1.4), B1 = u(0.8, 1.2), B0 = u(-100, 100))
maps = (R1obs = tissue.R1obs, B1 = tissue.B1, B0 = tissue.B0)

mamt = QMTMAMT(; lab...)
sp = QMTSledPike(; lab...)
truth = merge(map(x -> x isa Real ? fill(x, N) : x, nominal(mamt)), tissue)
Y = simulate(mamt, truth; snr = 800, noise = :rician, rng = MersenneTwister(2))

starts(r) = (; (n => Free(start = r.params[n]) for n in FREE)...)
solvers = (("default tolerances", LM()), ("ftol 1e-6", LM(ftol = 1e-6)), ("ftol 1e-5", LM(ftol = 1e-5)), ("ftol 1e-4", LM(ftol = 1e-4)))
small = map(x -> x[1:4], maps)
rs4 = fit(sp, Y[1:4, :]; small...)
for (_, s) in solvers                                                        # compile
    fit(mamt, Y[1:4, :]; small..., solver = s)
    fit(mamt, Y[1:4, :]; small..., starts(rs4)..., solver = s)
end
span(s) = s < 120 ? @sprintf("%5.1f s  ", s) : s < 7200 ? @sprintf("%5.1f min", s / 60) : @sprintf("%5.2f h  ", s / 3600)
nt = Threads.nthreads()
tsp = @elapsed (rs = fit(sp, Y; maps...))
@printf("== %d voxels, %d threads; QMTSledPike's fit (the start) %.0f µs a voxel, the brain %s on 4 threads\n", N, nt,
        1e6 * tsp * nt / N, span(tsp * NBRAIN / N * nt / 4))

results = []
for (start, kw) in (("default start", NamedTuple()), ("from QMTSledPike", starts(rs))), (sname, s) in solvers
    t = @elapsed (r = fit(mamt, Y; maps..., kw..., solver = s))
    push!(results, (start, sname, r, t))
end
r0 = results[1][3]                                                           # default start, default tolerances
sd = stderror(r0; σ)
println("   QMTMAMT                               CPU a voxel   its mean (median)  conv.   brain: 4 / 32 threads   |Δθ|/SD: median, 99th pct, largest (PSR, kmf, T2f, T2m, M0f)")
for (start, sname, r, t) in results
    @printf("   %-17s %-18s %8.0f ms   %6.1f (%3.0f)   %6.1f%%   %10s %10s ", start, sname, 1e3 * t * nt / N, mean(r.iterations),
            median(r.iterations), 100 * mean(isconverged(r)), span(t * NBRAIN / N * nt / 4), span(t * NBRAIN / N * nt / 32))
    for n in FREE
        z = filter(isfinite, abs.(r.params[n] .- r0.params[n]) ./ sd[n])    # voxels with an SD
        @printf("  %s %.0e %.0e %.0e", n, median(z), quantile(z, 0.99), maximum(z))
    end
    println()
    flush(stdout)
end
println("\n== the errors from the noise, for scale: median |θ̂ − θ|/SD over the voxels (default start, default tolerances);")
println("   voxels without an SD (the parameter on a bound) left out above")
for n in FREE[1:4]
    @printf("   %s %.2f (%d without)", n, median(filter(isfinite, abs.(r0.params[n] .- tissue[n]) ./ sd[n])), count(!isfinite, sd[n]))
end
println()

# In the data's own metric, which a flat valley cannot hide: the SSE above the reference's, over σ²,
# is |δ|² with δ in SDs (the excess SSE of an error δ, above), so its square root is the distance
# left to the minimum in SDs, flat valleys included (a negative excess: the fit found a lower SSE
# than the reference's, where that one stopped short or found another minimum)
println("\n== the distance left in the data's metric, √(max(SSE − SSE_ref, 0)/σ²) in SDs: median, 99th percentile, largest;")
println("   voxels with SSE below the reference's by more than 1e-6 σ²; and T2f in the voxels without its SD (on a bound)")
flat = findall(!isfinite, sd.T2f)
for (start, sname, r, t) in results[2:end]
    e = (r.sse .- r0.sse) ./ σ^2
    d = sqrt.(max.(e, 0))
    dT2f = abs.(r.params.T2f[flat] .- r0.params.T2f[flat]) ./ r0.params.T2f[flat]
    @printf("   %-17s %-18s  %.0e %.0e %.0e   below: %d   T2f in the %d flat voxels: |Δ|/T2f median %.0e, largest %.0e\n",
            start, sname, median(d), quantile(d, 0.99), maximum(d), count(<(-1e-6), e), length(flat),
            isempty(flat) ? NaN : median(dT2f), isempty(flat) ? NaN : maximum(dT2f))
end
