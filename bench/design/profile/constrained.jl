# =================================================================================================
# crlb's search with a profile condition: within 3 of the protocol's own crlb SDs, the misfit
# must rise at least a given fraction as steeply as crlb's quadratic assumes (D ≥ fraction × 9
# at PSR = the truth ± 3 SDs, each the best fit over 5 kmf starts). The arguments: the tissue
# (common.jl) and the fraction, 0.5 by default; 0 searches on crlb alone. 5, 6 and 8 points,
# 4 starts each; each optimum checked by common.jl's `check`.
#
#   julia -t 4 --project=test bench/design/profile/constrained.jl [lesion|wm] [fraction]
#                                                                       (about 3 minutes)
#
# Measured 2026-12-23 (lesion, a half) on design-profile-proto (the package code of main, 75b2c0c),
# 4 threads, 163 s (the searches 143 s, 25–51 s each, 100 000–160 000 evaluations). Every search
# held the condition, at its edge (margin 0.00–0.10): crlb 0.92–1.21, Monte Carlo 3.68–7.61
# (3.3–6.4 times crlb), 99.9–100% converged, PSR's median 0.054–0.055; 11 of the 12 below the
# schemes' 7.2–7.3. The best on seed 1, 6 points from start 4 (3.68 ± 0.16), is 3.64 on seed 2's
# independent noise: half the schemes' error × time. Monte Carlo tells apart what crlb scores
# alike: the four 5-point optima, crlb 1.18–1.21, Monte Carlo 3.99–7.61. Seed 2 within 8.7% of seed
# 1 (1.4 standard errors).
#
# The other runs, the same day, 2.5 to 3.5 minutes each. In white matter the 16-point scheme scores
# crlb 3.46, Monte Carlo 5.09; the 5-point 1.86, 6.58.
#   - lesion 0.25: crlb 0.77–0.97, Monte Carlo 16.2–29.5, 98.9–100% converged, D beyond 3 SDs 2.3:
#     too loose, the profile flat far beyond 3 SDs (valleys.jl).
#   - lesion 1: crlb 10.3–13.7 (relative SD near 100%), Monte Carlo 7.7–33.1, 91.2–100% converged,
#     PSR's median 0.053–0.104: too strict; with an SD that large the point at -3 SDs falls below
#     PSR = 0.002, where the condition counts as held, so only the high side is checked.
#   - wm 0 (crlb alone): crlb 0.19–0.22, Monte Carlo 4.5–21.1, 93.3–100% converged, PSR's median
#     0.29–0.45 (the truth 0.2), D beyond 3 SDs at most 0.2.
#   - wm 0.25: crlb 0.21–0.25, Monte Carlo 0.84–0.93, 100% converged.
#   - wm 0.5: crlb 0.23–0.29, Monte Carlo 0.34–0.43 (1.4–1.6 times crlb), 100% converged, PSR's
#     median 0.203–0.208: 12–15 times better than the 16-point scheme.
#   - wm 1: crlb 0.61–0.82, Monte Carlo 0.63–0.84, crlb's verdict `holds` for all twelve.
# =================================================================================================
include("common.jl")

const ZCHECK = [-3.0, 3.0]
const FRACTION = length(ARGS) < 2 ? 0.5 : parse(Float64, ARGS[2])

# The search's constraints at x (N points): TI + TD ≥ 0.5 s, then D - fraction × z² ≥ 0 at ±3
# SDs. A point below PSR = 0.002 counts as held, which lets a protocol with a very large SD escape
# the low side's check. An infeasible or non-finite x skips the profile, and fraction 0 always does
function constraints(objective, x, N)
    xr = r10(x)
    sar = xr[1:N] .+ xr[N+1:2N] .- 0.5
    FRACTION == 0 && return sar
    v = objective(xr)
    (all(>=(0), sar) && isfinite(v)) || return [sar; -9FRACTION; -9FRACTION]
    m = sir(xr, N)
    sd = sqrt(v / scantime(m)) * θ.PSR
    D = profileD(m, sd, ZCHECK)
    held = [θ.PSR + z * sd < 0.002 ? 0.0 : D[i] - FRACTION * z^2
            for (i, z) in enumerate(ZCHECK)]
    return [sar; held]
end
println("tissue $TISSUE, fraction $FRACTION")

t0 = time()
jobs = [(N, s) for N in (5, 6, 8) for s in 1:4]
found = Vector{Any}(undef, length(jobs))
Threads.@threads :dynamic for j in eachindex(jobs)
    N, s = jobs[j]
    objective = designobjective(N)               # one per task: ProtocolDesign has buffers
    t = @elapsed x, r = search(objective, x -> constraints(objective, x, N), N, s)
    found[j] = (N, s, x, minimum(constraints(objective, x, N)), t, r.evaluations)
end
@printf("searches: %.1f s\n", time() - t0)
for (N, s, x, margin, t, evaluations) in found
    check("$N points, start $s", sir(x, N))
    @printf("    condition %s (margin %.2f); search %.0f s, %d evaluations\n    %s\n",
            margin >= 0 ? "held" : "broken", margin, t, evaluations, settings(sir(x, N)))
end
check.(first.(REFERENCES), last.(REFERENCES))
@printf("total: %.1f s\n", time() - t0)
