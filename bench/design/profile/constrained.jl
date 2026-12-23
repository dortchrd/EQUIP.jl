# =================================================================================================
# crlb's search with a profile condition: within 3 of the protocol's own crlb SDs, the misfit
# must rise at least half as steeply as crlb's quadratic assumes (D ≥ 4.5 at PSR = the truth
# ± 3 SDs, each the best fit over 5 kmf starts). 5, 6 and 8 points, 4 starts each; each optimum
# checked by common.jl's `check`.
#
#   julia -t 4 --project=test bench/design/profile/constrained.jl       (about 3 minutes)
#
# Measured 2026-12-23 on design-profile-proto (the package code of main, 75b2c0c), 4 threads, 163 s
# (the searches 143 s, 25–51 s each, 100 000–160 000 evaluations). Every search held the condition,
# at its edge (margin 0.00–0.10): crlb 0.92–1.21, Monte Carlo 3.68–7.61 (3.3–6.4 times crlb),
# 99.9–100% converged, PSR's median 0.054–0.055; 11 of the 12 below the schemes' 7.2–7.3. The best
# on seed 1, 6 points from start 4 (3.68 ± 0.16), is 3.64 on seed 2's independent noise: half the
# schemes' error × time. Monte Carlo tells apart what crlb scores alike: the four 5-point optima,
# crlb 1.18–1.21, Monte Carlo 3.99–7.61. Seed 2 within 8.7% of seed 1 (1.4 standard errors).
# =================================================================================================
include("common.jl")

const ZCHECK = [-3.0, 3.0]

# The search's constraints at x (N points): TI + TD ≥ 0.5 s, then D - z²/2 ≥ 0 at ±3 SDs (a
# point below PSR = 0.002 counts as held: that protocol's SD is too large to compete). An
# infeasible or non-finite x skips the profile
function constraints(objective, x, N)
    xr = r10(x)
    sar = xr[1:N] .+ xr[N+1:2N] .- 0.5
    v = objective(xr)
    (all(>=(0), sar) && isfinite(v)) || return [sar; -4.5; -4.5]
    m = sir(xr, N)
    sd = sqrt(v / scantime(m)) * θ.PSR
    D = profileD(m, sd, ZCHECK)
    held = [θ.PSR + z * sd < 0.002 ? 0.0 : D[i] - z^2 / 2 for (i, z) in enumerate(ZCHECK)]
    return [sar; held]
end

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
