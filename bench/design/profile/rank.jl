# =================================================================================================
# Do crlb, the noise-free profile and Monte Carlo rank SIR protocols alike? crlb's own search
# (PSR's relative MSE × T, protocols rounded to 10 ms): set A, the distinct optima of 6 starts
# at 5, 6, 8, 10 and 12 points; set B, the best 8-point optimum and 12 jitters of it (each value
# × e^(0.25 z), kept if feasible); the two published schemes. Each checked by common.jl's
# `check`; then the rank correlations with Monte Carlo's score.
#
#   julia -t 4 --project=test bench/design/profile/rank.jl              (about 1 minute)
#
# Measured 2026-12-23 on design-profile-proto (the package code of main, 75b2c0c), 4 threads, 46 s
# (the searches 16.5 s). Distinct optima: 2, 2, 3, 4 and 4 at 5 to 12 points. Set A: crlb
# 0.665–0.694, Monte Carlo 117–435 (168–654 times crlb), 58–80% converged, PSR's median 0.126–0.171
# (the truth 0.05), D beyond 3 SDs at most 0.1. The 8-point optimum is three settings: TI 0.01 s
# (three points, TD 3.2–3.8 s), TI 0.13–0.16 s (four, TD 2.8–2.9 s), TI 1.56 s (one, TD 0.01 s).
# Set B: crlb 0.74–1.37, Monte Carlo 23–335, D at most 1.0; the best jitter (9, Monte Carlo 23.2 ±
# 0.7) still three times the schemes. The 16-point scheme: crlb 2.66, Monte Carlo 7.32 ± 0.39, D
# 4.8; the 5-point: 1.30, 7.23 ± 0.22, 2.4. Seed 2 within 6.5% of seed 1 throughout. Rank
# correlation with Monte Carlo over the 30: crlb -0.73, second order 0.79, the profile 0.68.
# =================================================================================================
include("common.jl")

t0 = time()
jobs = [(N, s) for N in (5, 6, 8, 10, 12) for s in 1:6]
found = Vector{Any}(undef, length(jobs))
Threads.@threads :dynamic for j in eachindex(jobs)
    N, s = jobs[j]
    objective = designobjective(N)               # one per task: ProtocolDesign has buffers
    x, _ = search(objective, x -> x[1:N] .+ x[N+1:2N] .- 0.5, N, s)
    found[j] = (N, x, objective(x))
end
@printf("searches: %.1f s\n", time() - t0)

A = []
for N in (5, 6, 8, 10, 12)
    fs = sort([f for f in found if f[1] == N && isfinite(f[3])]; by = last)
    kept = []
    for f in fs                                  # optima within 0.1% counted as one
        any(k -> abs(k[3] / f[3] - 1) < 1e-3, kept) || push!(kept, f)
    end
    @printf("%2d points: %d of 6 finite, %d distinct\n", N, length(fs), length(kept))
    append!(A, [("A, $N points, $i", sir(f[2], N)) for (i, f) in enumerate(kept)])
end
best8 = sort([f for f in found if f[1] == 8 && isfinite(f[3])]; by = last)[1][2]
objective8 = designobjective(8)
B = [("B, 8-point optimum", sir(best8, 8))]
rng = Xoshiro(7)
while length(B) < 13
    x = clamp.(r10(best8 .* exp.(0.25 .* randn(rng, 16))), 0.01, 10.0)
    feasible = all(x[1:8] .+ x[9:16] .>= 0.5) && isfinite(objective8(x))
    feasible && push!(B, ("B, jitter $(length(B))", sir(x, 8)))
end
println("best 8-point optimum: ", settings(B[1][2]))

rows = [check(label, m) for (label, m) in [A; B; REFERENCES]]
rk(x) = invperm(sortperm(x))                     # each value's rank, 1 for the smallest
spearman(a, b) = cor(rk(a), rk(b))
mc = [r.mc1 for r in rows]
@printf("rank correlation with Monte Carlo (%d protocols): crlb %.2f, second order %.2f",
        length(rows), spearman([r.crlb1 for r in rows], mc), spearman([r.crlb2 for r in rows], mc))
@printf(", profile %.2f (the higher D, the better)\n", spearman(-[r.Dfar for r in rows], mc))
@printf("total: %.1f s\n", time() - t0)
