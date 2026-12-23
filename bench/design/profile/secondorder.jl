# =================================================================================================
# The search on crlb's second-order score (PSR's relative MSE × T, the bias to second order):
# does a score that sees more than the quadratic avoid the protocols the first-order search
# finds? 5 and 8 points, 4 starts each; each optimum checked by common.jl's `check`.
#
#   julia -t 4 --project=test bench/design/profile/secondorder.jl       (about 2 minutes)
#
# Measured 2026-12-23 on design-profile-proto (the package code of main, 75b2c0c), 4 threads, 93 s
# (the searches 79 s): the second-order score 0.73–0.85 (first order the same within 0.001), Monte
# Carlo 44–60 (57–61 times crlb), 80–94% converged, D beyond 3 SDs 0.2–0.9. Better than the
# first-order search's 117–435, six times worse than the schemes' 7.2–7.3: the noise's bias to
# second order is a local expansion too, and small where the misfit is flat far from the truth.
# =================================================================================================
include("common.jl")

# The second-order score of the protocol x (N points), Inf where crlb is not finite
function score2(x, N)
    v = crlbscore(sir(x, N); secondorder = true)[1]
    return isfinite(v) ? v : Inf
end

t0 = time()
jobs = [(N, s) for N in (5, 8) for s in 1:4]
found = Vector{Any}(undef, length(jobs))
Threads.@threads :dynamic for j in eachindex(jobs)
    N, s = jobs[j]
    found[j] = (N, s, search(x -> score2(x, N), x -> x[1:N] .+ x[N+1:2N] .- 0.5, N, s)[1])
end
@printf("searches: %.1f s\n", time() - t0)
for (N, s, x) in found
    check("$N points, start $s", sir(x, N))
    println("    ", settings(sir(x, N)))
end
check.(first.(REFERENCES), last.(REFERENCES))
@printf("total: %.1f s\n", time() - t0)
