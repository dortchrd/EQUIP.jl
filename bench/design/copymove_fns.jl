# The copy move as design's search had it from 2026-12-01 to 2026-12-02 (src/design/search.jl's
# `_drawpc` and `_copypoint!`, removed after ablation.jl showed that with the rearrangement step
# it no longer helped), for the benchmarks that measured it: rearrange.jl, ablation.jl,
# sir8_families.jl (copystrategies.jl and copymove.jl have their own).
drawpc(rng) = rand(rng) < 0.5 ? 0.0 : 0.25           # a member's probability of copying: 0 or 0.25
function copypoint!(x, rng, N, fields)               # point k's settings onto point j ≠ k
    k = rand(rng, 1:N)
    j = rand(rng, 1:N); while j == k; j = rand(rng, 1:N); end
    for off in fields                                # field blocks: point i of the field at x[off + i]
        x[off + j] = x[off + k]
    end
    return x
end
