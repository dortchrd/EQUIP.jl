# =================================================================================================
# Protocol design and a parameter on its bound: crlb holds a free parameter that ends on its bound
# in the noise-free fit there (SD 0), which the noisy fits are not, so a design could favour such
# protocols. Dortch 2018's Table 2 design (kmf fixed at 12.5; Sf bounded at −1.05, truth −1.0)
# over 20,000 random protocols and at the search's optimum, then crlb against Monte Carlo at one.
#
#   julia -t auto --project=test bench/crlb_review/design_onbound.jl     (about 2 minutes)
#
# Measured 2026-12-13 on b6fe23e: 84 of the best 100 random protocols put WM_I's Sf on the bound,
# scoring on median 0.44 of the same protocols with the bound at −1.5; the optimum not among them.
# Since then such protocols score Inf (docs/decisions.md, 2026-12-13): on later code the counts
# are 0; run it on b6fe23e to see the old behaviour.
# =================================================================================================

using EQUIP, Random, Statistics
using EQUIP: Scenario, _protocol, _crlb!, _rank
tissues = (:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion)
bounds4 = (PSR = Free(lower = 0, upper = 1), R1f = Free(lower = 0, upper = 3),
           Sf = Free(lower = -1.05, upper = 0), M0f = Free(lower = 0, upper = 10))
st(m) = sum(m.TI .+ m.TD .+ 0.3)
g(m) = m.TI .+ m.TD .- 0.5
m4 = QMTSIR(; SIR_4POINT..., magnitude = false)
s4 = [Scenario(QMTSIR, nominal(QMTSIR, t); kmf = 12.5, bounds4...) for t in tissues]
d4 = ProtocolDesign(m4, s4; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                    scantime = st, constraints = g)

# Which scenarios leave which parameters on a bound at protocol x
function pinned(d, x)
    p = _protocol(d, x)
    out = String[]
    for gr in d.groups, i in eachindex(gr.truths)
        k = _crlb!(gr.cache, p, gr.truths[i], gr.σ2[i])
        for (j, n) in enumerate(keys(k.fit))
            k.pinned[j] && push!(out, "$(tissues[gr.index[i]]):$n")
        end
    end
    return out
end

rng = MersenneTwister(5)
vals, pins = Float64[], Vector{String}[]
for _ in 1:20_000
    x = d4.lower .+ rand(rng, length(d4.lower)) .* (d4.upper .- d4.lower)
    v = d4(x)
    isfinite(v) || continue
    push!(vals, v); push!(pins, pinned(d4, x))
end
anyp = .!isempty.(pins)
println("random feasible protocols: ", length(vals), "; with a parameter on a bound: ", count(anyp))
o = sortperm(vals)
for q in (10, 100, 1000)
    println("  the best $q: ", count(anyp[o[1:q]]), " with one on a bound")
end
counts = Dict{String,Int}()
foreach(p -> foreach(s -> counts[s] = get(counts, s, 0) + 1, p), pins)
println("  which: ", sort(collect(counts); by = last, rev = true))
println("median objective: on a bound ", median(vals[anyp]), ", not ", median(vals[.!anyp]))

r = design(d4; starts = 3, rng = MersenneTwister(3))
println("search optimum: ", r.value, "; TI ", round.(r.protocol.TI; digits = 3), " TD ",
        round.(r.protocol.TD; digits = 3))
println("  on a bound at the optimum: ", pinned(d4, [r.protocol.TI; r.protocol.TD]))

# The same protocols judged with Sf's bound far away (−1.5): what the bound changes in the objective
bw = merge(bounds4, (Sf = Free(lower = -1.5, upper = 0),))
sw = [Scenario(QMTSIR, nominal(QMTSIR, t); kmf = 12.5, bw...) for t in tissues]
dw = ProtocolDesign(m4, sw; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                    scantime = st, constraints = g)
rng = MersenneTwister(5)
xs = Vector{Float64}[]
for _ in 1:20_000
    x = d4.lower .+ rand(rng, length(d4.lower)) .* (d4.upper .- d4.lower)
    isfinite(d4(x)) && push!(xs, x)
end
best = xs[o[1:100]]
ratio = [d4(x) / dw(x) for x in best]
println("the best 100 random: objective with the bound / without: median ",
        round(median(ratio); digits = 3), ", range ", round.(extrema(ratio); digits = 3))
println("the search's optimum without the bound: ", dw([r.protocol.TI; r.protocol.TD]),
        " (with: ", r.value, ")")

# One pinned protocol among the best: crlb against Monte Carlo for WM_I (Sf on its bound)
xp = first(x for x in best if "SIR_WM_I:3" in pinned(d4, x))
p = _protocol(d4, xp)
mp = QMTSIR(; TI = collect(p.TI), TD = collect(p.TD), magnitude = false)
θ = nominal(QMTSIR, :SIR_WM_I)
c = crlb(mp, θ; snr = 200, kmf = 12.5, bounds4...)
mc = montecarlo(mp, θ; snr = 200, noise = :gaussian, kmf = 12.5, bounds4..., n = 4000,
                rng = MersenneTwister(2))
println("protocol TI ", round.(p.TI; digits = 3), " TD ", round.(p.TD; digits = 3), "; onbound ",
        c.onbound)
for n in (:PSR, :R1f, :Sf, :M0f)
    r3(x) = round(getfield(x, n); sigdigits = 3)
    println("  ", rpad(n, 4), " crlb bias ", r3(c.bias), " sd ", r3(c.sd), " | MC bias ",
            r3(mc.bias), " sd ", r3(mc.sd))
end
println("  MC Sf at the bound: ", round(mean(mc.result.params.Sf .<= -1.05 + 1e-9); digits = 3))
