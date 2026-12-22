# Protocol design for a derived quantity: which prediction of its error ranks protocols as Monte
# Carlo does, and does the protocol it picks have the least error? (docs/decisions.md, 2026-12-21)
#
#   dti: DTI's FA, 36 images, n0 = 1–12 at b = 0 and the rest at one b, 300–2500 (276 protocols)
#   dki: DKI's AK, 66 images, n0 ∈ {3, 6, 10} at b = 0, shell 1's share of the rest ∈ {1/3, 1/2,
#        2/3} at b1 ∈ {300, 600, 1000}, the rest at b2 ∈ {1500, 2000, 2500, 3000} (108 protocols),
#        the data from the tissue's compartments (`simulate_with`): DKI's truncation is a bias
#
# cases.jl's wm, crossing and gm, one rotation each; Gaussian noise, SNR 20 at b = 0. A protocol's
# score is the worst tissue's (bias² + SD²)/q², q the quantity's true value, predicted four ways
# (the delta method and 2000 draws, each without and with the second-order noise bias) and judged
# by montecarlo (4000 fits a tissue); then each way's pick at 40,000 fits. Draws with second
# order is ProtocolDesign's score with `weights = (FA = 1,)` (checked here: the same).
#
#   julia -t auto --project=bench bench/validation/dti_dki/design.jl dti|dki OUTDIR [quick]
#
# OUTDIR gets grid.csv. `quick`: four protocols and fewer fits, to check that it runs.
# Measured 2026-12-21 (4 threads; dti 1.5 minutes, dki 10): DTI ranks its protocols as Monte Carlo
# does every way (rank correlation 0.998), each way's pick within 0.1% of the best (0.2932 at
# 40,000 fits). DKI does not: delta 0.758, draws 0.809, delta with second order 0.474, draws with
# it 0.975 (its five best Monte Carlo's five best); the picks at 40,000 fits, delta 0.611, delta
# with second order 0.558, draws and draws with it 0.534, Monte Carlo's best. Predicted over Monte
# Carlo's error, median by tissue: draws with second order 0.93–1.01, delta 0.63–1.38, delta with
# second order 0.98–3.43. ProtocolDesign's score is crlb's draws with second order to 4e-16.
include(joinpath(@__DIR__, "cases.jl"))
using EQUIP: Scenario
using Printf, Statistics

const PART = Symbol(ARGS[1])
const OUT = ARGS[2]
const QUICK = length(ARGS) > 2 && ARGS[3] == "quick"
const SNR = 20
const TNAMES = (:wm, :crossing, :gm)
const WAYS = (:delta, :draws, :delta2, :draws2)    # 2: with the second-order noise bias
const ROT = let rng = Xoshiro(20261221)
    Dict(t => randomrotation(rng) for t in TNAMES)
end
const TRUTH = Dict(t => truth(PART, t, ROT[t]) for t in TNAMES)
const DIRS = Dict{Int,Vector{SVector{3,Float64}}}()
dirs(k) = get!(() -> uniformdirections(k), DIRS, k)

# The tissue's own signal, S0·Σ f·exp(−b gᵀDg) over its compartments (rotated): DKI's data
comps(t) = [(f, SMatrix{3,3,Float64}(ROT[t] * D * ROT[t]')) for (f, D) in TISSUES[t]]
const C_WM, C_CROSSING, C_GM = comps(:wm), comps(:crossing), comps(:gm)
mix(cs, b, g) = sum(f * exp(-b * dot(g, D * g)) for (f, D) in cs)
@mrimodel MixWM(b, g; S0 = Free(start = :scale, lower = 0)) = S0 * mix(C_WM, b, g)
@mrimodel MixCrossing(b, g; S0 = Free(start = :scale, lower = 0)) = S0 * mix(C_CROSSING, b, g)
@mrimodel MixGM(b, g; S0 = Free(start = :scale, lower = 0)) = S0 * mix(C_GM, b, g)
const MIX = Dict(:wm => MixWM, :crossing => MixCrossing, :gm => MixGM)

# Each grid's protocols, as (label, encoding); n0 images at b = 0 (their direction unused)
bzero(n0) = (fill(0.0, n0), fill(SVector(1.0, 0, 0), n0))
function dtigrid()
    one(n0, b) = (@sprintf("%2d b0, b %4.0f", n0, b),
                  (b = [bzero(n0)[1]; fill(b, 36 - n0)], g = [bzero(n0)[2]; dirs(36 - n0)]))
    return [one(n0, b) for n0 in 1:12 for b in 300.0:100.0:2500.0]
end
function dkigrid()
    function one(n0, share, b1, b2)
        n1 = round(Int, share * (66 - n0))
        n2 = 66 - n0 - n1
        return (@sprintf("%2d/%2d/%2d b %4.0f/%4.0f", n0, n1, n2, b1, b2),
                (b = [bzero(n0)[1]; fill(b1, n1); fill(b2, n2)],
                 g = [bzero(n0)[2]; dirs(n1); dirs(n2)]))
    end
    return [one(n0, share, b1, b2) for n0 in (3, 6, 10), share in (1 / 3, 1 / 2, 2 / 3),
            b1 in (300.0, 600.0, 1000.0), b2 in (1500.0, 2000.0, 2500.0, 3000.0)][:]
end

const FITTED = PART === :dti ? DTI : DKI
const Q = PART === :dti ? :FA : :AK
const GRID = PART === :dti ? dtigrid() : dkigrid()
const QT = Dict(t => derived(FITTED(; GRID[1][2]...), TRUTH[t])[Q] for t in TNAMES)
dataof(t, enc) = PART === :dti ? nothing : MIX[t](; enc...) => (S0 = S0,)

# One protocol and tissue: the four predictions of (bias² + SD²)/q², and Monte Carlo's
function scores(enc, t; n, seed)
    m, θ, data = FITTED(; enc...), TRUTH[t], dataof(t, enc)
    r(c) = (c.bias[Q]^2 + c.sd[Q]^2) / QT[t]^2
    p(; kw...) = r(crlb(m, θ; snr = SNR, simulate_with = data, kw...))
    mc = montecarlo(m, θ; snr = SNR, noise = :gaussian, simulate_with = data, n,
                    rng = Xoshiro(seed))
    return (delta = p(), draws = p(draws = 2000), delta2 = p(secondorder = true),
            draws2 = p(secondorder = true, draws = 2000), mc = r(mc), conv = mc.converged)
end

ranks(v) = invperm(sortperm(v))
spearman(a, b) = let ra = ranks(a), rb = ranks(b), n = length(a)
    1 - 6 * sum(abs2, ra .- rb) / (n * (n^2 - 1))
end

function main()
    mkpath(OUT)
    grid = QUICK ? GRID[1:4] : GRID
    nmc, nbig = QUICK ? (200, 1000) : (4000, 40_000)
    println("$PART, SNR $SNR; $Q: ", join(("$t $(round(QT[t]; digits = 3))" for t in TNAMES), ", "))

    # ProtocolDesign's score at every protocol: the worst tissue's draws with second order
    d = ProtocolDesign(FITTED(; grid[1][2]...), [Scenario(FITTED, TRUTH[t]) for t in TNAMES];
                       snr = SNR, acquisition = (b = (0.0, 3000.0),), scantime = m -> 1.0,
                       weights = NamedTuple{(Q,)}((1,)),
                       simulate_with = [dataof(t, grid[1][2]) for t in TNAMES])

    # Each protocol's scores in each tissue, the worst tissue's by each way, and the design's
    function scored(label, enc)
        s = Dict(t => scores(enc, t; n = nmc, seed = 1) for t in TNAMES)
        worst = NamedTuple{(WAYS..., :mc)}(Tuple(maximum(getfield(s[t], k) for t in TNAMES)
                                                for k in (WAYS..., :mc)))
        return (; label, enc, s, worst..., design = d(FITTED(; enc...)),
                conv = minimum(s[t].conv for t in TNAMES))
    end
    t0 = time()
    rows = [scored(label, enc) for (label, enc) in grid]
    @printf("%d protocols in %.0f s\n", length(rows), time() - t0)
    open(joinpath(OUT, "grid.csv"), "w") do io
        println(io, "protocol,", join(("$(k)_$t" for k in (WAYS..., :mc) for t in TNAMES), ","))
        for r in rows
            println(io, '"', r.label, '"', ",", join((getfield(r.s[t], k) for k in (WAYS..., :mc)
                                             for t in TNAMES), ","))
        end
    end

    J(k) = [getfield(r, k) for r in rows]
    @printf("ProtocolDesign against draws with second order: largest relative difference %.1e\n",
            maximum(abs.(J(:design) ./ J(:draws2) .- 1)))
    @printf("lowest convergence of the fits: %.3f\n", minimum(J(:conv)))
    println("rank agreement with montecarlo: ",
            join((@sprintf("%s %.3f", k, spearman(J(k), J(:mc))) for k in WAYS), ", "))
    for t in TNAMES
        ratio(k) = median(r.s[t][k] / r.s[t].mc for r in rows)
        println("$t, predicted/montecarlo, median: ",
                join((@sprintf("%s %.2f", k, ratio(k)) for k in WAYS), ", "))
    end

    # Each way's five best by montecarlo, and their mean excess over montecarlo's best
    mc = J(:mc)
    for k in (WAYS..., :mc)
        top = sortperm(J(k))[1:min(5, length(rows))]
        @printf("%-6s top 5: %s; montecarlo %s, mean excess %.0f%%\n", k,
                join((rows[i].label for i in top), "; "),
                join((@sprintf("%.3f", mc[i]) for i in top), " "),
                100 * (mean(mc[top]) / minimum(mc) - 1))
    end

    # Each way's pick, judged at 40,000 fits a tissue
    println("each way's pick at $nbig fits (worst tissue):")
    picks = Dict(k => argmin(J(k)) for k in (WAYS..., :mc))
    for k in (WAYS..., :mc)
        i = picks[k]
        big = maximum(scores(rows[i].enc, t; n = nbig, seed = 2).mc for t in TNAMES)
        @printf("  %-6s %s: %.4f\n", k, rows[i].label, big)
    end
end
main()
