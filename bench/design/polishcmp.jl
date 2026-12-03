# =================================================================================================
# The polish: Optim's Nelder–Mead (design's) against NLopt's BOBYQA and SLSQP on the minimax form
#
#     julia --project=bench bench/design/polishcmp.jl        (about 5 minutes)
#
# The question (the owner, 2026-12-03: "is Nelder Mead the right approach? ... in MATLAB,
# polishing is done ... with fmincon ... let's think about if we can make this slightly faster").
# MATLAB's documentation (read 2026-12-03): ga's HybridFcn is [] by default, or fminsearch
# (Nelder–Mead), patternsearch, fminunc or fmincon; fmincon's default algorithm is interior-point
# (also sqp, sqp-legacy, active-set, trust-region-reflective), gradients by forward finite
# differences unless supplied, the Hessian a BFGS approximation; fminimax "solves a minimax
# problem by converting it into a goal attainment problem" (SQP). Here, from the same starting
# protocols (each start's search result, 3 seeds, and from each polished one 3 protocols with one
# point moved, as the rearrangement step's full polishes start from), on five problems:
#   - Nelder–Mead as `_polish` (200·D iterations);
#   - BOBYQA (NLopt LN_BOBYQA: derivative-free, quadratic models, bounds; infeasible points
#     valued 1e6 times the start's);
#   - SLSQP (NLopt LD_SLSQP) on min t s.t. each scenario's value × T ≤ t and the protocol's
#     constraints, as fminimax rewrites it; gradients by forward differences (D + 1 evaluations).
# Counted: evaluations, and the value against the best of the three from the same start.
#
# Measured 2026-12-03 (recorded in docs/design.md). Median evaluations; starts at the best of three:
#                            Nelder–Mead          BOBYQA                    SLSQP (minimax)
#     SIR 8-point (12)       4842, 9 of 12        340, 1 (median 2.1% up)   1984, 2 (median 5.5% up)
#     SIR 4-point (3)        1109, ≤ 0.0001% up   156, ≤ 0.001% up          172, all
#     T1 with TD, 6 (12)     3601, 3 (0.0001%)    264, 0 (median 0.27% up)  372, 9
#     pulsed MT (7)          15, 3                178, 6                    74, 5
#     CW qMT (10)            699, 5               306, 10                   139, 4 (some far off)
# BOBYQA, about 10 times fewer evaluations, stops early at the maximum's corner (the 8-point SIR
# 2.1% worse); SLSQP, best on the 6-point T1, fails badly where finite differences meet a corner
# or a nearly singular protocol; Nelder–Mead the one that reaches the best on the minimax
# problems: kept. Its weakness seen: from a moved protocol on the pulsed-MT and CW-qMT problems it
# stopped after 15 evaluations (its first simplex past the SAR constraint), harmless in `design`
# today (their optima do not repeat settings, the step finds nothing there either).
# =================================================================================================
using EQUIP, Random, Printf, Statistics
import NLopt
include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))
const ALL = [PROBLEMS; HELDOUT]
val(d, x) = EQUIP._objective(EQUIP._rank(d, clamp.(x, d.lower, d.upper)))

function nm(d, x)
    xp, sp, n = EQUIP._polish(d, copy(x), EQUIP._rank(d, x); iterations = 200 * length(x))
    return EQUIP._objective(sp), n
end
function bobyqa(d, x)
    lo, hi = d.lower, d.upper; D = length(x); n = Ref(0)
    v0 = val(d, x); big = 1e6 * abs(v0)
    f(y, g) = (n[] += 1; v = val(d, y); isfinite(v) ? v : big)
    o = NLopt.Opt(:LN_BOBYQA, D); o.lower_bounds = lo; o.upper_bounds = hi
    o.min_objective = f; o.ftol_rel = 1e-10; o.xtol_rel = 1e-10; o.maxeval = 200 * D * 3
    (fmin, xmin, ret) = NLopt.optimize(o, clamp.(x, lo, hi))
    v = val(d, xmin)
    return min(v, v0), n[]
end
# the scenarios' values × T (the minimax's pieces) and the protocol's constraints g ≥ 0, at x
function pieces(d, x)
    p = EQUIP._protocol(d, clamp.(x, d.lower, d.upper))
    s = EQUIP._rank(d, p)
    T = Float64(d.scantime(p))
    c = d.values .* T
    g = d.constraints === nothing ? Float64[] : Float64.(collect(d.constraints(p)))
    return c, g, s
end
function slsqp(d, x)
    lo, hi = d.lower, d.upper; D = length(x); n = Ref(0)
    c0, g0, s0 = pieces(d, x); n[] += 1
    m, q = length(c0), length(g0)
    # value and forward-difference Jacobian of [c; -g] at x (one evaluation, plus D for the Jacobian)
    function cg(y, wantgrad)
        c, g, _ = pieces(d, y); n[] += 1
        r = [c; -g]
        J = zeros(length(r), D)
        if wantgrad
            for j in 1:D
                h = 1e-7 * (hi[j] - lo[j]); yj = copy(y)
                yj[j] + h <= hi[j] ? (yj[j] += h) : (yj[j] -= h; h = -h)
                c2, g2, _ = pieces(d, yj); n[] += 1
                J[:, j] = ([c2; -g2] .- r) ./ h
            end
        end
        return r, J
    end
    cache = Dict{Vector{Float64},Tuple{Vector{Float64},Matrix{Float64}}}()
    function con(res, z, grad)
        y = z[1:D]; t = z[end]
        r, J = cg(y, length(grad) > 0)
        res .= [r[1:m] .- t; r[m+1:end]]
        if length(grad) > 0              # NLopt's layout: grad[j, i] = ∂res_i/∂z_j
            grad .= 0
            grad[1:D, :] .= J'
            grad[end, 1:m] .= -1
        end
    end
    o = NLopt.Opt(:LD_SLSQP, D + 1)
    o.lower_bounds = [lo; -Inf]; o.upper_bounds = [hi; Inf]
    o.min_objective = (z, grad) -> (length(grad) > 0 && (grad .= 0; grad[end] = 1); z[end])
    NLopt.inequality_constraint!(o, con, fill(1e-12, m + q))
    o.ftol_rel = 1e-10; o.xtol_rel = 1e-10; o.maxeval = 300
    z0 = [clamp.(x, lo, hi); maximum(c0) * (1 + 1e-9)]
    (fmin, zmin, ret) = try NLopt.optimize(o, z0) catch; (NaN, z0, :error) end
    v = val(d, zmin[1:D])
    return min(v, val(d, x)), n[]
end

rows = []
for k in (2, 1, 4, 6, 11)
    name, d0 = ALL[k]; d = copy(d0); D = length(d.lower)
    N, fields = EQUIP._points(d)
    starts = Vector{Float64}[]
    for s in 1:3
        x, sc, _ = EQUIP._differential_evolution(d, Xoshiro(s), nothing, 10D, 1000)
        push!(starts, copy(x))
        xp, _, _ = EQUIP._polish(d, x, sc)
        rng = Xoshiro(100 + s)
        for _ in 1:3
            y = copy(xp); a = rand(rng, 1:N); b = rand(rng, 1:N); while b == a; b = rand(rng, 1:N); end
            for off in fields; y[off + b] = y[off + a]; end
            isfinite(val(d, y)) && push!(starts, y)
        end
    end
    res = Dict(m => [] for m in ("Nelder–Mead", "BOBYQA", "SLSQP (minimax)"))
    for x in starts
        r = (nm(d, x), bobyqa(d, x), slsqp(d, x))
        best = minimum(first.(r))
        for (m, (v, n)) in zip(("Nelder–Mead", "BOBYQA", "SLSQP (minimax)"), r)
            push!(res[m], (100 * (v / best - 1), n))
        end
    end
    println("\n", first(name, 40), " (D = $D), ", length(starts), " starting protocols:")
    for m in ("Nelder–Mead", "BOBYQA", "SLSQP (minimax)")
        g = first.(res[m]); e = last.(res[m])
        @printf("  %-18s evaluations median %6.0f (range %5d-%5d); above the best of the three: median %.5f%%, worst %.4f%%; best or tied in %d of %d\n",
                m, median(e), minimum(e), maximum(e), median(g), maximum(g), count(<=(1e-6), g), length(g))
    end
end
