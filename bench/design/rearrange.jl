# =================================================================================================
# The rearrangement step and the generation budget, on the twelve design problems
#
#     julia -t 4 --project=bench bench/design/rearrange.jl        (95 minutes on 4 threads)
#
# The question (the owner, 2026-12-01: "yes run the rearrangement and budget test"): the 8-point
# SIR's best is one point away from the arrangement most runs reach, but that move is worse until
# the other settings shift, and no start converges within 1000 generations (sir8_families.jl).
# Two changes, alone and together, against design's search as it is (local mating, the learned
# copy move, Optim's Nelder–Mead):
#   - the budget: 5000 generations in place of 1000;
#   - the rearrangement step, after the polish: every single-point copy (point k's settings onto
#     point j), each polished, the best kept if it improves; repeated while it improves;
#   - and two cheaper steps (the owner: "try the cheaper version too - polish only the best
#     copies"): the 5 best copies by their value as copied, or the 5 best after a short polish
#     (20·D Nelder–Mead iterations, about 600 evaluations against 5000 for the full polish), fully
#     polished. Why both: the copy that leads to the best ranks 8th-13th of 56 by its raw value but
#     1st-5th after the short polish (three protocols that miss, scratch check of 2026-12-01).
# One differential evolution per run to 5000 generations, its best at generation 1000 kept (the
# same draws as design's 1000: checked below), so the eight strategies share their runs. 50 runs
# per problem; a hit: within 1e-4 of the best known value (the best of these runs if lower).
#
# Measured (2026-12-02; recorded in docs/design.md, the 8-point SIR's entry). The 8-point SIR's
# runs end in the three families of sir8_families.jl: A the best, B 1.78% above, C 3.16% above
# (other: not yet settled, mostly 3.2-4.3% above). Of 50 runs, and the mean evaluations per run:
#                                     A   B   C  other  best of 8   evaluations
#     1000 generations (design now)   0   3  13   34        0%        165k
#       + step, all copies           13   0  36    1       91%       2112k  (12.8×)
#       + step, 5 best raw            0   7  34    9        0%        390k
#       + step, 5 best screened       7   0  41    2       70%        584k  (3.5×)
#     5000 generations                1  13  33    3       15%        807k
#       + step, all copies           15   0  35    0       94%       2526k
#       + step, 5 best raw            1  14  35    0       15%       1081k
#       + step, 5 best screened      15   0  35    0       94%       1218k  (7.4×)
# Both full steps take every run near B to A, and none in C: C is a different arrangement, more
# than one copy away. The screened step matches the full one once the runs have settled (5000),
# at half its cost; at 1000 it takes half as many. The raw ranking does not work (the copy that
# leads to A is not among the 5 best as copied). The other eleven problems: every strategy reaches
# the best known on each but the 6-point T1 per run 84% (design now), 98% screened, 100% full,
# 90% at 5000 alone; the step's cost there at most +79k evaluations (6-point T1, 0.13 s per
# start); on the 4- and 5-point SIR every copy makes the protocol singular (Inf), so the step
# costs 12-20 evaluations. The budget doubles or triples the evaluations where a population has
# not converged by 1000 generations (4-point SIR 81k → 164k, pulsed MT 120k → 339k) and gains only
# on the 8-point SIR and the 6-point T1. Time, the 8-point SIR, one start on one thread (scratch
# timing of two runs): the search 2.3 s (1.4e-5 s per evaluation; 2.1e-5 s in Nelder–Mead), the
# polish 0.1-1.4 s, the screened step 3-7 s, the full step 55-61 s; `design` runs two starts per
# thread (8 on 4), so about 5 s now, 20-25 s with the screened step, 40 s with 5000 generations
# and the screened step, 2 minutes with the full step.
# Built into design (the owner, 2026-12-02: "build the screened step with 5000 generations"):
# src/design/search.jl's `_rearrange`, the screened step here (`rearrange(...; mode = :screen)`),
# its values identical run for run to strategy 8 (docs/design.md, the 8-point SIR's entry).
# =================================================================================================
using EQUIP, Random, Printf, Statistics, Serialization
import Optim
include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))
const ALL = [PROBLEMS; HELDOUT]
const BEST = [0.24325512, 0.25759856, 0.0013202085, 0.0012618875, 1.2052904, 4.7343435,
              1.602025, 0.7613163, 0.01962597, 0.1066692, 0.02900248, 0.0003317915]
const RUNS, SHORT, LONG = 50, 1000, 5000

# design's differential evolution (src/design/search.jl, as built), its best kept at generation SHORT
function search(d, rng, NP)
    lo, hi = d.lower, d.upper; D = length(lo)
    N, fields = EQUIP._points(d)
    copies = N > 1 && !isempty(fields)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP)
    PC = [copies ? EQUIP._drawpc(rng) : 0.0 for _ in 1:NP]
    trial = zeros(D); n = NP
    snap = nothing
    for gen in 1:LONG
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            PCi = copies && rand(rng) < 0.1 ? EQUIP._drawpc(rng) : PC[i]
            a, b, c = EQUIP._three_neighbors(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = clamp(t, lo[j], hi[j])
            end
            copies && rand(rng) < PCi && EQUIP._copypoint!(trial, rng, N, fields)
            st = EQUIP._rank(d, trial); n += 1
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i], PC[i] = st, Fi, CRi, PCi; end
        end
        conv = EQUIP._converged(score)
        if gen == SHORT || (conv && snap === nothing)
            i = argmin(score); snap = (copy(pop[i]), score[i], n)
        end
        conv && break
    end
    i = argmin(score)
    return snap, (copy(pop[i]), score[i], n)
end

# design's polish (_polish: Optim's Nelder–Mead) with fewer iterations: the short polish that screens
function shortpolish(d, x, sx, iters)
    lo, hi = d.lower, d.upper
    inbox(y) = clamp.(y, lo, hi)
    f(y) = (r = EQUIP._rank(d, inbox(y)); r[1] > 0 ? Inf : Float64(r[2]))
    o = Optim.optimize(f, collect(Float64, x), Optim.NelderMead(), Optim.Options(iterations = iters, g_tol = 1e-10 * abs(sx[2])))
    xb = inbox(Optim.minimizer(o)); sb = EQUIP._rank(d, xb)
    return isless(sb, sx) ? (xb, sb, Optim.f_calls(o) + 1) : (x, sx, Optim.f_calls(o) + 1)
end

# The rearrangement step: from x (polished), the single-point copies polished (mode :all, every
# one; :raw, the m best as copied; :screen, the m best after a short polish, polished on from
# there); the best kept if it improves (relative 1e-9); repeated while it improves, at most 10 rounds
function rearrange(d, x, s; mode = :all, m = 5)
    N, fields = EQUIP._points(d)
    n = 0
    (N > 1 && !isempty(fields) && s[1] == 0) || return x, s, n
    D = length(x)
    for _ in 1:10
        xb, sb = x, s
        cands = Tuple{Vector{Float64},Tuple{Float64,Float64}}[]
        for k in 1:N, j in 1:N
            j == k && continue
            all(off -> x[off + j] == x[off + k], fields) && continue      # already a replicate
            y = copy(x)
            for off in fields; y[off + j] = x[off + k]; end
            sy = EQUIP._rank(d, y); n += 1
            if mode === :screen
                y, sy, q = shortpolish(d, y, sy, 20D); n += q
            end
            push!(cands, (y, sy))
        end
        mode === :all || (cands = sort(cands, by = last)[1:min(m, end)])
        for (y, sy) in cands
            yp, sp, q = EQUIP._polish(d, y, sy); n += q
            if isless(sp, sb)                # (not `cond && (xb, sb = yp, sp)`: a tuple, no assignment)
                xb, sb = yp, sp
            end
        end
        sb[1] == 0 && sb[2] < s[2] * (1 - 1e-9) || break
        x, s = xb, sb
    end
    return x, s, n
end

value(s) = s[1] > 0 ? Inf : s[2]

# check: the snapshot at SHORT is design's _differential_evolution at SHORT, draw for draw
let (name, d) = ALL[2], D = length(d.lower)
    snap, _ = search(d, Xoshiro(7), 10D)
    x, s, _ = EQUIP._differential_evolution(d, Xoshiro(7), nothing, 10D, SHORT)
    @assert snap[1] == x && snap[2] == s "the snapshot differs from design's search"
    println("check: the generation-$SHORT snapshot is design's search, draw for draw")
end

const MODES = (:all, :raw, :screen)
const STRATS = ["1000 generations (design now)", "1000 + step, all copies", "1000 + step, 5 best raw", "1000 + step, 5 best screened",
                "5000 generations", "5000 + step, all copies", "5000 + step, 5 best raw", "5000 + step, 5 best screened"]
jobs = [(k, r) for k in eachindex(ALL) for r in 1:RUNS]
out = Vector{Any}(undef, length(jobs))
t0 = time()
Threads.@threads :dynamic for q in eachindex(jobs)
    k, r = jobs[q]
    d = copy(ALL[k][2]); D = length(d.lower)
    snap, last = search(d, Xoshiro(r), 10D)
    res = Tuple{Float64,Int}[]
    for (x, s, n) in (snap, last)
        xp, sp, m = EQUIP._polish(d, x, s)
        push!(res, (value(sp), n + m))
        for mode in MODES
            xr, sr, mr = rearrange(d, xp, sp; mode)
            push!(res, (value(sr), n + m + mr))
        end
    end
    out[q] = (k, r, res)
end
@printf("%d runs in %.0f s\n\n", length(jobs), time() - t0)
serialize(joinpath(@__DIR__, "rearrange.jls"), out)

# summary: per-run hit rate, the best of 8 starts, mean evaluations per run
best = [min(BEST[k], minimum(minimum(first.(o[3])) for o in out if o[1] == k)) for k in eachindex(ALL)]
hit(v, k) = v <= best[k] * (1 + 1e-4)
println("hit rate per run (mean evaluations), by problem; the strategies in order:")
foreach(((i, s),) -> println("  $i. $s"), enumerate(STRATS))
for k in eachindex(ALL)
    @printf("%-32s", first(ALL[k][1], 31))
    for s in eachindex(STRATS)
        v = [o[3][s][1] for o in out if o[1] == k]; e = [o[3][s][2] for o in out if o[1] == k]
        @printf("%4.0f%% (%5.0fk)", 100 * mean(hit.(v, k)), mean(e) / 1000)
    end
    println()
end
println("\nbest of 8 starts (1 − (1 − p)^8) and, for the 8-point SIR, its best of 8 resampled 2000 times:")
rng = Xoshiro(0)
for s in eachindex(STRATS)
    p8 = [1 - (1 - mean(hit.([o[3][s][1] for o in out if o[1] == k], k)))^8 for k in eachindex(ALL)]
    v2 = [o[3][s][1] for o in out if o[1] == 2]
    gaps = [100 * (minimum(rand(rng, v2, 8)) / best[2] - 1) for _ in 1:2000]
    @printf("  %-30s problems at ≥ 99%%: %2d of 12; 8-point SIR best of 8: %.0f%% reach it, median %.2f%% above; per run within 0.1%%: %d of %d\n",
            STRATS[s], count(>=(0.99), p8), 100 * p8[2], median(gaps), count(v -> v <= best[2] * 1.001, v2), length(v2))
end
@printf("\nbest known values used (changed where a run went lower): %s\n", join([@sprintf("%.8g", b) for b in best], ", "))
