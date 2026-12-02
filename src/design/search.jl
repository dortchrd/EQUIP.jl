# =================================================================================================
# The protocol search: differential evolution, then Nelder–Mead, from several starts on threads
#
#   r = design(d; starts, rng)          (named `optimize_protocol` until 2026-11-09)
#       for each start (a task, with its own copy of the design and its own random stream):
#         1. differential evolution over the bounds (global: finds the right basin)
#         2. Nelder–Mead from its best point (local: the last digits; Optim.jl's)
#         3. the rearrangement step: one point moved onto another's settings and the protocol
#            polished again, kept when better (how many points sit on each setting, which steps
#            1 and 2 do not change once the population has settled)
#       the best start's protocol, sorted by TI; the same rounded to the ms, evaluated again
#
# Why these two (docs/design.md, "The plan: ProtocolDesign"): the variables are a handful of
# continuous acquisition values within bounds, the case differential evolution was made for
# (Storn & Price, J Glob Optim 1997;11:341): a population, each member challenged by a trial
# built from the scaled difference of two others, so the steps shrink as the population
# converges; the others drawn from its neighbors on a ring (local mating), so separate parts of it
# can settle into separate basins before the best wins. Optimal protocols repeat measurements
# (about one setting per free parameter, the rest replicates), which differences of continuous
# values reach only by chance, so a trial may also copy one point's settings onto another (the
# copy move, below). The objective has corners (the maximum over scenarios: at a minimax optimum the
# worst ones tie) and no exact gradient with respect to the acquisition yet, so the polish
# compares values only (Nelder–Mead, Optim's). Points are compared by `_rank`: feasibility first,
# then the objective, so constraints need no penalty weight (the polish keeps that rule: `_polish`).
# =================================================================================================

"""
    DesignResult

What [`design`](@ref) returns:

- `protocol`: the best protocol found, a model, points sorted by the first varied field (for
  an objective of your own, `design(f, lower, upper)`: the values x), and `value`, the
  objective there
- `rounded` and `rounded_value`: the same rounded (to the ms by default for a fit's errors,
  `ProtocolDesign`; as `round` says for an objective of your own) and its objective: of the
  ways to round each value down or up, the best, since rounding each to the nearest step can
  raise one of the scenarios that tie at the optimum
- `x`: the best values as the search saw them (the varied fields one after the other)
- `starts`: every start's best value, in order, so their spread shows how reliable the search
  is; `evaluations` (all starts together) and `time` (s)
"""
struct DesignResult{M,D}
    protocol::M
    value::Float64
    rounded::M
    rounded_value::Float64
    x::Vector{Float64}
    starts::Vector{Float64}
    evaluations::Int
    time::Float64
    design::D
end

"""
    design(d::ProtocolDesign; starts = 2 * Threads.nthreads(), rng, popsize,
           generations = 5000, polish = true, round = 0.001) -> DesignResult
    design(m, scenarios; snr, acquisition, scantime, ..., starts, rng, ...) -> DesignResult

Search the protocol that minimizes the objective `d` ([`ProtocolDesign`](@ref)) within its
bounds and constraints: differential evolution, then Nelder–Mead from its best point, from
`starts` independent starts on Julia's threads (start Julia with `-t auto`). The protocol given
to `d` is one member of the first start's population. In one call, `design(m, scenarios;
...)` makes the objective first: the keywords of [`ProtocolDesign`](@ref) and the search's
together, as `fit(m, data)` is `init` then `fit!`. (Named `optimize_protocol` until
2026-11-09: the main functions are short, `fit`, `crlb`, `montecarlo`, `design`, as the command
line's `equip design`.)

- `rng`: the random number generator; one number is drawn from it per start (that start's
  seed), so `MersenneTwister(1)` (from Random) repeats a search exactly, threads or not.
- `popsize`: the population of each start (default 10 per variable); `generations`: at most
  this many, fewer when the population has converged (its values within 1e-6 of each other;
  most problems converge within 1000 or 2000, the 8-point SIR not by 5000).
- `polish`: Nelder–Mead after differential evolution, then the rearrangement step: one point
  moved onto another point's settings, the protocol polished again and kept when better.
  Optimal protocols repeat a few settings, and a search can end with the right settings but the
  wrong number of points on each (docs/design.md, "The plan: ProtocolDesign").
- `round`: the step the result is rounded to (s), or `nothing`.

```julia
r = design(d; starts = 24, rng = MersenneTwister(1))
r.protocol, r.value            # the best protocol and its Eq. 5
r.rounded, r.rounded_value     # rounded to the ms
```
"""
function design(d::Union{ProtocolDesign,VectorObjective}; starts::Integer = 2 * Threads.nthreads(),
                rng::AbstractRNG = Random.default_rng(),
                popsize::Integer = 10 * length(d.lower), generations::Integer = 5000,
                polish::Bool = true, round = _defaultround(d))
    starts >= 1 || throw(ArgumentError("`starts` must be at least 1"))
    popsize >= 4 || throw(ArgumentError("`popsize` must be at least 4 (a trial uses three others)"))
    t0 = time()
    seeds = [rand(rng, UInt64) for _ in 1:starts]
    x0 = _start(d)
    # One task per start, each with its own copy of the design (buffers) and random stream.
    tasks = [Threads.@spawn _onestart(copy(d), Xoshiro(seeds[i]), i == 1 ? x0 : nothing,
                                      popsize, generations, polish) for i in 1:starts]
    results = fetch.(tasks)
    best = argmin(r -> r.score, results)
    x = best.x
    xr, sr, nr = round === nothing ? (copy(x), best.score, 0) : _rounded(d, x, round)
    p, pr = _sortedprotocol(d, x), _sortedprotocol(d, xr)
    return DesignResult(p, _objective(best.score), pr, _objective(sr), x,
                        [_objective(r.score) for r in results], sum(r.evaluations for r in results) + nr,
                        time() - t0, d)
end

# In one call: the objective (ProtocolDesign's keywords), then the search (its own).
function design(m::MRIModel, scenarios; starts::Integer = 2 * Threads.nthreads(),
                rng::AbstractRNG = Random.default_rng(), popsize = nothing,
                generations::Integer = 5000, polish::Bool = true, round = 0.001, kwargs...)
    d = ProtocolDesign(m, scenarios; kwargs...)
    return design(d; starts, rng, popsize = something(popsize, 10 * length(d.lower)),
                  generations, polish, round)
end

# One start: differential evolution, then (optionally) Nelder–Mead from its best point and the
# rearrangement step.
function _onestart(d, rng, x0, popsize, generations, polish)
    x, s, n = _differential_evolution(d, rng, x0, popsize, generations)
    if polish
        x, s, m = _polish(d, x, s)
        n += m
        x, s, m = _rearrange(d, x, s)
        n += m
    end
    return (x = x, score = s, evaluations = n)
end

# -------------------------------------------------------------------------------------------------
# Differential evolution, DE/rand/1/bin with self-adapting F and CR (jDE: Brest et al., IEEE
# Trans Evol Comput 2006;10:646)
# -------------------------------------------------------------------------------------------------

# For each member xᵢ of the population, a trial: xₐ + F(x_b − x_c) from three others (a, b, c),
# its neighbors (below), taken for each variable with probability CR (and for one at random, so the trial differs),
# the rest from xᵢ. The trial replaces xᵢ when it scores no worse. Each member has its own F and
# CR, renewed at random with probability 0.1 and kept when they gave a better trial: the search
# tunes itself. A trial outside the bounds is put back on the bound it crossed (the optima of
# SIR schemes sit on bounds: TI = 10 ms, TD = 10 ms). Then, with the member's own probability
# PC (the copy move, below; learned as F and CR are), one point of the trial is made a replicate
# of another.
function _differential_evolution(d, rng, x0, NP, generations)
    lo, hi = d.lower, d.upper
    D = length(lo)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    x0 === nothing || (pop[1] = copy(x0))
    score = [_rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP)
    N, fields = _points(d)
    copies = N > 1 && !isempty(fields)     # else no draws for it: the search as before
    PC = [copies ? _drawpc(rng) : 0.0 for _ in 1:NP]
    trial = zeros(D)
    n = NP
    for _ in 1:generations
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            PCi = copies && rand(rng) < 0.1 ? _drawpc(rng) : PC[i]
            a, b, c = _three_neighbors(rng, NP, i)
            jr = rand(rng, 1:D)
            @inbounds for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                trial[j] = clamp(t, lo[j], hi[j])
            end
            copies && rand(rng) < PCi && _copypoint!(trial, rng, N, fields)
            st = _rank(d, trial)
            n += 1
            if !isless(score[i], st)             # no worse: feasibility first, then the value
                pop[i] .= trial
                score[i], F[i], CR[i], PC[i] = st, Fi, CRi, PCi
            end
        end
        _converged(score) && break
    end
    i = argmin(score)
    return pop[i], score[i], n
end

# Three distinct members among i's 8 neighbors on the population ring, i − 4 … i + 4 (local mating,
# BlackBoxOptim's radius-limited sampling): mixing travels slowly round the ring, so the population
# keeps several basins longer. Measured (bench/design/mating.jl, six design problems, 50 runs each):
# the runs reaching each problem's best known value, 58% → 74% on average (pulsed MT 38% → 100%,
# T1 with TD at 6 points 12% → 42%, the others at 100% as before), the 8-point SIR's best of 50
# 3.4% → 1.9% above its best known, at the same speed; BlackBoxOptim's other change, a crossover
# rate from two peaks, adds nothing to it. A population of 9 or fewer has every member within
# reach: any three others.
function _three_neighbors(rng, NP, i)
    NP <= 9 && return _three_others(rng, NP, i)
    off() = (k = rand(rng, 1:8); k <= 4 ? k - 5 : k - 4)      # −4 … −1, 1 … 4
    a = off(); b = off(); while b == a; b = off(); end
    c = off(); while c == a || c == b; c = off(); end
    return mod1(i + a, NP), mod1(i + b, NP), mod1(i + c, NP)
end

# Three distinct members other than i.
function _three_others(rng, NP, i)
    a = rand(rng, 1:NP); while a == i; a = rand(rng, 1:NP); end
    b = rand(rng, 1:NP); while b == i || b == a; b = rand(rng, 1:NP); end
    c = rand(rng, 1:NP); while c == i || c == a || c == b; c = rand(rng, 1:NP); end
    return a, b, c
end

# The copy move: point k's settings (every field that has one value per point) copied onto
# point j ≠ k, so the trial measures setting k twice. Optimal protocols are mostly replicates (an
# optimal design for p parameters at one truth needs at most p(p + 1)/2 distinct settings,
# Carathéodory's bound, often just p; Pukelsheim, Optimal Design of Experiments, Wiley 1993), and
# a difference of continuous values lands on an existing setting only by chance. How often to copy depends on the problem, so each member learns it as F and
# CR: PC is 0 or 0.25, renewed at random with probability 0.1 and kept with a better trial. A
# fixed probability could not do both (bench/design/copymove.jl: the 6-point T1 with TD, whose
# optimum repeats measurements, reached its best in 48% of runs without copying and 82% at 0.25,
# pulsed MT, whose optimum does not, 100% → 70%); learned (copystrategies.jl, 50 runs on twelve
# problems): 76% and 96%, the others as before. A shared field (one value for every point) is
# not copied; an objective of your own (`design(f, lower, upper)`) has no points, and no copy.
_points(d::ProtocolDesign{N}) where {N} = (N, [d.offsets[k] for k in eachindex(d.offsets) if !d.shared[k]])
_points(::VectorObjective) = (1, Int[])
_drawpc(rng) = rand(rng) < 0.5 ? 0.0 : 0.25
function _copypoint!(x, rng, N, fields)
    k = rand(rng, 1:N)
    j = rand(rng, 1:N); while j == k; j = rand(rng, 1:N); end
    for off in fields                    # field blocks: point i of the field at x[off + i]
        x[off + j] = x[off + k]
    end
    return x
end

# Converged: every member feasible and their values within 1e-6 of the best (relative).
function _converged(score)
    all(s -> s[1] == 0 && isfinite(s[2]), score) || return false
    lo, hi = extrema(s -> s[2], score)
    return hi - lo <= 1e-6 * abs(lo)
end

# -------------------------------------------------------------------------------------------------
# The polish: Optim's Nelder–Mead
# -------------------------------------------------------------------------------------------------

# Optim.jl's Nelder–Mead (its defaults: adaptive coefficients, Gao & Han, Comput Optim Appl
# 2012;51:259) from the search's best point, at most 200·D iterations (20·D for the rearrangement
# step's short polish, below), stopping when the simplex's values agree to 1e-10 of the start's. An established implementation in place of EQUIP's own (the
# owner, 2026-12-01: "use an established Nelder Mead ... I dont want to maintain an algo if it
# doesnt have a real benefit"): measured as good (bench/design/polish8.jl). The bounds: a point
# past one is scored at the bound (clamped), and the answer clamped. The constraints without a
# weight, as `_rank` ranks: from a feasible start an infeasible point scores Inf, so the polish
# stays feasible; from an infeasible one (no feasible point found) it lowers the violation. The
# start is kept unless the polish ranks better.
function _polish(d, x, sx; iterations = 200 * length(x))
    lo, hi = d.lower, d.upper
    feasible = sx[1] == 0
    feasible && !isfinite(sx[2]) && return x, sx, 0       # nothing determined to improve on
    inbox(y) = clamp.(y, lo, hi)
    f(y) = (r = _rank(d, inbox(y)); feasible ? (r[1] > 0 ? Inf : Float64(r[2])) : Float64(r[1]))
    tol = 1e-10 * abs(feasible ? sx[2] : sx[1])
    o = Optim.optimize(f, collect(Float64, x), Optim.NelderMead(), Optim.Options(; iterations, g_tol = tol))
    xb = inbox(Optim.minimizer(o))
    sb = _rank(d, xb)
    n = Optim.f_calls(o) + 1
    return isless(sb, sx) ? (xb, sb, n) : (x, sx, n)
end

# -------------------------------------------------------------------------------------------------
# The rearrangement step: one point moved onto another's settings, the protocol polished again
# -------------------------------------------------------------------------------------------------

# A search can end with the right settings but the wrong number of points on each. The 8-point
# SIR's runs end in arrangements of the same settings (bench/design/sir8_families.jl): the best
# with 3 points at (TI 0.31, TD 1.0) and 2 at (1.01, 0.01), the next, 1.8% above, with 2 at
# (0.33, 1.1) and 3 at (0.76, 0.01). From the second, moving one point to the other setting is
# worse until the other settings shift (its 56 single-point copies: median 37% above, none
# better), so differential evolution, which keeps only a better trial, does not make the move once
# its population has settled, and Nelder–Mead cannot (it moves values, not points). The step makes
# it: every single-point copy (point k's settings onto point j, as the copy move does), each given
# a short polish (20·D iterations, about 600 evaluations at D = 16) so the other settings can
# start to shift; the 5 best of them polished fully (200·D, about 5000); the best kept if it
# improves (relative 1e-9), and again from there, at most 10 rounds. Why the short polish first:
# ranked as copied, the copy that leads to the best was 8th-13th of 56 (three runs), after the
# short polish 1st-5th; polishing all 56 fully cost twice as much in all and, at 5000
# generations, reached the best in no more runs.
# Measured (bench/design/rearrange.jl, 12 problems × 50 runs, 5000 generations): the 8-point
# SIR's runs reaching its best 1 → 15 of 50 (best of 8 starts 15% → 94%; the other 35 end in an
# arrangement more than one point away); the 6-point T1 with TD 90% → 98%; the others at 100%,
# the step adding at most 0.13 s a start. A copy that makes the protocol singular scores Inf and
# is passed over at once (`_polish`: on the 4- and 5-point SIR every copy is), and an objective
# of your own (`design(f, lower, upper)`) has no points, and no step.
function _rearrange(d, x, s)
    N, fields = _points(d)
    n = 0
    (N > 1 && !isempty(fields) && s[1] == 0) || return x, s, n
    D = length(x)
    for _ in 1:10
        candidates = Tuple{Vector{Float64},typeof(s)}[]
        for k in 1:N, j in 1:N
            j == k && continue
            all(off -> x[off + j] == x[off + k], fields) && continue    # already a replicate
            y = copy(x)
            for off in fields                  # field blocks: point i of the field at x[off + i]
                y[off + j] = x[off + k]
            end
            y, sy, m = _polish(d, y, _rank(d, y); iterations = 20D)
            n += m + 1
            push!(candidates, (y, sy))
        end
        sort!(candidates, by = last)           # feasibility first, then the value (`_rank`)
        xb, sb = x, s
        for (y, sy) in Iterators.take(candidates, 5)
            yp, sp, m = _polish(d, y, sy)
            n += m
            if isless(sp, sb)
                xb, sb = yp, sp
            end
        end
        sb[1] == 0 && sb[2] < s[2] * (1 - 1e-9) || break
        x, s = xb, sb
    end
    return x, s, n
end

# The values rounded to `step` (the ms): of the ways to round each one down or up, the one that
# scores best (all 2^D of them up to D = 12 variables), then single steps up or down while one
# improves. Why not the nearest step: at a minimax optimum the worst scenarios tie, and rounding
# each value to the nearest ms can raise one of them (4-point SIR: WM I and the lesion tie, and
# the nearest ms raised the maximum by 0.3%, past Table 2's own rounded scheme).
function _rounded(d, x, round)
    lo, hi = d.lower, d.upper
    steps = _roundsteps(d, round)
    # each value as k-ths of its step (1000 for the ms); a variable without a step is kept
    k = [s === nothing ? 0.0 : inv(s) for s in steps]
    grid(v, j) = clamp(v / k[j], lo[j], hi[j])
    on(r, j) = steps[j] === nothing ? x[j] : grid(r(x[j] * k[j]), j)
    down = [on(floor, j) for j in eachindex(x)]
    up = [on(ceil, j) for j in eachindex(x)]
    best = [on(Base.round, j) for j in eachindex(x)]
    sbest = _rank(d, best)
    n, D = 1, length(x)
    if D <= 12
        y = similar(x)
        for bits in 0:(2^D - 1)
            for j in 1:D
                y[j] = isodd(bits >> (j - 1)) ? up[j] : down[j]
            end
            s = _rank(d, y); n += 1
            if isless(s, sbest)
                best .= y; sbest = s
            end
        end
    end
    improved = true
    while improved
        improved = false
        for j in 1:D, δ in (-1, 1)
            steps[j] === nothing && continue
            y = copy(best)
            y[j] = grid(Base.round(y[j] * k[j]) + δ, j)
            s = _rank(d, y); n += 1
            if isless(s, sbest)
                best = y; sbest = s; improved = true
            end
        end
    end
    return best, sbest, n
end

# Each value's rounding step from `round`: one number for all; for an objective of your own
# (`design(f, lower, upper)`) also one per value, `nothing` to keep that value as found
function _roundsteps(d, round)
    D = length(d.lower)
    step(s, j) = s === nothing ? nothing : s isa Real && isfinite(s) && s > 0 ? Float64(s) :
        throw(ArgumentError("`round`: value $j's step must be a number > 0 (or nothing), got $(repr(s))"))
    round isa Real && return Union{Nothing,Float64}[step(round, j) for j in 1:D]
    d isa VectorObjective && round isa AbstractVector && length(round) == D &&
        return Union{Nothing,Float64}[step(round[j], j) for j in 1:D]
    throw(ArgumentError("`round`: a step (one number for every value)" *
        (d isa VectorObjective ? ", one per value ($D)" : "") * ", or `nothing`; got $(repr(round))"))
end
_defaultround(::ProtocolDesign) = 0.001
_start(d::ProtocolDesign) = _x(d, d.model)          # the protocol given, as the search's values

# -------------------------------------------------------------------------------------------------
# The result: the protocol as a plain model, points sorted
# -------------------------------------------------------------------------------------------------

# The protocol at x, with plain vectors and its points in order of the first varied field (the
# CRLB does not depend on their order).
function _sortedprotocol(d::ProtocolDesign{N,V,W}, x) where {N,V,W}
    p = _protocol(d, x)
    o = sortperm(collect(getfield(p, V[1])))
    sorted(v) = v isa AbstractVector{<:Real} && length(v) == N && !(v isa AbstractVector{Bool}) ?
                Vector{Float64}(v[o]) : v
    return W(map(sorted, _fields(p))...)
end

function Base.show(io::IO, ::MIME"text/plain", r::DesignResult)
    f(x) = string(round(x; sigdigits = 6))
    good = count(v -> v - r.value <= 0.01 * abs(r.value), r.starts)    # (a negative value too: a maximum, negated)
    model = r.protocol isa MRIModel
    print(io, "DesignResult for ", model ? "$(nameof(typeof(r.protocol))), $(nobs(r.protocol)) points" :
          "an objective of $(length(r.x)) values", ": value ", f(r.value), " (rounded: ", f(r.rounded_value), "); ",
          length(r.starts), " starts, ", good, " within 1% of the best; ", r.evaluations, " evaluations, ",
          string(round(r.time; sigdigits = 3)), " s")
    if model
        names = [n for n in fieldnames(typeof(r.rounded)) if getfield(r.rounded, n) isa AbstractVector{<:Real}]
        print(io, "\n  rounded:  ", join(("$n = " * _acqvalue(getfield(r.rounded, n)) for n in names), ", "))
        print(io, "\n  found:    ", join(("$n = " * _acqvalue(getfield(r.protocol, n)) for n in names), ", "))
    else
        print(io, "\n  rounded:  x = ", _acqvalue(r.rounded), "\n  found:    x = ", _acqvalue(r.protocol))
    end
end
Base.show(io::IO, r::DesignResult) =
    print(io, "DesignResult(", r.protocol isa MRIModel ? nameof(typeof(r.protocol)) : "values", ", value ",
          round(r.value; sigdigits = 6), ")")
