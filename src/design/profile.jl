# =================================================================================================
# The profile condition of a protocol search (`ProtocolDesign(...; profile = 0.5)`): whether the
# fit's cost rises away from its minimum as fast as crlb's quadratic says it does
#
#   for each scenario and each weighted free parameter j, under protocol p:
#     δ    = ±3 SDⱼ (crlb's; with a budget, its share of it), brought in to a bound if past one
#     Δ(δ) = min over the other free parameters of Σwᵢrᵢ² with θⱼ = θ̂ⱼ + δ, less the noise-free
#            fit's own Σwᵢrᵢ² (θ̂ the noise-free fit, r its residuals, w the fit's weights)
#     ρ(δ) = Δ(δ) (H⁻¹)ⱼⱼ / δ²,  H the Hessian of ½Σwᵢrᵢ² at θ̂ (crlb's)
#     kept where ρ ≥ the fraction on both sides
#
# Why: crlb's SD is the curvature of the fit's cost at its minimum. Where another tissue fits
# the protocol's data nearly as well a few SDs away (a long, shallow valley: SIR in lesions with
# kmf free), the noisy fits fall into it and spread many times wider than crlb says; a search on
# crlb alone finds such protocols, since a valley out there costs crlb nothing. The noise-free
# profile Δ (the cost with θⱼ held, the other parameters refitted) sees it: near θ̂ the cost is
# Σwᵢrᵢ² + δᵀHδ, whose least value with δⱼ held is δⱼ²/(H⁻¹)ⱼⱼ, so ρ → 1; in a valley ρ falls
# well below 1. The rule and its fraction are measured, not derived (docs/decisions.md,
# "Protocol search with kmf free"): a half kept the lesion's and white matter's searches to
# protocols whose noisy fits spread as crlb says.
#
# Each Δ is the scenario's own fit to the noise-free data its kernel just made, with θⱼ's two
# bounds both at the value held (the solver projects each step onto its bounds, so θⱼ stays
# there): no other fit to compile, no other buffers. It starts at θ̂, and from each value of a
# free parameter that the scenario starts from BestOf (computed for the protocol scored, when
# the start is a function of the acquisition): the valley's far end is often far in that
# parameter (kmf), where a fit started at θ̂ alone stops short of it.
# =================================================================================================

# The SDs on each side of θ̂ where the profile is checked: ±3, where 99.7% of the noisy fits
# would fall if crlb held.
const _PROFILE_Z = 3.0

# The condition for one group of scenarios (one fit): the fraction of the quadratic to keep, the
# weighted free parameters (their places among the fit's), each member's BestOf parameter (its
# place, 0 for none) and values, and the solver's settings for the profile's fits (the fit's
# defaults: a fraction of a cost needs no more digits). V, the type of each member's values: a
# vector, or the function that computes them from the protocol (`_profilegrid`); one type per
# group, since `_scenariogroups` keeps the two kinds apart.
struct _Profile{T,V}
    fraction::Float64
    held::Vector{Int}
    best::Vector{Int}
    values::Vector{V}
    opts::SolverOptions{T}
end

# A group's condition: the free parameters weighted more than 0, and each member scenario's
# BestOf, its values within the fit's bounds (as the fit takes them).
function _Profile(c::CRLBCache{F,P,T}, ss, idx, weights, fraction) where {F,P,T}
    held = [j for j in 1:P if weights[j] > 0]
    best = zeros(Int, length(idx))
    # The cache checked only the first member's starts. Each fit must have at most one
    # BestOf, with a value inside the bounds, even when the cache is shared.
    function grid(n)
        s = ss[idx[n]]
        roles = map(r -> _at_acquisition(r, c.mT), s.roles)
        spec = _spec(c.mT, roles, T, s.weights)
        b = spec.candindex
        best[n] = b
        b == 0 && return spec.candidates
        start = s.roles[F[b]].start
        return start isa Function ? _profilegrid(start) : spec.candidates
    end
    return _Profile(Float64(fraction), held, best, map(grid, eachindex(idx)),
                    SolverOptions{T}(LM()))
end

# A start computed from the acquisition (a built-in model's, as T1IR's T1 grid from its TIs, or
# `Free(start = m -> BestOf(...))`) follows each candidate protocol, as `fit` would compute it for
# that protocol: computed at every evaluation, its values allocated each time.
_profilegrid(start::F) where {F} = p -> (start(p)::BestOf).values

# Scenario n's BestOf values under protocol p: its list, or the grid its start computes from p;
# nothing where p moves that whole grid outside the fit's bounds (no start the fit could use,
# though the template had one).
function _profilevalues(pr::_Profile{T}, c, n, p) where {T}
    grid = pr.values[n]
    grid isa Function || return grid::Vector{T}
    values = grid(p)
    b = pr.best[n]
    inside(v) = c.lower[b] <= v <= c.upper[b]
    return any(inside, values) ? values : nothing
end

# How far a scenario can fall short: the whole fraction on both sides of every parameter.
_worst(::Nothing) = 0.0
_worst(pr::_Profile) = 2 * pr.fraction * length(pr.held)

# Scenario n's shortfall (n its place in group g) under protocol p, from its kernel's result k:
# by how much ρ falls below the fraction, summed over both sides of each weighted parameter (0
# where every side keeps it). A scenario crlb cannot score (`ok` false: not determined, or on a
# bound) falls short by all of it, so the search prefers any protocol crlb can score.
_shortfall(::Nothing, g, n, p, k, τ, ok) = 0.0
@noinline function _shortfall(pr::_Profile, g, n, p, k, τ, ok)
    ok || return _worst(pr)
    values = _profilevalues(pr, g.cache, n, p)
    values === nothing && return _worst(pr)
    s = 0.0
    for j in pr.held
        s += _heldshortfall(pr, g.cache, n, p, k, τ, j, values)
    end
    return s
end

# The shortfall of parameter j (both sides), as `_shortfall`, its fits started from `values`
# (`_profilevalues`). (H⁻¹)ⱼⱼ from the Cholesky factor of H (positive definite where crlb scored
# the scenario); a side with no room (an SD of 0) keeps the condition.
function _heldshortfall(pr::_Profile, c::CRLBCache{F,P,T}, n, p, k, τ, j,
                        values = _profilevalues(pr, c, n, p)) where {F,P,T}
    L, ok = _cholesky(k.H)
    ok || return 2 * pr.fraction
    ej = SVector{P,T}(ntuple(i -> T(i == j), Val(P)))
    hjj = _chol_solve(L, ej)[j]
    sd = sqrt(τ * k.cov[j, j])
    s = 0.0
    for side in (-1, 1)
        ψ = clamp(k.fit[j] + side * _PROFILE_Z * sd, c.lower[j], c.upper[j])
        δ = ψ - k.fit[j]
        iszero(δ) && continue
        ρ = (_profilesse(pr, c, n, p, k.fit, j, ψ, values) - k.sse) * hjj / δ^2
        s += isfinite(ρ) ? clamp(pr.fraction - ρ, 0.0, pr.fraction) : pr.fraction
    end
    return s
end

# The least Σwᵢrᵢ² with θⱼ held at ψ: the scenario's fit to the noise-free data in the cache
# (its kernel's), θⱼ's bounds both ψ, from θ̂ and from each of scenario n's BestOf `values`
# within them. The best of the starts whose fits end with a finite sum (Inf if none does).
function _profilesse(pr::_Profile, c::CRLBCache{F,P,T}, n, p, θ̂, j, ψ,
                     values = _profilevalues(pr, c, n, p)) where {F,P,T}
    prob = VoxelProblem{F}(p, c.y, c.fixed, c.w)
    lo, hi = Base.setindex(c.lower, ψ, j), Base.setindex(c.upper, ψ, j)
    θ0 = Base.setindex(θ̂, ψ, j)
    best(sse, θs) = min(sse, _finiteor(levmar(prob, θs, lo, hi, pr.opts, c.fitbuf).sse))
    sse = best(T(Inf), θ0)
    b = pr.best[n]
    if b != 0 && b != j                          # (BestOf on θⱼ itself: it is held)
        for v in values
            lo[b] <= v <= hi[b] || continue
            sse = best(sse, Base.setindex(θ0, v, b))
        end
    end
    return sse
end

# A sum of squares that is not finite (a failed fit) counts as none.
_finiteor(x) = isfinite(x) ? x : oftype(x, Inf)

# The weighted parameters that fall short at protocol p, scenario by scenario: (scenario,
# parameter) pairs, for `design`'s check of its result when the search ran without the
# condition (a fraction given here). The groups with derived quantities weighted are passed over
# (their profile is not the parameters'), as are scenarios crlb cannot score.
function _profilefailures(d::ProtocolDesign, p, fraction)
    T = Float64(d.scantime(p))
    τ = d.budget === nothing ? 1.0 : T / d.budget
    failures = Tuple{Int,Symbol}[]
    for g in d.groups
        g.derived === nothing || continue
        pr = _Profile(g.cache, d.scenarios, g.index, g.weights, fraction)
        for n in eachindex(g.truths)
            k = _kernelat(g, n, p, g.σ2[n])
            scored = all(j -> isfinite(k.cov[j, j]), 1:length(k.fit)) && !any(k.pinned)
            scored || continue
            values = _profilevalues(pr, g.cache, n, p)
            values === nothing && continue
            for j in pr.held
                _heldshortfall(pr, g.cache, n, p, k, τ, j, values) > 0 &&
                    push!(failures, (g.index[n], _crlbnames(g.cache)[j]))
            end
        end
    end
    return failures
end
