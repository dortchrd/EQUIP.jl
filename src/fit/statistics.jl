# =================================================================================================
# Fit statistics: how good a fit is, and how uncertain its values, from the fit itself
#
#   nobs, dof, dof_residual, rss        the counts: N observations, P free parameters (+ σ)
#   residualsd                          σ̂ = √(rss/(N − P)): the noise, estimated from the residuals
#   vcov, stderror, cor                 σ̂²(JᵀJ)⁻¹ at the fit's answer (J the Jacobian there),
#                                       its square-rooted diagonal, its correlations
#   loglikelihood, aic, aicc, bic       Gaussian, σ estimated: for choosing between models fitted
#                                       to the same data (mono- against bi-exponential)
#   onbound                             the parameters the fit left on a bound
#
# StatsAPI's names (GLM's, StatsBase's); `dof` counts the free parameters and σ, as GLM does.
# Numbers for one voxel, maps for a dataset. All assume Gaussian noise of one SD: for magnitude
# data at low SNR (Rician) the residual SD and standard errors are biased. The covariance is the
# least-squares one, first order in the noise, σ²(JᵀJ)⁻¹: crlb's at the fit's answer when nothing
# fixed is wrong (tested); a parameter on a bound is held (as in crlb), its SD NaN. Weighted
# (minimizing Σwᵢrᵢ²): noise variances σ²/wᵢ, σ̂² = Σwr²/(N − P), Cov ≈ σ²(JᵀWJ)⁻¹, the
# log-likelihood with ½Σ log wᵢ, and N counting the observations of positive weight.
# =================================================================================================

# Can the data tell the parameters apart? The Cholesky pivots of G = JᵀJ (or JᵀΣ⁻¹J) with unit
# diagonal (each column of J normalized) are the squared sines of the angles between each column
# and the span of the ones before it. A pivot below `_PIVOT_MIN` (an angle below 1e-6 rad: the
# condition number of J is then at least ~1e6, a relative SD of ~1e6 × noise/signal) means a
# parameter is a combination of the others, to within what rounding in JᵀJ can resolve. A
# parameter with no influence at all (a zero column) is undetermined too. Why test: a singular
# H can look positive definite after rounding, and the covariance then has finite, meaningless
# values. `u` masks parameters on a bound (the observation count is checked by the caller).
const _PIVOT_MIN = 1e-12        # the smallest pivot: a squared sine, an angle of 1e-6 rad
@inline function _determined(G::SMatrix{P,P,T}, u::SVector{P,T}) where {P,T}
    g = diag(G)
    any((u .> 0) .& .!(g .> 0)) && return false

    s = map((gj, uj) -> uj > 0 ? inv(sqrt(gj)) : zero(T), g, u)
    L, ok = _cholesky((s * s') .* G + Diagonal(one(T) .- u))
    ok || return false
    return all(j -> u[j] == 0 || L[j, j]^2 >= _PIVOT_MIN, 1:P)
end

# Whether x is at a (finite) bound: within 1e-9 of it, relative, or within a few units in the last
# place of x's own precision, whichever is looser. A Float32 fit's bound 0.4 is 0.4f0, which is
# 6e-9 from 0.4: without the second term, a Float32 fit would never be reported on such a bound
# (0.4, QMTSIR's R1f ≥ 0.05, Sf ≥ -1.2, ...), only on exactly representable ones (0, 1, 2.5).
@inline _near(x, bound) = isfinite(bound) &&
    abs(x - bound) <= max(1e-9, 4 * eps(float(typeof(x)))) * max(1, abs(bound))

# One docstring for the four functions (`?nobs`, `?dof`, `?dof_residual` and `?rss` show it):
# they are StatsAPI's functions, each with its own generic docstring
const _COUNTS_DOC = """
    nobs(r::FitResult) -> Int
    dof(r::FitResult) -> Int
    dof_residual(r::FitResult) -> Int
    rss(r::FitResult) -> number or map

The number of observations N (per voxel, for a dataset), the degrees of freedom the fit uses
(its P free parameters and the noise σ: P + 1, as GLM counts), the residual degrees of freedom
N − P, and the residual sum of squares (`r.sse`). StatsAPI's names.

```julia
using EQUIP: dof, dof_residual, rss   # public, not exported

r = fit(T2Decay(TE = 0.01:0.01:0.32), data)   # data: one voxel's 32 echoes
nobs(r), dof(r), dof_residual(r)      # (32, 3, 30): S0, T2 and σ; 32 − 2
rss(r)                                # the residual sum of squares, r.sse
```
"""

@doc _COUNTS_DOC nobs(r::FitResult) = _nobs(_weights(r), r.model)
# The observations that count: every one, or those with a positive weight.
_nobs(::Nothing, m) = nobs(m)
_nobs(w::AbstractVector, m) = count(>(0), w)
_weights(r::FitResult) = get(r.settings, :weights, nothing)
dof(r::FitResult) = length(r.params) + 1
dof_residual(r::FitResult) = nobs(r) - length(r.params)
rss(r::FitResult) = r.sse
@doc _COUNTS_DOC dof(::FitResult)
@doc _COUNTS_DOC dof_residual(::FitResult)
@doc _COUNTS_DOC rss(::FitResult)

"""
    residualsd(r::FitResult) -> number or map

The noise SD estimated from the residuals, σ̂ = √(rss/(N − P)), voxel by voxel: unbiased for σ²
when the model is right and the noise Gaussian. `NaN` when N = P (as many observations as free
parameters: the fit passes through every point, the residuals say nothing about the noise;
give the noise to `stderror` instead, `σ = ...`).

```julia
using EQUIP: residualsd   # public, not exported

res = fit(T2Decay(TE = 0.01:0.01:0.32), data; mask)
σ = residualsd(res)            # a map: the noise SD estimated in each voxel
```
"""
function residualsd(r::FitResult)
    _norician(r, "residualsd")
    return _onevoxel(r) ? _residualsd(r.sse, dof_residual(r)) : _residualsd.(r.sse, dof_residual(r))
end

# σ̂ from the SSE and the residual degrees of freedom ν; NaN when there are none
_residualsd(sse, ν) = ν > 0 ? sqrt(Float64(sse) / ν) : NaN

# One docstring for the four functions (`?loglikelihood`, `?aic`, `?aicc` and `?bic` show it):
# they are StatsAPI's functions, each with its own generic docstring
const _CRITERIA_DOC = """
    loglikelihood(r::FitResult) -> number or map
    aic(r::FitResult), aicc(r::FitResult), bic(r::FitResult) -> number or map

The Gaussian log-likelihood at the fit, with σ at its maximum-likelihood value (rss/N):
ℓ = −(N/2)(log(2π·rss/N) + 1); and the information criteria from it, AIC = −2ℓ + 2k,
AICc = AIC + 2k(k + 1)/(N − k − 1), BIC = −2ℓ + k·log N, with k = `dof(r)` (the free parameters
and σ). For choosing between models fitted to the same data: the lower, the better (a
difference above about 2 for AIC, 6 for BIC, is notable). Voxel by voxel for a dataset.
AICc is the one to use with few observations per parameter (Burnham & Anderson: N/k below
about 40, so nearly every voxel-wise fit). `NaN` when the residuals say nothing: all four when
N ≤ P (the fit passes through every point, as the 4-point SIR scheme's does), and AICc when
N ≤ k + 1 (its correction undefined).

```julia
using EQUIP: aicc, bic   # public, not exported

te = 0.01:0.01:0.32
r1 = fit(T2Decay(TE = te), data)              # data: one voxel's 32 echoes
r2 = fit(T2BiexpDecay(TE = te), data)
bic(r2) < bic(r1)              # the second pool is worth its two parameters
aicc(r2) < aicc(r1)            # the same question, by AICc
```
"""

@doc _CRITERIA_DOC function loglikelihood(r::FitResult)
    _norician(r, "loglikelihood")
    return _voxelwise(sse -> _loglik(r, sse, nobs(r), dof_residual(r)), r)
end

function aic(r::FitResult)
    _norician(r, "aic")
    return _voxelwise(sse -> -2 * _loglik(r, sse, nobs(r), dof_residual(r)) + 2 * dof(r), r)
end

function aicc(r::FitResult)
    _norician(r, "aicc")
    N, k = nobs(r), dof(r)

    # The correction 2k(k + 1)/(N − k − 1) is defined for N > k + 1 only: at N = k + 1 it is
    # infinite, below it negative (it would reward the parameters it is meant to penalize).
    N > k + 1 || return _voxelwise(sse -> NaN, r)
    aiccof(sse) = -2 * _loglik(r, sse, N, dof_residual(r)) + 2k + 2k * (k + 1) / (N - k - 1)
    return _voxelwise(aiccof, r)
end

function bic(r::FitResult)
    _norician(r, "bic")
    return _voxelwise(sse -> -2 * _loglik(r, sse, nobs(r), dof_residual(r)) + log(nobs(r)) * dof(r),
                      r)
end

@doc _CRITERIA_DOC aic(::FitResult)
@doc _CRITERIA_DOC aicc(::FitResult)
@doc _CRITERIA_DOC bic(::FitResult)

# ℓ needs residuals: with N ≤ P (ν = N − P ≤ 0) the fit passes through every point, the SSE is
# rounding and its log meaningless (it made AIC and BIC huge and negative): NaN, as `residualsd`.
_loglik(sse, N, ν) = ν > 0 ? -N / 2 * (log(2π * Float64(sse) / N) + 1) : NaN
# For a fit: weighted, the noise variances s²/wᵢ add ½Σ log wᵢ (over the positive weights), so ℓ
# is the same for any scaling of the weights.
_loglik(r::FitResult, sse, N, ν) = _withweights(_loglik(sse, N, ν), _weights(r))
_withweights(ℓ, ::Nothing) = ℓ
_withweights(ℓ, w) = ℓ + sum(x -> x > 0 ? log(Float64(x)) : 0.0, w) / 2

# f of the SSE: a number for one voxel, a map for a dataset
_voxelwise(f, r::FitResult) = _onevoxel(r) ? f(r.sse) : map(f, r.sse)

"""
    onbound(r::FitResult) -> named tuple of Bool (or of maps)

Which free parameters the fit left on a bound (within 1e-9, relative for large bounds), voxel
by voxel for a dataset: a value there was held by the bound, not determined by the data alone
(a sign the bounds, the model or the starts need a look). Their standard errors are `NaN`.

```julia
using EQUIP: onbound   # public, not exported

res = fit(T2Decay(TE = 0.01:0.01:0.32), data; mask)
count(onbound(res).T2)         # the voxels whose T2 ended on a bound
```
"""
function onbound(r::FitResult)
    c = _statscache(r)
    F, P = freenames(c.spec), length(r.params)
    lo, hi = c.spec.lower, c.spec.upper
    function at(v, j)                                # parameter j of voxel v on a bound
        x = _paramvalue(r, F[j], v)
        return _near(x, lo[j]) || _near(x, hi[j])
    end

    _onevoxel(r) && return NamedTuple{F}(ntuple(j -> at(1, j), P))
    return NamedTuple{F}(ntuple(j -> _onboundmap(r.params[F[j]], lo[j], hi[j]), P))
end

# One parameter's map on its bounds, voxel by voxel (a function of its own, so that the loop
# knows the map's type: looked up by a name known only at run time, each voxel cost a lookup)
_onboundmap(x, lo, hi) = _near.(x, lo) .| _near.(x, hi)

# One docstring for the three functions (`?vcov`, `?stderror` and `?cor` show it): stderror and
# cor are StatsAPI's and Statistics' functions, each with its own generic docstring
const _COVARIANCE_DOC = """
    vcov(r::FitResult; σ) -> Matrix (one voxel) or array of matrices (a dataset)
    stderror(r::FitResult; σ) -> named tuple of numbers (or of maps)
    cor(r::FitResult) -> Matrix (or array of matrices)

The covariance of the fitted free parameters (model order, `keys(r.params)`), first order in
the noise: σ²(JᵀJ)⁻¹, J the Jacobian at the fit's answer; their standard errors, by name, like
`r.params` (`stderror(res).T2` a map for a dataset); and their correlations. σ: the noise SD,
from the residuals by default ([`residualsd`](@ref), voxel by voxel), or given: `σ = 10.0` (a
number, or a map), as from an image's background or a known SNR, which also works when N = P
(the 4-point SIR scheme: four observations, four free parameters).

A parameter on a bound ([`onbound`](@ref)) is held there (its row of JᵀJ masked, as in
`crlb`): its SD is `NaN`, the others as if it were fixed. Parameters the data cannot determine
(dependent columns of J, or fewer observations than parameters): `Inf`. Voxels that were not
fitted: `NaN`. When nothing fixed is wrong this is `crlb`'s SD at the fit's values, so the two
can be compared: what the data say against what the protocol predicts.

```julia
res = fit(T2Decay(TE = 0.01:0.01:0.32), data; mask)
se = stderror(res).T2               # a map of the T2 standard error
stderror(res; σ = 12.0).T2          # with the noise known instead
```
"""
@doc _COVARIANCE_DOC vcov(r::FitResult; σ = nothing) =
    _onevoxel(r) ? Matrix(first(_covariances(r, σ))) : _covariances(r, σ)

function stderror(r::FitResult; σ = nothing)
    C = _covariances(r, σ)
    F = keys(r.params)
    # the SD from a variance: NaN stays NaN, a variance below 0 (rounding) gives NaN
    function sd(c, j)
        v = c[j, j]
        defined = isnan(v) || v >= 0
        return defined ? sqrt(v) : NaN
    end

    _onevoxel(r) && return NamedTuple{F}(ntuple(j -> sd(C[1], j), length(F)))
    return NamedTuple{F}(ntuple(j -> sd.(C, j), length(F)))          # a map per parameter
end

function cor(r::FitResult)
    R = map(_correlation, _covariances(r, nothing; unit = true))
    return _onevoxel(r) ? Matrix(first(R)) : R
end

@doc _COVARIANCE_DOC stderror(::FitResult)
@doc _COVARIANCE_DOC cor(::FitResult)

# Cᵢⱼ/(sᵢsⱼ), 1 on the diagonal (as Statistics' cor, also for a held parameter), NaN beside a
# held or undetermined one.
function _correlation(C::SMatrix{P,P,T}) where {P,T}
    s = sqrt.(diag(C))
    entry(i, j) = i == j ? one(T) : clamp(C[i, j] / (s[i] * s[j]), -one(T), one(T))
    return _smatrix(entry, Val(P), T)
end

# The covariance of every voxel, as static P×P matrices (an array of the maps' size; one entry
# for one voxel). `unit = true`: with σ = 1 (for correlations, which do not depend on σ).
function _covariances(r::FitResult, σ; unit::Bool = false)
    c = _statscache(r)
    return _covariances(c, c.spec, r, σ, unit)
end

# The same, behind a function barrier: the spec's free parameters known to the compiler
function _covariances(c::FitCache, spec::FitSpec{F,P,T}, r, σ, unit) where {F,P,T}
    nv = _onevoxel(r) ? 1 : length(r.sse)
    _checkmap(:σ, σ)                                 # read unchecked below, by voxel
    σ isa AbstractArray && size(σ) != size(r.sse) && throw(DimensionMismatch("`σ` is a map " *
        "of size $(size(σ)); the fit's maps are $(size(r.sse))"))

    ν = dof_residual(r)
    N = nobs(r)                                      # with weights: those that are positive
    fill!(c.y, zero(T))                              # JᵀJ does not depend on the data
    out = Vector{SMatrix{P,P,T,P * P}}(undef, nv)

    for v in 1:nv
        θ = SVector{P,T}(ntuple(j -> T(_paramvalue(r, F[j], v)), Val(P)))
        s2 = if unit                                 # σ² of this voxel
            one(T)
        elseif σ === nothing
            T(_residualsd(_sse(r, v), ν))^2
        else
            T(_pick(σ, v, T))^2
        end
        # This voxel's fixed values: as the fit used them (`r.fixed`: numbers and ties, or maps
        # for a dataset), in the cache's form (`_value`: a tie by name as a `_Tie`).
        fixed = map(x -> _pick(_value(x, T), v, T), r.fixed)
        out[v] = _covariance(c, spec, θ, s2, fixed, N)
    end
    return _onevoxel(r) ? out : reshape(out, size(r.sse))
end

# One voxel: JᵀJ at θ (JᵀWJ when weighted: the solver's own sums, with this voxel's fixed
# values), parameters on a bound held (masked to the identity, as crlb does), then σ²(JᵀJ)⁻¹;
# NaN rows for the held ones.
# (`w`: the weights, the fit's by default; a Rician fit's :wmean gives its own, rician.jl.)
function _covariance(c, spec::FitSpec{F,P,T}, θ, s2, fixed, N, w = spec.weights) where {F,P,T}
    fitted = all(isfinite, θ) && isfinite(s2)
    fitted || return fill(T(NaN), SMatrix{P,P,T})

    _, A, _ = normal_equations(VoxelProblem{F}(c.model, c.y, fixed, w), θ, c.buf)  # JᵀWJ
    pinned, u = _held(θ, spec)
    L, ok = _cholesky((u * u') .* A + Diagonal(one(T) .- u))
    determined = N >= count(!, pinned) && ok && _determined(A, u)
    determined || return _nanheld(fill(T(Inf), SMatrix{P,P,T}), pinned)

    Ai = _cholinverse(L)
    return _nanheld(s2 .* (Ai + Ai') ./ 2, pinned)
end

# The parameters held on a bound at θ (`pinned`, as `onbound` finds them), and the mask u: 1 for
# the others, 0 for them (their rows of JᵀJ replaced by the identity's, as crlb does).
@inline function _held(θ::SVector{P,T}, spec) where {P,T}
    pinned = map(_near, θ, spec.lower) .| map(_near, θ, spec.upper)
    return pinned, map(p -> ifelse(p, zero(T), one(T)), pinned)
end

# C with NaN in the rows and columns of the held parameters
_nanheld(C::SMatrix{P,P,T}, pinned) where {P,T} =
    _smatrix((i, j) -> pinned[i] || pinned[j] ? T(NaN) : C[i, j], Val(P), T)

# (L Lᵀ)⁻¹, column by column from the Cholesky factor L
function _cholinverse(L::SMatrix{P,P,T}) where {P,T}
    unit(j) = SVector{P,T}(ntuple(k -> ifelse(k == j, one(T), zero(T)), Val(P)))   # eⱼ
    return hcat(ntuple(j -> _chol_solve(L, unit(j)), Val(P))...)
end

# The P×P matrix with entries f(i, j)
_smatrix(f, ::Val{P}, ::Type{T}) where {P,T} =
    SMatrix{P,P,T}(ntuple(n -> f((n - 1) % P + 1, (n - 1) ÷ P + 1), Val(P * P)))

# The fit's own setup again (its free parameters, bounds and fixed values, maps included), in
# Float64 whatever the fit's precision: the statistics are sums and an inverse, worth the digits.
function _statscache(r::FitResult)
    kw = Base.structdiff(r.settings, NamedTuple{(:mask, :precision)})
    return init(r.model; kw..., precision = Float64)
end

# Parameter n's value and the SSE of voxel v: numbers for one voxel, a map's entry for a dataset
_paramvalue(r::FitResult, n, v) = _onevoxel(r) ? r.params[n] : r.params[n][v]
_sse(r::FitResult, v) = _onevoxel(r) ? r.sse : r.sse[v]
