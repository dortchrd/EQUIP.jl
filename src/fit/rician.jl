# =================================================================================================
# Fitting magnitude data with Rician noise: `fit(m, data; likelihood = :rician, σ, method)`
#
#   likelihood = :rician    magnitude data; σ the noise SD of each channel (a number, or a map
#                           read voxel by voxel, as a fixed parameter's map is)
#   method = :ml            maximum likelihood, the full Rician model (the default)
#            :mean          least squares on the Rician mean, E|y| = ricianmean(A, σ)
#            :wmean         the same, each observation weighted by 1/Var|y| (`ricianvar`)
#
# Each voxel is fitted twice, in one `fit!`:
#   1. as without the keyword, from the model's own starts, which work on the data as they are;
#   2. from that result, with the noise model: `:mean` through the Rician mean
#      (`_RicianMeanSignal`); `:wmean` the same, reweighted `_WMEAN_PASSES` times from the
#      previous values (quasi-likelihood: Wedderburn, Biometrika 1974;61:439); `:ml` the model's
#      magnitude (`_RicianLikelihood`) with the Rician negative log-likelihood in place of the sum
#      of squares, minimized by Fisher scoring in the same solver (its own `normal_equations`;
#      Sijbers et al., IEEE Trans Med Imaging 1998;17:357; Karlsen et al., MRM 1999;41:614).
#
# The result is a FitResult of the model itself. Its `sse` is Σ(y − E|y|)² for every method; its
# `iterations` both fits'. The standard errors use the known σ: the inverse Rician information
# (`:ml`), the sandwich with the Rician variance (`:mean`), (JᵀV⁻¹J)⁻¹ (`:wmean`). Not supported:
# the user's weights, averages, σ fitted, the Rician log-likelihood and AIC/BIC (they need the
# data).
# =================================================================================================

const _LIKELIHOODS = (:gaussian, :rician)
const _METHODS = (:ml, :mean, :wmean)
const _WMEAN_PASSES = 2      # weights from the Gaussian fit's values, then from the first pass's

# The fit's noise model, checked for `init` and `Scenario`: (likelihood, method), the method
# :none for least squares and :ml by default for the Rician likelihood
function _noisemodel(likelihood, method, weights)
    likelihood in _LIKELIHOODS || throw(ArgumentError("`likelihood` is the noise model the fit " *
        "assumes: :gaussian (least squares, the default) or :rician (magnitude data), got " *
        "$(repr(likelihood))"))
    if likelihood === :gaussian
        method === nothing || throw(ArgumentError("`method` is for likelihood = :rician (:ml, " *
            ":mean or :wmean); least squares, the default, has none"))
        return (:gaussian, :none)
    end

    method === nothing && (method = :ml)
    method in _METHODS || throw(ArgumentError("`method` is one of $(join(repr.(_METHODS), ", ")) " *
        "(:ml, the full Rician model, by default), got $(repr(method))"))
    weights === nothing || throw(ArgumentError("`weights` with likelihood = :rician: not yet " *
        "(method = :wmean weights by the Rician variance)"))
    return (:rician, method)
end

# --- The models the second fit sees --------------------------------------------------------------

# The model's signal through the Rician mean, or its magnitude. σ is one of their parameters (in
# the fit's fixed values, `p.σ`), so that a σ map is read voxel by voxel like any fixed
# parameter's.
struct _RicianMeanSignal{M<:MRIModel} <: MRIModel
    model::M
end

# The model inside the :ml fit, whose `normal_equations` are the Rician likelihood's (below).
struct _RicianLikelihood{M<:MRIModel} <: MRIModel
    model::M
end

# The model's own observations
nobs(w::Union{_RicianMeanSignal,_RicianLikelihood}) = nobs(w.model)

# The model's magnitude |S| with the ordinary least-squares sums: what crlb's prediction of the
# :ml fit fits, weighted by the Rician information (src/errors/crlb.jl, `_rician!`).
struct _Magnitude{M<:MRIModel} <: MRIModel
    model::M
end

# The model's own observations, start, labels and derived quantities; its signal's magnitude
nobs(w::_Magnitude) = nobs(w.model)
datastart(w::_Magnitude, y, p) = datastart(w.model, y, p)
relabel(w::_Magnitude, θ) = relabel(w.model, θ)
derived(w::_Magnitude, p) = derived(w.model, p)
function signal!(out, w::_Magnitude, p)
    signal!(out, w.model, p)
    @inbounds for j in eachindex(out)
        out[j] = abs(out[j])
    end
    return out
end

# The model's signal through the Rician mean, E|y| = ricianmean(|S|, σ)
function signal!(out, w::_RicianMeanSignal, p)
    signal!(out, w.model, p)
    σ = p.σ
    @inbounds for j in eachindex(out)
        out[j] = ricianmean(abs(out[j]), σ)
    end
    return out
end

# The model's magnitude, for the likelihood's sums (`normal_equations`, below)
function signal!(out, w::_RicianLikelihood, p)
    signal!(out, w.model, p)
    @inbounds for j in eachindex(out)
        out[j] = abs(out[j])                  # on a dual number, the derivatives' sign follows
    end
    return out
end

# The Rician fit's sums, for Levenberg–Marquardt as Fisher scoring. With Aⱼ the model's magnitude
# (its derivatives Jⱼ from dual numbers) and zⱼ = yⱼAⱼ/σ², the negative log-likelihood is, up to
# terms without θ,
#
#   Σⱼ (yⱼ − Aⱼ)²/2σ² − log(e^(−zⱼ)·I₀(zⱼ))         ((yⱼ² + Aⱼ²)/2σ² − log I₀(zⱼ), written stably)
#
# its gradient Σⱼ (Aⱼ − yⱼ·I₁/I₀(zⱼ))/σ² · Jⱼ, and its expected Hessian (the Fisher information)
# Σⱼ R(Aⱼ/σ)/σ² · JⱼJⱼᵀ (`ricianinformation`'s factor, from its table). The solver's quantities
# are then: "sse" = 2 × that objective, g = the gradient, A = the information, so that its step
# (A + μD)h = −g and its predicted decrease −(2gᵀs + sᵀAs) are Fisher scoring's, damped. At
# high SNR (I₁/I₀ → 1, R → 1) these are least squares' sums divided by σ²: the same fit.
@noinline function normal_equations(prob::VoxelProblem{F,<:_RicianLikelihood}, θ::SVector{P,T},
                                    buf) where {F,P,T}
    p = _params(Val(F), _seed(θ), prob.fixed)
    signal!(buf, prob.model, p)                  # |signal|, with its derivatives
    σ2 = T(prob.fixed.σ)^2

    A = zero(SMatrix{P,P,T})
    g = zero(SVector{P,T})
    q = zero(T)
    y = prob.y
    @inbounds for i in eachindex(buf)
        d = buf[i]
        J = SVector{P,T}(partials(d).values)
        a = T(value(d))
        yi = T(y[i])
        i0, i1 = _i01e(yi * a / σ2)
        ρ = i0 > 0 ? i1 / i0 : zero(T)           # I₁/I₀(z), 0 at z = 0
        q += (yi - a)^2 / σ2 - 2 * log(i0)
        g += ((a - yi * ρ) / σ2) * J
        A += (T(_ricianRtable(a / sqrt(σ2))) / σ2) * (J * J')
    end
    return q, A, g
end

# --- The cache, and one voxel's two fits ---------------------------------------------------------

"""
    RicianFitCache

What [`init`](@ref) makes for a fit with `likelihood = :rician`: the cache of the least-squares
fit of the model's magnitude (the first fit, its starts) and the cache of the fit with the Rician
noise model (the second, from the first's result), with σ among the second's fixed values. Used
as a [`FitCache`](@ref) is: [`fit!`](@ref)`(cache, y; voxel)`. Not thread-safe.
"""
struct RicianFitCache{G<:FitCache,R<:FitCache,M,S<:FitSpec,T,K}
    gauss::G                # the first fit: least squares of the model's magnitude |S|
    rician::R               # the second: its Rician mean, or its magnitude with the likelihood
    method::Symbol
    model::M                # the model, in the working precision (the results' model)
    spec::S                 # the second fit's spec: the free parameters, bounds, σ among the fixed
    y::Vector{T}            # (the first fit's data buffer: the observations' count)
    w::Vector{T}            # :wmean's weights for this voxel
    s::Vector{T}            # the signal, in plain numbers
    settings::K
end

# One line: the model, the method, the free parameters, the observations and the precision.
function Base.show(io::IO, c::RicianFitCache)
    print(io, "RicianFitCache(", nameof(typeof(c.model)), "; method :", c.method, ", free ",
          freenames(c.spec), ", ", length(c.y), " observations, ", eltype(c.y), ")")
end

# The working precision; a copy with its own buffers, for each task of a dataset fit
_precision(::RicianFitCache{G,R,M,S,T}) where {G,R,M,S,T} = T
function _copycache(c::RicianFitCache)
    g = _copycache(c.gauss)
    return RicianFitCache(g, _copycache(c.rician), c.method, c.model, c.spec, g.y, similar(c.w),
                          similar(c.s), c.settings)
end

# `init(m; likelihood = :rician, σ, method, ...)`: the two caches. The first is `init` without
# the Rician keywords, fitting the model's magnitude |S|, as the data are magnitudes (a signed
# model's signal, an inversion recovery's with `magnitude = false`, would start and end at the
# wrong sign); the second shares its spec (free parameters, bounds), with σ added to the fixed
# values and none of the starts (it starts from the first fit's values). The method is checked
# already (`_noisemodel`).
function _rician_init(model::MRIModel, method, precision, solver, params)
    _refuse_ricianmean(model)
    haskey(params, :σ) || throw(ArgumentError("likelihood = :rician needs the noise SD, `σ`: a " *
        "number, or a map with one value per voxel (σ of each channel, as `simulate`'s)"))
    :σ in keys(parameters(model)) && throw(ArgumentError("$(nameof(typeof(model))) has a " *
        "parameter named `σ`, which likelihood = :rician uses for the noise; rename the parameter"))

    σ = params[:σ]
    if σ isa Real
        usable = isfinite(σ) && σ > 0
        usable || throw(ArgumentError("`σ` must be finite and > 0, got $σ"))
    elseif !(σ isa AbstractArray{<:Real})
        throw(ArgumentError("`σ` is a number or a map (an array of numbers), got $(repr(σ))"))
    end
    _checkmap(:σ, σ)

    T = precision
    rest = Base.structdiff((; params...), NamedTuple{(:σ,)})
    # The first cache is `init`'s with the model swapped for |S|, and the log pass made for |S|:
    # S's can differ from it in sign near a null, once the acquisition is in the fit's precision.
    g = init(model; precision, solver, rest...)
    mag = _Magnitude(g.model)
    logpass = _logpass(mag, g.spec, length(g.y))
    gauss = FitCache(mag, g.spec, g.opts, g.buf, g.y, g.settings, logpass)

    gs = gauss.spec
    fixed = merge(gs.fixed, (σ = _value(σ, T),))
    P = length(freenames(gs))
    nostart = ntuple(_ -> false, P)
    spec = FitSpec{freenames(gs),P,T,typeof(gs.start),typeof(fixed),Nothing}(
        gs.lower, gs.upper, gs.start, 0, fixed, T[], 0, nostart, nostart, nostart, nothing)

    rmodel = method === :ml ? _RicianLikelihood(g.model) : _RicianMeanSignal(g.model)
    n = length(gauss.y)
    rician = FitCache(rmodel, spec, gauss.opts, similar(gauss.buf), Vector{T}(undef, n),
                      gauss.settings, nothing)
    settings = (; precision, solver, likelihood = :rician, method, params...)
    return RicianFitCache(gauss, rician, method, g.model, spec, gauss.y, Vector{T}(undef, n),
                          Vector{T}(undef, n), settings)
end

# One voxel: the first fit, then the second from its values. Returns the lean result, as
# `_fit_voxel` of a FitCache does (dataset.jl stores it in maps; `fit!` makes a FitResult).
function _fit_voxel(c::RicianFitCache, spec::FitSpec{F,P,T}, y, v) where {F,P,T}
    # (above `_FIT_INLINE_MAXP` free parameters called as a function, as dataset.jl does, with
    # the cache's fields read first: voxel.jl says why)
    gauss = c.gauss
    gspec = gauss.spec
    r1 = P > _FIT_INLINE_MAXP ? (@noinline _fit_voxel(gauss, gspec, y, v)) :
                                _fit_voxel(gauss, gspec, y, v)
    r1.status in (InvalidData, Failed) && return r1

    rc = c.rician
    copyto!(rc.y, y)
    fixed = map(x -> _pick(x, v, T), spec.fixed)
    σ = fixed.σ
    # Magnitudes are ≥ 0, and σ a noise SD (a map's background, NaN or 0, is not fitted)
    usable = all(>=(0), rc.y) && isfinite(σ) && σ > 0
    usable || return _invalid(spec)

    θ0 = SVector{P,T}(Tuple(r1.params))
    if c.method === :wmean
        θ, iters, status = θ0, Int32(0), MaxIterations
        for _ in 1:_WMEAN_PASSES
            _rician_weights!(c, θ, fixed, Val(F))
            r = levmar(VoxelProblem{F}(rc.model, rc.y, fixed, c.w), θ, spec.lower, spec.upper,
                       rc.opts, rc.buf)
            θ, iters, status = r.θ, iters + r.iterations, r.status
            status == Failed && break
        end
    else
        r = levmar(VoxelProblem{F}(rc.model, rc.y, fixed), θ0, spec.lower, spec.upper, rc.opts,
                   rc.buf)
        θ, iters, status = r.θ, r.iterations, r.status
    end

    sse = _rician_sse(c, θ, fixed, Val(F))
    return _VoxelFit(relabel(c.model, NamedTuple{F}(Tuple(θ))), sse, r1.iterations + iters, status)
end

# The model's signal at θ (plain numbers) into c.s; `fixed` holds σ, which the model ignores.
@inline function _signal_at!(c::RicianFitCache, θ, fixed, ::Val{F}) where {F}
    signal!(c.s, c.model, _params(Val(F), θ, fixed))
    return c.s
end

# :wmean's weights at θ: 1/Var|y|, the Rician variance at the model's magnitude there.
function _rician_weights!(c::RicianFitCache, θ, fixed, ::Val{F}) where {F}
    s = _signal_at!(c, θ, fixed, Val(F))
    @inbounds for j in eachindex(c.w, s)
        c.w[j] = 1 / ricianvar(abs(s[j]), fixed.σ)
    end
    return c.w
end

# Σ(y − E|y|)² at θ: the data against their mean under the fit, the same for every method.
function _rician_sse(c::RicianFitCache, θ, fixed, ::Val{F}) where {F}
    s = _signal_at!(c, θ, fixed, Val(F))
    T = eltype(c.s)
    sse = zero(T)
    @inbounds for j in eachindex(s, c.rician.y)
        sse += (c.rician.y[j] - ricianmean(abs(s[j]), fixed.σ))^2
    end
    return sse
end

# One voxel, as `fit!` of a FitCache (voxel.jl)
function fit!(c::RicianFitCache, y::AbstractVector; voxel::Integer = 1)
    _checklength(c, y)
    _checkvoxel(c.spec, voxel)
    r = _fit_voxel(c, c.spec, y, voxel)
    fixed = _voxel_fixed(c.gauss.spec, voxel)
    # the voxel's σ (a map's value there), so that the result stands alone, as its fixed values do
    settings = merge(c.settings, (σ = _pick(c.spec.fixed.σ, voxel, eltype(c.y)),))
    return FitResult(r.params, fixed, r.sse, r.iterations, r.status, c.model, settings)
end

# --- A Rician fit's statistics -------------------------------------------------------------------

# statistics.jl dispatches here: σ is the fit's, not estimated.
_isrician(r::FitResult) = get(r.settings, :likelihood, :gaussian) === :rician
_norician(r::FitResult, what) = _isrician(r) && throw(ArgumentError("$what of a fit with " *
    "likelihood = :rician: not yet (the Rician log-likelihood needs the data). Its σ is the " *
    "fit's, `res.settings.σ`; its standard errors: `stderror(res)`"))

# σ of voxel v, from the settings: a number or a map.
_resultσ(r::FitResult, v, ::Type{T}) where {T} = _pick(_value(r.settings.σ, T), v, T)

# Each voxel's covariance, by the fit's method (`_rician_covariance`); NaN where not fitted.
function _covariances(c::RicianFitCache, spec::FitSpec{F,P,T}, r, σ, unit) where {F,P,T}
    σ === nothing || throw(ArgumentError("`σ`: a fit with likelihood = :rician has its own " *
        "(`res.settings.σ`), which its standard errors use"))

    nv = _onevoxel(r) ? 1 : length(r.sse)
    N = nobs(r)
    rc = c.rician
    fill!(rc.y, zero(T))                         # the information does not depend on the data
    out = Vector{SMatrix{P,P,T,P * P}}(undef, nv)

    for v in 1:nv
        θ = SVector{P,T}(ntuple(j -> T(_paramvalue(r, F[j], v)), Val(P)))
        voxelfixed = map(x -> _pick(_value(x, T), v, T), r.fixed)
        fixed = merge(voxelfixed, (σ = _resultσ(r, v, T),))
        out[v] = _rician_covariance(c, spec, θ, fixed, N)
    end
    return _onevoxel(r) ? out : reshape(out, size(r.sse))
end

# One voxel. `:ml`: the inverse Rician information at θ (its sums, `normal_equations` above,
# already divided by σ²). `:wmean`: (JᵀV⁻¹J)⁻¹, J of the Rician mean, V its variance at θ.
# `:mean`: the sandwich (JᵀJ)⁻¹JᵀVJ(JᵀJ)⁻¹. Parameters on a bound held, as for a Gaussian fit.
function _rician_covariance(c::RicianFitCache, spec::FitSpec{F,P,T}, θ, fixed, N) where {F,P,T}
    fitted = all(isfinite, θ) && isfinite(fixed.σ) && fixed.σ > 0
    fitted || return fill(T(NaN), SMatrix{P,P,T})
    rc = c.rician
    c.method === :ml && return _covariance(rc, spec, θ, one(T), fixed, N)

    s = _signal_at!(c, θ, fixed, Val(F))
    @inbounds for j in eachindex(c.w, s)
        c.w[j] = ricianvar(abs(s[j]), fixed.σ)     # V, the variance of each observation
    end
    if c.method === :wmean
        c.w .= inv.(c.w)
        return _covariance(rc, spec, θ, one(T), fixed, N, c.w)
    end

    # :mean, the sandwich: A = JᵀJ, B = JᵀVJ; A⁻¹BA⁻¹ over the parameters not on a bound
    _, A, _ = normal_equations(VoxelProblem{F}(rc.model, rc.y, fixed), θ, rc.buf)
    _, B, _ = normal_equations(VoxelProblem{F}(rc.model, rc.y, fixed, c.w), θ, rc.buf)
    pinned, u = _held(θ, spec)
    L, ok = _cholesky((u * u') .* A + Diagonal(one(T) .- u))
    determined = N >= count(!, pinned) && ok && _determined(A, u)
    determined || return _nanheld(fill(T(Inf), SMatrix{P,P,T}), pinned)

    Ai = _cholinverse(L)
    Bm = (u * u') .* B
    C = Ai * Bm * Ai
    return _nanheld((C + C') ./ 2, pinned)
end
