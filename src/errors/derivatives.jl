# =================================================================================================
# crlb's pieces, one function each: a cache made once per fit, and sums over the observations into
# static P×P matrices that allocate nothing (crlb.jl's kernel composes them)
#
#   c = CRLBCache(m, s; cov)     once per fit: free parameters (in the type), bounds, fixed values
#   noisefree!(c, m, t)          θ̂: the fit of the noise-free data, started at the truth
#   hessian!(c, m, θ̂, exact)     H = Σᵢ JᵢJᵢᵀ + rᵢ∇²gᵢ and G = Σᵢ JᵢJᵢᵀ, at θ̂
#   attruth!(buf, c, m, t, θ)    the rows Jᵢ of the true signal's Jacobian
#   meat, information            J₀ᵀΣJ₀, and JᵀΣ⁻¹J (Dortch 2018, Eq. 4)
#   crossgram, curvature         J₀ᵀJ_t, and Σᵢ wᵢ∇²gᵢ
#   sandwich, biasgradient       H⁻¹MH⁻¹, and ∇b = H⁻¹K − I (the implicit function theorem)
#   biasedcrlb                   (I + ∇b)F⁻¹(I + ∇b)ᵀ (Dortch 2018, Eq. 3)
#
# One evaluation of the model with dual numbers gives each observation's value gᵢ and row Jᵢ (with
# nested duals, ∇²gᵢ too), and each sum adds one row at a time, as the solver sums JᵀJ: the N×P
# matrix J is never stored. The tests check them against ForwardDiff on `signal`.
#
# Then, for the REPL, one call each from a model and a scenario (a cache made inside):
# noisecovariance, noisefree, bias, jacobian, hessian, informationmatrix, biasgradient. Each also
# takes the truth and the fit's changes as keywords, `jacobian(m, θ; kmf = Free())`.
# =================================================================================================

# The noise-free fit's solver: the step tolerance alone, and room to get there. 1e-10 gives θ̂ to
# a few 1e-9 (relative), about as well as the flat minimum defines it; a tighter one costs
# iterations for digits that are not real (docs/design.md, "crlb").
const _CRLB_SOLVER = LM(maxiter = 1000, xtol = 1e-10, ftol = 0.0, gtol = 0.0)

# The noise-free fit is exact (it reproduces the data) when ‖r‖ ≤ 1e-12 ‖y‖: every case where
# nothing fixed is wrong, and schemes with as many observations as free parameters (4-point SIR).
# Then H = JᵀJ (the curvature term Σᵢ rᵢ∇²gᵢ is 0), and first-order duals suffice.
const _EXACT = 1e-12

# --- The cache -----------------------------------------------------------------------------------

"""
    CRLBCache(m, s::Scenario; cov = :sandwich)
    CRLBCache(m, θ; cov = :sandwich, changes...)

What [`crlb`](@ref) needs that depends on the fit but not on the truth or the noise, made once
for a [`Scenario`](@ref)'s fit under protocol `m` (or `Scenario(m, θ; changes...)`'s): the fit's
free parameters (in the type, so the compiler knows how many), their bounds, the fixed values as
written (`kmf = 12.5`, `R1m = :R1f`), the solver settings of the noise-free fit and the buffers.
What [`init`](@ref) is for fitting. Reuse it with [`crlb!`](@ref) for many noise levels or
truths (a sweep): the setup is most of a one-off call's time. The fit stays the scenario's: with
another truth, `crlb!` judges that same fit against it (its fixed values do not follow the new
truth, as in a sweep over true values). Not thread-safe: one cache per task.

```julia
using EQUIP: CRLBCache, crlb!   # public, not exported

m = QMTSIR(; SIR_4POINT...)
c = CRLBCache(m, nominal(m, :SIR_WM_I); kmf = 12.5)
[crlb!(c, nominal(m, :SIR_WM_I; kmf = k); snr = 200) for k in 5.0:2.5:20.0]   # the true kmf
```
"""
struct CRLBCache{F,P,T,M,MT,X,B1,B2,W}
    model::M                   # the model, as given (kept in the results)
    mT::MT                     # the same, acquisition in precision T (what is computed with)
    lower::SVector{P,T}
    upper::SVector{P,T}
    fixed::X                   # the fit's fixed values: numbers and ties (`_Tie`)
    opts::SolverOptions{T}
    biased::Bool               # Eq. 3 (`cov = :biased`) rather than the sandwich
    y::Vector{T}               # the noise-free data
    fitbuf::B1                 # Vector{Dual{FitTag,T,P}}: the noise-free fit; then J_t
    jbuf::B1                   # J₀ at θ̂ (first-order duals), when the fit is exact
    hbuf::B2                   # Vector{Dual{CRLBTag,Dual{FitTag,T,P},P}}: J₀ and ∇²g at θ̂
    w::W                       # the fit's weights: nothing, or one per observation (Vector{T})
    rician::Symbol             # :none (least squares), or the Rician fit's method (:ml, :mean,
                               # :wmean): mT is then its model, w and σ set per call (`_rician!`)
end

# From a scenario, or from the truth and the fit's changes.
CRLBCache(m::MRIModel, s::Scenario; cov::Symbol = :sandwich) = _CRLBCache(m, s, cov)
CRLBCache(m::MRIModel, θ::NamedTuple; cov::Symbol = :sandwich, changes...) =
    _CRLBCache(m, Scenario(m, θ; _fitsettings("CRLBCache", m, changes, (:cov,))...), cov)

# What the functions below call. The scenario's roles go to the fit's setup whole (`_spec`,
# fit/setup.jl), each start computed for this protocol; a one-voxel fit's own settings
# (`_cacheof`, below) go through `setup`, as `fit` uses them.
function _CRLBCache(m::MRIModel, s::Scenario, cov::Symbol)
    _check_protocol(m, s)
    _check_cov(cov)
    mT = _with_precision(m, Float64)           # acquisition vectors as Float64, as `fit` does
    roles = map(r -> _at_acquisition(r, mT), s.roles)
    s.likelihood === :rician && return _rician_crlbcache(m, mT, roles, s.method, cov)
    spec = _spec(mT, roles, Float64, s.weights)
    return _crlbcache(m, mT, spec, cov === :biased)
end

# From a one-voxel fit's own settings (`_cacheof`, below).
function _CRLBCache(m::MRIModel, fit::NamedTuple, cov::Symbol)
    _check_cov(cov)
    mT = _with_precision(m, Float64)
    return _crlbcache(m, mT, setup(mT, Float64; fit...), cov === :biased)
end

# The covariance's form: the sandwich, or Eq. 3.
_check_cov(cov) = cov in (:sandwich, :biased) ||
    throw(ArgumentError("`cov` must be :sandwich or :biased, got $(repr(cov))"))

# A separate function so that P is a type parameter, to make the buffers' types.
function _crlbcache(m, mT, spec::FitSpec{F,P,T}, biased::Bool, rician::Symbol = :none) where {F,P,T}
    n = nobs(mT)
    D1 = Dual{FitTag,T,P}
    D2 = Dual{CRLBTag,D1,P}
    return CRLBCache{F,P,T,typeof(m),typeof(mT),typeof(spec.fixed),Vector{D1},Vector{D2},
                     typeof(spec.weights)}(
        m, mT, spec.lower, spec.upper, spec.fixed, SolverOptions{T}(_CRLB_SOLVER), biased,
        Vector{T}(undef, n), Vector{D1}(undef, n), Vector{D1}(undef, n), Vector{D2}(undef, n),
        spec.weights, rician)
end

# For a weighted fit (the cache's `w`): the observations that count (a weight 0 leaves one out),
# and the data's weighted sum of squares Σwy², the scale of the exactness test. Unweighted, the
# count and Σy².
@inline _ncounted(c::CRLBCache) = c.w === nothing ? length(c.y) : count(>(0), c.w)
@inline _sumsq(y, ::Nothing) = sum(abs2, y)
@inline _sumsq(y, w::AbstractVector) = sum(i -> w[i] * abs2(y[i]), eachindex(y, w))
_crlbnames(::CRLBCache{F}) where {F} = F

# One line: the model, the fit's free parameters and the covariance's form.
Base.show(io::IO, c::CRLBCache{F}) where {F} =
    print(io, "CRLBCache(", nameof(typeof(c.model)), ": ", join(F, ", "), "; ",
          c.biased ? "Eq. 3" : "sandwich", ")")

# The truth, checked (every parameter, no roles; `resolve`'s checks, `_complete`), in model order,
# with ties by name as `_Tie` so the functions below read them as plain field accesses. Done once
# per truth: a tie's type depends on the name it holds, which is only known at run time here.
_crlb_truth(m::MRIModel, truth::NamedTuple) =
    map(_tie, _complete(nameof(typeof(m)), parameters(m), truth))

# The free values of a truth from `_crlb_truth`, as a static vector in the order F.
@inline function _freevalues(c::CRLBCache{F,P,T}, t::NamedTuple) where {F,P,T}
    θres = _resolve_ties(t)
    return SVector{P,T}(ntuple(j -> T(getfield(θres, F[j])), Val(P)))
end

# --- Dual numbers: one evaluation of the model gives the rows of J (and ∇²g) ---------------------

# A second tag for the outer layer of nested dual numbers (second derivatives), distinct from
# the solver's FitTag (first derivatives).
struct CRLBTag end

# Nested dual numbers: θⱼ seeded twice, so one evaluation of the model gives each observation's
# value gᵢ, its gradient Jᵢ and its second derivatives ∇²gᵢ (see `_second`).
@inline function _seed2(θ::SVector{P,T}) where {P,T}
    inner = _seed(θ)                           # Dual{FitTag}: value θⱼ, partials eⱼ
    D = eltype(inner)
    unit(j) = ntuple(k -> ifelse(k == j, one(D), zero(D)), Val(P))   # eⱼ, the outer partials
    return SVector(ntuple(j -> Dual{CRLBTag}(inner[j], unit(j)), Val(P)))
end

# The seed for a buffer's kind of dual: first order, or nested.
@inline _seedfor(::AbstractVector{<:Dual{FitTag}}, θ) = _seed(θ)
@inline _seedfor(::AbstractVector{<:Dual{CRLBTag}}, θ) = _seed2(θ)

# From one dual: the value gᵢ, the row Jᵢ = ∇gᵢ, and (nested) ∇²gᵢ. For ∇²gᵢ, the outer partial
# k is ∂gᵢ/∂θₖ, itself a dual whose partial l is ∂²gᵢ/∂θₖ∂θₗ; `SMatrix` takes the P² entries
# column by column.
@inline _val(d::Dual{FitTag}) = value(d)
@inline _val(d::Dual{CRLBTag}) = value(value(d))
@inline _row(d::Dual{FitTag,T,P}) where {T,P} = SVector{P,T}(partials(d).values)
@inline _row(d::Dual{CRLBTag}) = _row(value(d))
@inline function _second(d::Dual{CRLBTag,Dual{FitTag,T,P},P}) where {T,P}
    ps = partials(d).values
    return SMatrix{P,P,T}(ntuple(n -> partials(ps[(n - 1) ÷ P + 1]).values[(n - 1) % P + 1],
                                 Val(P * P)))
end

# A zero P×P matrix for a buffer's rows.
@inline _zeroPP(::AbstractVector{Dual{FitTag,T,P}}) where {T,P} = zero(SMatrix{P,P,T})
@inline _zeroPP(::AbstractVector{Dual{CRLBTag,Dual{FitTag,T,P},P}}) where {T,P} =
    zero(SMatrix{P,P,T})

# Evaluate the model into `buf` (first-order or nested duals) at the free values θ, the other
# values the fit's (`atfit!`: its fixed values and ties, as in the fit) or the truth's
# (`attruth!`: its own ties followed, so R1m = :R1f in the truth moves with R1f, as the MATLAB's
# `R1 + eps` on both).
@inline atfit!(buf, c::CRLBCache{F}, m, θ) where {F} =
    signal!(buf, m, _params(Val(F), _seedfor(buf, θ), c.fixed))
@inline attruth!(buf, c::CRLBCache{F}, m, t, θ) where {F} =
    signal!(buf, m, _resolve_ties(merge(t, NamedTuple{F}(Tuple(_seedfor(buf, θ))))))

# --- ① The noise-free fit, ② the Hessian of its cost ---------------------------------------------

"""
    noisefree!(c, m, t, dm, dt) -> (θ̂, θt, r)

The noise-free data g(θ) into `c.y` (from `dm` at `dt`: the fitted model `m` and its truth `t`,
or another model's, `simulate_with`), and their fit: the package's solver ([`levmar`](@ref))
started at the truth's free values θt, with the fit's fixed values and bounds. Returns θ̂
(`relabel`ed, as `fit` does), θt and the solver's result (`r.sse`, `r.status`). Truths from
`_crlb_truth`. No allocation.
"""
@inline function noisefree!(c::CRLBCache{F,P,T}, m, t, dm, dt) where {F,P,T}
    signal!(c.y, dm, _resolve_ties(dt))
    θt = _freevalues(c, t)
    r = levmar(VoxelProblem{F}(m, c.y, c.fixed, c.w), θt, c.lower, c.upper, c.opts, c.fitbuf)
    θ̂ = SVector{P,T}(Tuple(relabel(m, NamedTuple{F}(Tuple(r.θ)))))
    return θ̂, θt, r
end

"""
    hessian!(c, m, θ̂, exact) -> (H, G)

The Hessian of the fit's cost ½‖g − y‖² at θ̂, H = Σᵢ (JᵢJᵢᵀ + rᵢ∇²gᵢ), rᵢ = gᵢ(θ̂) − yᵢ, and its
Gauss–Newton part G = Σᵢ JᵢJᵢᵀ = J₀ᵀJ₀ (static P×P); for a weighted fit (cost ½Σwᵢrᵢ²) each
term times wᵢ: H = Σᵢ wᵢ(JᵢJᵢᵀ + rᵢ∇²gᵢ), G = J₀ᵀWJ₀. The second term, the residual's curvature,
is what a wrong assumption adds; when the fit is `exact` (r = 0) it is zero, H = G, and the
model is evaluated with first-order duals (into `c.jbuf`) instead of nested ones (`c.hbuf`,
3–6× the cost). The rows J₀ᵢ stay in that buffer for `meat` and `crossgram`. No allocation.
"""
@inline function hessian!(c::CRLBCache{F,P,T}, m, θ̂, exact::Bool) where {F,P,T}
    if exact
        atfit!(c.jbuf, c, m, θ̂)
        G = _gram(c.jbuf, c.w, T)
        return G, G
    end

    # Not exact: nested duals, and the residual's curvature added to H
    atfit!(c.hbuf, c, m, θ̂)
    H = zero(SMatrix{P,P,T})
    G = zero(SMatrix{P,P,T})
    @inbounds for i in eachindex(c.hbuf)
        d = c.hbuf[i]
        Jᵢ = _row(d)
        w = _wt(c.w, i, T)                       # 1 when unweighted (x·1 is exact)
        wJ = w * Jᵢ
        G += wJ * Jᵢ'
        H += wJ * Jᵢ' + (w * (_val(d) - c.y[i])) * _second(d)
    end
    return H, G
end

# The Gauss–Newton matrix J₀ᵀWJ₀ from a buffer's rows: unweighted, J₀ᵀJ₀ (`information` with
# σ² = 1); weighted, Σ wᵢJᵢJᵢᵀ.
@inline _gram(buf, ::Nothing, ::Type{T}) where {T} = information(buf, one(T))
@inline function _gram(buf, w::AbstractVector, ::Type{T}) where {T}
    G = _zeroPP(buf)
    @inbounds for i in eachindex(buf)
        Jᵢ = _row(buf[i])
        G += (w[i] * Jᵢ) * Jᵢ'
    end
    return G
end

# H = G = J₀ᵀJ₀ from the rows the noise-free fit left in `c.fitbuf` (its evaluation at its start,
# when it stopped there), copied to `c.jbuf`, where `meat`, `crossgram` and the result read J₀.
@inline function _startrows!(c::CRLBCache{F,P,T}) where {F,P,T}
    copyto!(c.jbuf, c.fitbuf)
    G = _gram(c.jbuf, c.w, T)
    return G, G
end

# --- The sums that involve the noise -------------------------------------------------------------

# By the noise's form (Julia picks the method by the type of σ²): one variance for every
# observation (a number), one per observation (a vector), or a full covariance Σ = LLᵀ
# (`_FullNoise`, whitening the rows). Sums of squares, so never a negative variance. `u` masks the
# rows of parameters held on a bound. None writes anything, so one noise is shared by every task.

# A full noise covariance by its Cholesky factor (Σ = LLᵀ, lower triangle) and the factor's
# inverse, stored transposed, (L⁻¹)ᵀ (upper triangle), both made once: `meat` whitens with L,
# `information` with L⁻¹. Transposed so that `information`'s inner loop reads down a column (Julia
# stores matrices column by column). Read only, so it can be shared between tasks.
struct _FullNoise{T}
    L::Matrix{T}
    Linvt::Matrix{T}           # (L⁻¹)ᵀ: Linvt[i, k] = (L⁻¹)ₖᵢ
end

# σᵢ²: one number for every observation, or one per observation.
@inline _at(s::Real, i) = s
@inline _at(s::AbstractVector, i) = @inbounds s[i]

"""
    meat(rows, σ², u[, w]) -> SMatrix{P,P}

The sandwich's "meat" J₀ᵀΣJ₀: Σᵢ σᵢ² JᵢJᵢᵀ, or with a full Σ = LLᵀ, Σₖ wₖwₖᵀ with wₖ = row k of
LᵀJ₀ = Σᵢ≥ₖ LᵢₖJᵢ (O(N²P), N ≤ 100). `rows`: a buffer evaluated by `hessian!`. For a weighted
fit (weights `w`), J₀ᵀWΣWJ₀: each row Jᵢ times wᵢ (Σᵢ wᵢ²σᵢ² JᵢJᵢᵀ; rows of LᵀWJ₀).
"""
@inline function meat(buf, σ2::Union{Real,AbstractVector}, u::SVector{P,T}) where {P,T}
    M = zero(SMatrix{P,P,T})
    @inbounds for i in eachindex(buf)
        Jᵢ = u .* _row(buf[i])
        M += _at(σ2, i) * (Jᵢ * Jᵢ')
    end
    return M
end

# With a full Σ: the rows wₖ of LᵀJ₀, each made where it is used.
function meat(buf, n::_FullNoise, u::SVector{P,T}) where {P,T}
    L = n.L
    M = zero(SMatrix{P,P,T})
    @inbounds for k in eachindex(buf)
        w = zero(SVector{P,T})
        for i in k:length(buf)
            w += L[i, k] * _row(buf[i])
        end
        w = u .* w
        M += w * w'
    end
    return M
end

# The fit's weights: none, the meat above; else each row times its weight.
@inline meat(buf, σ2, u, ::Nothing) = meat(buf, σ2, u)
@inline function meat(buf, σ2::Union{Real,AbstractVector}, u::SVector{P,T},
                      w::AbstractVector) where {P,T}
    M = zero(SMatrix{P,P,T})
    @inbounds for i in eachindex(buf)
        Jᵢ = u .* (w[i] * _row(buf[i]))
        M += _at(σ2, i) * (Jᵢ * Jᵢ')
    end
    return M
end

# Weighted, with a full Σ: the rows of LᵀWJ₀.
function meat(buf, n::_FullNoise, u::SVector{P,T}, wt::AbstractVector) where {P,T}
    L = n.L
    M = zero(SMatrix{P,P,T})
    @inbounds for k in eachindex(buf)
        v = zero(SVector{P,T})
        for i in k:length(buf)
            v += (L[i, k] * wt[i]) * _row(buf[i])     # row k of LᵀWJ₀
        end
        v = u .* v
        M += v * v'
    end
    return M
end

"""
    information(rows, σ²) -> SMatrix{P,P}

The Fisher information JᵀΣ⁻¹J (Dortch et al., MRM 2018, Eq. 4): Σᵢ JᵢJᵢᵀ/σᵢ², or with a full
Σ = LLᵀ, Σₖ vₖvₖᵀ with vₖ = row k of L⁻¹J = Σᵢ≤ₖ (L⁻¹)ₖᵢJᵢ, made where it is used (O(N²P), as
`meat` makes its rows of LᵀJ). With σ² = 1, the Gauss–Newton matrix JᵀJ.
"""
@inline function information(buf, σ2::Union{Real,AbstractVector})
    Fm = _zeroPP(buf)
    @inbounds for i in eachindex(buf)
        Jᵢ = _row(buf[i])
        Fm += (Jᵢ * Jᵢ') / _at(σ2, i)
    end
    return Fm
end

# With a full Σ: the rows vₖ of L⁻¹J, each made where it is used.
function information(buf, n::_FullNoise)
    Wt = n.Linvt
    Fm = _zeroPP(buf)
    @inbounds for k in eachindex(buf)
        v = Wt[1, k] * _row(buf[1])               # vₖ = Σᵢ≤ₖ (L⁻¹)ₖᵢ Jᵢ: column k of (L⁻¹)ᵀ
        for i in 2:k
            v += Wt[i, k] * _row(buf[i])
        end
        Fm += v * v'
    end
    return Fm
end

"""
    crossgram(rows₀, rowsₜ, u[, w]) -> SMatrix{P,P}

K = J₀ᵀJ_t = Σᵢ J₀ᵢJ_tᵢᵀ: the fit's Jacobian at θ̂ against the true signal's at the truth (J₀'s
rows masked by `u`), for the bias gradient; for a weighted fit J₀ᵀWJ_t.
"""
@inline function crossgram(b0, bt, u::SVector{P,T}) where {P,T}
    K = zero(SMatrix{P,P,T})
    @inbounds for i in eachindex(b0)
        K += (u .* _row(b0[i])) * _row(bt[i])'
    end
    return K
end

# The fit's weights: none, the sum above; else J₀ᵀWJ_t.
@inline crossgram(b0, bt, u, ::Nothing) = crossgram(b0, bt, u)
@inline function crossgram(b0, bt, u::SVector{P,T}, w::AbstractVector) where {P,T}
    K = zero(SMatrix{P,P,T})
    @inbounds for i in eachindex(b0)
        K += (u .* (w[i] * _row(b0[i]))) * _row(bt[i])'
    end
    return K
end

"""
    curvature(rows, w) -> SMatrix{P,P}

Σᵢ wᵢ∇²gᵢ, from nested duals: the second term of a Hessian (w = r for the fit's cost, w = Σ⁻¹r
for the negative log-likelihood).
"""
@inline function curvature(buf, w)
    S = _zeroPP(buf)
    @inbounds for i in eachindex(buf)
        S += w[i] * _second(buf[i])
    end
    return S
end

# --- ③ The formulas: on static P×P matrices (the kernel), and on ordinary ones -------------------

"""
    sandwich(H, M) -> matrix
    sandwich(H, J, Σ) -> Matrix

The covariance of a least-squares fit, first order in the noise: H⁻¹MH⁻¹ with the "meat"
M = JᵀΣJ, J the Jacobian at the fit's answer, H the Hessian of its cost ½‖g − y‖² there
([`hessian`](@ref)) and Σ the noise covariance ([`noisecovariance`](@ref)). Noise ε moves the
fit by δ = −H⁻¹Jᵀε (expand the fit's zero-gradient condition), so Cov(δ) is the meat (how hard
the noise pushes) between two slices of "bread" H⁻¹ (how stiff the cost is). Huber–White
(White, Econometrica 1982;50:1); the misspecified CRB (Fortunati et al., IEEE Signal Process
Mag 2017;34(6):142). With H = JᵀJ (the fit exact) and Σ = σ²I: the classical σ²(JᵀJ)⁻¹.

```julia
using EQUIP: hessian, jacobian, noisecovariance, noisefree, sandwich   # public, not exported
using LinearAlgebra: diag

m = QMTSIR(; SIR_4POINT...)
s = Scenario(m, nominal(m, :SIR_WM_I); kmf = 12.5)   # the fit assumes kmf = 12.5
r = noisefree(m, s)                                   # the noise-free fit
C = sandwich(hessian(r, signal(m, s.truth)), jacobian(r), noisecovariance(m, s; snr = 200))
sqrt.(diag(C))                                        # crlb(m, s; snr = 200).sd
```
"""
@inline function sandwich(H::SMatrix{P,P,T}, M::SMatrix{P,P,T}) where {P,T}
    Hi = _cholinverse(first(_cholesky(H)))
    C = Hi * M * Hi
    return (C + C') / 2
end

# On ordinary matrices (at the REPL).
sandwich(H::AbstractMatrix, M::AbstractMatrix) = _sym(H \ M / H)
sandwich(H::AbstractMatrix, J::AbstractMatrix, Σ) = sandwich(H, J' * Σ * J)

"""
    biasgradient(H, K) -> matrix

The bias gradient from the derivatives at the noise-free fit's answer θ̂: the fit's gradient
G(θ̂, θ) = J₀ᵀ[g(θ̂) − g(θ)] is 0 for every truth θ, so differentiating it (the implicit
function theorem) gives I + ∇b = ∂θ̂/∂θ = H⁻¹K, K = J₀ᵀJ_t ([`crossgram`](@ref)), and
∇b = H⁻¹K − I. One linear solve, no refits of perturbed data. A parameter held on a bound (its
row and column of H masked to the identity, its row of K 0) gets the row −eⱼ: ∂θ̂ⱼ/∂θ = 0.
"""
@inline biasgradient(H::SMatrix{P,P,T}, K::SMatrix{P,P,T}) where {P,T} =
    _cholinverse(first(_cholesky(H))) * K - one(SMatrix{P,P,T})

# On ordinary matrices (at the REPL).
biasgradient(H::AbstractMatrix, K::AbstractMatrix) = H \ K - I

"""
    biasedcrlb(∇b, F) -> matrix

The covariance bound of Dortch et al., MRM 2018, Eq. 3, for any estimator with the bias
gradient ∇b ([`biasgradient`](@ref)): (I + ∇b)F⁻¹(I + ∇b)ᵀ, with F the Fisher information at
the truth ([`informationmatrix`](@ref)). With ∇b = 0, the classical F⁻¹. Computed as XᵀX,
X = L⁻¹(I + ∇b)ᵀ with F = LLᵀ: a sum of squares, so never a negative variance.

```julia
using EQUIP: biasedcrlb, biasgradient, informationmatrix   # public, not exported
using LinearAlgebra: diag

m = QMTSIR(; SIR_4POINT...)
θ = nominal(m, :SIR_WM_I)
F = informationmatrix(m, θ; snr = 200)
∇b = biasgradient(m, θ; kmf = 12.5)
sqrt.(diag(biasedcrlb(∇b, F)))   # crlb(m, θ; snr = 200, kmf = 12.5, cov = :biased).sd
```
"""
@inline function biasedcrlb(∇b::SMatrix{P,P,T}, F::SMatrix{P,P,T}) where {P,T}
    L = first(_cholesky(F))
    D = one(SMatrix{P,P,T}) + ∇b
    X = hcat(ntuple(j -> _fwd_solve(L, D[j, :]), Val(P))...)   # L⁻¹Dᵀ
    return X' * X
end

# On ordinary matrices (at the REPL).
function biasedcrlb(∇b::AbstractMatrix, F::AbstractMatrix)
    X = cholesky(Symmetric(F)).L \ (I + ∇b)'
    return X' * X
end

# Symmetric part, for sums that come out symmetric only to rounding.
_sym(A) = (A + A') / 2

# (`_determined` and `_near`, which crlb uses too, are in fit/statistics.jl: the fit's
# statistics need them, and the fit layer comes first.)

# Inf for every pair of parameters not on a bound, 0 for those on one.
@inline _infcov(u::SVector{P,T}) where {P,T} =
    SMatrix{P,P,T}(ntuple(n -> u[(n - 1) % P + 1] > 0 && u[(n - 1) ÷ P + 1] > 0 ? T(Inf) : zero(T),
                          Val(P * P)))

# Forward substitution (L z = b) alone. `_cholesky` and `_chol_solve` are the solver's (levmar.jl),
# and the inverse from the factor, `_cholinverse`, the fit's statistics' (fit/statistics.jl).
@inline function _fwd_solve(L::SMatrix{P,P,T}, b::SVector{P,T}) where {P,T}
    z = MVector{P,T}(b)
    @inbounds for i in 1:P
        t = z[i]
        for k in 1:i-1
            t -= L[i, k] * z[k]
        end
        z[i] = t / L[i, i]
    end
    return SVector(z)
end

# --- The noise: at a scenario's truth, and in the form the sums take -----------------------------

# The noise model itself, `noisecovariance(m, θ)` and its checks, is sim/noise.jl, shared with
# `simulate`.

# The noise at a scenario's truth.
function noisecovariance(m::MRIModel, s::Scenario; snr = nothing, σ = nothing, Σ = nothing,
                         averages = nothing)
    _check_protocol(m, s)
    return noisecovariance(m, s.truth; snr, σ, Σ, averages)
end

# Σ checked and factored as `simulate` does (`_noisefactor`, sim/noise.jl), and the factor
# inverted once: (Lᵀ)⁻¹ = (L⁻¹)ᵀ, a triangular inverse in place on a copy of Lᵀ (O(N³/3); N ≤ 100).
function _fullnoise(Σ, N)
    L = _noisefactor(Σ, N)
    Linvt = permutedims(L)
    LinearAlgebra.inv!(UpperTriangular(Linvt))
    return _FullNoise{Float64}(L, Linvt)
end

# The noise in the form the sums take, from `noisecovariance`: one variance for every
# observation (σ² "pulled out", the common case), one per observation, or the full covariance.
_kernelnoise(Σ::Diagonal, P) = allequal(Σ.diag) ? Float64(Σ.diag[1]) : Vector{Float64}(Σ.diag)
_kernelnoise(Σ::AbstractMatrix, P) = _fullnoise(Σ, size(Σ, 1))
_kernelnoise(Σ::UniformScaling, P) = Float64(Σ.λ)

# --- From a model and values, one call each (a cache made inside) --------------------------------

"""
    noisefree(m, s::Scenario; simulate_with) -> FitResult
    noisefree(m, θ; simulate_with, changes...) -> FitResult

The fit of the noise-free data `signal(m, θ)` with a [`Scenario`](@ref)'s fit (or
`Scenario(m, θ; changes...)`'s: the fixed parameters at θ's values, with the changes given,
e.g. `kmf = 12.5`), started at θ's free values (whatever the scenario's `starts`), with the
fit's bounds and a tight tolerance. Its values θ̂ (`r.params`) are where noisy fits center (the
"pseudo-true" values): θ itself unless a fixed value of the fit is wrong (`kmf = 12.5` for a
tissue with kmf = 5), or the data come from another model (`simulate_with = m2 => θ2`, as for
[`crlb`](@ref)). A [`FitResult`](@ref): [`bias`](@ref), [`jacobian`](@ref) and
[`hessian`](@ref) take it.

```julia
using EQUIP: noisefree   # public, not exported

m = QMTSIR(; SIR_4POINT...)
r = noisefree(m, nominal(m, :SIR_WM_I); kmf = 12.5)   # the fit assumes kmf = 12.5
r.params.PSR                   # where the noisy fits' PSR centers
```
"""
noisefree(m::MRIModel, θ::NamedTuple; simulate_with = nothing, changes...) =
    noisefree(m, Scenario(m, θ; _fitsettings("noisefree", m, changes, (:simulate_with,))...);
              simulate_with)
function noisefree(m::MRIModel, s::Scenario; simulate_with = nothing)
    dm, dθ = _datasource(m, s.truth, simulate_with)
    c = _CRLBCache(m, s, :sandwich)
    dmT = simulate_with === nothing ? c.mT : _with_precision(dm, Float64)
    roles = map(r -> _at_acquisition(r, c.mT), s.roles)
    return _noisefree(c, _crlb_truth(m, s.truth), dmT, _crlb_truth(dm, dθ), roles)
end

# The noise-free fit as a FitResult, its settings kept as `fit` keeps them.
function _noisefree(c::CRLBCache{F}, t, dm, dt, roles) where {F}
    θ̂, _, r = noisefree!(c, c.mT, t, dm, dt)
    settings = (; precision = Float64, solver = _CRLB_SOLVER, roles...)   # as `fit` keeps them
    return FitResult(NamedTuple{F}(Tuple(θ̂)), map(_untie, c.fixed), r.sse, r.iterations,
                     r.status, c.mT, settings)
end

"""
    bias(m, s::Scenario; simulate_with) -> named tuple
    bias(m, θ; simulate_with, changes...) -> named tuple
    bias(r::FitResult, θ) -> named tuple

The bias b = θ̂ − θ of each free parameter of the fit: the noise-free fit's values
([`noisefree`](@ref)) minus the truth θ. Zero unless the fit fixes a parameter at a wrong value
(`s.wrong`) or the data come from another model (`simulate_with`). The last form takes the
noise-free fit itself.

```julia
using EQUIP: bias   # public, not exported

m = QMTSIR(; SIR_4POINT...)
θ = nominal(m, :SIR_WM_I)      # kmf = 5 in this tissue
bias(m, θ; kmf = 12.5)         # each free parameter's bias when the fit assumes 12.5
```
"""
bias(m::MRIModel, θ::NamedTuple; simulate_with = nothing, changes...) =
    bias(noisefree(m, θ; simulate_with, changes...), θ)
bias(m::MRIModel, s::Scenario; simulate_with = nothing) =
    bias(noisefree(m, s; simulate_with), s.truth)
function bias(r::FitResult, θ::NamedTuple)
    θt = resolve(r.model, θ)
    F = keys(r.params)
    return NamedTuple{F}(map(n -> r.params[n] - θt[n], F))
end

# The cache of a one-voxel fit's own settings: its free parameters, fixed values and bounds.
function _cacheof(r::FitResult)
    _onevoxel(r) || throw(ArgumentError("give a one-voxel FitResult"))
    return _CRLBCache(r.model, Base.structdiff(r.settings, NamedTuple{_OPTIONS}), :sandwich)
end

# A fit's values in the cache's order, as a static vector.
_freevalues(c::CRLBCache{F,P,T}, r::FitResult) where {F,P,T} =
    SVector{P,T}(ntuple(j -> T(getfield(r.params, F[j])), Val(P)))

# A buffer's rows as an N×P matrix.
function _matrix(buf)
    P = length(_row(buf[1]))
    return [_row(buf[i])[j] for i in eachindex(buf), j in 1:P]
end

"""
    jacobian(m, θ; changes...) -> Matrix (N×P)
    jacobian(m, s::Scenario) -> Matrix
    jacobian(r::FitResult) -> Matrix

The Jacobian J = ∂g/∂θ of the signal g = `signal(m, θ)`: row i observation i, column j the
j-th free parameter of the fit (keywords, as for [`fit`](@ref): `kmf = Free()` adds a column;
in model order, as `keys(r.params)`; the model's free parameters when none are given), or of a
scenario's fit at its truth. At the values θ, every one of them θ's: the fit chooses the
columns, not the point. Ties in θ are followed: with `R1m = :R1f`, the R1f column includes
R1m's change. Dual numbers, exact to rounding.

The second form: at a one-voxel fit's answer, with its free parameters, fixed values and ties
(e.g. `jacobian(noisefree(m, θ))`, the J₀ of [`crlb`](@ref)).

```julia
using EQUIP: jacobian   # public, not exported

m = QMTSIR(; SIR_4POINT...)
θ = nominal(m, :SIR_WM_I)
J = jacobian(m, θ)                           # 4×4: PSR, R1f, Sf, M0f
J5 = jacobian(m, θ; kmf = Free())           # 4×5: kmf too
```

The sensitivity efficiency of Dortch et al., MRM 2018;80:1824, Eq. 6, is J with each row
divided by √t, t the observation's time (TI + TD + t_FSE for SIR): how much each observation
tells about each parameter per √s of scan. With each column times θⱼ/M0f, the paper's maps
(Fig. 2A, in % there): the signal's change for a relative change of θⱼ, comparable between
parameters. The candidate observations are any protocol's; a grid of acquisition values is one
protocol with every combination as its observations (the paper's script's values and grid):

```julia
using EQUIP: jacobian   # public, not exported

θ = nominal(QMTSIR; PSR = 0.12, R1f = 1.0, Sf = -1.0, kmf = 12.5)
ti = exp10.(range(log10(0.01), log10(5), 1000)); td = exp10.(range(log10(0.01), log10(5), 100))
points = vec(collect(Iterators.product(ti, td)))                   # every (TI, TD), TI fastest
g = QMTSIR(TI = first.(points), TD = last.(points))
S = jacobian(g, θ; kmf = Free()) ./ sqrt.(g.TI .+ g.TD .+ 0.3)    # Eq. 6: PSR, R1f, Sf, M0f, kmf
rel = S .* [θ.PSR θ.R1f θ.Sf θ.M0f θ.kmf] ./ θ.M0f                # θ·∂S/∂θ, in units of M0f
reshape(rel[:, 1], length(ti), length(td))                         # Fig. 2A's PSR map
```

Also exported by Zygote and DifferentiationInterface: with either loaded, write
`EQUIP.jacobian`.
"""
jacobian(m::MRIModel, θ::NamedTuple; changes...) =
    jacobian(m, Scenario(m, θ; _fitsettings("jacobian", m, changes, ())...))
jacobian(m::MRIModel, s::Scenario) = _jacobian(_CRLBCache(m, s, :sandwich), _crlb_truth(m, s.truth))
jacobian(r::FitResult) = _jacobian(_cacheof(r), r)

# J at the truth.
function _jacobian(c::CRLBCache, t::NamedTuple)
    attruth!(c.fitbuf, c, c.mT, t, _freevalues(c, t))
    return _matrix(c.fitbuf)
end

# J at a fit's answer, with its own fixed values.
function _jacobian(c::CRLBCache, r::FitResult)
    atfit!(c.jbuf, c, c.mT, _freevalues(c, r))
    return _matrix(c.jbuf)
end

"""
    hessian(m, θ, y; Σ = I, changes...) -> Matrix (P×P)
    hessian(m, s::Scenario, y; Σ = I) -> Matrix
    hessian(r::FitResult, y; Σ = I) -> Matrix

The Hessian of the cost ½ rᵀΣ⁻¹r, r = g(θ) − y the residual of the data `y`, with respect to the
free parameters (as for [`jacobian`](@ref)), at θ (or a scenario's truth):

    H = JᵀΣ⁻¹J + Σᵢ (Σ⁻¹r)ᵢ ∇²gᵢ

With `Σ = I` (the default), the cost the fit minimizes, ½‖g − y‖², and H = JᵀJ + Σᵢ rᵢ∇²gᵢ:
JᵀJ is the Gauss–Newton part the solver uses; the second, the residual's curvature, is zero
when the model fits `y` exactly and not when an assumption is wrong. With Σ the noise
covariance, the negative log-likelihood's Hessian: the observed information. Nested dual
numbers, exact to rounding.

The second form: at a one-voxel fit's answer, e.g. `hessian(noisefree(m, θ), signal(m, θ))`,
the H of [`crlb`](@ref).
"""
hessian(m::MRIModel, θ::NamedTuple, y::AbstractVector; Σ = I, changes...) =
    hessian(m, Scenario(m, θ; _fitsettings("hessian", m, changes, (:Σ,))...), y; Σ)
hessian(m::MRIModel, s::Scenario, y::AbstractVector; Σ = I) =
    _hessian(_CRLBCache(m, s, :sandwich), _crlb_truth(m, s.truth), y, Σ)
hessian(r::FitResult, y::AbstractVector; Σ = I) = _hessian(_cacheof(r), r, y, Σ)

# H at a fit's answer or at the truth (`at`), from nested duals.
function _hessian(c::CRLBCache{F,P}, at, y, Σ) where {F,P}
    length(y) == length(c.y) || throw(DimensionMismatch("`y` has $(length(y)) values; the " *
        "model has $(length(c.y)) observations"))

    if at isa FitResult
        atfit!(c.hbuf, c, c.mT, _freevalues(c, at))
    else
        attruth!(c.hbuf, c, c.mT, at, _freevalues(c, at))
    end
    r = [_val(c.hbuf[i]) - y[i] for i in eachindex(y)]
    H = information(c.hbuf, _kernelnoise(Σ, P)) + curvature(c.hbuf, Σ \ r)
    return Matrix(_sym(H))
end

"""
    informationmatrix(m, θ; snr or σ or Σ, averages, expected = true, y, changes...) -> Matrix (P×P)
    informationmatrix(m, s::Scenario; snr or σ or Σ, averages, expected = true, y) -> Matrix

The information matrix of the free parameters (as for [`jacobian`](@ref)) at the values θ (or a
scenario's truth), for Gaussian noise (the noise as for [`noisecovariance`](@ref)).
`expected = true`: the Fisher information F = JᵀΣ⁻¹J (Dortch et al., MRM 2018, Eq. 4: JᵀJ/σ²
for one σ); its inverse is the CRLB of an unbiased estimator, and at the truth it is the F of
Eq. 3. `expected = false`: the observed information, the Hessian of the negative log-likelihood
of the data `y` ([`hessian`](@ref) with Σ), which adds the residual's curvature; `y` is the
noise-free signal at θ when left out, and then the two are equal. StatsAPI's function, with
EQUIP's methods.

```julia
using EQUIP: informationmatrix   # public, not exported
using LinearAlgebra: diag

m = QMTSIR(; SIR_4POINT...)
θ = nominal(m, :SIR_WM_I)
F = informationmatrix(m, θ; snr = 200)       # at the truth
sqrt.(diag(inv(F)))                          # the classical CRLB of each SD
```
"""
informationmatrix(m::MRIModel, θ::NamedTuple; snr = nothing, σ = nothing, Σ = nothing,
                  averages = nothing, expected::Bool = true, y = nothing, changes...) =
    informationmatrix(m, Scenario(m, θ; _fitsettings("informationmatrix", m, changes,
                                                     (:snr, :σ, :Σ, :averages, :expected, :y))...);
                      snr, σ, Σ, averages, expected, y)
function informationmatrix(m::MRIModel, s::Scenario; snr = nothing, σ = nothing, Σ = nothing,
                           averages = nothing, expected::Bool = true, y = nothing)
    Σn = noisecovariance(m, s.truth; snr, σ, Σ, averages)
    expected || return hessian(m, s, something(y, signal(m, s.truth)); Σ = Σn)
    return _information(_CRLBCache(m, s, :sandwich), _crlb_truth(m, s.truth), Σn)
end

# F = JᵀΣ⁻¹J at the truth.
function _information(c::CRLBCache{F,P}, t, Σn) where {F,P}
    attruth!(c.fitbuf, c, c.mT, t, _freevalues(c, t))
    return Matrix(information(c.fitbuf, _kernelnoise(Σn, P)))
end

"""
    biasgradient(m, s::Scenario; method = :implicit, steps = 3) -> Matrix (P×P)
    biasgradient(m, θ; method = :implicit, steps = 3, changes...) -> Matrix

The bias gradient ∇b = ∂b/∂θ: how the bias of each free parameter of the fit (row) changes with
the true value of each (column), in Eq. 3 of Dortch et al., MRM 2018 (see [`biasedcrlb`](@ref)).
Zero when nothing fixed is wrong (`s.wrong` empty). Two ways, which agree (tested):

- `:implicit` (default): the implicit function theorem at the noise-free fit's answer θ̂,
  ∇b = H⁻¹J₀ᵀJ_t − I (see [`biasgradient(H, K)`](@ref biasgradient)): `crlb`'s own kernel, with
  `cov = :biased`. A parameter that ends on a bound stays there: its row of I + ∇b is 0.
- `:unrolled`: ForwardDiff carried through `steps` Gauss–Newton steps of the noise-free fit
  from the truth, θ̂ ← θ̂ − (JᵀJ)⁻¹Jᵀ(g(θ̂) − g(θ)): the derivative of the iterations
  themselves. No bounds; accurate when a few steps reach the fit (3 for the 4-point scheme,
  kmf assumed 12.5: to 1e-10; the 5- and 16-point schemes need about 10). The form to use where
  derivatives with respect to the protocol are needed too.

`NaN` when the data cannot determine the parameters (`:implicit`).
"""
biasgradient(m::MRIModel, θ::NamedTuple; method::Symbol = :implicit, steps::Integer = 3,
             changes...) =
    biasgradient(m, Scenario(m, θ; _fitsettings("biasgradient", m, changes, (:method, :steps))...);
                 method, steps)
function biasgradient(m::MRIModel, s::Scenario; method::Symbol = :implicit, steps::Integer = 3)
    method in (:implicit, :unrolled) ||
        throw(ArgumentError("`method` must be :implicit or :unrolled, got $(repr(method))"))
    method === :unrolled && return _biasgradient_unrolled(m, s, steps)
    return _biasgradient(_CRLBCache(m, s, :biased), _crlb_truth(m, s.truth))
end

# ∇b from crlb's kernel (a cache made with `cov = :biased`).
_biasgradient(c::CRLBCache{F,P,T}, t) where {F,P,T} = Matrix(_crlb!(c, c.mT, t, one(T)).∇b)

# ∂θ̂/∂θ by differentiating `steps` Gauss–Newton iterations from the truth: the noise-free data
# g(θ) from the truth's free values x (the truth's own fixed values and ties), fitted with the
# fit's fixed values. Nested ForwardDiff on the allocating `signal`: the outer duals carry ∂/∂x
# through every step. A cross-check, and the pattern for derivatives with respect to the protocol.
function _biasgradient_unrolled(m::MRIModel, s::Scenario, steps::Integer)
    _check_protocol(m, s)
    θ = s.truth
    spec = _spec(m, map(r -> _at_acquisition(r, m), s.roles), Float64, s.weights)
    F = freenames(spec)
    θfit = merge(θ, map(_untie, spec.fixed))     # the values the fit assumes
    w = spec.weights                             # the fit's weights, or nothing

    # The signal at the free values x, the others `vals`'s; one Gauss–Newton step, (JᵀJ)⁻¹Jᵀr,
    # or (JᵀWJ)⁻¹JᵀWr for a weighted fit
    g(vals, x) = signal(m, merge(vals, NamedTuple{F}(Tuple(x))))
    step(J, r) = w === nothing ? (J' * J) \ (J' * r) : (J' * (w .* J)) \ (J' * (w .* r))

    # The fit θ̂ of the noise-free data at the true values x: `steps` iterations from the truth
    function θ̂(x)
        y = g(θ, x)                              # the noise-free data, true values x
        φ = x                                    # the fit, started at the truth
        for _ in 1:steps
            J = ForwardDiff.jacobian(p -> g(θfit, p), φ)
            φ = φ - step(J, g(θfit, φ) - y)
        end
        return φ
    end

    θt = resolve(m, θ)
    return ForwardDiff.jacobian(θ̂, [Float64(θt[n]) for n in F]) - I
end

# --- Checks shared by crlb, montecarlo and the functions above -----------------------------------

# Values given by name (`vary`, `uncertain`, protocol design's `weights` and `acquisition`) are a
# named tuple, the shape of EQUIP's results (`res.params.T2`, `c.sd.PSR`): one rule for the whole
# package (docs/design.md, item 24). Anything else is refused with the form written out. The
# usual slip is one entry without its comma: `(B1 = 0.03)` is, to Julia, the value 0.03 in
# parentheses, so the keyword gets a number (`(; B1 = 0.03)` also makes one).
function _byname(x, what::AbstractString, example::AbstractString)
    x isa NamedTuple && return x
    got = x isa Pair ? "a pair, `$(repr(x))`" : "`$(first(repr(x), 60))`"
    throw(ArgumentError("`$what` takes values by name, as a named tuple: `$what = $example`. " *
        "With one entry Julia needs the trailing comma, `(name = value,)`, or " *
        "`(; name = value)`: without either, the parentheses hold just the value. Got $got"))
end

# Whether a value is a map: an array, or a role holding one (crlb is for one voxel).
_hasmap(x::AbstractArray) = true
_hasmap(x::Free) = x.start isa AbstractArray
_hasmap(x::Fixed) = x.value isa AbstractArray
_hasmap(x) = false

# The changes to the fit, given as keywords named after the parameters (`kmf = 12.5`,
# `kmf = Free()`), as for `fit`, collected into a named tuple for `Scenario`. Julia takes the
# function's own keywords (`own`: `snr`, `cov`, ...) first, so a parameter with one of those names
# could not be set: an error, as `setup` gives for `fit`'s options. A name that is neither a
# parameter nor an option is a mistake, and so are `fit`'s options here: the noise-free fit sets
# its own (montecarlo takes `solver` and `precision` as its own keywords).
function _fitsettings(fname, m::MRIModel, settings, own)
    names = keys(parameters(m))
    for n in names
        n in own && throw(ArgumentError("$(nameof(typeof(m))) has a parameter named `$n`, " *
            "which is also an option of $fname; rename the parameter"))
    end

    # Each setting: a parameter's, or the scenario's noise model or weights
    for k in keys(settings)
        k in (:likelihood, :method) && continue  # the fit's noise model: part of the scenario
        k in _OPTIONS && throw(ArgumentError("`$k`: the noise-free fit sets its own options; " *
            "give only the parameters' settings"))
        k === :weights && continue               # the fit's weights: part of the scenario
        k in names || throw(ArgumentError("`$k` is neither a parameter of " *
            "$(nameof(typeof(m))) ($(join(names, ", "))) nor an option of $fname" *
            (isempty(own) ? "" : " ($(join(own, ", ")))")))
    end
    return values(settings)
end

# Where the data come from: the fitted model at θ, or another model (`simulate_with = m2 =>
# θ2`), with as many observations; no maps. The values themselves are checked once, by
# `_crlb_truth` (every parameter, no roles), which every caller runs next.
function _datasource(m::MRIModel, θ::NamedTuple, simulate_with)
    _check_simulate_with(simulate_with)
    if simulate_with === nothing
        _nomaps(θ)
        return m, θ
    end

    # Another model's data: its values (given by derived quantities: parameters), as many
    # observations
    dm, dθ = simulate_with.first, simulate_with.second
    dθ = _fromderived(dm, dθ, keys(parameters(dm)))
    _nomaps(θ)
    _nomaps(dθ)
    nobs(dm) == nobs(m) || throw(DimensionMismatch("the data's model has $(nobs(dm)) " *
        "observations, the fitted model $(nobs(m))"))
    return dm, dθ
end

# One voxel's values: no maps.
function _nomaps(θ::NamedTuple)
    any(_hasmap, values(θ)) && throw(ArgumentError("crlb is for one voxel: give numbers, not maps"))
    return nothing
end

# `simulate_with`: nothing, or a model and its truth.
_check_simulate_with(::Nothing) = nothing
_check_simulate_with(s) = s isa Pair{<:MRIModel,<:NamedTuple} || throw(ArgumentError(
    "`simulate_with = model => truth`: a model and every value of its parameters, e.g. " *
    "`T2BiexpDecay(TE = te) => (S0 = 1.0, fshort = 0.2, T2short = 0.02, T2long = 0.08)`"))
