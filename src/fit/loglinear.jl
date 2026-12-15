# =================================================================================================
# The log-linear start, `Free(start = :loglinear)`: the weighted fit of ln y with ln S, from the
# model's own signal (step 2 of each voxel's start, starts.jl)
#
#   _loglinear_start     the two passes, OLS then WLS weighted by the predicted signal²
#   _logpass             the first pass, made once per fit when it is the same in every voxel
#   _warn_loglinear      `init`'s warning where ln S is not linear in those parameters
#
# Which parameters start here, and which are time constants fitted through 1/θ, is found by
# `setup` (setup.jl: `fromlog`, `reciprocal`).
# =================================================================================================

# --- The two passes ------------------------------------------------------------------------------

# Many diffusion and relaxation signals have a logarithm linear in their parameters
# (ln S = ln S0 − b·gᵀDg for DTI), and their standard start is the weighted linear fit of ln y.
# Here it comes from the model's own `signal!`, not a formula per model: Gauss–Newton passes on the
# residuals ln S(θ) − ln y, with ∂ln S/∂θ = (∂S/∂θ)/S from the solver's dual numbers. Where ln S is
# linear in the parameters, a pass lands on the log-linear fit from any point.
#
# Two passes, OLS then WLS (Chung et al., NeuroImage 2006; DIPY's default): the first with only the
# fit's own observation weights (by rule: a start from a map would shape any other weighting), the
# second weighted by the first's predicted signal², since the noise in ln y is about σ/S. For a
# model whose ln S is linear the start is then DIPY's WLS (to 1e-13); for one that is not, two
# Gauss–Newton steps that LM refines (`init` warns: below). A fixed number of passes, not a
# convergence test: each pass changes the weights, and the LM fit that follows is what converges.
# Weighting by the data, y² (Basser et al., J Magn Reson B 1994), puts the noise into the weights:
# its MD came out 2.0% low at b = 2500, against 0.2% here (docs/design.md, "Predicted-signal
# weights").
#
# What moves: the `:loglinear` parameters, from 0 (their placeholder), and the `:scale` parameter,
# the intercept, stepped on ln S0 (S0·exp(ΔS0/S0); stepped in S0 it creeps from 1 towards 1000
# over many steps), then set again by least squares on y (`_scale_start`). Time constants (T2: no
# signal at 0) start very long and are stepped on their reciprocal, ∂ln S/∂(1/θ) = −θ²·∂ln S/∂θ,
# landing at θ = 1/(1/θ + Δu); a step that would make 1/θ ≤ 0 (data that do not decay) leaves θ
# where it is (`setup` finds them: `reciprocal`). The rest stay where they are.
#
# The pieces, each as in the solver: weights S²·w, S divided by the data's largest value; images
# with y ≤ 0 or S ≤ 0 skipped (no logarithm); sums in Float64 at least; the system scaled to a unit
# diagonal and solved by `_cholesky`; a parameter no image measures at this point does not move; a
# system the data cannot determine (a pivot below eps^(1/4)) leaves the start where it is; each
# pass clamped to the bounds. Allocates nothing.
#
# The first pass is made once per fit (`_logpass`) when nothing in the start varies by voxel: the
# signal and ∂ln S/∂θ at the start are then the same in every voxel, and each voxel sums its own
# data against them, with the same arithmetic, so the same starts bit for bit.

const _LOGLINEAR_PASSES = 2          # OLS, then WLS weighted by OLS's predicted signal

# The model whose ln S the log start fits: the fit's own, but a RicianMean's wrapped model. At the
# placeholder start (the scale at 1) the Rician mean lies on the noise floor, nearly flat, so the
# passes could not move it (a T2 stayed long, then ran to its lower bound). The data's logarithm
# is fitted with the noise-free signal instead, as the Gaussian fit that starts
# `likelihood = :rician` does; LM then fits the Rician mean.
_logmodel(m::MRIModel) = m
_logmodel(w::RicianMean) = w.model

# The start: θ0 with the `:loglinear` parameters and the scale moved by the two passes.
function _loglinear_start(prob::VoxelProblem{F}, θ0::SVector{P,T}, spec, buf,
                          logpass = nothing) where {F,P,T}
    any(spec.fromlog) || return θ0               # no :loglinear start in this fit: no cost
    S = promote_type(Float64, T)                 # the precision of the sums and the solve
    ymax = S(maximum(prob.y))
    ymax > 0 || return θ0

    moves = ntuple(k -> spec.fromlog[k] || k == spec.scale, Val(P))   # what the log fit moves
    θ = θ0
    for pass in 1:_LOGLINEAR_PASSES
        made = pass == 1 && logpass !== nothing  # the first pass, made once per fit
        q, A, g = made ? _log_normal_equations(prob, logpass) :
                         _log_normal_equations(prob, θ, buf, ymax, S, pass > 1, spec.reciprocal)
        isfinite(q) || return θ
        Δ, ok = _loglinear_step(A, g, moves)
        ok || return θ                           # the data cannot determine the parameters
        θ = _logstep(θ, SVector{P,T}(Δ), spec.scale, spec.reciprocal)
        θ = clamp.(θ, spec.lower, spec.upper)
    end
    return θ
end

# θ + Δ, with the scale parameter (number `sc`, 0 for none) stepped on its logarithm, and a time
# constant (`recip`) on its reciprocal: 1/(1/θ + Δ), or unchanged where that is not positive.
@inline function _logstep(θ::SVector{P,T}, Δ::SVector{P,T}, sc, recip) where {P,T}
    function step(k)
        recip[k] || return θ[k] + Δ[k]
        u = inv(θ[k]) + Δ[k]                     # the step on 1/θ
        return u > 0 ? inv(u) : θ[k]
    end
    θn = SVector{P,T}(ntuple(step, Val(P)))
    (sc > 0 && θ[sc] > 0) || return θn
    return Base.setindex(θn, θ[sc] * exp(Δ[sc] / θ[sc]), sc)
end

# The weighted normal equations of the log fit at θ: Σw·r², JᵀWJ and JᵀWr, with r = ln S − ln y,
# J = ∂ln S/∂θ (∂ln S/∂(1/θ) = −θ²·∂ln S/∂θ for a time constant, `recip`) and w the fit's
# weight, times (S/ymax)² when `predicted` (S the signal at θ); summed in precision S.
@noinline function _log_normal_equations(prob::VoxelProblem{F}, θ::SVector{P,T}, buf, ymax,
                                         ::Type{S}, predicted::Bool, recip) where {F,P,T,S}
    model = _logmodel(prob.model)
    signal!(buf, model, _params(Val(F), _seed(θ), prob.fixed))        # S and ∂S/∂θ, as the solver
    d = SVector{P,S}(ntuple(k -> recip[k] ? -S(θ[k])^2 : one(S), Val(P)))   # the chain rule

    A = zero(SMatrix{P,P,S})
    g = zero(SVector{P,S})
    q = zero(S)
    @inbounds for i in eachindex(buf)
        y, f = S(prob.y[i]), S(value(buf[i]))
        haslog = y > 0 && f > 0
        haslog || continue
        J = SVector{P,S}(partials(buf[i]).values) .* d * inv(f)          # ∂ln S/∂θ (or ∂/∂(1/θ))
        r = log(f / y)                                                   # ln S − ln y
        # the weight: the fit's own, times the predicted signal² (or 1)
        w = _wt(prob.w, i, S) * (predicted ? (f / ymax)^2 : one(S))
        wJ = w * J
        A += wJ * J'
        g += r * wJ
        q += w * r^2
    end
    return q, A, g
end

# The first pass at the placeholder start, the same in every voxel: the signal f and ∂ln S/∂θ
# there (∂ln S/∂(1/θ) for a time constant), made when the cache is made; `nothing` when the start
# varies by voxel (a map among the starts or the fixed values, a `:data` start) or there is no
# `:loglinear` start. Computed exactly as `_log_normal_equations` computes them.
struct _LogPass{S,P}
    f::Vector{S}
    J::Vector{SVector{P,S}}
end

# The first pass for a fit, or `nothing` when it varies by voxel.
function _logpass(model, spec::FitSpec{F,P,T}, n) where {F,P,T}
    any(spec.fromlog) || return nothing
    ismap(x) = x isa AbstractArray
    pervoxel = any(spec.fromdata) || any(ismap, values(spec.start)) ||
               any(ismap, values(spec.fixed))   # a start that varies by voxel
    pervoxel && return nothing

    S = promote_type(Float64, T)
    θ = SVector{P,T}(Tuple(spec.start))
    buf = Vector{Dual{FitTag,T,P}}(undef, n)
    signal!(buf, _logmodel(model), _params(Val(F), _seed(θ), _firstvoxel(spec.fixed, T)))
    d = SVector{P,S}(ntuple(k -> spec.reciprocal[k] ? -S(θ[k])^2 : one(S), Val(P)))
    f = [S(value(b)) for b in buf]
    J = [SVector{P,S}(partials(b).values) .* d * inv(S(value(b))) for b in buf]
    return _LogPass{S,P}(f, J)
end

# A voxel's first pass from the made one: the OLS normal equations of its data (the fit's own
# observation weights only), as `_log_normal_equations` sums them.
@noinline function _log_normal_equations(prob::VoxelProblem, lp::_LogPass{S,P}) where {S,P}
    A = zero(SMatrix{P,P,S})
    g = zero(SVector{P,S})
    q = zero(S)
    @inbounds for i in eachindex(lp.f)
        y, f = S(prob.y[i]), lp.f[i]
        haslog = y > 0 && f > 0
        haslog || continue
        J = lp.J[i]
        r = log(f / y)
        w = _wt(prob.w, i, S)
        wJ = w * J
        A += wJ * J'
        g += r * wJ
        q += w * r^2
    end
    return q, A, g
end

# The Gauss–Newton step for the parameters that move (and that the data measure at this point,
# A[k, k] > 0), from the system scaled to a unit diagonal; the others get step 0 (masked as in
# the solver). `ok = false` when the data cannot determine them: a pivot below eps^(1/4).
@inline function _loglinear_step(A::SMatrix{P,P,S}, g::SVector{P,S}, moves) where {P,S}
    on = SVector{P,Bool}(ntuple(k -> moves[k] && A[k, k] > 0, Val(P)))
    any(on) || return zero(SVector{P,S}), false

    sc = map((o, a) -> o ? 1 / sqrt(a) : zero(S), on, diag(A))   # the scaling; 0 masks
    M = (sc * sc') .* A + Diagonal(map(o -> ifelse(o, zero(S), one(S)), on))   # 1 where masked
    L, ok = _cholesky(M)
    determined = ok && minimum(diag(L)) > sqrt(sqrt(eps(S)))
    determined || return zero(SVector{P,S}), false
    return sc .* _chol_solve(L, -(sc .* g)), true
end

# --- Is the start the log-linear fit? A warning when it is not -----------------------------------

# The two passes are the log-linear fit only when ln S is linear in what they move (each
# `:loglinear` parameter, through 1/θ for a time constant): then ∂ln S/∂φ is the same at any two
# points. ADCDecay, DTI, DKI in V = MD²·W and T2Decay (through 1/T2) are; ADCKurtosis with ADC and
# K both at `:loglinear` is not (∂ln S/∂K = b²·ADC²/6 grows with ADC). There the start is two
# Gauss–Newton steps that LM refines, and the name would mislead, so `init` says so, once.
#
# The two points: the start (a map's first voxel), and the start with each `:loglinear` parameter
# moved by 1/max|∂ln S/∂φ|, which changes ln S by about 1 in its most sensitive observation (no
# unit needed), clamped to the bounds; the scale is not moved (it only adds ln S0). Observations
# without a logarithm at either point are left out. A change above 1e-6 of the derivative's largest
# value counts: the linear models change by at most 3.5e-16, ADCKurtosis's K by 1.0. In Float64
# whatever the fit's precision: linearity is the model's, not the arithmetic's.

const _LOGLINEAR_TOL = 1e-6           # the change, of the derivative's largest value, that counts

# The parameter whose ∂ln S/∂θ changes most between the two points, and by how much; or nothing.
function _loglinear_nonlinearity(model, spec::FitSpec{F,P}) where {F,P}
    any(spec.fromlog) || return nothing
    θ0 = SVector{P,Float64}(Tuple(_firstvoxel(spec.start, Float64)))
    fixed = _firstvoxel(spec.fixed, Float64)
    n = nobs(model)
    b0, b1 = Vector{Dual{FitTag,Float64,P}}(undef, n), Vector{Dual{FitTag,Float64,P}}(undef, n)

    signal!(b0, model, _params(Val(F), _seed(θ0), fixed))
    s0 = zero(SVector{P,Float64})                # max |∂ln S/∂φ| at the start, by parameter
    for s in b0
        J = _logderivative(s, θ0, spec.reciprocal)
        J === nothing || (s0 = max.(s0, abs.(J)))
    end

    θ1 = _logmove(θ0, s0, spec)
    signal!(b1, model, _params(Val(F), _seed(θ1), fixed))
    big = zero(SVector{P,Float64})               # max |∂ln S/∂φ| at either point
    dif = zero(SVector{P,Float64})               # max change between them
    for i in 1:n
        J0 = _logderivative(b0[i], θ0, spec.reciprocal)
        J1 = _logderivative(b1[i], θ1, spec.reciprocal)
        skip = J0 === nothing || J1 === nothing  # either signal without a logarithm
        skip && continue
        big = max.(big, abs.(J0), abs.(J1))
        dif = max.(dif, abs.(J1 .- J0))
    end

    worst, change = 0, 0.0
    for k in 1:P                                 # a parameter no observation measures: skipped
        measured = spec.fromlog[k] && big[k] > 0
        if measured && dif[k] / big[k] > change
            worst, change = k, dif[k] / big[k]
        end
    end
    return change > _LOGLINEAR_TOL ? (F[worst], change) : nothing
end

# The second point: each `:loglinear` parameter moved by 1/s (s its largest |∂ln S/∂φ|; through
# 1/θ for a time constant), clamped to its bounds. A function of its own, not a closure: `s0` is
# reassigned in the loop above, and a closure capturing it would box it (it allocated, and the
# check took twice as long).
function _logmove(θ0::SVector{P,Float64}, s0, spec) where {P}
    function moved(k)
        stays = !spec.fromlog[k] || s0[k] == 0   # not a :loglinear parameter, or none measures it
        stays && return θ0[k]
        θ1 = spec.reciprocal[k] ? inv(inv(θ0[k]) + 1 / s0[k]) : θ0[k] + 1 / s0[k]
        return clamp(θ1, spec.lower[k], spec.upper[k])
    end
    return SVector{P,Float64}(ntuple(moved, Val(P)))
end

# ∂ln S/∂φ of one observation (∂S/∂θ / S, times −θ² for a time constant: ∂/∂(1/θ)), or
# `nothing` where its signal is not positive (no logarithm).
@inline function _logderivative(s::Dual, θ::SVector{P,T}, recip) where {P,T}
    f = value(s)
    (isfinite(f) && f > 0) || return nothing
    d = SVector{P,T}(ntuple(k -> recip[k] ? -θ[k]^2 : one(T), Val(P)))
    return SVector{P,T}(partials(s).values) .* d ./ f
end

# The warning, once per model and set of `:loglinear` parameters in a session (`maxlog`, counted
# by `_id`): a dataset, a montecarlo or a sweep sets up its fit once each, and would say it again.
function _warn_loglinear(model, spec::FitSpec{F}) where {F}
    r = _loglinear_nonlinearity(_logmodel(model), spec)
    r === nothing && return nothing
    name, change = r
    M = nameof(typeof(model))
    lognames = Tuple(n for (n, l) in zip(F, spec.fromlog) if l)
    k = findfirst(==(name), F)
    d = spec.reciprocal[k] ? "∂ln S/∂(1/$name)" : "∂ln S/∂$name"
    @warn("`$(join(lognames, "`, `"))` start at :loglinear, but the logarithm of $M's signal is " *
          "not linear in them ($d changed by $(round(100 * change; sigdigits = 2))% between two " *
          "points): the start is then two Gauss–Newton steps on ln S, which the fit refines, not " *
          "the weighted log-linear fit. It is that fit for a signal whose logarithm is linear " *
          "(ADCDecay's ADC, DTI, DKI in V = MD²·W, T2Decay's T2 through 1/T2); for this one, " *
          "write the signal so, or start these parameters otherwise (a number, :data, BestOf).",
          maxlog = 1, _id = (:loglinear, M, lognames))
    return nothing
end
