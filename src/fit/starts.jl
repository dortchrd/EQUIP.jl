# =================================================================================================
# Starting values: where each voxel's starting point comes from
#
# Each free parameter's start says where it comes from (see `Free`). θ0, the voxel's starting
# point (one value per free parameter), already holds the numbers and this voxel's value of any
# start map; then, per voxel, in this order (called from `_fit_voxel` in voxel.jl):
#   1. `_data_start`: parameters starting at `:data`, at the model's estimates from the data
#      (`datastart`)
#   2. `_loglinear_start`: parameters starting at `:loglinear`, at the weighted fit of ln y with
#      ln S (in loglinear.jl, as the part of the start that needs most explaining)
#   3. `_best_start`: a parameter starting from `BestOf(values)`, at the value that fits best;
#      or else `_scale_start`: the `:scale` parameter (M0, S0, ...) at its best value
#
# Step 3 rests on one calculation, `_score`: the signal at a candidate starting point with the
# scale parameter solved exactly, and the SSE there. BestOf scores each of its values; the scale
# start scores the one starting point.
#
# All three steps use the start's model, `_startmodel`: the fit's own, but for a RicianMean the
# magnitude of its wrapped model's signal.
# =================================================================================================

# The model a voxel's start is found with: the fit's own, but for a RicianMean the magnitude |S| of
# its wrapped model's signal. At the placeholder start (the scale at 1) the Rician mean lies on
# the noise floor, nearly flat: the log passes could not move from it (a T2 ran to its lower
# bound), the scale's slope came out about mean(y)/(σ·√(π/2)), and BestOf scored its values alike
# (a T1 ended at 0.0018). The start is found with the noise-free signal, as the Gaussian fit that
# starts `likelihood = :rician` is (rician.jl); LM then fits the Rician mean. The magnitude, as the
# data are: a signed model's signal (an inversion recovery's, `magnitude = false`) scored against
# magnitudes would start T1 at 0.0018 again.
_startmodel(m::MRIModel) = m
_startmodel(w::RicianMean) = _Magnitude(w.model)

# Score a candidate starting point θ. The signal is proportional to the scale parameter (number
# `sc` among the free ones), so with s the signal at scale 1, the best scale for the data y is the
# least-squares slope through the origin, a = (s·y)/(s·s), and the SSE there is
# y·y − 2a·(s·y) + a²·(s·s), each product weighted by wᵢ in a weighted fit. Returns θ with that
# scale, and the SSE; without a scale parameter (sc = 0), θ and its SSE. An unusable a (no signal,
# NaN, a ≤ 0) leaves the scale at 1. Plain numbers in the dual buffer: nothing allocated.
# `@inline`: BestOf calls it once per value, and called as a function it was slower
# (docs/design.md).
@inline function _score(prob::VoxelProblem{F}, θ::SVector{P,T}, sc, lo, hi, buf) where {F,P,T}
    sc > 0 && (θ = Base.setindex(θ, one(T), sc))           # the signal at scale 1: its shape
    signal!(buf, prob.model, _params(Val(F), θ, prob.fixed))

    sy = ss = yy = zero(T)
    @inbounds for i in eachindex(buf)
        s, y = T(value(buf[i])), T(prob.y[i])
        w = _wt(prob.w, i, T)
        ws = w * s
        sy += ws * y
        ss += ws * s
        yy += w * y * y
    end

    sc > 0 || return θ, yy - 2 * sy + ss                     # Σ (s - y)²
    a = sy / ss
    usable = isfinite(a) && a > 0
    a = clamp(usable ? a : one(T), lo[sc], hi[sc])
    return Base.setindex(θ, a, sc), yy - 2 * a * sy + a^2 * ss    # θ with its scale, Σ (a·s - y)²
end

# The scale parameter `sc` at its best value, given the other starts.
_scale_start(prob, θ0, sc, lo, hi, buf) = first(_score(prob, θ0, sc, lo, hi, buf))

# The best of the BestOf values (see `BestOf`) for free parameter k: score each value (the scale
# solved for each) and keep the lowest SSE. If none is usable (e.g. NaN signals), fall back to the
# scale start from θ0, which holds the middle value.
function _best_start(prob::VoxelProblem{F}, θ0::SVector{P,T}, spec, buf) where {F,P,T}
    k, sc = spec.candindex, spec.scale
    best, bestsse = θ0, T(Inf)
    for g in spec.candidates
        θ, sse = _score(prob, Base.setindex(θ0, g, k), sc, spec.lower, spec.upper, buf)
        if sse < bestsse                                     # NaN never wins
            best, bestsse = θ, sse
        end
    end

    isfinite(bestsse) && return best
    return sc > 0 ? _scale_start(prob, θ0, sc, spec.lower, spec.upper, buf) : θ0
end

# Starting values from the model's own estimates on this voxel's data (see `datastart`), for the
# free parameters that start at `:data`; clamped to the bounds. `setup` checked that `datastart`
# covers them. A NaN estimate stays NaN, and the fit then stops at once with status Failed.
function _data_start(prob::VoxelProblem{F}, θ0::SVector{P,T}, spec) where {F,P,T}
    any(spec.fromdata) || return θ0             # no :data start in this fit
    d = datastart(prob.model, prob.y, prob.fixed)
    d === nothing && return θ0                  # no data start: decided when compiling, no cost

    for (name, x) in pairs(d)
        k = findfirst(==(name), F)              # position among the free parameters, or nothing
        if k !== nothing && spec.fromdata[k]
            θ0 = Base.setindex(θ0, clamp(T(x), spec.lower[k], spec.upper[k]), k)
        end
    end
    return θ0
end
