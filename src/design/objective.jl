# =================================================================================================
# A protocol search for an objective of your own
#
#   design(f, lower, upper; start, constraints, round)   f(x) → a number to minimize, x a vector
#                                                        of acquisition values within the bounds
#
# ProtocolDesign's objective is Eq. 5, a fit's errors from crlb; some protocols are judged by
# something else, such as MTR's CNR between two tissues per √(scan time), from `propagate`. The
# search is the same (search.jl); the objective and the protocol are the user's: f builds its
# candidate protocol from x with the model's keyword constructor, so the model checks it, and
# which values vary, which are shared between images and which are kept is plain code in f.
# `constraints(x)` are checked before f is called (feasibility first, as ProtocolDesign's), so f
# never sees a protocol its constructor would refuse (TR ≥ tm + ts) if that rule is a constraint.
# =================================================================================================

# The objective as the search takes it: f, its bounds, a start (or none) and the constraints
struct VectorObjective{F,C}
    f::F
    lower::Vector{Float64}
    upper::Vector{Float64}
    start::Union{Nothing,Vector{Float64}}
    constraints::C
end

# (how much the constraints are broken, the objective): the search's order, as ProtocolDesign's;
# f only where the constraints hold, NaN read as Inf
function _rank(d::VectorObjective, x::AbstractVector{<:Real})
    v = _violation(d.constraints, x)
    v > 0 && return (v, Inf)
    y = Float64(d.f(x))
    return (0.0, isnan(y) ? Inf : y)
end

# A copy per start: nothing to copy (no buffers of EQUIP's; f is the user's)
Base.copy(d::VectorObjective) = d

# The point start 1's population includes, if any
_start(d::VectorObjective) = d.start

# No points for the rearrangement step: the values are not a protocol's points
_points(::VectorObjective) = (1, Int[])

# The result's protocol: the values themselves
_sortedprotocol(d::VectorObjective, x) = copy(x)

# No rounding unless asked
_defaultround(::VectorObjective) = nothing

"""
    design(f, lower, upper; start = nothing, constraints = nothing, round = nothing,
           starts = 8, rng, popsize, generations = 1000, polish = true, tuning) -> DesignResult

Search the values x within `lower` and `upper` (one bound each) that minimize an objective of
your own, `f(x)` (a number; `Inf` or `NaN` where a protocol is no good), with the same search
as for a fit's errors: differential evolution, then Nelder–Mead, `starts` starts on threads. `f`
builds its candidate protocol from x, with the model's keyword constructor.

- `constraints`: a function of x whose values must all be ≥ 0, checked first: f is called only
  where they hold (a SAR limit; TR ≥ tm + ts, which the pulsed-MT models' constructor checks)
- `start`: a point that the first start's population includes (today's protocol, say)
- `round`: the result's step, one number for every value or one per value (`nothing` keeps
  that value as found); `nothing` by default
- the result's `protocol` and `rounded` are the values x (`r.rounded`, `-r.rounded_value` for a
  maximum searched as a negative minimum)
- `starts`, `rng`, `popsize`, `generations`, `polish`, `tuning`: the search's, as for
  [`design`](@ref) with a `ProtocolDesign` (an objective of your own has no points, so no
  rearrangement step)

`f` is called from several threads at once (a start each): it must not share buffers between
calls.

```julia
# MTR's CNR between two tissues per √s: x = (offset, B1e, TR, FA), one MT image and its
# MT-off reference at one TR and flip angle; `wm` and `lesion`, each tissue's parameters (as in
# examples/mtr_design.jl)
wm = (PSR = 0.15, kmf = 20.0, T2f = 0.040, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0,
      R1obs = 1.1, B1 = 1.0, B0 = 0.0)
lesion = merge(wm, (PSR = 0.08, T2f = 0.070, R1f = 0.9, R1obs = 0.85))
protocol(x) = QMTYarnykh(offset = [x[1], 0.0], B1e = [x[2], 0.0], tm = 0.012, ts = 0.002,
                         TR = x[3], FA = x[4])
function cnrefficiency(x)
    p = protocol(x)
    g(y) = mtr(y[1], y[2])
    a, b = propagate(p, wm, g; snr = 800), propagate(p, lesion, g; snr = 800)
    return abs(a.truth - b.truth) / sqrt(a.sd^2 + b.sd^2) / sqrt(2 * x[3])
end
r = design(x -> -cnrefficiency(x), [2e3, 1.0, 0.02, 3.0], [20e3, 12.0, 0.1, 30.0];
           constraints = x -> [25.6 - x[2]^2 * 0.012 / x[3], x[3] - 0.014],   # SAR; TR ≥ tm + ts
           round = [100, 0.1, 0.001, 0.5])
protocol(r.rounded), -r.rounded_value
```
"""
function design(f, lower::AbstractVector{<:Real}, upper::AbstractVector{<:Real}; start = nothing,
                constraints = nothing, round = nothing, starts::Integer = 8,
                rng::AbstractRNG = Random.default_rng(), popsize = nothing,
                generations::Integer = 1000, polish::Bool = true, tuning = (;))
    D = length(lower)
    samelength = D >= 1 && length(upper) == D
    samelength || throw(DimensionMismatch("design: `lower` and `upper` have $D and " *
                                          "$(length(upper)) values"))
    for j in 1:D
        inorder = isfinite(lower[j]) && isfinite(upper[j]) && lower[j] < upper[j]
        inorder || throw(ArgumentError("design: value $j's bounds must be finite, lower < " *
                                       "upper; got $(lower[j]), $(upper[j])"))
    end
    start === nothing || length(start) == D ||
        throw(DimensionMismatch("design: `start` has $(length(start)) values for $D bounds"))

    lo, hi = Float64.(collect(lower)), Float64.(collect(upper))
    s = start === nothing ? nothing : clamp.(Float64.(collect(start)), lo, hi)
    d = VectorObjective(f, lo, hi, s, constraints)
    # once, so a mistake in f or the constraints shows here
    _rank(d, something(s, (lo .+ hi) ./ 2))

    popsize = something(popsize, 10 * D)
    return _search(d; starts, rng, popsize, generations, polish, round, tuning)
end
