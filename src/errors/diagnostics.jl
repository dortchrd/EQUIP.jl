# =================================================================================================
# Diagnostics: where a fit's errors come from, computed from a result when called
#
#   cond(c)     how hard the data make the free parameters to tell apart (crlb's result)
#   cor(c)      the correlations of the estimates, predicted (crlb) ...
#   cor(mc)     ... and measured (montecarlo)
#   leakage(m, s)   how an error in each fixed parameter moves the fitted ones, dθ̂/dc
#
# Functions of a result rather than fields of it, as `fitted` and `residuals` are for a fit: a
# `crlb!` call does not pay for them, and each is computed from what the result keeps. Methods
# of LinearAlgebra's `cond` and Statistics' `cor`, re-exported. `leakage` needs no crlb result
# (no noise): it takes the protocol and a scenario, as crlb does. (Dortch 2018's Eq. 6, the
# sensitivity efficiency, is `jacobian` divided by √t: see its docstring.)
# =================================================================================================

"""
    cond(c::CRLBResult) -> Float64

How hard the data make the fit's free parameters to tell apart: the condition number of the
Jacobian J₀ (at the noise-free fit's values θ̂) with each column scaled to unit length, over the
parameters not on a bound. The scaling takes out the units and the parameters' values (a tensor
element that is 0, or near it, along the axes chosen), and no other scaling of the columns gives
a number smaller by more than a factor √P, for P parameters (van der Sluis). 1 when the columns
are orthogonal; large when they are nearly dependent, some combination of the parameters
changing the signal much less than each one alone, so that noise moves the estimates along it
(their correlations grow with it). How little a parameter changes the signal on its own shows
in its SD (`relsd`), not here. It depends on the protocol and the truth, not on the noise level.
`Inf` when there are fewer observations than parameters to estimate, a parameter does not
change the signal, or the columns are dependent. For a sweep, `cond.(s.results)`.

```julia
using EQUIP: cond   # public, not exported

m = QMTSIR(; SIR_4POINT...)
θ = nominal(m, :SIR_WM_I)
cond(crlb(m, θ; snr = 200))                  # 5.5
cond(crlb(m, θ; snr = 200, kmf = Free()))    # kmf estimated too, 5 parameters from 4 points: Inf
```
"""
cond(c::CRLBResult) = _condition(c.gram, map(in(c.onbound), _freenames(c)), length(c.σ))

# √(λmax/λmin) of J₀ᵀJ₀ scaled to a unit diagonal, P×P (no SVD of the N×P J₀): the singular
# values of J₀ with unit columns are the square roots of its eigenvalues. Marquardt's scaling, as
# the solver's (levmar.jl). The parameters on a bound (`pinned`) left out. Inf when there are
# fewer observations N than parameters, a column is zero (a parameter that does not change the
# signal), or the scaled J₀ᵀJ₀ is singular.
function _condition(G::SMatrix{P,P}, pinned, N) where {P}
    U = any(pinned) ? [j for j in 1:P if !pinned[j]] : (1:P)    # usually none on a bound
    toofew = isempty(U) || N < length(U)                       # none free, or N below their count
    toofew && return Inf

    A = Matrix(G)[U, U]
    d = sqrt.(diag(A))                           # the columns' lengths
    all(>(0), d) || return Inf
    λ = eigvals(Symmetric(A ./ (d .* d')))
    return λ[1] > 0 ? sqrt(λ[end] / λ[1]) : Inf
end

"""
    cor(c::CRLBResult) -> Matrix

The predicted correlations of the estimates of the fit's free parameters (in model order, as
`vcov(c)`: the first names of `c.fit`, before the model's derived quantities), from the
covariance [`vcov`](@ref)`(c)`: Cᵢⱼ / (SDᵢ·SDⱼ), 1 on the diagonal (as Statistics' `cor`). Near
±1: noise moves the two estimates together (what makes `cond(c)` large). `NaN` off the
diagonal for a parameter held on a bound (SD 0) or not determined by the data (SD `Inf`).
[`cor`](@ref)`(mc)` measures the same from a Monte Carlo's estimates.

```julia
using EQUIP: cor   # public, not exported

m = QMTSIR(; SIR_4POINT...)
c = crlb(m, nominal(m, :SIR_WM_I); snr = 200, kmf = 12.5)
keys(c.fit)                      # (:PSR, :R1f, :Sf, :M0f), the order of the rows and columns
cor(c)[1, 2]                     # PSR with R1f: -0.71
```
"""
function cor(c::CRLBResult)
    C = c.cov
    sd = sqrt.(diag(C))
    R = clamp.(C ./ (sd .* sd'), -1.0, 1.0)     # rounding can leave |r| just above 1, as in `cor`
    R[diagind(R)] .= 1.0
    return R
end

"""
    cor(mc::MonteCarloResult) -> Matrix

The measured correlations of the estimates of the fit's free parameters (in model order), over
every fitted copy, as `vcov(mc)`: Statistics' `cor` of the estimates. The prediction, from
derivatives: [`cor`](@ref)`(mc.crlb)`.
"""
cor(mc::MonteCarloResult) = cor(_estimates(mc))

# --- Leakage: how an error in each fixed parameter moves the fitted ones -------------------------
#
#   the fit's gradient  G(θ̂; c) = J₀ᵀ r = 0   for every value c the fit assumes for a fixed
#                                              parameter (r = g(θ̂; c) − y, y the true signal)
#   so (implicit function theorem)   dθ̂/dc = −H_θθ⁻¹ H_θc
#   with the blocks of the cost's Hessian over (θ, c):  H_θθ = Σᵢ JᵢJᵢᵀ + rᵢ∇²_θθ gᵢ (crlb's H)
#                                                       H_θc = Σᵢ Jᵢ(∂gᵢ/∂c)ᵀ + rᵢ∂²gᵢ/∂θ∂c
#   at the truth (r = 0): −(JᵀJ)⁻¹Jᵀ∂g/∂c, the linear leakage; away from it (a fixed value
#   already wrong) the curvature terms count too (docs/design.md, "Diagnostics")
#
# Times an error Δc, dθ̂/dc is the first-order bias, b ≈ (dθ̂/dc)·Δc, for every fixed parameter at
# once and without a fit per assumed value. Both blocks come from one evaluation of the model:
# a second cache in which the fixed numbers are free parameters too (`joint`), so `hessian!`
# seeds them with the free ones, as it seeds the free ones for crlb.

# Made once per fit: crlb's cache (the noise-free fit, θ̂) and the joint one (the free parameters
# and the fixed numbers C, in model order, all seeded: H over (θ, c)). `C` (their names) and `K`
# (their number) are type parameters, so the kernel's matrices have static sizes.
struct LeakageCache{C,K,A<:CRLBCache,B<:CRLBCache}
    crlb::A
    joint::B
end

# The leakage cache for a protocol and a scenario.
function _LeakageCache(m::MRIModel, s::Scenario)
    c = _CRLBCache(m, s, :sandwich)               # checks the protocol against the scenario

    # The fixed parameters held at a number (a tie, R1m = :R1f, follows the parameter it names:
    # its own leakage, of a deviation from the tie, is for later).
    C = Tuple(n for n in keys(s.roles) if s.roles[n] isa Fixed && s.roles[n].value isa Real)
    isempty(C) && throw(ArgumentError("leakage: the fit fixes no parameter at a number"))

    # The joint fit: the same roles with those fixed numbers free. Nothing is fitted with it, so
    # the starts are placeholders (a number each, so that no `:data` or `BestOf` is worked out).
    function jointrole(n)
        r = s.roles[n]
        n in C && return Free(start = 0.0)
        r isa Free && return Free(start = 0.0, lower = r.lower, upper = r.upper)
        return r
    end

    joint = map(jointrole, NamedTuple{keys(s.roles)}(keys(s.roles)))
    a = _crlbcache(m, c.mT, _spec(c.mT, joint, Float64, s.weights), false)   # the same weights
    return LeakageCache{C,length(C),typeof(c),typeof(a)}(c, a)
end

# Where each of `names` sits in the joint cache's free parameters (model order).
@inline _positions(names::NTuple{P,Symbol}, among::Tuple) where {P} =
    SVector{P,Int}(ntuple(j -> something(findfirst(==(names[j]), among)), Val(P)))

"""
    _leakage!(lc, m, t) -> (; fit, truth, D, status, pinned, exact)

The kernel of [`leakage`](@ref), without allocation: the noise-free fit θ̂ (as crlb's), the
true free values, D = dθ̂/dc (P×K, a static matrix: column k for fixed parameter C[k]; 0 for a
free parameter held on a bound, NaN when the data cannot determine the free parameters), the
noise-free fit's status, which free parameters are on a bound, and whether the fit was exact.
`t` from `_crlb_truth`; `m` the cache's protocol or another with as many observations.
"""
function _leakage!(lc::LeakageCache{C,K}, m::MRIModel, t::NamedTuple) where {C,K}
    c, a = lc.crlb, lc.joint
    F, FA = _crlbnames(c), _crlbnames(a)
    P, PA = length(F), length(FA)
    T = Float64

    # ① The noise-free fit, as crlb's: θ̂, and the parameters it leaves on a bound (held there).
    θ̂, θt, r = noisefree!(c, m, t, m, t)
    pinned = map(_near, θ̂, c.lower) .| map(_near, θ̂, c.upper)
    # (No closure captures T: a closure holds a type as a `DataType`, and Julia 1.11 then infers
    # nothing computed inside it, so the kernel allocated there.)
    u = ifelse.(pinned, zero(T), one(T))
    exact = r.sse <= _EXACT^2 * _sumsq(c.y, c.w)

    # ② The cost's Hessian over (θ, c) at θ̂ and the values the fit assumes, for the same data:
    #    the joint cache, with the free values θ̂ and the fixed numbers in model order. When the
    #    fit is exact (r = 0) the curvature terms are 0 and first-order duals suffice.
    copyto!(a.y, c.y)
    at = merge(c.fixed, NamedTuple{F}(Tuple(θ̂)))
    x = SVector{PA,T}(ntuple(j -> getfield(at, FA[j]), Val(PA)))
    H, G = hessian!(a, m, x, exact)
    iF, iC = _positions(F, FA), _positions(C, FA)
    Hθθ, Hθc, Gθθ = H[iF, iF], H[iF, iC], G[iF, iF]

    # ③ Can the data determine the free parameters (as crlb's ③)? Otherwise NaN.
    Hm = (u * u') .* Hθθ + Diagonal(one(T) .- u)     # held parameters: identity rows
    L, ok = _cholesky(Hm)
    N = _ncounted(c)
    nan = fill(T(NaN), SMatrix{P,K,T})
    out(D) = (fit = θ̂, truth = θt, D, status = r.status, pinned, exact)
    determinable = N >= count(!, pinned) && _determined(Gθθ, u) && ok
    determinable || return out(nan)

    # ④ dθ̂/dc = −H_θθ⁻¹H_θc, one column per fixed parameter; a held parameter's row is 0.
    return out(-hcat(ntuple(k -> _chol_solve(L, u .* Hθc[:, k]), Val(K))...))
end

"""
    LeakageResult

What [`leakage`](@ref) returns. Three named tuples, by fixed parameter and then free parameter
(`l.absolute.kmf.PSR`), each the slope dθ̂ⱼ/dc of the noise-free fit's free parameter θ̂ⱼ against
the value c the fit assumes for a fixed parameter:

- `absolute`: dθ̂ⱼ/dc, in θⱼ's units per unit of c (PSR per s⁻¹ of kmf)
- `relative`: the same divided by |θⱼ| (the true value), per unit of c: times an error Δc, the
  first-order relative bias (as crlb's `relbias`)
- `elasticity`: (|c|/|θⱼ|)·dθ̂ⱼ/dc, the % change of θ̂ⱼ per % change of c: comparable between
  fixed parameters with different units (kmf in s⁻¹, Sm without); 0 for a c of 0

and `fit` (the noise-free fit θ̂), `truth`, `fixed` (the fit's fixed values: where the slopes
are taken), `onbound` (free parameters on a bound in the noise-free fit: held there, slope 0),
`status` (the noise-free fit's) and `model`. `NaN` when the data cannot determine the free
parameters (as crlb's SD `Inf`).

```julia
using EQUIP: leakage   # public, not exported

m = QMTSIR(; SIR_5POINT...)
l = leakage(m, nominal(m, :SIR_WM_I))   # kmf fixed at the truth's 5 s⁻¹
l.absolute.kmf.PSR             # PSR's change per s⁻¹ of kmf
l.elasticity.kmf               # every free parameter's % change per % of kmf
```
"""
struct LeakageResult{M<:MRIModel,A<:NamedTuple,N<:NamedTuple,Tr<:NamedTuple,X<:NamedTuple}
    absolute::A
    relative::A
    elasticity::A
    fit::N
    truth::Tr
    fixed::X
    onbound::Vector{Symbol}
    status::FitStatus
    model::M
end

"""
    leakage(m, s::Scenario) -> LeakageResult
    leakage(m, θ; changes...)

How much an error in each fixed parameter leaks into the fitted ones: for each parameter the
fit holds at a number c (kmf, Sm, ... in qMT), dθ̂/dc, how the noise-free fit's answer moves per
unit change in the value it assumes, at that fit (the truth when nothing fixed is wrong). Times
an error Δc it is the first-order bias, b ≈ (dθ̂/dc)·Δc (for the exact one, [`crlb`](@ref) at
the wrong value): which assumptions matter for a protocol and tissue, and by how much, without a
fit per assumed value. The slope of Dortch et al., MRM 2018;80:1824, Fig. 2B.

- `m`: the protocol, a model with its acquisition.
- `s`: the scenario, the truth and the fit; or the truth θ with the changes as keywords, as for
  `crlb` (`kmf = 12.5`: the slopes where the fit assumes 12.5).

From derivatives, no fits beyond crlb's noise-free one: dθ̂/dc = −H_θθ⁻¹H_θc, the blocks of the
fit's cost's Hessian over the free parameters θ and the fixed ones c (the implicit function
theorem: the fit's gradient is 0 whatever c it assumes); at the truth, −(JᵀJ)⁻¹Jᵀ∂g/∂c. No
noise: leakage is a property of the protocol, the truth and the fit. Ties (`R1m = :R1f`) follow
the parameter they name, and are not among the fixed parameters reported.

```julia
using EQUIP: leakage   # public, not exported

m = QMTSIR(; SIR_5POINT...)
l = leakage(m, nominal(m, :SIR_WM_I))       # kmf fixed at the truth's 5 s⁻¹
l.relative.kmf.PSR                          # −0.119: PSR 11.9% low per s⁻¹ kmf is assumed high
l.elasticity.kmf.PSR                        # % of PSR per % of kmf
l.absolute.kmf.PSR * 0.25                   # the first-order bias of assuming 5.25: crlb's, nearly
leakage(m, nominal(m, :SIR_WM_I); kmf = 12.5)   # the slopes where the fit assumes 12.5
```
"""
function leakage(m::MRIModel, θ::NamedTuple; changes...)
    ch = _fitsettings("leakage", m, changes, ())
    return leakage(m, Scenario(m, θ; ch...))
end

# For a scenario: its leakage cache, then the kernel at its truth.
function leakage(m::MRIModel, s::Scenario)
    s.likelihood === :rician && throw(ArgumentError("leakage of a fit with likelihood = " *
        ":rician: not yet (its least-squares fit's, without the keyword, is)"))
    lc = _LeakageCache(m, s)
    return _leakageresult(lc, s.truth, _crlb_truth(m, s.truth))
end

# The kernel's numbers as a LeakageResult: by fixed parameter, then free parameter. A separate
# function (a function barrier) so that the names and sizes are known types here.
function _leakageresult(lc::LeakageCache{C,K}, truth, t) where {C,K}
    c = lc.crlb
    F = _crlbnames(c)
    P = length(F)
    k = _leakage!(lc, c.mT, t)
    cv = map(n -> Float64(getfield(c.fixed, n)), C)            # the values the fit assumes

    # A table by fixed parameter (column j of D), then free parameter (row i): f(slope, true
    # value, fixed value)
    column(f, j) = NamedTuple{F}(ntuple(i -> f(k.D[i, j], k.truth[i], cv[j]), Val(P)))
    bytable(f) = NamedTuple{C}(ntuple(j -> column(f, j), Val(K)))
    absolute(d, θ, x) = d
    relative(d, θ, x) = d / abs(θ)
    elasticity(d, θ, x) = d * abs(x) / abs(θ)

    onbound = Symbol[F[j] for j in 1:P if k.pinned[j]]
    return LeakageResult(bytable(absolute), bytable(relative), bytable(elasticity),
                         NamedTuple{F}(Tuple(k.fit)), truth, map(_untie, c.fixed), onbound,
                         k.status, c.model)
end

# --- Uncertain inputs: a fixed parameter whose value was measured --------------------------------
#
# A B1 map, a T1 for MTsat, with the SD of that measurement:
#
#   the fit's value c = c₀ + ε, ε ~ N(0, s²), independent of the image noise (another scan)
#   so θ̂(c) ≈ θ̂(c₀) + D·ε, D = dθ̂/dc (leakage's slope, at c₀: where the fit runs)
#   and the covariance adds D·diag(s²)·Dᵀ to the image noise's (crlb's), to first order in both
#
# The bias of a wrong c₀ (a B1 map 5% high) is already crlb's, at that fixed value; this adds its
# random part. The slope is taken where the fit runs, at the fit's c₀, not at the truth, as
# montecarlo confirms (docs/decisions.md). montecarlo takes the same keyword and draws each
# copy's value.

# Inputs whose errors are correlated: an input's error may include other inputs' errors, each
# times a slope, `R1obs = (sd = 0.02, B1 = 2.0)`: δR1obs = ε + 2.0·δB1, ε its own error (SD 0.02),
# δB1 B1's (an R1 map made with the B1 map: from variable flip angles, R1 moves with B1, its slope
# the R1 map's own `leakage`). The fixed values' errors are then δc = L·ε, with ε the inputs' own
# errors (independent, SDs as given) and L the identity plus the slopes (row: the input, column:
# the one it depends on), so their covariance is V = L·diag(sd²)·Lᵀ: the covariance crlb adds is
# D·V·Dᵀ, and montecarlo draws each copy's ε and adds the slopes. An input may depend only on
# inputs given by their SD alone (one level).
#
# What crlb carries for the uncertain inputs: the scenario's leakage cache (made once, used at
# every truth of a sweep), the fixed numbers' input covariance V in that cache's order (0 for
# those not listed), and the inputs as given (kept in the result).
struct _Uncertain{L<:LeakageCache,K,U<:NamedTuple,KK}
    lc::L
    V::SMatrix{K,K,Float64,KK}
    sd::U
end

# An input given by its SD alone, or as `(sd = ..., B1 = slope, ...)`: its SD, and its slopes.
_inputsd(x::Real) = x
_inputsd(x::NamedTuple) = x.sd
_inputslopes(x::Real) = (;)
_inputslopes(x::NamedTuple) = Base.structdiff(x, NamedTuple{(:sd,)})

# The fixed parameters a leakage cache was made for.
_fixednames(::LeakageCache{C}) where {C} = C

# `uncertain` checked against the scenario and made into an `_Uncertain`; `nothing` for none.
# Each must be a parameter the fit holds at a number; refused where leakage is not yet (a Rician
# fit, least squares on magnitude data, data from another model).
function _uncertain(m::MRIModel, s::Scenario, u; noise = :gaussian, simulate_with = nothing)
    u = _byname(u, "uncertain", "(B1 = 0.03,)")
    isempty(u) && return nothing

    s.likelihood === :rician && throw(ArgumentError("`uncertain` with likelihood = :rician: " *
        "not yet (leakage of a Rician fit is not yet)"))
    noise === :rician && throw(ArgumentError("`uncertain` with noise = :rician: not yet (the " *
        "slopes of a fit to the Rician mean)"))
    simulate_with === nothing || throw(ArgumentError("`uncertain` with `simulate_with`: not yet"))

    M = nameof(s.model)
    for (n, x) in pairs(u)
        haskey(s.roles, n) || throw(ArgumentError("`uncertain`: `$n` is not a parameter of $M " *
            "($(join(keys(s.roles), ", ")))"))
        r = s.roles[n]
        (r isa Fixed && r.value isa Real) || throw(ArgumentError("`uncertain`: `$n` is " *
            (r isa Free ? "estimated by the fit" : "tied to another parameter") * "; an " *
            "uncertain input is a parameter the fit holds at a measured number (`$n = value`)"))

        if x isa NamedTuple                          # its own SD, and slopes on other inputs
            haskey(x, :sd) || throw(ArgumentError("`uncertain`: `$n = (sd = ..., B1 = slope, " *
                "...)`: give its own SD as `sd`, and a slope for each input its error moves with"))
            for (j, sl) in pairs(_inputslopes(x))
                bysd = haskey(u, j) && u[j] isa Real          # an input given by its SD alone
                bysd || throw(ArgumentError("`uncertain`: `$n` moves with `$j`, which must be an " *
                    "uncertain input given by its SD (`$j = ...`)"))
                (sl isa Real && isfinite(sl)) || throw(ArgumentError("`uncertain`: the slope of " *
                    "`$n` on `$j` must be a finite number ($n's units per $j's), got $(repr(sl))"))
            end
        end

        sd = _inputsd(x)
        usable = sd isa Real && isfinite(sd) && sd >= 0
        usable || throw(ArgumentError("`uncertain`: the SD of `$n` must be a number ≥ 0 (in $n's " *
            "units), got $(repr(sd))"))
    end

    # The fixed values' input covariance V = L·diag(sd²)·Lᵀ, in the leakage cache's order
    lc = _LeakageCache(m, s)
    C = _fixednames(lc)
    K = length(C)

    var = [haskey(u, n) ? Float64(_inputsd(u[n]))^2 : 0.0 for n in C]
    L = Matrix{Float64}(I, K, K)
    for (i, n) in enumerate(C), (j, c) in enumerate(C)
        haskey(u, n) && haskey(_inputslopes(u[n]), c) && (L[i, j] = Float64(_inputslopes(u[n])[c]))
    end
    V = SMatrix{K,K,Float64}(L * Diagonal(var) * L')

    given = map(x -> x isa NamedTuple ? map(Float64, x) : Float64(x), u)
    return _Uncertain(lc, V, given)
end

# The inputs' leakage D = dθ̂/dc (P × K, the leakage at the noise-free fit for truth `t`, the
# kernel's form), for crlb's covariance with the inputs' added, D·V·Dᵀ, and its derived
# quantities' (`_derivedcrlb`); `nothing` when the data cannot determine the parameters (Inf
# already, left as it is).
function _inputleakage(u::_Uncertain, t, cov::SMatrix{P,P,Float64}) where {P}
    all(isfinite, cov) || return nothing
    return _leakage!(u.lc, u.lc.crlb.mT, t).D
end

# Each copy's own value of each uncertain input, for montecarlo: the fit's value plus a Gaussian
# error with the SD given (independent between inputs and of the image noise), from a stream of
# its own seeded from the noise's seed, so that a sweep's settings share the draws (common random
# numbers, as for the noise). A fixed map over the copies, as a B1 map is over voxels.
function _inputdraws(s::Scenario, u::NamedTuple, n::Integer, seed)
    rng = Xoshiro(hash(seed, hash(:uncertain)))
    value(k) = Float64(s.roles[k].value)

    # Each input's own errors, in the order given (the same draws as before correlated inputs)
    draw(k) = value(k) .+ Float64(_inputsd(u[k])) .* randn(rng, n)
    own = NamedTuple{keys(u)}(Tuple(draw(k) for k in keys(u)))

    # An input that moves with others: plus each one's error times its slope, copy by copy
    function moved(k)
        d = own[k]
        for (j, sl) in pairs(_inputslopes(u[k]))
            d = d .+ Float64(sl) .* (own[j] .- value(j))
        end
        return d
    end
    return NamedTuple{keys(u)}(Tuple(moved(k) for k in keys(u)))
end

# At the REPL: the relative slopes (in %) and the elasticities (a ratio, % per %), one row per
# fixed parameter. A slope of zero is shown as 0 (not -0.0).
function Base.show(io::IO, ::MIME"text/plain", l::LeakageResult)
    num(x) = isfinite(x) ? string(iszero(x) ? 0 : round(x; sigdigits = 3)) : string(x)
    pct(x) = isfinite(x) ? num(100 * x) * "%" : string(x)

    print(io, "leakage for ", nameof(typeof(l.model)), ", ", nobs(l.model), " observations: ",
          "how the noise-free fit moves per unit of error in each fixed value")
    _print_fixed(io, l.fixed, resolve(l.model, l.truth))
    isconverged(l.status) || print(io, "\nthe noise-free fit did not converge ($(l.status)): " *
                                       "the slopes may be inaccurate")
    isempty(l.onbound) || print(io, "\non a bound in the noise-free fit (held there, slope 0): ",
                                join(l.onbound, ", "))

    F = keys(l.fit)
    tables = (("relative: % of each true value per unit of the fixed value", l.relative, pct),
              ("elasticity: % of each true value per 1% of the fixed value", l.elasticity, num))
    for (title, tab, f) in tables
        print(io, "\n", title)
        header = ("fixed", "value", string.(F)...)
        rows = [(string(n), _showvalue(l.fixed[n]), (f(tab[n][p]) for p in F)...)
                for n in keys(tab)]
        _print_table(io, header, rows)
    end
end
