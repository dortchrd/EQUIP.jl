# =================================================================================================
# The noise model: what `snr`, `σ` and `Σ` mean, checked in one place for `simulate` (the noise it
# adds) and for `crlb` and the pieces (the noise they assume, `noisecovariance`)
#
#   snr   relative to the model's scale parameter (`Free(start = :scale)`: M0, S0, M0f),
#         σ = scale/snr: the SNR at thermal equilibrium of Dortch et al. 2018, independent of the
#         protocol, as on a scanner
#   σ     absolute, in the signal's units: one number, or one per observation
#   Σ     the covariance matrix of the noise between observations (correlated noise)
#
# `averages` (NEX per observation) go with `snr` or `σ`, one average's noise: σⱼ = σ/√NEXⱼ. `Σ` is
# the noise of the data as fitted, after averaging, so it takes none. How averages were combined
# matters only for Rician noise, which only `simulate` makes (`averaging`).
# =================================================================================================

"""
    noisecovariance(m, θ; snr or σ or Σ, averages) -> Diagonal or Matrix
    noisecovariance(m, s::Scenario; snr or σ or Σ, averages) -> Diagonal or Matrix

The covariance Σ of Gaussian noise between the observations of `m` (N×N), from one of:

- `snr`: relative to the model's scale parameter at the values θ (a scenario's truth), as for
  [`simulate`](@ref):
  σ = M0/snr, the same for every observation, independent: Σ = σ²I (a `Diagonal`)
- `σ`: a number (Σ = σ²I), or one SD per observation (Σ = Diagonal(σ²): independent noise, e.g.
  different numbers of averages)
- `Σ`: the covariance matrix itself (correlated noise, e.g. after denoising), checked
  (symmetric, positive definite) and returned
- `averages`: the number of averages (NEX) of each observation, or one number for all, with
  `snr` or `σ` (one average's noise): σⱼ² = σ²/NEXⱼ. Not with `Σ`, which is the covariance of
  the averaged data.

```julia
noisecovariance(m, nominal(m, :SIR_WM_I); snr = 200)       # 4×4 Diagonal, (M0f/200)²
noisecovariance(m, s; snr = 200)                           # the same at a scenario's truth
noisecovariance(m, s; snr = 200, averages = [1, 2, 4, 8])   # (M0f/200)²/NEX
```
"""
function noisecovariance(m::MRIModel, θ::NamedTuple; snr = nothing, σ = nothing, Σ = nothing,
                         averages = nothing)
    N = nobs(m)
    scale, _ = _checked_noise(m, N, snr, σ, Σ, averages)
    Σ === nothing || return Σ

    # One average's variance per observation: σ = scale/snr, or σ as given (one, or one each).
    if snr !== nothing
        v = fill((_scalevalue(m, θ, scale) / snr)^2, N)
    elseif σ isa Real
        v = fill(Float64(σ)^2, N)
    else
        v = Float64.(collect(σ)) .^ 2
    end

    averages === nothing || (v ./= _averages(averages, N))      # σⱼ² = σ²/NEXⱼ
    return Diagonal(v)
end

# (The scenario's method, `noisecovariance(m, s::Scenario)`, is with the scenario's other pieces:
# errors/derivatives.jl.)

# The checks every noise level gets, the same for `simulate` and `noisecovariance`: one of `snr`,
# `σ` and `Σ`; `snr` needs a scale parameter; `σ` is a number or one SD per observation; `Σ` an
# N×N covariance matrix, checked by factoring it; `averages` as `_check_averages` says. Returns
# the scale parameter's name (with `snr`) and Σ's Cholesky factor (with `Σ`, which `simulate` draws
# with), each `nothing` otherwise. N = nobs(m) is passed in, as the callers have it already.
function _checked_noise(m::MRIModel, N, snr, σ, Σ, averages = nothing)
    count(!isnothing, (snr, σ, Σ)) == 1 ||
        throw(ArgumentError("give the noise level as `snr`, `σ` or `Σ` (one of them)"))

    scale = snr === nothing ? nothing : _scalename(m)
    snr !== nothing && scale === nothing &&
        throw(ArgumentError("$(nameof(typeof(m))) has no `Free(start = :scale)` parameter to " *
                            "define the SNR; give `σ`"))

    if σ !== nothing && !(σ isa Real)
        σ isa AbstractVector || throw(ArgumentError("`σ` is a number or one SD per observation; " *
                                                    "for a covariance matrix, give `Σ`"))
        length(σ) == N ||
            throw(DimensionMismatch("`σ` has $(length(σ)) values; the model has $N observations"))
    end

    averages === nothing || _check_averages(averages, N, Σ)
    return scale, Σ === nothing ? nothing : _noisefactor(Σ, N)
end

# `averages`: the number of averages of each observation (NEX), whole numbers ≥ 1, or one number
# for all; not with `Σ`.
function _check_averages(a, N, Σ)
    Σ === nothing || throw(ArgumentError("`averages` with `Σ`: Σ is the covariance of the data " *
        "as fitted, after averaging; give the averaged data's Σ, without `averages`"))

    a isa Real || a isa AbstractVector ||
        throw(ArgumentError("`averages` is one number of averages per observation, or one for all"))
    if a isa AbstractVector && length(a) != N
        throw(DimensionMismatch("`averages` has $(length(a)) values; the model has $N " *
                                "observations"))
    end
    all(x -> x isa Real && isinteger(x) && x >= 1, a) ||
        throw(ArgumentError("`averages` must be whole numbers, at least 1, got $(repr(a))"))
    return nothing
end

# The averages, checked, as one number per observation.
_averages(a::Real, N) = fill(Int(a), N)
_averages(a::AbstractVector, N) = Int.(collect(a))

# The scale parameter's value (M0, S0): read directly when given as a number; otherwise (a tie,
# or missing: then `resolve` says what is wrong) through `resolve`, which checks every value.
_scalevalue(m, θ, scale) =
    haskey(θ, scale) && θ[scale] isa Real ? Float64(θ[scale]) : Float64(resolve(m, θ)[scale])

# The lower Cholesky factor of a noise covariance matrix, checked: M×M, symmetric, positive
# definite.
function _noisefactor(Σ::AbstractMatrix, M)
    size(Σ) == (M, M) ||
        throw(DimensionMismatch("`Σ` is $(join(size(Σ), "×")); the model has $M observations"))
    isapprox(Σ, Σ'; rtol = 1e-10) || throw(ArgumentError("`Σ` must be symmetric"))
    c = cholesky(Symmetric(Matrix{Float64}(Σ)); check = false)
    issuccess(c) || throw(ArgumentError("`Σ` must be positive definite"))
    return Matrix(c.L)
end

# Anything else given as `Σ`.
_noisefactor(Σ, M) = throw(ArgumentError("`Σ` is the noise covariance matrix, $M×$M"))

# The noise's distribution: the user's choice, with no default, since it follows from how the
# images were made, which the model does not know: magnitude images have Rician noise,
# |S + σ(n₁ + i·n₂)|; real-valued data (phase-corrected, the real channel) Gaussian, S + σn, the
# noise crlb assumes.
function _checked_kind(noise)
    noise === nothing && throw(ArgumentError("give the noise's distribution: `noise = :rician` " *
        "(magnitude images) or `noise = :gaussian` (real-valued data; the noise crlb assumes)"))
    noise in (:rician, :gaussian) ||
        throw(ArgumentError("`noise` must be :rician or :gaussian, got $(repr(noise))"))
    return noise
end

# How the averages were combined, `:complex` or `:magnitude` (simulate's docstring): the user's
# choice, as the distribution is, needed only where it changes the data, Rician noise with
# averages. Real-valued data average the same either way, so `averaging` is refused there, as
# without `averages`.
function _checked_averaging(averaging, noise, averages)
    if averages === nothing
        averaging === nothing || throw(ArgumentError("`averaging` says how the `averages` were " *
            "combined: give `averages` too (the number of averages of each observation)"))
    elseif noise === :rician
        averaging === nothing && throw(ArgumentError("with Rician noise and `averages`, give how " *
            "they were combined: `averaging = :complex` (complex images averaged, then the " *
            "magnitude: the noise floor falls with √NEX) or `averaging = :magnitude` (magnitude " *
            "images averaged, as in most diffusion: the floor stays at one average's)"))
        averaging in (:complex, :magnitude) || throw(ArgumentError("`averaging` must be " *
            ":complex or :magnitude, got $(repr(averaging))"))
    else
        averaging === nothing || throw(ArgumentError("`averaging` is for Rician noise (magnitude " *
            "images); real-valued data (`noise = :gaussian`) average the same either way: leave " *
            "it out"))
    end

    return averaging
end

# The error for `noise`, `averages` or `averaging` given where they do not belong (keywords copied
# from a montecarlo call, say): the fit, a scenario, and the tools first order in the noise, which
# assume Gaussian noise whatever the data's. Each message says where the keyword matters instead.
function _noise_refused(fname, key = :noise)
    if key in (:averages, :averaging)
        if fname == "Scenario"
            why = "A scenario is the truth and the fit judged against it; the noise belongs to " *
                "the data: give `averages` and `averaging` to `montecarlo` or `simulate` (and " *
                "`averages` to `crlb`)."
        elseif fname == "fit"
            why = "To weight the fit by them, give `weights = nex` (σ/√NEX: wᵢ = NEXᵢ is 1/σᵢ² " *
                "up to a scale); how averages were combined matters where data are made " *
                "(`simulate`, `montecarlo`)."
        else
            why = "It is first order in Gaussian noise, where NEX averages give σ/√NEX however " *
                "they were combined (give `averages`); for magnitude data, crlb takes " *
                "`noise = :rician` and `averaging` (the floor that magnitude averaging keeps), " *
                "and montecarlo measures it."
        end
        return ArgumentError("`$key`: $fname takes no $key. " * why)
    end

    if fname == "fit"
        why = "The fit's noise model is `likelihood`: least squares (Gaussian, the default), or " *
            "`likelihood = :rician` with `σ` for magnitude data at low SNR, where the floor " *
            "biases least squares."
    elseif fname == "Scenario"
        why = "A scenario is the truth and the fit judged against it; the noise belongs to the " *
            "data: give it to `montecarlo(m, s; noise = :rician, ...)` or `simulate`."
    else
        why = "It is first order in the noise and assumes Gaussian noise; for magnitude images, " *
            "`crlb(m, θ; snr, noise = :rician)` predicts the floor's effect on a least-squares " *
            "fit, and `montecarlo(m, θ; noise = :rician, ...)` measures it."
    end
    return ArgumentError("`noise`: $fname takes no noise distribution. " * why)
end
