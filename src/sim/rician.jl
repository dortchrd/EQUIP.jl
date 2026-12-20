# =================================================================================================
# The Cramér–Rao bound of Rician data
#
#   ricianbound(m, θ; snr, ...) the Cramér–Rao bound of Rician data (Devan et al. 2020, Appendix)
#
# Built on the Rician information in src/models/rician.jl. A least-squares fit of magnitude data
# is crlb's `noise = :rician` (src/errors/crlb.jl).
# =================================================================================================

# One image's σ per observation (from `snr` or `σ`) and the averages, checked as `simulate` and
# `noisecovariance` check them.
function _rician_σ(m, θ, snr, σ, averages)
    σ1 = sqrt.(diag(noisecovariance(m, θ; snr, σ)))
    N = length(σ1)
    averages === nothing && return σ1, ones(Int, N)

    _check_averages(averages, N, nothing)
    return σ1, _averages(averages, N)
end

"""
    ricianbound(m, θ; snr or σ, averages = nothing, averaging = :complex, changes...) -> CRLBResult

The Cramér–Rao bound of Rician magnitude data: the SD no unbiased estimator can beat, with the
Fisher information of each observation R(A/σ)/σ² ([`ricianinformation`](@ref)) in place of the
Gaussian 1/σ², as in Devan et al., Magn Reson Imaging 2020;74:56, Appendix. A maximum-likelihood
fit of the magnitudes reaches it at high enough SNR (`crlb(m, θ; snr, likelihood = :rician)`
predicts that fit: the same numbers when nothing fixed is wrong); least squares does not (its
bias and SD: `crlb(m, θ; snr, noise = :rician)`). With `averages`, averaged as complex data (one
Rician value with σ/√NEX) or as magnitudes (NEX Rician values with σ: less information at low
SNR). The fit's other settings as keywords, as for [`crlb`](@ref).

Computed as crlb's Gaussian bound with each observation's effective σ, σⱼ/√(NEXⱼ·Rⱼ) (magnitude
averaging) or σⱼ/√(NEXⱼ·Rⱼ') (complex, R at the averaged SNR), and the matching weights, which
make the fit's covariance the inverse of the Fisher information. A signal of exactly 0 (a null)
carries no information, so its effective σ is infinite: refused here. Unaveraged or averaged as
complex data, `crlb` with `likelihood = :rician` gives the bound and allows it (when nothing
fixed is wrong); averaged as magnitudes, neither takes a null yet: move the observation off it.

```julia
using EQUIP: ricianbound   # public, not exported

m = T2Decay(TE = 0.01:0.01:0.32)
θ = (S0 = 1.0, T2 = 0.07)
ricianbound(m, θ; snr = 10).sd.T2   # 0.0095: the best SD from magnitude data
crlb(m, θ; snr = 10).sd.T2          # 0.0081: with Gaussian noise, smaller
```
"""
function ricianbound(m::MRIModel, θ::NamedTuple; snr = nothing, σ = nothing, averages = nothing,
                     averaging::Symbol = :complex, changes...)
    _refuse_ricianmean(m)
    averaging in (:complex, :magnitude) || throw(ArgumentError("ricianbound: `averaging` is " *
                                                               ":complex or :magnitude"))
    σ1, nex = _rician_σ(m, θ, snr, σ, averages)

    # Each observation's Fisher information: at the averaged SNR (complex averaging), or NEX times
    # one average's (magnitude averaging).
    A = abs.(signal(m, θ))
    info = averaging === :complex ? ricianinformation.(A, σ1 ./ sqrt.(nex)) :
                                    nex .* ricianinformation.(A, σ1)
    nulls = findall(iszero, info)                    # R(0) = 0: no information at a null
    if !isempty(nulls)
        magnitudeaveraged = averages !== nothing && averaging === :magnitude
        instead = magnitudeaveraged ?
            "with magnitude averaging nothing here takes a null yet (the mean of NEX Rician " *
            "values is not Rician): move the observation off it" :
            "crlb(m, θ; snr or σ, likelihood = :rician) gives this bound (when nothing fixed is " *
            "wrong) and allows them"
        throw(ArgumentError("ricianbound: the signal is 0 at observation(s) $nulls, which carry " *
                            "no information; " * instead))
    end

    # crlb's Gaussian bound with σ = 1/√information and those weights: its covariance is then the
    # inverse of the Fisher information.
    σeff = 1 ./ sqrt.(info)
    return crlb(m, θ; σ = σeff, weights = info, changes...)
end
