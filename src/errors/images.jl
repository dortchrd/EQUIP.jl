# =================================================================================================
# A quantity calculated from the images (MTR, ...): its errors from the images' own noise
#
#   propagate(m, θ, g; snr)   g at the noise-free images, its SD and covariance by the delta
#                             method, and its sensitivity to the truth's parameters
#
# g takes one voxel's images (a vector, in the acquisition's order) and returns a number or a
# vector of numbers: `y -> mtr(y[1], y[2])`. Nothing is fitted: the images' mean is the model's
# noise-free signal μ at θ, their covariance Σ the noise model's (`noisecovariance`: `snr`
# relative to the scale parameter, `σ`, `Σ`, `averages`), and to first order
#
#   Cov g(y) ≈ ∇g Σ ∇gᵀ
#
# (MTRs that share a reference are correlated). The sensitivity, ∂g/∂p for every parameter θ
# gives as a number, through the model: how MTR moves with PSR, or with B1 (a B1 known only to
# within σ_B1 gives MTR an error of |∂g/∂B1|·σ_B1, which an objective adds in quadrature).
#
# Not propagate(c, g), crlb's: that propagates a fit's parameter covariance, and an MTR protocol
# (a reference and a few MT images) has no qMT fit to take one from (docs/design.md, item 5).
# The same name for the same method, the delta method, from the images instead of a fit (the
# owner, 2026-11-28: "Keep propagate on image"). Trimmed that day: the second-order bias, uncertain
# inputs with their correlations, the Monte Carlo twin and the result types are on branch `mtr`.
# =================================================================================================

"""
    propagate(m, θ, g; snr or σ or Σ, averages) -> (; truth, sd, cov, sensitivity)

The errors of a quantity calculated from the images, not fitted (MTR): `g` takes one voxel's
images (a vector, in `m`'s acquisition order) and returns a number or a vector of numbers. By
the delta method from the images' own noise (Gaussian, as [`noisecovariance`](@ref) sets it
from `snr`, `σ`, `Σ`, `averages`):

- `truth`: g at the noise-free images, `signal(m, θ)`
- `sd`: its SD, shaped as g's value; `cov`: the covariance between g's values (a matrix: MTRs
  that share a reference are correlated)
- `sensitivity`: ∂g/∂p through the model, for every parameter θ gives as a number, by name, each
  shaped as g's value (`e.sensitivity.PSR`, `e.sensitivity.B1`)

```julia
m = QMTYarnykh(offset = [2e3, 8e3, 0.0], B1e = [6.0, 6.0, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
e = propagate(m, θ, y -> mtr(y; reference = 3)[1:2]; snr = 800)
e.truth, e.sd, e.sensitivity.PSR       # the two MTRs, their SDs, ∂MTR/∂PSR
```
"""
function propagate(m::MRIModel, θ::NamedTuple, g; snr = nothing, σ = nothing, Σ = nothing,
                   averages = nothing)
    t = resolve(m, θ)
    μ = signal(m, t)
    Σy = Matrix{Float64}(noisecovariance(m, t; snr, σ, Σ, averages))
    x0 = g(μ)
    gv(y) = _gvector(g(y))
    v = Float64.(gv(μ))
    J = ForwardDiff.jacobian(gv, μ)                          # ∂g/∂y: one row per value of g
    C = J * Σy * J'
    # the parameters θ gives as numbers, through the model: ∂g/∂p (ties follow, as in signal)
    K = Tuple(k for k in keys(θ) if θ[k] isa Real)
    gp(p) = gv(signal(m, merge(θ, NamedTuple{K}(Tuple(p)))))
    Sp = ForwardDiff.jacobian(gp, Float64[θ[k] for k in K])
    sh(a) = x0 isa Real ? a[1] : collect(a)                  # shaped as g's value
    return (truth = sh(v), sd = sh(sqrt.(max.(diag(C), 0))), cov = C,
            sensitivity = NamedTuple{K}(Tuple(sh(Sp[:, j]) for j in eachindex(K))))
end

# g's value as a vector, for the derivatives
_gvector(x::Real) = [x]
_gvector(x::AbstractVector{<:Real}) = x
_gvector(x) = throw(ArgumentError("`g` returns a number or a vector of numbers from the images " *
                                  "(`y -> mtr(y[1], y[2])`); got $(typeof(x))"))
