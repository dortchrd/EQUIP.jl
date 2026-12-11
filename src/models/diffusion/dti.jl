# =================================================================================================
# DTI: the diffusion tensor (Basser, Mattiello and LeBihan, Biophys J 1994;66:259)
#
#   S    = S0·exp(−b·gᵀDg)
#   gᵀDg = gx²·Dxx + gy²·Dyy + gz²·Dzz + 2gx·gy·Dxy + 2gx·gz·Dxz + 2gy·gz·Dyz
#
# One image per gradient direction: the acquisition is each image's b-value and gradient
# direction, the vectors b and g (from a .bval and a .bvec by `diffusionencoding`; g[j] =
# (gx, gy, gz), a unit vector). gᵀDg is the diffusivity along the gradient direction g; along one
# direction this is ADCDecay with ADC = gᵀDg. D is symmetric, so it has six distinct elements,
# and each off-diagonal one appears twice in the 3×3 sum (Dxy and Dyx): hence the 2s.
#
# Assumptions:
#   - Gaussian diffusion, one tensor: ln S linear in b, up to about b = 1000 s/mm² in brain;
#     beyond, the decay bends (ADCKurtosis, DKI).
#   - one fiber population: where fibers cross, as in about 90% of white-matter voxels (Jeurissen
#     et al., Hum Brain Mapp 2013;34:2747), the tensor averages them and FA drops.
#   - no perfusion term: images at b below about 200 s/mm² carry IVIM's and raise the diagonal.
#   - the T2 weighting at the fixed TE goes in S0.
#   - b·ggᵀ is each image's B-matrix: the images aligned and corrected for motion and eddy
#     currents beforehand, the imaging gradients' cross terms neglected.
#
# The six elements are fitted, not eigenvalues and angles: the eigen form is degenerate where two
# eigenvalues are equal, its angles wrap, and it needs a relabel. FA, MD, AD, RD and the principal
# direction are functions of the six, computed from the fit (`derived`, below), their errors in
# crlb and montecarlo from the same hook. A model of fibers adds zeppelins with directions
# (compartments.jl), not tensors: a sum of full tensors is hard to fit (two tensors swap, and
# parallel ones cannot be told apart).
#
# The diagonal elements, each the diffusivity along an axis, are bounded from 0 to 4e-3 mm²/s:
# not negative (D is positive semi-definite: gᵀDg ≥ 0 for every g, and the diagonal is gᵀDg
# along the axes), and at most `_DMAX` (builtin.jl), above free water's 3.05e-3, which an
# apparent diffusivity can exceed, so that a voxel whose signal is lost in the noise (CSF) ends
# on a bound instead of running away. The off-diagonal ones are unbounded: they may be negative,
# and the eigenvalues being positive is a condition on all six at once, which box bounds cannot
# state.
#
# Each voxel starts from the weighted log-linear fit, `:loglinear` (src/fit/loglinear.jl; Basser,
# Mattiello and LeBihan, J Magn Reson B 1994;103:247): ln S is linear in ln S0 and the six
# elements, so the two passes on ln y, OLS then WLS, with the derivatives of this signal, land
# on it. No start is written here, and none needs tuning; S0 is then set by least squares.
#
# Written by hand, as DKI is (dki.jl), the two a pair: DKI's signal is DTI's plus the kurtosis
# term, and both compute gᵀDg as the weights against D's six elements (`_tensorweights`,
# `_tensorvector`, below), which the log-linear start's B-matrix uses too (with @mrimodel, DKI's
# fits were slower: docs/decisions.md). After the signal: `derived`, `fromderived`, and the
# eigendecomposition with its derivatives.
# =================================================================================================

"""
    DTI(; b, g)

The diffusion tensor (Basser, Mattiello and LeBihan, Biophys J 1994;66:259): one image per
gradient direction, the signal decaying with the diffusivity along that direction,

    S    = S0·exp(−b·gᵀDg),
    gᵀDg = gx²·Dxx + gy²·Dyy + gz²·Dzz + 2gx·gy·Dxy + 2gx·gz·Dxz + 2gy·gz·Dyz,   g = (gx, gy, gz)

- acquisition: `b` (s/mm²) and the gradient direction `g` (a unit vector, `SVector{3}`) of every
  image, from a .bval and a .bvec by [`diffusionencoding`](@ref)
- free by default: `S0` (the signal at b = 0) and the tensor's six elements `Dxx`, `Dyy`, `Dzz`,
  `Dxy`, `Dxz`, `Dyz` (mm²/s). The diagonal elements from 0 (a diffusivity along an axis is not
  negative) to 4e-3 mm²/s, above free water's 3.05e-3 (an apparent diffusivity can exceed it),
  so data whose decay is lost in the noise end on a bound (`onbound`). The bound is for b in
  s/mm²; with other units, or to remove it: `Dxx = Free(upper = Inf)` (and `Dyy`, `Dzz`). The
  off-diagonal ones unbounded: a tensor's eigenvalues being positive is a condition on all six
  at once, so check it on the results.

The data must determine the six: at least six gradient directions, not all in one plane (or on
one cone), and, for S0, images at a second b-value (b = 0, or a second shell): on one shell
alone, S0 and the tensor's trace give the same signal change.

Each voxel starts from the log-linear fit, ln S = ln S0 − b·gᵀDg, linear in ln S0 and the six
elements, in two passes: OLS, then WLS weighted by OLS's predicted signal² (DIPY's WLS; Chung,
Lu and Henry, NeuroImage 2006;33:531): `Free(start = :loglinear)`, which EQUIP computes from
this signal. When the data cannot give the six, they start at 0.

A truth for simulation from derived quantities ([`nominal`](@ref), [`fromderived`](@ref)): an
axially symmetric tensor, from `MD` and `FA` or `AD` and `RD`, and the direction of its axis,
`nominal(DTI; S0 = 1000, MD = 0.8e-3, FA = 0.7, direction = fiberdirection(θ, φ))`.

```julia
acq = diffusionencoding("dwi.bval", "dwi.bvec")    # b, g
res = fit(DTI(; acq...), dwi; mask)
```
"""
@kwdef struct DTI{A<:AbstractVector,G<:DiffusionDirections} <: MRIModel
    b::A                                # b-values (s/mm²)
    g::G                                # gradient direction of each image (a unit SVector{3})
    # The inner constructor, which Julia calls however the model is made: b and g checked together
    DTI(b::A, g::G) where {A,G} = new{A,G}(b, checkencoding(b, g))   # (directions.jl)
end

# The parameters: S0 and D's six elements, all but S0 from the log-linear fit
parameters(::Type{<:DTI}) = (
    S0 = Free(start = :scale, lower = 0),
    Dxx = Free(start = :loglinear, lower = 0, upper = _DMAX),
    Dyy = Free(start = :loglinear, lower = 0, upper = _DMAX),
    Dzz = Free(start = :loglinear, lower = 0, upper = _DMAX),
    Dxy = Free(start = :loglinear), Dxz = Free(start = :loglinear), Dyz = Free(start = :loglinear),
)

# gᵀDg as a dot product, for DTI's and DKI's signals and the directional models' log-linear start:
# the weights of D's six distinct elements, each its monomial times the number of index orders that
# give it (1 for Dxx, 2 for Dxy: Dxy and Dyx), as DKI's `_kurtosisweights` are for W, so that
# gᵀDg = inner(_tensorweights(g), _tensorvector(p)). Times −b, they are a row of the B-matrix (the
# log-linear tensor fit's, `_tensorvectors`, multicompartment.jl). They take the direction itself,
# g = (x, y, z), a static vector or a tuple (as `_kurtosisweights`).
@inline function _tensorweights(g)
    x, y, z = g
    return SVector(x^2, y^2, z^2, 2x * y, 2x * z, 2y * z)
end

# D's six elements, in the weights' order, from any named tuple that has them (a model's
# parameters, S0 and V's among them): the one place that order is written, for DTI's and DKI's
# signals. The bundle goes in whole and the six are picked by name: the others are not read, and
# nothing is copied (a named tuple's fields are known when compiling).
@inline _tensorvector(p) = SVector(p.Dxx, p.Dyy, p.Dzz, p.Dxy, p.Dxz, p.Dyz)

# S = S0·exp(−b·gᵀDg), image by image
function signal!(out, m::DTI, p)
    (; b, g) = m
    (; S0) = p
    D = _tensorvector(p)                                # D's six, in _tensorweights' order
    @inbounds for j in eachindex(out, b, g)
        gDg = inner(_tensorweights(g[j]), D)            # image j's gradient direction, gᵀDg
        out[j] = S0 * exp(-b[j] * gDg)
    end
    return out
end

# The quantities read off a tensor (`derived`: the maps beside the six elements): the mean
# diffusivity MD = tr(D)/3; the fractional anisotropy FA = √(3/2)·‖D − MD·I‖/‖D‖ (Basser &
# Pierpaoli, J Magn Reson B 1996;111:209; Frobenius norms, so no eigenvalues: equal to the
# eigenvalue form to rounding); the axial diffusivity AD = λ1 and the radial RD = (λ2 + λ3)/2;
# and the principal eigenvector, e1, as its three components V1x, V1y, V1z (FSL's V1), the
# fibers' direction. Eigenvalues and eigenvectors from StaticArrays' closed form for a symmetric
# 3×3 matrix (no allocation), their derivatives by perturbation theory (`_symeigen`, below). An
# eigenvector's sign is arbitrary (e1 and −e1 are one direction): it is put in the upper
# hemisphere, z ≥ 0, as `uniformdirections`'s are, and on the equator y > 0, then x > 0, so that
# neighbouring voxels agree. Where λ1 = λ2 (an oblate or isotropic tensor) e1 is not defined:
# any vector of the plane is one, and the values there are arbitrary; so are AD's and RD's
# derivatives (the largest of two equal eigenvalues has none), which are then NaN, so that crlb
# says so rather than give a number. A tensor that noise made not positive definite gives the
# values as computed (an eigenvalue can be negative); a zero tensor, FA = NaN.
derived(::DTI, p) = first(_tensorindices(_tensor(p)))

# The tensor as a symmetric 3×3 static matrix (DTI's, DKI's), from any named tuple that has D's six
# (a model's parameters; `fromderived`'s six alone). Written out by name, as the matrix is, so it
# reads against the equation: no order to match here (`_tensorvector`'s is for the weights).
@inline function _tensor(p)
    (; Dxx, Dyy, Dzz, Dxy, Dxz, Dyz) = p
    return @SMatrix [Dxx Dxy Dxz
                     Dxy Dyy Dyz
                     Dxz Dyz Dzz]
end

# The tensor's quantities (above), and its eigenvalues (ascending) and eigenvectors (columns, in
# the same order), which DKI's kurtosis indices need too.
@inline function _tensorindices(D)
    λ, U = _symeigen(D)                                          # values ascending
    MD = tr(D) / 3
    FA = sqrt(oftype(MD, 3) / 2) * norm(D - MD * I) / norm(D)

    # AD = λ1 (λ[3], ascending), RD and the principal eigenvector e1: no derivatives where λ1 = λ2
    top = _equaleigen(λ, 2, 3)
    AD = _nopartials(λ[3], top)
    RD = _nopartials((λ[1] + λ[2]) / 2, top)
    e1 = _upperhemisphere(U[:, 3])
    V1x, V1y, V1z = _nopartials(e1[1], top), _nopartials(e1[2], top), _nopartials(e1[3], top)

    q = (; MD, FA, AD, RD, V1x, V1y, V1z)
    return q, λ, U
end

# The reverse, for `nominal` (`fromderived`): a truth from derived quantities. Six elements
# need six numbers, so the tensor is taken axially symmetric, the most common prescription
# (white matter's fibers along one axis): AD along `direction`, RD across it,
#
#   D = RD·I + (AD − RD)·nnᵀ          (a zeppelin, n the unit vector of `direction`)
#
# from AD and RD, or from MD and FA: λ1 = MD + 2δ, λ2 = λ3 = MD − δ (their mean is MD), and
# FA² = 3δ²/(MD² + 2δ²) gives δ = MD·FA/√(3 − 2FA²), with RD > 0 for every FA < 1. A general
# tensor (three different eigenvalues): give its six elements.
fromderived(::Type{<:DTI}, q::NamedTuple) = _axialtensor(DTI, q).elements
fromderived(::Type{<:DTI}) = (:MD, :FA, :AD, :RD, :direction)

# The six elements of an axially symmetric tensor from `q` (DTI's and DKI's: the names the model
# takes are `fromderived(M)`), with AD, RD, MD and the unit vector n.
function _axialtensor(M, q::NamedTuple)
    model = nameof(M)
    takes = "MD and FA, or AD and RD, with the direction of the tensor's axis " *
            "(`direction = (x, y, z)`, e.g. `fiberdirection(θ, φ)`)"

    # The quantities given are numbers (the direction aside)
    for n in keys(q)
        n === :direction || q[n] isa Real || throw(ArgumentError("nominal($model; ...): `$n` " *
            "must be a number (derived quantities make one voxel's truth), got $(repr(q[n]))"))
    end

    # One pair of the two: mf, MD and FA; ar, AD and RD
    mf, ar = haskey(q, :MD) || haskey(q, :FA), haskey(q, :AD) || haskey(q, :RD)
    mf && ar && throw(ArgumentError("nominal($model; ...): give MD and FA, or AD and RD, not both"))
    mf || ar || throw(ArgumentError("nominal($model; ...): the tensor: give $takes"))
    pair = mf ? (:MD, :FA) : (:AD, :RD)
    all(n -> haskey(q, n), pair) || throw(ArgumentError("nominal($model; ...): give " *
        "$(pair[1]) and $(pair[2]) together (one alone does not fix the tensor)"))

    # The direction of the axis, as the unit vector n
    haskey(q, :direction) || throw(ArgumentError("nominal($model; ...): give the direction " *
        "of the tensor's axis: `direction = (x, y, z)` (any length), e.g. `fiberdirection(θ, φ)`"))
    d = q.direction
    isdirection = length(d) == 3 && all(x -> x isa Real && isfinite(x), d) && any(!iszero, d)
    isdirection || throw(ArgumentError("nominal($model; ...): `direction` must be three finite " *
                                       "numbers, not all 0 (got $(repr(d)))"))
    n = normalize(SVector{3,Float64}(d...))

    # The eigenvalues: AD along n, RD across it, and their mean MD
    if mf
        MD, FA = float(q.MD), float(q.FA)
        inrange = MD > 0 && 0 <= FA < 1
        inrange || throw(ArgumentError("nominal($model; ...): MD > 0 and 0 ≤ FA < 1 (an " *
            "axially symmetric tensor with FA = 1 has RD = 0: give AD and RD)"))
        δ = MD * FA / sqrt(3 - 2FA^2)
        AD, RD = MD + 2δ, MD - δ
    else
        AD, RD = float(q.AD), float(q.RD)
        inrange = AD > 0 && 0 <= RD <= AD
        inrange || throw(ArgumentError("nominal($model; ...): AD > 0 and 0 ≤ RD ≤ AD (AD is " *
            "the largest eigenvalue; an oblate tensor, RD > AD: give its six elements)"))
        MD = (AD + 2RD) / 3
    end

    # The tensor, D = RD·I + (AD − RD)·nnᵀ, and its six elements
    D = RD * I + (AD - RD) * n * n'
    elements = (Dxx = D[1, 1], Dyy = D[2, 2], Dzz = D[3, 3], Dxy = D[1, 2], Dxz = D[1, 3],
                Dyz = D[2, 3])
    return (; elements, AD, RD, MD, n)
end

# v or −v, whichever has z > 0 (on the equator y > 0, then x > 0): one sign for one direction.
# The first nonzero of z, y, x decides.
@inline function _upperhemisphere(v)
    x, y, z = v
    if z != 0
        flip = z < 0
    elseif y != 0
        flip = y < 0
    else
        flip = x < 0
    end
    return flip ? -v : v
end

# -------------------------------------------------------------------------------------------------
# The eigendecomposition and its derivatives
#
# For numbers, StaticArrays' closed form (`eigen(Symmetric(D))`). For dual numbers (crlb's delta
# method, the fit's standard errors) the values' decomposition, and each partial by first-order
# perturbation theory, for D + dD with eigenvalues λᵢ and orthonormal eigenvectors uᵢ:
#
#   dλᵢ = uᵢᵀ dD uᵢ                       (Hellmann–Feynman)
#   duᵢ = Σⱼ≠ᵢ uⱼ (uⱼᵀ dD uᵢ)/(λᵢ − λⱼ)
#
# Rather than differentiating the closed form, whose trigonometric solution of the cubic divides
# by zero where two eigenvalues are equal (a prolate tensor, λ2 = λ3: every derivative NaN, the
# eigenvalues' too). Here a pair of equal eigenvalues (equal to `_EIGTOL`, relative: the closed
# form splits an exact pair by up to 1.5e-8) has its term dropped: the eigenvectors of a pair
# have no derivative within its plane (any basis of the plane is one), so the pair's vectors
# turn only out of it. What is right then: every quantity that does not depend on which basis of
# the plane was chosen and is smooth there, which is what the pair's eigenvalues give as a sum
# (RD = (λ2 + λ3)/2 of a prolate tensor), or what a kurtosis tensor symmetric in that plane gives
# (DKI's `_symmetricin`). The rest is marked by `_nopartials`. Nested duals (second derivatives)
# work through the recursion: the values' decomposition is itself one of duals.
# -------------------------------------------------------------------------------------------------

const _EIGTOL = 1e-6                    # relative: two eigenvalues this close are a pair

# The eigenvalues (ascending) and eigenvectors (the columns, in the same order) of a symmetric
# 3×3 matrix: for numbers, StaticArrays' closed form; for dual numbers, with their derivatives
@inline function _symeigen(D::SMatrix{3,3,<:Real})
    E = eigen(Symmetric(D))
    return E.values, E.vectors
end

# ... for dual numbers: the values' decomposition, then its derivatives (above)
@inline function _symeigen(D::SMatrix{3,3,Dual{Tg,V,N}}) where {Tg,V,N}
    λ, U = _symeigen(value.(D))                         # the values' decomposition

    # D's derivatives as N plain matrices, dD/dθₖ, one per parameter (a dual matrix holds them
    # element by element), each turned into the eigenframe: M = Uᵀ·dD/dθₖ·U, its diagonal the
    # eigenvalues' derivatives, its off-diagonal elements the eigenvectors' turns
    dD = ntuple(k -> partials.(D, k), Val(N))
    eigenframe(dDk) = U' * dDk * U
    M = eigenframe.(dD)

    # G[j, i] = 1/(λᵢ − λⱼ), 0 on the diagonal and for an equal pair
    gap(i, j) = _equaleigen(λ, i, j) ? zero(λ[i]) : inv(λ[i] - λ[j])
    G = @SMatrix [gap(i, j) for j in 1:3, i in 1:3]

    # The derivatives for each parameter, dλᵢ = Mᵢᵢ and duᵢ = Σⱼ uⱼ·Mⱼᵢ/(λᵢ − λⱼ) (column i of
    # U·(M .* G))
    turn(Mk) = U * (Mk .* G)
    dλ = diag.(M)
    dU = turn.(M)

    # Each element with its N derivatives, as dual numbers again
    λd = Dual{Tg}.(λ, dλ...)
    Ud = Dual{Tg}.(U, dU...)
    return λd, Ud
end

# Are eigenvalues i and j (of λ, ascending) equal, to `_EIGTOL` of the largest in size?
@inline _equaleigen(λ, i, j) = abs(λ[i] - λ[j]) <= _EIGTOL * maximum(abs, λ)

# x with its value, and NaN for every derivative: a quantity that has none at this point (e1
# where λ1 = λ2), so that the delta method gives NaN rather than a number. Numbers unchanged.
# `_nopartials(x, when)`: so only when `when` is true.
_nopartials(x::Real) = x
_nopartials(x::Dual{T}) where {T} =
    Dual{T}(_nopartials(value(x)), ForwardDiff.Partials(map(p -> p * NaN, partials(x).values)))
@inline _nopartials(x, when::Bool) = when ? _nopartials(x) : x
