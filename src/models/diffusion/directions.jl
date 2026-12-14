# =================================================================================================
# Directions: a directional model's b and g checked, a fiber's direction, gradient direction sets
#
#   DiffusionDirections     the type of a directional model's `g`: a vector of SVector{3}s
#   checkencoding(b, g)     a directional model's acquisition checked: a direction per b-value,
#                           unit vectors where b > 50 s/mm² (every directional model's
#                           constructor, the ones @mrimodel and newmodel write, and
#                           `diffusionencoding`)
#   fiberdirection(θ, φ)    a fiber's unit vector n, from its angles: the view ξ = inner(g, n)
#                           that the directional compartments take (stick, zeppelin)
#   uniformdirections(N)    N gradient directions spread evenly over the sphere (electrostatic
#                           repulsion), to simulate a scanner's scheme
# =================================================================================================

"""
    DiffusionDirections

The type of a directional model's gradient directions `g`: a vector with one `SVector{3}` of
numbers per image (what [`diffusionencoding`](@ref) makes from a .bvec). As a type parameter's
bound in a model's struct it says what `g` holds, and Julia refuses anything else (a vector of
plain vectors, a matrix) when the model is made:

```julia
using EQUIP: DiffusionDirections, MRIModel, checkencoding   # public, not exported

@kwdef struct MyModel{A<:AbstractVector,G<:DiffusionDirections} <: MRIModel
    b::A                                # b-values (s/mm²)
    g::G                                # gradient direction of each image (a unit SVector{3})
    MyModel(b::A, g::G) where {A,G} = new{A,G}(b, checkencoding(b, g))
end
```

The line inside is the struct's *inner constructor*: Julia calls it however the model is made
(`MyModel(b = ..., g = ...)`, from files, rebuilt in a fit's precision), and it checks b and g
with [`checkencoding`](@ref). Every built-in directional model is written so, and
[`@mrimodel`](@ref) and [`newmodel`](@ref) write it for a model whose acquisition is `b` and `g`.
"""
const DiffusionDirections = AbstractVector{<:SVector{3,<:Real}}

# s/mm²: at or below it an image counts as b = 0, and its direction is not checked
# (`checkencoding`) or scaled (`diffusionencoding`'s `scaleb`, io/encoding.jl)
const _B0THRESHOLD = 50

"""
    checkencoding(b, g) -> g

A directional model's acquisition checked, the rule in one place: one gradient direction per
b-value, and a unit vector (within 1e-2, as DIPY checks) wherever b > 50 s/mm²; at b ≈ 0 the
direction does not matter, and FSL writes 0 0 0 there. Returns `g`; an error names the image
otherwise. Called by every directional model's constructor (see [`DiffusionDirections`](@ref))
and by [`diffusionencoding`](@ref), so a model made by hand, or rebuilt in the fit's precision
or by the protocol designer, is checked as one made from files is. The b-values are not
changed. One pass over the images, nothing allocated.

```julia
using EQUIP: checkencoding   # public, not exported

b = fill(1000.0, 30)
g = checkencoding(b, uniformdirections(30))   # one unit direction per b-value: returned as is
```
"""
function checkencoding(b, g)
    length(b) == length(g) || _badencodinglength(b, g)
    @inbounds for j in eachindex(b, g)
        b[j] > _B0THRESHOLD || continue
        abs(norm(g[j]) - 1) <= 1e-2 || _notunit(j, b[j], g[j])
    end
    return g
end
# the errors made in functions of their own, so the check's loop stays small (and allocates nothing)
@noinline _badencodinglength(b, g) = throw(DimensionMismatch("$(length(b)) b-values but " *
    "$(length(g)) gradient directions: there must be one direction per image"))
@noinline _notunit(j, bj, gj) = throw(ArgumentError("image $j (b = $bj): the gradient direction " *
    "($(gj[1]), $(gj[2]), $(gj[3])) has length $(round(norm(gj); sigdigits = 4)), not 1: the " *
    "directions must be unit vectors (where b > $_B0THRESHOLD s/mm²)"))

"""
    fiberdirection(θ, φ) -> SVector{3}

The unit vector at polar angle θ (from z) and azimuth φ (from x, in the x–y plane), in radians:
a fiber's direction n, an `SVector{3}` like the gradient directions `g` it is compared with. The
cosine between image j's gradient direction and the fiber, ξ = inner(g[j], n), is the view that
the compartments [`stick`](@ref) and [`zeppelin`](@ref) take ([`inner`](@ref) is EQUIP's dot
product, the same as LinearAlgebra's `g[j] ⋅ n` but faster on dual numbers). Only ξ² enters
their signals, so n and −n are the same fiber.

In a model, compute n once per voxel, before the loop over the images: its sines and cosines are
the same for every image, and the compiler does not move them out of the loop.

```julia
using EQUIP: fiberdirection, inner, stick, zeppelin   # public, not exported

# in a model's signal, the direction once per voxel and the cosine per observation
n = fiberdirection(π / 2, 0.0)                     # a fiber along x: θ from z, φ from x (rad)
g = uniformdirections(30)                           # one shell's 30 gradient directions
ξ = inner.(g, Ref(n))                               # each direction's cosine to the fiber
S = @. 0.6 * stick(1000.0, 1.7e-3, ξ) + 0.4 * zeppelin(1000.0, 1.7e-3, 0.5e-3, ξ)
```
"""
@inline fiberdirection(θ, φ) = SVector(sin(θ) * cos(φ), sin(θ) * sin(φ), cos(θ))

"""
    uniformdirections(N; iterations = 2000) -> Vector{SVector{3,Float64}}

`N` gradient directions spread evenly over the sphere, not at random, as unit vectors with z ≥ 0
(a direction and its opposite are the same for diffusion): electrostatic repulsion between the
directions and their opposites (Jones et al., Magn Reson Med 1999;42:515), as MRtrix's `dirgen`
makes them. `iterations` is the number of the repulsion's steps, from a Fibonacci spiral; 0 gives
the spiral itself, spread fairly evenly already. The same `N` always gives the same set.

For several shells, give each its own set, `uniformdirections(N_s)` for a shell of `N_s` directions,
and so the same set on shells of equal counts. A spherical mean's sampling error (SMT's) is then
small on each shell, and shared by shells of equal counts, where it cancels in the fit. Sets
interleaved across the shells, or one shell's inside another's, give larger sampling errors and
no better precision (`crlb`); directions that overlap on different shells cost nothing.

```julia
g = uniformdirections(30)
b = [0.0; fill(1000.0, 30); fill(2000.0, 30)]           # b = 0, then two shells of the same 30
acq = diffusionencoding(b, [[zeros(3)]; g; g])          # any direction at b = 0: here 0 0 0
m = DKI(; acq...)
```
"""
function uniformdirections(N::Integer; iterations::Integer = 2000)
    N >= 1 || throw(ArgumentError("uniformdirections: N = $N; it must be at least 1"))

    # the start: a Fibonacci spiral over the upper half
    g = [_fibonacci(k, N) for k in 0:N-1]
    N == 1 && return g

    # the push on direction i from the others and their opposites (d/|d|³ each), along the sphere
    function force(i)
        f = zero(SVector{3,Float64})
        for j in 1:N
            j == i && continue
            for h in (g[j], -g[j])
                d = g[i] - h
                f += d / norm(d)^3
            end
        end
        return f - inner(f, g[i]) * g[i]          # its part along the sphere
    end

    # repel, in steps that move the most-pushed direction 5% of the spacing at first, shrinking
    # linearly toward 0
    spacing = sqrt(2π / N)                       # about the distance between neighbours
    F = similar(g)
    for it in 1:iterations
        F .= force.(1:N)
        step = 0.05 * spacing * (1 - (it - 1) / iterations) / maximum(norm, F)
        g .= normalize.(g .+ step .* F)
    end

    # a direction and its opposite are one: each given with z ≥ 0
    return [x[3] < 0 ? -x : x for x in g]
end

# The k-th (from 0) of N points of a Fibonacci spiral over the upper half of the sphere: z evenly
# spaced (bands of equal area), the azimuth turned by the golden angle, π(3 − √5), each time
function _fibonacci(k, N)
    z = 1 - (k + 0.5) / N
    r = sqrt(1 - z^2)
    φ = π * (3 - sqrt(5)) * k
    return SVector(r * cos(φ), r * sin(φ), z)
end
