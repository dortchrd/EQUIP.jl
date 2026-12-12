# =================================================================================================
# Directional models: every image, no spherical mean (a sketch for discussion, 2026-11-04 and 06)
#
#   1. sticks and a zeppelin along one fiber direction n(θ, φ), the same parallel diffusivity,
#      the tortuosity limit for the extra-axonal radial one (Kaden's tissue, without averaging)
#   2. the standard tensor (DTI, built in), S0·exp(−b·gᵀDg)
#   3. the two together: DTI's principal direction as the fibers' direction, fixed (per-voxel
#      maps) or as the start of a fit of θ and φ
#
# The acquisition is each image's b and gradient direction (the .bval and .bvec files), as four
# vectors b, gx, gy, gz, made by `diffusionencoding` (from the files, or here from arrays) and
# passed to any directional model as keywords. The cosine between gradient and fiber, ξ = g·n, is
# computed in the model, because it joins the acquisition (g) and the parameters (n); the
# compartments take it as a number: `n = fiberdirection(θ, φ)` once per voxel, `ξ = inner(g, n)`
# (Julia's dot) for each image, g = (gx[j], gy[j], gz[j]). The stick + zeppelin is built in
# (`StickZeppelin`, src/models/diffusion/multicompartment.jl), with `@mrimodel` and n as a `@hoist`
# line, computed once per voxel: without `@hoist`, the body (which runs once per image) computes
# n's sines and cosines for every image, and the fit takes about twice as long (both are timed at
# the end).
# DTI is built in (src/models/diffusion/dti.jl), written out the same way. A stick and
# a zeppelin are tensors (D = D∥·nnᵀ; D = D⊥·I + (D∥ − D⊥)·nnᵀ): checked below.
#
# Run from the repository folder (about 30 s):
#   julia -t 4 --project=. examples/directional_models.jl
# =================================================================================================

using EQUIP, Random, LinearAlgebra, StaticArrays, Statistics, Printf
# EQUIP's public tools, by name (not exported)
using EQUIP: fiberdirection, inner, stick, zeppelin
import EQUIP: parameters, signal!
rng = MersenneTwister(11)

# --- the acquisition: b and the gradient direction of every image (bval, bvec) ---------------------
g = uniformdirections(64)                                   # 64 unit vectors, z ≥ 0
bval = [fill(0.0, 4); fill(1000.0, 64); fill(2500.0, 64)]
bvec = reduce(hcat, [fill(SVector(0.0, 0.0, 0.0), 4); g; g])   # 3×132, as a .bvec (0 0 0 at b = 0)
acq = diffusionencoding(bval, bvec)                         # (b, g), checked;
                                                            # from files: diffusionencoding("dwi.bval", "dwi.bvec")

# --- 1. stick + zeppelin along one fiber direction n(θ, φ): EQUIP's `StickZeppelin` --------------
# S0·[vax·stick(b, Dax, ξ) + (1 − vax)·zeppelin(b, Dax, (1 − vax)·Dax, ξ)], ξ = inner(g, n(theta, phi)),
# n computed once per voxel, a `@hoist` line of its `@mrimodel` definition.

# the same model without `@hoist`: the body is one image's signal, so n is computed for every image
@mrimodel function StickZeppelinMacro(b, g; S0 = Free(start = :scale, lower = 0),
                                      vax = Free(start = 0.5, lower = 0, upper = 1),
                                      Dax = Free(start = 2.0e-3, lower = 0, upper = 4.0e-3),
                                      theta = Free(start = 0.5), phi = Free(start = 0.0))
    ξ = inner(g, fiberdirection(theta, phi))                        # the cosine, gradient to fiber
    Dperp = (1 - vax) * Dax                                          # tortuosity
    S0 * (vax * stick(b, Dax, ξ) + (1 - vax) * zeppelin(b, Dax, Dperp, ξ))
end

# --- 2. the standard tensor (DTI): S0·exp(−b·gᵀDg), six elements ---------------------------------
# Built into EQUIP (src/models/diffusion/dti.jl): the six elements fitted, each voxel starting
# from the weighted log-linear fit. Used below, on the b ≤ 1000 images.

m = StickZeppelin(; acq...)                                 # `...`: b and g as keywords
display(m); println()

# a stick and a zeppelin are tensors: D = D∥·nnᵀ, and D⊥·I + (D∥ − D⊥)·nnᵀ
n = SVector(fiberdirection(0.7, 0.3)); gg = g[5]; ξ5 = inner(gg, n)
Dst = 2e-3 * n * n'; Dzp = 0.8e-3 * I + (2e-3 - 0.8e-3) * n * n'
println("stick as a tensor:    ", stick(2500.0, 2e-3, ξ5) ≈ exp(-2500.0 * gg' * Dst * gg))
println("zeppelin as a tensor: ", zeppelin(2500.0, 2e-3, 0.8e-3, ξ5) ≈ exp(-2500.0 * gg' * Dzp * gg))

# --- simulate 300 voxels, fibers in random directions --------------------------------------------
nv = 300
ns = [normalize(SVector{3}(randn(rng, 3))) for _ in 1:nv]; ns = [x[3] < 0 ? -x : x for x in ns]
θt, φt = acos.(getindex.(ns, 3)), atan.(getindex.(ns, 2), getindex.(ns, 1))
truth = (S0 = fill(1000.0, nv), vax = fill(0.6, nv), Dax = fill(1.9e-3, nv), theta = θt, phi = φt)
Y = simulate(m, truth; σ = 10.0, noise = :gaussian, rng)          # SNR 100 at b = 0

# --- fit DTI on b ≤ 1000, take its principal direction ---------------------------------------------
lo = findall(<=(1000), bval)
mdti = DTI(; diffusionencoding(bval[lo], bvec[:, lo])...)
rd = fit(mdti, Y[:, lo])
function principal(p, i)
    D = Symmetric(SMatrix{3,3}(p.Dxx[i], p.Dxy[i], p.Dxz[i], p.Dxy[i], p.Dyy[i], p.Dyz[i], p.Dxz[i], p.Dyz[i], p.Dzz[i]))
    e = eigen(D); v = e.vectors[:, 3]; v = v[3] < 0 ? -v : v
    return acos(clamp(v[3], -1, 1)), atan(v[2], v[1]), (e.values[3] - mean(e.values)) * sqrt(1.5) / norm(e.values)
end
pr = [principal(rd.params, i) for i in 1:nv]
θd, φd, fa = first.(pr), getindex.(pr, 2), last.(pr)
angerr(θ1, φ1, i) = acosd(clamp(abs(inner(SVector(sin(θ1) * cos(φ1), sin(θ1) * sin(φ1), cos(θ1)), ns[i])), 0, 1))
@printf("DTI (b ≤ 1000): FA %.2f, its direction %.1f° from the fibers (median)\n", median(fa), median(angerr.(θd, φd, 1:nv)))

# --- stick + zeppelin: orientation fixed at DTI's, or fitted from it -------------------------------
rf = fit(m, Y; theta = θd, phi = φd)                                 # orientation fixed (maps)
rs = fit(m, Y; theta = Free(start = θd), phi = Free(start = φd))     # fitted, from DTI's
rd0 = fit(m, Y)                                                      # fitted, from the default start:
                                                                     # each voxel's own tensor, all shells
@printf("stick+zeppelin, orientation fixed at DTI's:  vax %.3f ± %.3f, Dax %.3e (truth 0.6, 1.9e-3)\n",
        mean(rf.params.vax), std(rf.params.vax), mean(rf.params.Dax))
@printf("stick+zeppelin, orientation fitted from it: vax %.3f ± %.3f, Dax %.3e; direction %.2f° from the fibers\n",
        mean(rs.params.vax), std(rs.params.vax), mean(rs.params.Dax), median(angerr.(rs.params.theta, rs.params.phi, 1:nv)))
@printf("stick+zeppelin, from its default start:     vax %.3f ± %.3f; direction %.2f° from the fibers\n",
        mean(rd0.params.vax), std(rd0.params.vax), median(angerr.(rd0.params.theta, rd0.params.phi, 1:nv)))
mm = StickZeppelinMacro(; acq...)
rm = fit(mm, Y; theta = Free(start = θd), phi = Free(start = φd))
println("without `@hoist`, the same fits: ", maximum(abs.(rm.params.vax .- rs.params.vax)) < 1e-8)
t = minimum(@elapsed(fit(m, Y; theta = Free(start = θd), phi = Free(start = φd))) for _ in 1:5) / nv * 1e6
tm = minimum(@elapsed(fit(mm, Y; theta = Free(start = θd), phi = Free(start = φd))) for _ in 1:5) / nv * 1e6
@printf("fit time, µs per voxel (5 parameters, 132 images, %d threads): with `@hoist` (built in) %.1f, \
        without %.1f\n",
        Threads.nthreads(), t, tm)
