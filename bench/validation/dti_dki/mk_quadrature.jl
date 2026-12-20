# MK by quadrature (docs/validation.md, "MK near equal eigenvalues"). From the same D and V, DIPY's
# NLLS fits of the Gaussian data at SNR 100, EQUIP's MK (`derived`) and DIPY's (mk()) against the
# mean of K(n) = V(n)/D(n)² over the sphere: Gauss–Legendre in cos θ, equal steps in φ. MK is
# that mean by definition, and at 40 nodes the quadrature gives it to rounding (80 give the same).
#
#   julia --project=bench bench/validation/dti_dki/mk_quadrature.jl OUTDIR [NODES]
#
# OUTDIR: the folder compare.jl read; NODES: 40 unless given. The first 40 voxels of each tissue's
# first orientation (about a minute).
include(joinpath(@__DIR__, "cases.jl"))
using Printf, Statistics

# Gauss–Legendre nodes and weights on [−1, 1] (Golub & Welsch, Math Comp 1969;23:221): the
# eigenvalues of the Jacobi matrix, and twice the squares of its eigenvectors' first components
function gausslegendre(n)
    β = [k / sqrt(4k^2 - 1) for k in 1:(n - 1)]
    E = eigen(SymTridiagonal(zeros(n), β))
    return E.values, 2 .* E.vectors[1, :] .^ 2
end

# The sphere's directions and weights: n nodes in cos θ, 2n equal steps in φ, the weights summing
# to 1 (so that the weighted sum is the mean over the sphere)
function spheregrid(n)
    u, wu = gausslegendre(n)
    φ = 2π .* (0:(2n - 1)) ./ 2n
    dirs = [[sqrt(1 - ui^2) * cos(φj), sqrt(1 - ui^2) * sin(φj), ui] for ui in u, φj in φ]
    weights = [wi / 4n for wi in wu, _ in φ]
    return vec(dirs), vec(weights)
end

# V(n) = Σ Vᵢⱼₖₗ nᵢnⱼnₖnₗ over all 81 index orders: each of V's 15 distinct elements (named by its
# indices: V1112, ...) times the number of orders of its indices
function vdirectional(θ, n)
    total = 0.0
    for name in VNAMES
        idx = [parse(Int, c) for c in string(name)[2:5]]
        orders = factorial(4) ÷ prod(factorial(count(==(i), idx)) for i in unique(idx))
        total += orders * θ[name] * prod(n[idx])
    end
    return total
end

# MK as the sphere's mean of K(n) = V(n)/D(n)²
function mkquadrature(θ, dirs, weights)
    D = [θ.Dxx θ.Dxy θ.Dxz; θ.Dxy θ.Dyy θ.Dyz; θ.Dxz θ.Dyz θ.Dzz]
    return sum(w * vdirectional(θ, n) / (n' * D * n)^2 for (n, w) in zip(dirs, weights))
end

out = ARGS[1]
nodes = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 40
dirs, weights = spheregrid(nodes)
m, list = model(:dki), cases(:dki)
P = keys(parameters(m))

# fit_dipy.py's columns: the parameters, MD, FA, AD, RD, MK, AK, RK, MKT, the least eigenvalue
columns = (P..., :MD, :FA, :AD, :RD, :MK, :AK, :RK, :MKT, :λmin)
fits = reshape(reinterpret(Float64, read(joinpath(out, "dipy_dki_gaussian_NLLS.f64"))), :,
               length(columns))
mkcol = findfirst(==(:MK), columns)

for tissue in (:wm, :crossing, :gm)
    case = first(filter(c -> c.tissue == tissue && c.snr == 100, list))
    equip, dipy, exact = Float64[], Float64[], Float64[]
    for v in case.voxels[1:40]
        θ = NamedTuple{P}(Tuple(fits[v, 1:length(P)]))
        push!(equip, derived(m, θ).MK)
        push!(dipy, fits[v, mkcol])
        push!(exact, mkquadrature(θ, dirs, weights))
    end
    @printf("%-8s SNR 100: |EQUIP − DIPY| median %.1e, largest %.1e; from the mean of K(n), \
             EQUIP %.1e, DIPY %.1e\n", tissue, median(abs.(equip .- dipy)),
            maximum(abs.(equip .- dipy)), maximum(abs.(equip .- exact)),
            maximum(abs.(dipy .- exact)))
end
