# The cases of DTI's and DKI's stage 2 against DIPY (docs/validation.md, "DTI and DKI against
# DIPY"): the protocols, the tissues, their orientations and the noise. Included by simulate.jl
# and compare.jl, so both see the same truth.
using EQUIP, StaticArrays, LinearAlgebra, Random

const S0 = 1000.0
const SNRS = (20, 50, 100)                    # at b = 0: σ = S0/SNR
const NDRAWS = 2000                           # noisy voxels per case
const MIN_SIGNAL = 1e-4                       # DIPY raises values below to it (MIN_POSITIVE_SIGNAL)
const VNAMES = (:V1111, :V2222, :V3333, :V1112, :V1113, :V1222, :V2223, :V1333, :V2333, :V1122,
                :V1133, :V2233, :V1123, :V1223, :V1233)

# 6 images at b = 0, then the same 30 directions on each shell (s/mm²)
function protocol(shells)
    g = uniformdirections(30)
    b = [fill(0.0, 6); reduce(vcat, [fill(s, 30) for s in shells])]
    bvec = reduce(hcat, [fill(SVector(0.0, 0.0, 0.0), 6); reduce(vcat, [g for _ in shells])])
    return b, bvec
end

const PROTOCOLS = (dti = protocol((1000.0,)), dki = protocol((1000.0, 2000.0)))
model(name) = (name === :dti ? DTI : DKI)(; diffusionencoding(PROTOCOLS[name]...)...)

# The tissues as Gaussian compartments (fraction, D in mm²/s), the fibre along x. DTI is given
# their mean D; DKI their mean D and V, the compartments' variance (below).
const D_INTRA = Diagonal([1.2, 0.2, 0.2]) * 1e-3
const D_EXTRA = Diagonal([2.4, 0.8, 0.8]) * 1e-3
const SWAP_XY = [0 1 0; 1 0 0; 0 0 1]         # the second fibre, along y
const FIBRE = [(0.6, D_INTRA), (0.4, D_EXTRA)]
const TISSUES = (
    wm = FIBRE,
    crossing = [[(0.6f, D) for (f, D) in FIBRE];
                [(0.4f, SWAP_XY * D * SWAP_XY') for (f, D) in FIBRE]],     # 60/40, at 90°
    gm = [(0.4, Diagonal([0.3, 0.25, 0.2]) * 1e-3), (0.6, Diagonal([1.3, 1.2, 1.1]) * 1e-3)],
    csf = [(1.0, Diagonal([3.0, 3.0, 3.0]) * 1e-3)],
)

# A rotation drawn uniformly: from a random unit quaternion (w, x, y, z)
function randomrotation(rng)
    w, x, y, z = normalize(randn(rng, 4))
    return [1-2(y^2+z^2) 2(x*y-w*z)     2(x*z+w*y)
            2(x*y+w*z)   1-2(x^2+z^2)   2(y*z-w*x)
            2(x*z-w*y)   2(y*z+w*x)     1-2(x^2+y^2)]
end

# Dᵢⱼ·Dₖₗ + Dᵢₖ·Dⱼₗ + Dᵢₗ·Dⱼₖ: a Gaussian compartment's fourth moment, over b²
_moment(D, i, j, k, l) = D[i, j] * D[k, l] + D[i, k] * D[j, l] + D[i, l] * D[j, k]

# A tissue's parameters, rotated by R: D = Σ f·D_c and, for DKI,
#   V_ijkl = Σ f·moment(D_c) − moment(D)       (3·Var along one direction; V = MD²·W)
function truth(name, tissue, R)
    comps = [(f, R * D * R') for (f, D) in TISSUES[tissue]]
    D = sum(f * Dc for (f, Dc) in comps)
    θ = (S0 = S0, Dxx = D[1, 1], Dyy = D[2, 2], Dzz = D[3, 3], Dxy = D[1, 2], Dxz = D[1, 3],
         Dyz = D[2, 3])
    name === :dti && return θ
    V(v) = let (i, j, k, l) = parse.(Int, collect(string(v)[2:5]))
        sum(f * _moment(Dc, i, j, k, l) for (f, Dc) in comps) - _moment(D, i, j, k, l)
    end
    return merge(θ, NamedTuple{VNAMES}(map(V, VNAMES)))
end

# Every case, in the order of the data's voxels: each tissue at three orientations (CSF at one),
# each SNR, NDRAWS voxels; the same orientations for DTI and DKI
function cases(name)
    rng = Xoshiro(20261220)
    list = NamedTuple[]
    for tissue in keys(TISSUES), o in 1:(tissue === :csf ? 1 : 3)
        R = randomrotation(rng)
        θ = truth(name, tissue, R)
        if name === :dki            # the model's own signal, decreasing from b = 1000 to 2000
            S = signal(model(:dki), θ)
            all(S[37:66] .< S[7:36]) || error("$tissue: DKI's signal rises with b")
        end
        for snr in SNRS
            first = length(list) * NDRAWS + 1
            push!(list, (; tissue, orientation = o, snr, σ = S0 / snr, θ,
                         voxels = first:first+NDRAWS-1))
        end
    end
    return list
end
