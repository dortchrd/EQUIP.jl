# =================================================================================================
# SMT: the spherical mean technique, two compartments (Kaden et al., NeuroImage 2016;139:346), in
# the form used for multiple sclerosis imaging by Devan et al., Magn Reson Imaging 2020;74:56
# (its protocols and tissue values are below)
#
# Averaging the diffusion-weighted signal over the gradient directions of a shell (its spherical
# mean) removes the fiber orientation distribution: crossing, dispersion and undulation drop out,
# and what is left depends on the diffusion within one fiber and around it. Per shell b
# (Devan 2020, section 2.1):
#
#   S̄(b)  = v_ax·S̄_ax + (1 − v_ax)·S̄_ex
#   S̄_ax  = S0·√π·erf(√(b·D_ax)) / (2√(b·D_ax))                   intra-axonal: sticks (D⊥,in = 0)
#   S̄_ex  = S0·exp(−b·D⊥,ex)·√π·erf(√(b·(D_ax − D⊥,ex))) / (2√(b·(D_ax − D⊥,ex)))
#                                                                  extra-axonal: a zeppelin
#   D⊥,ex = (1 − v_ax)·D_ax                                        the tortuosity limit
#
# The intra- and extra-axonal parallel diffusivities are the same, D_ax. So the parameters are
# S0, v_ax (the apparent axonal volume fraction) and D_ax. The compartments are EQUIP's
# (compartments.jl): `stick(b, D_ax, powder)` is S̄_ax/S0, `zeppelin(b, D_ax, D⊥,ex, powder)` is
# S̄_ex/S0 (its anisotropy D_ax − D⊥,ex = v_ax·D_ax, never negative for v_ax and D_ax in their
# bounds). D_ax is at most free water's diffusivity at 37 °C, 3.05e-3 mm²/s (`_DFREE`,
# builtin.jl), as Kaden 2016 bounds it: diffusion along an axon is not faster than in free water.
#
# Assumptions (Kaden 2016; the biases from Devan 2020's simulations):
# - sticks: no diffusion across the axons, since clinical gradients cannot detect their
#   diameters. v_ax is accurate for mean axon diameters of 2.6 to 4.5 µm; at 1.5 µm it is 16%
#   too high (extra-axonal water restricted almost to zero across the axons is taken for axons),
#   at 5.5 µm 15% too low;
# - one parallel diffusivity, D_ax, inside and outside the axons;
# - the tortuosity limit, a first-order approximation for randomly placed parallel cylinders: at
#   high fiber density it breaks down, and v_ax is too high;
# - enough directions in each shell for their mean to be the spherical mean;
# - two compartments, no free water: CSF or oedema lowers v_ax and pulls D_ax towards free
#   water's diffusivity (SMTFreeWater adds it);
# - one echo time: v_ax is the axons' fraction of the signal at that TE, T2-weighted (SMTT2 fits
#   a T2 per compartment), and myelin water, whose T2 is far shorter than the TE, is not seen.
#   The rest of the T2 weighting, and the proton density, go in S0.
#
# Written with @mrimodel (macro.jl): each model's signal for one shell, and its parameters.
#
# The spherical means come from the data first: `sphericalmean` (after the models) averages the
# volumes of each shell (b-values within 100 s/mm² of each other are one shell, as in Devan
# 2020), and the model is fitted to one value per shell. A shell's mean over N directions has
# noise σ/√N: give `averages = directions` to crlb and montecarlo. (A mean of magnitude images
# keeps the Rician floor: in montecarlo, `averaging = :magnitude`.) It serves any model of
# direction-averaged data (ADCKurtosis on such data, a model of `powder` compartments), and stays
# here beside its main user. The protocols are at the end.
# =================================================================================================

"""
    SMT(; b)

The spherical mean technique, two compartments (Kaden et al., NeuroImage 2016), as used for
multiple sclerosis imaging by Devan et al. (Magn Reson Imaging 2020;74:56): the spherical mean
of the diffusion signal in a shell, from sticks (intra-axonal, no radial diffusion) and a
zeppelin around them (extra-axonal), with the same parallel diffusivity D_ax and the
extra-axonal radial diffusivity from the tortuosity limit, D⊥,ex = (1 − v_ax)·D_ax:

    S̄(b)    = S0·[v_ax·S̄_ax(b) + (1 − v_ax)·S̄_ex(b)]
    S̄_ax(b) = √π·erf(√(b·D_ax)) / (2√(b·D_ax))                                   (sticks)
    S̄_ex(b) = exp(−b·D⊥,ex)·√π·erf(√(b·(D_ax − D⊥,ex))) / (2√(b·(D_ax − D⊥,ex)))   (zeppelin)

In the code these are `stick(b, Dax, powder)` and `zeppelin(b, Dax, Dperp, powder)`, EQUIP's
compartments. The fibers' orientations (crossing, dispersion, undulation) drop out of the
spherical mean.

- acquisition: `b` (s/mm²), one per shell: the data are the shells' spherical means
  ([`sphericalmean`](@ref)); a shell at b = 0 gives S0 directly
- free by default: `S0`, `vax` (the apparent axonal volume fraction, 0 to 1), `Dax` (mm²/s,
  0 to 3.05e-3: no faster than free water at body temperature, as Kaden et al. bound it)

Protocols: [`SMT_PROTOCOLS`](@ref) (Devan 2020, Table 2); tissue values: `SMT_NWM`, `SMT_NAWM`,
`SMT_T2lesion`, `SMT_cBH` in [`TISSUES`](@ref) (Table 1).

```julia
using EQUIP: sphericalmean   # public, not exported

means, b, directions = sphericalmean(dwi, bvals)            # one value per shell
res = fit(SMT(b = b), means; mask)
crlb(SMT(b = b), nominal(SMT(b = b), :SMT_cBH); snr = 20, averages = directions)
```
"""
@mrimodel function SMT(b; S0 = Free(start = :scale, lower = 0),
                          vax = Free(start = 0.5, lower = 0, upper = 1),
                          Dax = Free(start = 2.0e-3, lower = 0, upper = _DFREE))   # mm²/s
    Dperp = (1 - vax) * Dax                       # extra-axonal radial diffusivity (tortuosity)
    Sax = stick(b, Dax, powder)                   # intra-axonal (sticks)
    Sex = zeppelin(b, Dax, Dperp, powder)         # extra-axonal (a zeppelin)
    return S0 * (vax * Sax + (1 - vax) * Sex)
end

# --- With free water: SMTFreeWater ---------------------------------------------------------------
"""
    SMTFreeWater(; b)

[`SMT`](@ref) with a third compartment: free water (CSF, or oedema from inflammation), isotropic
with diffusivity `Diso`, as NODDI's (Zhang et al., NeuroImage 2012;61:1000). Free water was the
largest confound of SMT in Devan et al. 2020 (Fig. 4: with the two-compartment model, v_ax falls and
D_ax rises towards free water's as its fraction grows):

    S̄(b) = S0·[(1 − viso)·(v_ax·S̄_ax + (1 − v_ax)·S̄_ex) + viso·exp(−b·Diso)]

with S̄_ax and S̄_ex as in `SMT` (sticks, and a zeppelin with the tortuosity limit).

- acquisition: `b` (s/mm²), one per shell, as for `SMT`
- free by default: `S0`, `vax` (the intra-axonal fraction of the tissue, without the free water:
  Devan's "relative intra-axonal volume fraction"; the axons' share of the voxel is
  (1 − viso)·vax), `Dax` (mm²/s), `viso` (free water's fraction of the signal, 0 to 1, as NODDI's)
- fixed: `Diso`, 3.0e-3 mm²/s (free water at body temperature); `Diso = Free()` estimates it

Free water makes the fit much less precise: for v_ax 0.45, D_ax 1.8e-3 mm²/s, 20% free water,
b-values 0–4500 s/mm² in 6 shells, at SNR 50 per shell mean, crlb predicts an SD of 0.10 in vax
and 0.29 in viso (SNR 500: 0.01 and 0.03; low b-values, 100–300, help viso a little). Check a
protocol with `crlb` before relying on viso.
"""
@mrimodel function SMTFreeWater(b; S0 = Free(start = :scale, lower = 0),
                                   vax = Free(start = 0.5, lower = 0, upper = 1),
                                   Dax = Free(start = 2.0e-3, lower = 0, upper = _DFREE),  # mm²/s
                                   viso = Free(start = 0.1, lower = 0, upper = 1),
                                   Diso = Fixed(3.0e-3; lower = 0, upper = _DMAX))   # as ADC's
    Dperp = (1 - vax) * Dax                       # tortuosity
    Sax = stick(b, Dax, powder)                   # intra-axonal (sticks)
    Sex = zeppelin(b, Dax, Dperp, powder)         # extra-axonal (a zeppelin)
    Siso = iso(b, Diso)                           # free water (isotropic)
    return S0 * ((1 - viso) * (vax * Sax + (1 - vax) * Sex) + viso * Siso)
end

# --- With a T2 per compartment: SMTT2 ------------------------------------------------------------
"""
    SMTT2(; b, TE)

[`SMT`](@ref) with a T2 for each compartment, for spherical means at several echo times
(TE-dependent diffusion imaging: Veraart et al., NeuroImage 2018;182:360 (TEdDI); McKinnon & Jensen,
Magn Reson Med 2019;81:2985, who measured a longer T2 inside axons than outside in healthy white
matter):

    S̄(b, TE) = S0·[v_ax·exp(−TE/T2ax)·S̄_ax(b) + (1 − v_ax)·exp(−TE/T2ex)·S̄_ex(b)]

with S̄_ax and S̄_ex as in `SMT`. `vax` is then the volume (water) fraction itself, and the
tortuosity limit uses it. At one TE, SMT's fraction is T2-weighted instead, and not exactly the
T2-weighted signal fraction vax·E_ax / (vax·E_ax + (1 − vax)·E_ex), E = exp(−TE/T2), since its
tortuosity limit then uses that fraction too: for vax = 0.45, T2 90 ms inside and 50 ms outside,
TE 80 ms, SMT gives 0.66, the T2-weighted fraction is 0.62. Veraart et al. showed that including
the compartments' T2s also removes the coupling between the fraction and D_ax.

- acquisition: `b` (s/mm²) and `TE` (s), one pair per observation (one shell at one echo time:
  [`sphericalmean`](@ref)`(data, b; TE)`); at least two echo times, to tell the T2s apart
- free by default: `S0` (the signal at b = 0 and TE = 0), `vax`, `Dax` (mm²/s), `T2ax`, `T2ex`
  (s, up to 1 s: white matter's compartments are far below; without the bound, a poorly
  determined fit at SNR 50 can wander to hundreds of seconds)

The T2s need a protocol made for them: with 3 echo times from 70 to 130 ms and 4 b-values, at
SNR 50 per shell mean, crlb predicts an SD of 47% in T2ax and 0.48 in vax (SNR 500: 5% and 0.05).
`ProtocolDesign` finds better ones.
"""
@mrimodel function SMTT2(b, TE; S0 = Free(start = :scale, lower = 0),
                                vax = Free(start = 0.5, lower = 0, upper = 1),
                                Dax = Free(start = 2.0e-3, lower = 0, upper = _DFREE),   # mm²/s
                                T2ax = Free(start = 0.08, lower = _TMIN, upper = 1),      # s
                                T2ex = Free(start = 0.05, lower = _TMIN, upper = 1))      # s
    Dperp = (1 - vax) * Dax                       # tortuosity
    Sax = exp(-TE / T2ax) * stick(b, Dax, powder)             # exp(−TE/T2ax)·S̄_ax
    Sex = exp(-TE / T2ex) * zeppelin(b, Dax, Dperp, powder)   # exp(−TE/T2ex)·S̄_ex
    return S0 * (vax * Sax + (1 - vax) * Sex)
end

# --- The data's spherical means: sphericalmean ---------------------------------------------------
"""
    sphericalmean(data, b; TE = nothing, tol = 100) -> (; means, b, directions, TE)

The spherical mean of diffusion-weighted data: the volumes of each shell averaged, the input of
[`SMT`](@ref) and its variants. `data` has the volumes along its last dimension (any number of
dimensions before, as for `fit`), `b` one b-value per volume (s/mm², e.g. from the `.bval` file:
`info.found[:b]` after [`readdata`](@ref)). Volumes whose b-values are within `tol` of the lowest
b-value of their shell form one shell (Devan 2020: within 100 s/mm²); b = 0 volumes are a shell
too. With `TE` (s, one per volume: data at several echo times, for [`SMTT2`](@ref)), a shell is
one echo time and one b-value: the volumes are grouped by TE first (TEs within 1 ms are one).

Returns a named tuple, in order: the means (the volumes replaced by one value per shell, by
increasing TE, then b), each shell's b (the mean of its volumes' b-values), its number of
volumes (`directions`: the `averages` for crlb and montecarlo, since a shell's mean has noise
σ/√N, and the fit's `weights`), and each shell's TE (`nothing` without `TE`). The first three
can be taken by position, `means, b, directions = sphericalmean(data, b)`.

```julia
using EQUIP: sphericalmean   # public, not exported

data, info = readdata("dwi.nii.gz"; bval = "dwi.bval", bvec = "dwi.bvec")
means, b, directions = sphericalmean(data, info.found[:b])   # one value per shell
res = fit(SMT(b = b), means; mask)
```
"""
function sphericalmean(data::AbstractArray{<:Real}, b::AbstractVector{<:Real};
                       TE::Union{Nothing,AbstractVector{<:Real}} = nothing, tol::Real = 100)
    N = size(data, ndims(data))
    length(b) == N || throw(DimensionMismatch("sphericalmean: $(length(b)) b-values for $N " *
                                              "volumes (the last dimension of the data)"))
    if TE !== nothing && length(TE) != N
        throw(DimensionMismatch("sphericalmean: $(length(TE)) echo times for $N volumes"))
    end

    # The volumes' groups: by echo time first (TEs within 1 ms are one; one group without TE),
    # then the b-value shells within each.
    tegroups = TE === nothing ? [collect(1:N)] : _groups(TE, 1e-3, 1:N)
    groups = reduce(vcat, [_groups(b, tol, g) for g in tegroups])
    shells = [mean(b[g]) for g in groups]
    directions = length.(groups)
    tes = TE === nothing ? nothing : [mean(TE[g]) for g in groups]

    # Each voxel's mean over each shell's volumes.
    T = float(eltype(data))
    flat = reshape(data, :, N)                                  # voxels × volumes
    means = Matrix{T}(undef, size(flat, 1), length(groups))     # voxels × shells
    for (s, g) in enumerate(groups)
        means[:, s] .= vec(mean(view(flat, :, g); dims = 2))
    end
    return (means = reshape(means, size(data)[1:end-1]..., length(groups)), b = shells,
            directions = directions, TE = tes)
end

# The indices `idx` grouped by their values x[idx], in increasing order: a new group where a
# value is more than `tol` above its group's lowest (not the previous value's, so b-values that
# drift slowly do not chain into one shell). With tol = 100:
#
#   x = [0, 1000, 5, 2000, 995, 1990]  →  sorted 0, 5 | 995, 1000 | 1990, 2000
#                                      →  groups [[1, 3], [5, 2], [6, 4]]
function _groups(x, tol, idx)
    groups = Vector{Int}[]
    for k in idx[sortperm(x[idx])]
        if isempty(groups) || x[k] - x[first(groups[end])] > tol
            push!(groups, [k])
        else
            push!(groups[end], k)
        end
    end
    return groups
end

# --- The protocols: SMT_PROTOCOLS ----------------------------------------------------------------
"""
    SMT_PROTOCOLS

The five SMT protocols compared by Devan et al., Magn Reson Imaging 2020;74:56, Table 2, each
about 100 acquisitions: `b` (s/mm², one per shell) and `directions` (gradient directions in
each shell). `A` and `B` were optimized there (`A`, 10 shells of 10 directions, shells within
100 s/mm² merged; `B`, 9 with one fixed at b = 0); `C` is NODDI's optimized protocol (Zhang et
al., NeuroImage 2012;61:1000), `D` the protocol of their earlier MS studies, `E` the original SMT
protocol of Kaden et al. 2016, shortened to the same scan time.

```julia
P = SMT_PROTOCOLS.A
m = SMT(b = P.b)
crlb(m, nominal(m, :SMT_cBH); snr = 20, averages = P.directions)   # SNR of one direction
```
"""
const SMT_PROTOCOLS = (
    A = (b = [430.0, 990.0, 4230.0], directions = [10, 10, 80]),
    B = (b = [0.0, 530.0, 3790.0], directions = [10, 10, 80]),
    C = (b = [0.0, 711.0, 2855.0], directions = [10, 32, 64]),
    D = (b = [0.0, 1000.0, 2500.0], directions = [10, 45, 45]),
    E = (b = [0.0, 1000.0, 2000.0, 3000.0], directions = [4, 32, 32, 32]),
)
