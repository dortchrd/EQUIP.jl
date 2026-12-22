# The cases of SIR qMT's stage 2 against qMRLab (docs/validation.md, "Stage 2: the design" and
# "SIR qMT against qMRLab"): the protocols, the fits, the tissues and the noise. Included by
# simulate.jl and compare.jl, so both see the same truth.
using EQUIP

const SNRS = (100, 200)                       # at equilibrium, low and typical: σ = M0f/SNR
const NDRAWS = 2000                           # noisy voxels per case
const TISSUES = (:SIR_WM_II, :SIR_GM, :SIR_lesion)     # Dortch et al. 2018, Table 1
const KMF = 12.5                              # s⁻¹: QMTSIR's kmf, where it is fixed

# The two fits. sir4: the lab's 4-point scheme (Dortch et al. 2018, Table 2), kmf fixed, as it
# was designed for. sir16: 15 TIs from 10 ms to 2 s, log-spaced, and 10 s, TD 2.5 s, kmf
# estimated. Both with QMTSIR's other defaults: Sm = 0.83, R1m = R1f.
const FITS = (sir4 = (protocol = SIR_4POINT, changes = (;)),
              sir16 = (protocol = SIR_16POINT, changes = (kmf = Free(),)))
model(name, M = QMTSIR) = M(; FITS[name].protocol...)
changes(name) = FITS[name].changes

# A tissue's parameters for one fit's model (M0f = 1). Where kmf is fixed the data have the
# fixed value, so that they come from the model fitted: the fitting is tested, not the
# assumption.
function truth(name, tissue, M = QMTSIR)
    m = model(name, M)
    return haskey(changes(name), :kmf) ? nominal(m, tissue) : nominal(m, tissue; kmf = KMF)
end

# Every case, in the order of the data's voxels: each tissue, each SNR, NDRAWS voxels
function cases(name)
    list = NamedTuple[]
    for tissue in TISSUES, snr in SNRS
        first = length(list) * NDRAWS + 1
        σ = truth(name, tissue).M0f / snr
        push!(list, (; tissue, snr, σ, voxels = first:first+NDRAWS-1))
    end
    return list
end
