# =================================================================================================
# Built-in models
#
# Units: all times in SECONDS (TE, TI, TD, TR) and rates in 1/s. The default starting values
# below assume this (e.g. T1 starts at 1 s). Flip angles are in degrees; b-values in s/mm², so
# the ADC is in mm²/s.
#
# The parameter that scales the whole signal (S0, M0, M0f) holds everything the model does not
# compute: proton density, receive gain and coil sensitivity, and any weighting that is the same
# in every image (T2* to a fixed echo time in a gradient echo, T1 recovery at a fixed TR in a T2
# decay). Each model's header names the weightings it folds in.
#
# Default starting values are mostly fixed numbers. The parameter that scales the whole signal
# (S0, M0, M0f) is declared `Free(start = :scale)` and starts, voxel by voxel, at the
# least-squares scale given the other starting values, so raw data (values in the hundreds or
# thousands) need no normalization. A few start from the data: T2Decay's T2, DTI and DKI
# (`:loglinear`, a log-linear fit) and the inversion-recovery T1 (`BestOf` 30 values). Override
# any start in the call, e.g. `T1 = Free(start = 0.8)` (a number or a per-voxel map).
#
# A model is written one of two ways:
#
# - With @mrimodel (macro.jl), when its signal is one equation per observation: the relaxometry
#   models, the diffusion models without directions (ADCDecay, ADCKurtosis, IVIM, SMT), and
#   StickZeppelin, StickZeppelinBall and BallStick, their fiber's direction a `@hoist` line
#   (computed once for all observations). The definition gives the acquisition, the options, each
#   parameter with its default role, and the signal of one observation; the macro writes the
#   struct, the keyword constructor, `parameters` and `signal!`'s loop; one number given for an
#   acquisition field (`T1MFA(FA = [...], TR = 0.015)`) is repeated once per observation when the
#   model is made. The hooks (`relabel`, ...) are methods after it.
# - By hand, when the signal shares work across observations (QMTSIR's exchange rates, computed
#   once per voxel, as in the other MT models), or needs what the macro does not write, or as a
#   pair (DTI and DKI: DKI's signal is DTI's plus the kurtosis term, on the tensor weights they
#   share; with the macro, DKI's fits were slower):
#
#   1. @kwdef struct    fields = the acquisition (one value per observation) and options.
#                       `@kwdef` gives the keyword constructor, e.g. `QMTSIR(TI = ..., TD = ...)`.
#                       Each vector field gets its own type parameter (A, B, ...), so a field can
#                       be any kind of vector (Vector, range, ...) and Julia still knows its
#                       exact type. `init` converts them to plain float vectors for fitting.
#   2. inner constructor (optional, inside the struct) lets one number stand for every
#                       observation, e.g. one TD: `TI, TD = _fillacq((TI, TD))` (interface.jl),
#                       then `new{...}(...)`, as QMTSIR's.
#   3. parameters(m)    every parameter with its default role.
#   4. signal!(out, m, p)
#                       unpack the model and the parameters by name, then loop over observations
#                       with `@inbounds for j in eachindex(out, <every per-observation field>)`:
#                       eachindex checks once that the lengths match, so @inbounds is safe.
# =================================================================================================

const _TMIN = 1e-6    # lower bound for time constants, so that t/T stays finite

# Default bounds for T2 (and T2*) and R2 in the T2 models (T2Decay, T2DecayOffset, T2BiexpDecay,
# and their R2 forms): T2 ≤ 2.5 s, above the longest in tissue (CSF, about 2 s), and
# R2 ≥ 1/2.5 s = 0.4 s⁻¹, so the two forms of a model give the same answer on the same data.
# Data that do not decay are best fitted by T2 → ∞ (R2 = 0): such voxels end on the bound, where
# `onbound` flags them, instead of running off. Widen it in a call:
# `fit(m, data; T2 = Free(upper = 10))`, `fit(m, data; R2 = Free(lower = 0))`.
const _T2MAX = 2.5
const _R2MIN = 1 / _T2MAX

# The same for T1 and R1 in the T1 models (T1IR, T1IRTD, T1SR, T1MFA and their R1 forms):
# T1 ≤ 5 s, above CSF's (4.1 s at 3 T, `TISSUES.CSF`), and R1 ≥ 1/5 s = 0.2 s⁻¹. With TIs much
# shorter than T1 the recovery is almost a straight line, fitted as well by any longer T1: such
# voxels end on the bound. Widen it in a call: `T1 = Free(upper = 10)`, `R1 = Free(lower = 0)`.
const _T1MAX = 5.0
const _R1MIN = 1 / _T1MAX

# Two upper bounds for diffusivities, in mm²/s for b in s/mm² (a .bval file's unit); with b in
# other units, or to remove one: `fit(m, data; ADC = Free(upper = Inf))`, `Dxx = Free(upper = Inf)`.
#
# `_DFREE`, for the intrinsic diffusivity of a compartment in tissue (the SMT models' and the
# stick–zeppelin models' D_ax, NODDI's D∥ when estimated): 3.05e-3, free water's diffusivity at
# 37 °C (Mills, J Phys Chem 1973;77:685), a physical limit, as Kaden et al., NeuroImage
# 2016;139:346, bound their D_ax: diffusion along an axon is not faster than in free water.
#
# `_DMAX`, for the apparent diffusivities (ADCDecay's and ADCKurtosis's ADC, IVIM's D, DTI's and
# DKI's diagonal elements, BallStick's d, free water's Diso when estimated): 4e-3, above free
# water's, since what speeds the decay (perfusion, CSF pulsation, motion, b-values slightly off,
# noise) can take an apparent diffusivity past it; a guard against runaway fits, which no tissue
# or CSF reaches. Where the signal falls to the noise (CSF at high b), any larger diffusivity fits
# the data as well, and a fit to the Rician mean can run away without it; least-squares fits in
# tissue are unchanged by it (measured: docs/design.md, the tier 2 plan, step 0). Such voxels end
# on the bound, where `onbound` flags them.
const _DFREE = 3.05e-3
const _DMAX = 4e-3

# Time-constant and rate versions (T1IR and R1IR, T2Decay and R2Decay, ...): each written with
# @mrimodel, its signal for one observation in its own quantity (T1 or R1, T2 or R2), so each
# reads as its equation; each has its own `parameters` (names, bounds, starts) and docstring
# (docs/decisions.md).

# n values from a to b, evenly spaced on a log scale (for grids of starting values).
_loggrid(a, b, n) = exp.(range(log(a), log(b); length = n))

# A grid of T1 values for starting values, spanning the inversion (or delay) times t: from a
# fifth of the shortest positive time to five times the longest, 30 values.
function _t1grid(t)
    tmin = minimum(x -> x > 0 ? float(x) : Inf, t)
    tmax = float(maximum(t))
    isfinite(tmin) || (tmin = tmax / 100)                  # all times 0: a nominal range
    return _loggrid(tmin / 5, 5 * tmax, 30)
end

# Grouped by area, one file per model (or per family of closely related models). Names put the
# quantity first, then the method: T1IR, T1MFA, T2Decay, QMTSIR, ...
include("relaxometry/t1_ir.jl")         # T1IR, R1IR, T1IRTD, R1IRTD: inversion recovery
include("relaxometry/t1_sr.jl")         # T1SR, R1SR: saturation recovery
include("relaxometry/t1_mfa.jl")        # T1MFA, R1MFA: multiple flip angles (spoiled gradient echo)
include("relaxometry/t2_decay.jl")      # T2Decay, R2Decay and their offset versions
include("relaxometry/t2_biexp_decay.jl")  # T2BiexpDecay, R2BiexpDecay: two T2 components
include("diffusion/directions.jl")      # checkencoding, fiberdirection, uniformdirections
include("diffusion/compartments.jl")    # the compartments: iso, stick, zeppelin and their view
                                        # powder (exported), for the diffusion models below
include("diffusion/dispersion.jl")      # their dispersed views: watson, bingham (signal averaged
                                        # over a distribution of directions), tensoraverage; NODDI's
                                        # integrals
include("diffusion/adc_decay.jl")       # ADCDecay
include("diffusion/adc_kurtosis.jl")    # ADCKurtosis: diffusion with kurtosis, one direction
include("diffusion/dti.jl")             # DTI: the diffusion tensor, an image per gradient direction
include("diffusion/dki.jl")             # DKI: diffusion kurtosis (V = MD²·W), MK, AK, RK as DIPY's
include("diffusion/smt.jl")             # SMT, SMTFreeWater, SMTT2: the spherical mean technique;
                                        #   sphericalmean
include("diffusion/multicompartment.jl") # StickZeppelin, StickZeppelinBall, BallStick: compartments
                                         #   along a direction, every image
include("diffusion/noddi.jl")           # WatsonNODDI, BinghamNODDI: sticks and a zeppelin dispersed
                                        #   (Watson, Bingham), a ball
include("diffusion/ivim.jl")            # IVIM: perfusion and diffusion, the segmented start
include("magnetizationtransfer/rf.jl")              # lineshapes, RF pulses, saturation (γH,
                                                    #   saturationrate, Sm) and inversion (Sf),
                                                    #   Graham's rate
include("magnetizationtransfer/blochmcconnell.jl")  # the two-pool equations and their solutions:
                                                    #   the pulsed models' operators
include("magnetizationtransfer/sir.jl")             # QMTSIR, QMTSIREqualR1: selective inversion
                                                    #   recovery
include("magnetizationtransfer/cw.jl")              # QMTCW: two pools under CW saturation; the
                                                    #   family's parameters
include("magnetizationtransfer/pulsedmt.jl")        # pulsed MT: its two sequences; what the
                                                    #   interleaved models share
include("magnetizationtransfer/yarnykh.jl")         # QMTYarnykh: interleaved pulsed MT, Yarnykh's
include("magnetizationtransfer/ramani.jl")          # QMTRamani: Ramani's (CW at the MT pulses'
                                                    #   mean power)
include("magnetizationtransfer/sledpike.jl")        # QMTSledPike: Sled & Pike's (Sf, and the
                                                    #   rectangle over the FWHM)
include("magnetizationtransfer/mamt.jl")            # QMTMAMT: the pulses played (MAMT);
                                                    #   mamtsegments
include("magnetizationtransfer/derived.jl")         # what the MT models derive: MPF, SIR's Sm
include("magnetizationtransfer/mtr.jl")             # MTR, calculated from images (not a model);
                                                    #   its B1 corrections
include("magnetizationtransfer/mtsat.jl")           # MTsat, calculated from three FLASH images;
                                                    #   its B1 correction's C
