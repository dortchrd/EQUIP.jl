"""
    EQUIP

**E**stimation of **QU**antitative **I**maging **P**arameters: MRI signal models and fast
voxel-wise fitting, for quantitative maps (T1, T2, qMT, ...).

A model is three pieces (see [`MRIModel`](@ref)):

1. a struct: everything that is the same for every voxel, i.e. the acquisition (`TI`, `TD`,
   ...) and options (`magnitude`), e.g. `QMTSIR(TI = [...], TD = 2.5)`,
2. [`parameters`](@ref)`(m)`: every parameter with its default role, [`Free`](@ref) or
   [`Fixed`](@ref),
3. [`signal!`](@ref)`(out, m, p)`: the signal equation.

Main entry points:

- [`signal`](@ref)`(m, p)`: simulate one voxel's signal.
- [`fit`](@ref)`(m, y)`: fit one voxel (`y` a vector), or every voxel of a dataset (`y` a matrix
  or N-d array, observations last; threaded).
- [`init`](@ref)`(m; ...)` + [`fit!`](@ref)`(cache, y)`: a reusable cache, for your own loops.
- [`refit`](@ref)`(res, data; changes...)`: fit again from an earlier result, with changes.
"""
module EQUIP

# --- Dependencies --------------------------------------------------------------------------------
# `using X` makes X's exported names available here. `import X: f` lets us *add methods* to a
# function that another package owns. We do that for a few standard function names, so that our
# `fit` IS StatsBase's `fit` (and our `init` is SciML's `init`): loading those packages together
# then causes no name clash.
using LinearAlgebra                        # dot (inner's fallback), Diagonal, diag; cholesky
import LinearAlgebra: cond                 # cond(c): a crlb result's condition number
using StaticArrays                         # SVector / SMatrix: small fixed-size arrays on the stack
using ForwardDiff: Dual, value, partials   # dual numbers for automatic derivatives
import ForwardDiff                         # crlb: ForwardDiff.jacobian, ForwardDiff.hessian
using Statistics: mean, median, quantile, std, var, cov   # starts; summaries; compare;
                                                          # montecarlo; Ropele's slope
import Statistics: cor                     # cor(c), cor(mc): correlations of the estimates
using Random: AbstractRNG, randn, Xoshiro  # simulate: noise; montecarlo: one stream per seed
import Random                              # Random.default_rng()
import Optim                               # design: the polish, Optim's Nelder–Mead
using FastGaussQuadrature: gausslegendre, gausschebyshevt   # nodes, made once (numerics/)
import CommonSolve                         # owner of `init` (the SciML convention)
using CommonSolve: init
import StatsAPI: fit, fit!, nobs, fitted, residuals   # owner of these names (StatsBase, GLM, ...)
import StatsAPI: informationmatrix, vcov, stderror    # crlb and montecarlo results; fits
import StatsAPI: dof, dof_residual, rss, loglikelihood, aic, aicc, bic   # fit statistics
using SpecialFunctions: erf, erfi, besselix, dawson   # spherical means (erfi: D⊥ > D∥); Watson's
                                                      # mean cos² (dawson); the Bessel series are
                                                      # fitted to besselix (bessel.jl); loaded by
                                                      # ForwardDiff anyway
import IrrationalConstants                 # @irrational: γH, the proton's γ, a constant like π
import MRImages                            # data files: NIfTI with BIDS sidecars, MATLAB (MAT)
using MRImages: MRImage, readimage, writeimage, readvalues, readbvec, samegeometry, filestem,
                sidecarpath, writesidecar, writemat

# --- What users see ------------------------------------------------------------------------------
# `export`: the names for ordinary work, which `using EQUIP` brings into scope. `public`: tools
# needed now and then, documented and supported, called as `EQUIP.name` or brought in by name
# (`using EQUIP: stick, zeppelin`). Every other name is internal and may change; `?EQUIP.name`
# says so for it (CONTRIBUTING.md, "What users see").

# Models: the interface, the values and signals, a model in one step
export Free, Fixed, parameters, signal, nobs, derived
export @mrimodel, @hoist
public MRIModel, BestOf, defaults, resolve, signal!          # a model written by hand
public datastart, relabel, fromderived                       # the other optional hooks
public newmodel                                              # a model as a file

# The built-in models: relaxometry, diffusion, magnetization transfer; their protocols
export T1IR, R1IR, T1IRTD, R1IRTD, T1SR, R1SR, T1MFA, R1MFA
export T2Decay, R2Decay, T2DecayOffset, R2DecayOffset, T2BiexpDecay, R2BiexpDecay
export ADCDecay, ADCKurtosis, DTI, DKI, SMT, SMTFreeWater, SMTT2, SMT_PROTOCOLS
export StickZeppelin, StickZeppelinBall, BallStick, WatsonNODDI, BinghamNODDI, IVIM
export QMTSIR, QMTSIREqualR1, SIR_5POINT, SIR_4POINT, SIR_16POINT
export QMTYarnykh, QMTRamani, QMTMAMT, QMTSledPike, QMTCW
public mamtsegments

# Diffusion: a protocol's directions; the compartments and their views, to write a model with
export uniformdirections
public iso, stick, zeppelin, powder                                 # powder: the spherical mean
public watson, bingham, watsontensor, binghamtensor, tensoraverage  # the dispersed views
public inner                                                        # EQUIP's dot product
public fiberdirection                                               # ξ = inner(g[j], n)
public DiffusionDirections, checkencoding                           # a directional model's g
public sphericalmean

# Magnetization transfer: RF pulses; MTR and MTsat from images; lineshapes, saturation, inversion
export blockpulse, gaussianpulse, sincpulse, composite7tpulse
export mtr, b1correctedmtr                          # MTR (its errors: propagate); B1 corrections
export mtsat, b1correctedmtsat, mtsatcalibration    # MTsat from three FLASH images; B1 correction
public RFPulse
public lorentzian, gaussian, superlorentzian, superlorentzianextrapolated
public saturationrate, γH                           # W = π·ω1²·g(Δ); ω1 from B1 in µT
public inversionefficiency, saturationefficiency

# Fitting, and a fit's statistics
export fit, fitted, residuals, stderror, isconverged
public init, fit!, refit, LM                                 # repeated fits; the solver
public FitResult, FitStatus, onbound
public dof, dof_residual, rss, residualsd, loglikelihood, aic, aicc, bic
public informationmatrix, vcov                               # StatsAPI's names (fits and crlb's)

# Simulation, and a fit's errors: predicted (crlb), measured (montecarlo, compare)
export simulate, nominal, compare, Scenario, scenarios, crlb, montecarlo, propagate
public TISSUES, tissue, Comparison, Propagation
public crlb!, CRLBCache, CRLBResult, MonteCarloResult, Sweep
public noisecovariance, noisefree, bias, jacobian, hessian, biasgradient    # crlb's pieces
public sandwich, biasedcrlb
public ricianmean, ricianvar, ricianinformation, RicianMean, ricianbound    # Rician noise
public cond, cor, leakage, LeakageResult                                    # diagnostics

# Protocol design
export ProtocolDesign, design
public DesignResult

# Data in, maps out
export readdata, readmap, writemaps, writetable
export diffusionencoding                                  # .bval + .bvec: b, g (one per image)
export readimage, writeimage                              # (from MRImages)
public DataInfo, MRImage, readvalues, readbvec

# --- Source files, in layers ---------------------------------------------------------------------
# Each layer only uses the layers above it: numerics ← models ← fit, sim ← errors ← design (fit
# and sim each use models alone); io (data in, maps out) uses fit.

# numerics: the general tools the models use
include("numerics/duals.jl")           # _plain: a number's value through its dual numbers
include("numerics/inner.jl")           # inner: EQUIP's dot product, ordered and inlined
include("numerics/tables.jl")          # tables: quintic Hermite (one variable), Chebyshev (a few)
include("numerics/quadrature.jl")      # _gausslegendre01, _simpsonweight: quadrature rules
include("numerics/bessel.jl")          # _i01e: e^(−x)·I₀(x) and e^(−x)·I₁(x), Chebyshev series

# models: the interface every model implements, and the built-in models
include("models/interface.jl")         # MRIModel, Free, Fixed, parameters, signal!, signal, nobs
include("models/macro.jl")             # @mrimodel: a model from a function of one observation
include("models/template.jl")          # newmodel: a model file to edit, blank or from @mrimodel
include("models/builtin.jl")           # the built-in models, by area (relaxometry, diffusion, qmt)
include("models/rician.jl")            # Rician noise: mean, variance, information; RicianMean

# fit: from a model and data to fitted parameters
include("fit/levmar.jl")               # the solver for one voxel
include("fit/setup.jl")                # parameter roles + the keywords of a fit -> FitSpec
include("fit/result.jl")               # FitResult: what fit and fit! return
include("fit/starts.jl")               # each voxel's starting point: :data, BestOf, :scale
include("fit/loglinear.jl")            # ... and :loglinear, the weighted fit of ln y with ln S
include("fit/cache.jl")                # init -> FitCache: everything a voxel fit needs, made once
include("fit/voxel.jl")                # one voxel: fit!(cache, y), fit(m, y::AbstractVector)
include("fit/dataset.jl")              # every voxel of a dataset, on threads: fit(m, data); refit
include("fit/statistics.jl")           # the fit's statistics: stderror, vcov, AIC/BIC, onbound
include("fit/rician.jl")               # likelihood = :rician: the fit with the Rician noise model

# sim: from true values to data (uses models only)
include("sim/tissues.jl")              # TISSUES (published values), tissue, nominal
include("sim/noise.jl")                # the noise model: snr, σ or Σ, checked; noisecovariance
include("sim/simulate.jl")             # simulate: noisy data (Rician or Gaussian)
include("sim/rician.jl")               # the Rician bound: ricianbound

# errors: a fit's errors against the truth, bias and SD, predicted from derivatives or measured
# (uses models, fit and sim)
include("errors/scenario.jl")          # Scenario: a truth and the fit judged against it
include("errors/derivatives.jl")       # crlb's pieces: CRLBCache, the sums, the formulas
include("errors/crlb.jl")              # crlb: bias, SD and RMSE without noisy fits; the kernel
include("errors/montecarlo.jl")        # montecarlo: the same measured, with crlb alongside
include("errors/compare.jl")           # compare: the same measured on a dataset (maps)
include("errors/diagnostics.jl")       # cond, cor, leakage: where the errors come from
include("errors/propagate.jl")         # propagate: crlb's errors for any function of the parameters
include("errors/images.jl")            # a quantity calculated from images (MTR): its errors
include("errors/sweep.jl")             # Sweep: crlb or montecarlo over noise levels and truths

# design: protocols chosen by their predicted errors (uses errors)
include("design/design.jl")            # ProtocolDesign: the objective (Eq. 5), made once
include("design/profile.jl")           # its profile condition: crlb's quadratic checked
include("design/objective.jl")         # design(f, lower, upper): an objective of your own
include("design/search.jl")            # design: the search (differential evolution, Nelder–Mead)
include("design/montecarlo.jl")        # montecarlo(d, p), montecarlo(r): the objective by fits
include("design/byfits.jl")            # design(d; by): its pick checked, refined by fits

# io: data files in, maps out (MRImages reads and writes the files; here, what fitting needs)
include("io/encoding.jl")              # diffusionencoding: a .bval and a .bvec as b, gx, gy, gz
include("io/data.jl")                  # readdata, readmap, DataInfo: a dataset's files as one array
include("io/maps.jl")                  # writemaps: the maps in the data's geometry, with sidecars
include("io/tables.jl")                # writetable: crlb's and montecarlo's rows as TSV

# Compile the common cases while the package is installed (see the file).
include("precompile.jl")

end # module
