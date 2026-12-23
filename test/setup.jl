# =================================================================================================
# test/setup.jl: what every test file uses: the packages, the test models (a model for
# `datastart`, a probe for subnormal flushing, @mrimodel versions of built-in models, a
# directional model written by hand), the zero-allocation check `@test_noalloc`, the shared
# cases (CASES: every built-in model with true values for every parameter) and protocols, and
# the independent references: SIR's matrix form (Dortch et al., MRM 2018, Eq. 1), pulsed-MT SPGR
# played TR by TR (Yarnykh's model) and by an RK4 integration of the two-pool Bloch equations
# (Portnoy & Stanisz's MAMT), and Gauss–Legendre nodes for spherical means. Included once, by
# test/runtests.jl.
# =================================================================================================
using EQUIP
using EQUIP: setup, freenames      # internal functions that the tests inspect
# EQUIP's public names the tests use (public, not exported: brought in by name)
using EQUIP: aic, aicc, BestOf, bias, biasedcrlb, biasgradient, bic, bingham, binghamtensor, cond,
             cor, crlb!, CRLBCache, CRLBResult, datastart, defaults, dof, dof_residual,
             fiberdirection, fit!, FitResult, FitStatus, gaussian, hessian, informationmatrix, init,
             inner, inversionefficiency, iso, jacobian, leakage, LM, loglikelihood, lorentzian,
             mamtsegments, MRIModel, newmodel, noisecovariance, noisefree, onbound, powder,
             readvalues, refit, relabel, residualsd, resolve, RFPulse, ricianbound,
             ricianinformation, RicianMean, ricianmean, ricianvar, rss, sandwich,
             saturationefficiency, saturationrate, signal!, sphericalmean, stick, superlorentzian,
             Sweep, tensoraverage, tissue, TISSUES, vcov, watson, watsontensor, zeppelin
using LinearAlgebra
using StaticArrays: SVector, SMatrix, SOneTo
using Random
using Statistics: mean, std, var, cov, median
using Test
import NIfTI, JSON                  # io tests: NIfTI files with a chosen geometry; sidecars
import SpecialFunctions, ForwardDiff   # SMT: erf, and derivatives of the stick's spherical mean
using OrdinaryDiffEqTsit5: Tsit5       # loads EQUIP's extension: QMTMAMT's rf = :continuous
using MAT                           # io tests: MATLAB files (MRImages' extension)
using EQUIP.MRImages: samegeometry, readmat, writemat

# A model for testing `datastart`: T2 starts at 0.05·c, from the fixed parameter c (as DESPOT1
# needs the voxel's B1), and at NaN when c < 0, which must make that voxel's fit fail.
struct DataStartTest <: MRIModel
    t::Vector{Float64}
end
EQUIP.parameters(::DataStartTest) = (S0 = Free(start = :scale, lower = 0),
                                     T2 = Free(start = :data, lower = 1e-6), c = Fixed(1.0))
function EQUIP.signal!(out, m::DataStartTest, p)
    for j in eachindex(out, m.t)
        out[j] = p.S0 * abs(p.c) * exp(-m.t[j] / p.T2)
    end
    return out
end
EQUIP.datastart(::DataStartTest, y, p) = (T2 = p.c < 0 ? NaN : 0.05 * p.c,)

# A model with a parameter named like a keyword of `fit` (`weights`): refused, with a message.
struct WeightsNamed <: MRIModel
    t::Vector{Float64}
end
EQUIP.parameters(::WeightsNamed) = (S0 = Free(start = :scale), weights = Free(start = 1.0))
EQUIP.signal!(out, m::WeightsNamed, p) = (out .= p.S0 .* exp.(-m.t .* p.weights); out)

# A vector indexed from 0, as an OffsetArray is (without the package): a map, or a design's x, must
# be indexed from 1, which EQUIP checks before reading them without bounds checks
struct ZeroBased <: AbstractVector{Float64}
    data::Vector{Float64}
end
Base.size(v::ZeroBased) = size(v.data)
Base.axes(v::ZeroBased) = (0:length(v.data)-1,)
Base.getindex(v::ZeroBased, i::Int) = v.data[i+1]

# The bytes one `fit!` allocates, measured inside a function (from top-level code Julia 1.11
# counts the call's boxing too, 128 bytes; 1.13 does not).
fitallocs(c, y) = @allocated fit!(c, y)
# Zero-allocation checks, `@test_noalloc expr`: a `@test` (the same expression, the same line in
# a failure's message), skipped when bounds checks are forced on everywhere. `Pkg.test` on Julia
# 1.11 starts the tests with --check-bounds=yes (1.13's no longer does), which turns off the
# code's `@inbounds`, and the allocation-free paths then allocate: CI's first run on 1.11.9
# failed 48 of these checks (fit! 96–576 bytes per fit by model, crlb's kernel, the design's
# d(x), leakage's kernel, up to 6560 bytes), and on 1.13 with the flag fit! allocates too, for
# QMTSIR (576) and R1IRTD in Float32 (192). Users run with the bounds checks the code sets, where
# fit! allocates nothing on 1.11 and 1.13 alike (measured 2026-11-08), so the allocations are
# checked only then; the rest of the suite, the bounds checks included, runs either way.
const BOUNDS_FORCED = Base.JLOptions().check_bounds == 1
macro test_noalloc(ex)
    t = Expr(:macrocall, Symbol("@test"), __source__, ex)
    s = Expr(:macrocall, Symbol("@test_skip"), __source__, ex)
    return esc(:($BOUNDS_FORCED ? $s : $t))
end

# A T2 decay that counts its evaluations with subnormal numbers flushed to zero, and without.
# Dataset fits call it from several threads at once, so the counts are atomic: not a lock, which
# could make a task yield when contended and resume on another thread, whose mode is not the one
# its chunk set (the mode belongs to the thread; the fit assumes a chunk never yields). With a
# lock, CI's first run (Julia 1.13.3) failed here, and this machine in 1–2 of 50 Float32 checks
# and 13–14 of 50 Float64 ones (4 and 16 threads); with the counts, 0 of 100 (2026-11-08).
const NFLUSHED = Threads.Atomic{Int}(0)
const NKEPT = Threads.Atomic{Int}(0)
countreset!() = (NFLUSHED[] = 0; NKEPT[] = 0; nothing)
struct FlushProbe <: MRIModel
    TE::Vector{Float64}
end
EQUIP.parameters(::FlushProbe) = (S0 = Free(start = :scale, lower = 0), T2 = Free(start = 0.05, lower = 1e-6))
function EQUIP.signal!(out, m::FlushProbe, p)
    Threads.atomic_add!(get_zero_subnormals() ? NFLUSHED : NKEPT, 1)   # this thread's mode; never yields
    out .= p.S0 .* exp.(-m.TE ./ p.T2)
    return out
end

# A model still being written, with no `parameters` method yet: it must still print.
struct NoParametersYet <: MRIModel
    TE::Vector{Float64}
    n::Int
end

# Models made with @mrimodel, with the equations of built-in models written per observation, to
# compare their fits (they must be the same, bit for bit), and models for its other features.
# (The built-in time forms call their rate forms, R2 = 1/T2: written here with the rate
# computed once, `@hoist`.)
"""T2 decay with an offset, made with @mrimodel: the same as T2DecayOffset."""
@mrimodel function MacroT2Offset(TE; S0 = Free(start = :scale, lower = 0),
                                 T2 = Free(start = mean(TE), lower = 1e-6),
                                 C = Free(start = 0.0))
    @hoist R2 = 1 / T2
    S0 * exp(-R2 * TE) + C
end

# T1MFA's equation; TR may be one number for every flip angle.
@mrimodel function MacroMFA(FA, TR; M0 = Free(start = :scale, lower = 0),
                            T1 = Free(start = 1.0, lower = 1e-6), B1 = 1.0)
    @hoist R1 = 1 / T1
    sinα, cosα = sincos(B1 * deg2rad(FA))
    E1 = exp(-R1 * TR)
    M0 * sinα * (1 - E1) / (1 - cosα * E1)
end

# QMTSIR's equation, per observation (the built-in computes the rates once per voxel); the same
# roles: kmf (≥ 1 if freed, as `Fixed(...)` written in the macro), Sm and the TD start values
# fixed, R1m tied to R1f by naming it.
@mrimodel function MacroSIR(TI, TD, magnitude = true;
                            PSR = Free(start = 0.1, lower = 0, upper = 1),
                            R1f = Free(start = 1.0, lower = 0.05, upper = 10),
                            Sf = Free(start = -0.95, lower = -1.2, upper = 0),
                            M0f = Free(start = :scale, lower = 0),
                            kmf = Fixed(12.5; lower = 1), R1m = R1f, Sm = 0.83, Mzf_td0 = 0.0, Mzm_td0 = 0.0)
    kfm = kmf * PSR
    ΔR1 = sqrt((R1f - R1m + kfm - kmf)^2 + 4 * kfm * kmf)
    R1⁺ = (R1f + R1m + kfm + kmf + ΔR1) / 2
    R1⁻ = R1⁺ - ΔR1
    invΔR1 = 1 / ΔR1
    bf_td⁺ = ((Mzf_td0 - 1) * (R1f - R1⁻) + (Mzf_td0 - Mzm_td0) * kfm) * invΔR1
    bf_td⁻ = (Mzf_td0 - 1) - bf_td⁺
    bm_td⁺ = ((Mzm_td0 - 1) * (R1m - R1⁻) + (Mzm_td0 - Mzf_td0) * kmf) * invΔR1
    bm_td⁻ = (Mzm_td0 - 1) - bm_td⁺
    E_td⁺, E_td⁻ = exp(-R1⁺ * TD), exp(-R1⁻ * TD)
    E_ti⁺, E_ti⁻ = exp(-R1⁺ * TI), exp(-R1⁻ * TI)
    Mzf_td = bf_td⁺ * E_td⁺ + bf_td⁻ * E_td⁻ + 1
    Mzm_td = bm_td⁺ * E_td⁺ + bm_td⁻ * E_td⁻ + 1
    Mzf_inv = Sf * Mzf_td
    Mzm_inv = Sm * Mzm_td
    bf_ti⁺ = ((Mzf_inv - 1) * (R1f - R1⁻) + (Mzf_inv - Mzm_inv) * kfm) * invΔR1
    bf_ti⁻ = (Mzf_inv - 1) - bf_ti⁺
    Mzf_ti = bf_ti⁺ * E_ti⁺ + bf_ti⁻ * E_ti⁻ + 1
    s = M0f * Mzf_ti
    return magnitude ? abs(s) : s
end

# A directional model made with @mrimodel (acquisition b and g): StickZeppelin's equation per
# image; the macro types g as `DiffusionDirections` and checks b and g when the model is made
@mrimodel function MacroStickZeppelin(b, g; S0 = Free(start = :scale, lower = 0),
                                      vax = Free(start = 0.5, lower = 0, upper = 1),
                                      Dax = Free(start = 2.0e-3, lower = 0), theta = Free(start = 0.6),
                                      phi = Free(start = 0.2))
    ξ = inner(g, fiberdirection(theta, phi))
    S0 * (vax * stick(b, Dax, ξ) + (1 - vax) * zeppelin(b, Dax, (1 - vax) * Dax, ξ))
end

# `@hoist` lines: an option and the parameters, two names from one line, and a call counted
# (once per signal, not once per observation)
const HOISTCALLS = Ref(0)
_counted(x) = (HOISTCALLS[] += 1; x)
@mrimodel function HoistDecay(t, scale = 2.0; A = Free(start = 1.0),
                              k = Free(start = 1.0, lower = 0))
    @hoist begin
        r = _counted(k)
        a, c = scale * A, -r
    end
    a * exp(c * t)
end

# Bodies that call other models by name (their signals of one observation): T2Decay (which calls
# R2Decay) with an offset, T2DecayOffset's equation; HoistDecay, its option given in order and its
# `@hoist` lines run at each call; StickZeppelin, a directional model with `@hoist` lines
@mrimodel CallsT2(TE; S0 = Free(start = :scale, lower = 0), T2 = Free(start = 0.05, lower = 1e-6),
                  C = Free(start = 0.0)) = T2Decay(TE; S0, T2) + C
@mrimodel CallsHoist(t; A = Free(start = 1.0), k = Free(start = 1.0, lower = 0)) =
    HoistDecay(t, 3.0; A, k) + 1
@mrimodel CallsSZ(b, g; S0, vax, Dax, theta, phi, C) =
    StickZeppelin(b, g; S0, vax, Dax, theta, phi) + C

# Two called models whose names differ only in case: `newmodel` would write both as `_atom`
@mrimodel Atom(TE; S = Free(start = 1.0)) = S * TE
@mrimodel ATOM(TE; S = Free(start = 1.0)) = S * TE^2
@mrimodel AtomMix(TE; S = Free(start = 1.0)) = Atom(TE; S) + ATOM(TE; S)

# A tie by a formula of another parameter, and a free parameter with no start (given in the call).
# T2Decay's equation written as a user writes it, relaxation as its equation, T2 fitted
@mrimodel BlockT2(TE; S0 = Free(start = :scale, lower = 0), T2 = Free(start = 0.05, lower = 1e-6)) =
    S0 * exp(-TE / T2)

# The directions given as plain vectors, one per image (not SVectors): refused, with what to write instead
Base.@kwdef struct DirVectors{A,G} <: MRIModel
    b::A
    g::G
end
EQUIP.parameters(::Type{<:DirVectors}) = (S0 = Free(start = :scale, lower = 0),)
EQUIP.signal!(out, m::DirVectors, p) = (out .= p.S0; out)

# Gauss–Legendre nodes and weights on [0, 1] (n of them, exact for polynomials of degree 2n − 1),
# by Newton's method on P_n from the Chebyshev guesses: the tests average a compartment's
# directional view over ξ ∈ [0, 1] with them (its spherical mean)
function gausslegendre01(n)
    x, w = zeros(n), zeros(n)
    for i in 1:n
        z = cos(π * (i - 0.25) / (n + 0.5))
        for _ in 1:100
            p0, p1 = 1.0, z
            for k in 2:n
                p0, p1 = p1, ((2k - 1) * z * p1 - (k - 1) * p0) / k
            end
            dp = n * (z * p1 - p0) / (z^2 - 1)
            dz = p1 / dp
            z -= dz
            abs(dz) < 1e-15 && break
        end
        p0, p1 = 1.0, z
        for k in 2:n
            p0, p1 = p1, ((2k - 1) * z * p1 - (k - 1) * p0) / k
        end
        dp = n * (z * p1 - p0) / (z^2 - 1)
        x[i] = (1 + z) / 2                       # [−1, 1] → [0, 1]
        w[i] = 1 / ((1 - z^2) * dp^2)            # 2/((1 − z²)P'²), halved for [0, 1]
    end
    return x, w
end
const GL01 = gausslegendre01(120)

@mrimodel TieFormula(t; A = Free(start = :scale), k1 = Free(start = 1.0), k2 = 0.5 * k1) =
    A * (exp(-k1 * t) + exp(-k2 * t))
@mrimodel NoStart(t; A = Free(start = :scale), k) = A * exp(-k * t)

# Derived quantities (the `derived` hook) on a T2 decay: R2 = 1/T2, whose SD by the delta method
# is SD(T2)/T2² exactly; and a model whose derived quantity takes a parameter's name (refused).
@mrimodel DerivedT2(TE; S0 = Free(start = :scale, lower = 0), T2 = Free(start = 0.05, lower = 1e-6)) =
    S0 * exp(-TE / T2)
EQUIP.derived(::DerivedT2, p) = (R2 = 1 / p.T2,)
@mrimodel ClashT2(TE; S0 = Free(start = :scale, lower = 0), T2 = Free(start = 0.05, lower = 1e-6)) =
    S0 * exp(-TE / T2)
EQUIP.derived(::ClashT2, p) = (T2 = p.T2, R2 = 1 / p.T2)

# A SIR protocol used throughout (s): the optimized 5-point scheme of Dortch et al., MRM 2018
const TI5 = [0.010, 0.050, 0.056, 0.277, 0.843]
const TD5 = [3.270, 4.489, 1.652, 2.922, 0.010]
# An inversion recovery protocol with a varying delay TD (s)
const TI6 = [0.03, 0.1, 0.3, 0.6, 1.2, 2.4]
const TD6 = [0.5, 3.0, 1.0, 0.2, 2.0, 0.05]

# A diffusion scheme for the multi-compartment models: b = 0 and two shells of 30 directions
const DWI_ACQ = let g = uniformdirections(30)
    diffusionencoding([0.0; fill(1000.0, 30); fill(2500.0, 30)], reduce(hcat, [[[0.0, 0.0, 0.0]]; collect.(g); collect.(g)]))
end
# A pulsed-MT SPGR protocol: offsets 1 to 32 kHz at two MT powers, and an image without the MT
# pulse (B1e = 0); a 12-ms MT pulse 2 ms before the excitation, TR 30 ms, 10°
const SPGR_ACQ = (offset = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3, 1e3, 2e3, 4e3, 8e3, 16e3, 32e3, 0.0],
                  B1e = [fill(4.0, 6); fill(8.0, 6); 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)

# The spherical mean models' shells (s/mm²): one mean per b-value
const SMT_B = [0.0, 500, 1000, 2000, 3000, 4500]
# A diffusion tensor with every element nonzero (eigenvalues 0.31, 0.64, 1.35e-3 mm²/s), so that
# a relative tolerance tests each of them
const DTI_TRUTH = (S0 = 1000.0, Dxx = 1.2e-3, Dyy = 0.6e-3, Dzz = 0.5e-3, Dxy = 0.3e-3, Dxz = -0.2e-3,
                   Dyz = 0.1e-3)
# The same tensor with a kurtosis tensor's fifteen elements (MD²·W, (mm²/s)²), each nonzero: the
# apparent kurtosis 0.4 to 3.9 over the directions
const DKI_TRUTH = merge(DTI_TRUTH,
    (V1111 = 0.65e-6, V2222 = 0.55e-6, V3333 = 0.6e-6, V1112 = 0.05e-6, V1113 = -0.04e-6,
     V1222 = 0.03e-6, V2223 = 0.04e-6, V1333 = -0.03e-6, V2333 = 0.05e-6, V1122 = 0.2e-6,
     V1133 = 0.18e-6, V2233 = 0.19e-6, V1123 = 0.02e-6, V1223 = -0.03e-6, V1233 = 0.04e-6))

# Each case: a model (with its acquisition), and the true values of EVERY parameter.
const CASES = [
    (T2Decay(TE = collect(0.01:0.01:0.32)), (S0 = 1000.0, T2 = 0.08)),
    (R2Decay(TE = collect(0.003:0.003:0.036)), (S0 = 1000.0, R2 = 33.0)),
    (T2DecayOffset(TE = collect(0.01:0.01:0.32)), (S0 = 1000.0, T2 = 0.08, C = 50.0)),
    (R2DecayOffset(TE = collect(0.003:0.003:0.036)), (S0 = 1000.0, R2 = 33.0, C = 50.0)),
    (ADCDecay(b = [0.0, 250, 500, 750, 1000, 1500, 2000]), (S0 = 1000.0, ADC = 0.8e-3)),
    (ADCKurtosis(b = [0.0, 250, 500, 1000, 1500, 2000, 2500]), (S0 = 1000.0, ADC = 0.8e-3, K = 1.0)),
    (T2BiexpDecay(TE = collect(0.01:0.01:0.32)), (S0 = 1000.0, fshort = 0.15, T2short = 0.02, T2long = 0.08)),
    (R2BiexpDecay(TE = collect(0.01:0.01:0.32)), (S0 = 1000.0, fshort = 0.15, R2short = 50.0, R2long = 12.5)),
    (T1IR(TI = [0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2]), (M0 = 1000.0, Sf = -0.9, T1 = 0.9)),
    (T1SR(TD = [0.1, 0.3, 0.6, 1.0, 2.0, 4.0]), (M0 = 1000.0, T1 = 1.2)),
    (T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015), (M0 = 1000.0, T1 = 1.4, B1 = 1.0)),
    (R1IR(TI = [0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2]), (M0 = 1000.0, Sf = -0.9, R1 = 1 / 0.9)),
    (T1IRTD(TI = TI6, TD = TD6), (M0 = 1000.0, Sf = -0.9, T1 = 1.3, Mz_td0 = 0.0)),
    (R1IRTD(TI = TI6, TD = TD6), (M0 = 1000.0, Sf = -0.9, R1 = 1 / 1.3, Mz_td0 = 0.0)),
    (R1SR(TD = [0.1, 0.3, 0.6, 1.0, 2.0, 4.0]), (M0 = 1000.0, R1 = 1 / 1.2)),
    (R1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015), (M0 = 1000.0, R1 = 1 / 1.4, B1 = 1.0)),
    (QMTSIR(TI = TI5, TD = TD5),
     (PSR = 0.12, R1f = 1.0, Sf = -0.95, M0f = 1000.0, kmf = 12.5, R1m = 1.0, Sm = 0.83,
      Mzf_td0 = 0.0, Mzm_td0 = 0.0)),
    (QMTSIREqualR1(TI = TI5, TD = TD5), (PSR = 0.12, R1f = 1.0, Sf = -0.95, M0f = 1000.0, kmf = 12.5, Sm = 0.83)),
    (QMTSIR(TI = TI5, TD = TD5, pulse = blockpulse(180, 1e-3)),         # Sm from the pulse: T2m, B1, B0
     (PSR = 0.12, R1f = 1.0, Sf = -0.95, M0f = 1000.0, kmf = 12.5, R1m = 1.0, T2m = 15e-6, B1 = 1.0, B0 = 0.0,
      Mzf_td0 = 0.0, Mzm_td0 = 0.0)),
    (QMTYarnykh(; SPGR_ACQ...), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1000.0, R1f = 1.0, R1m = 1.0,
                                  R1obs = 1.0, B1 = 1.0, B0 = 0.0)),     # R1obs = R1m: the tie gives R1f = 1.0
    (QMTRamani(; SPGR_ACQ...), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1000.0, R1f = 1.0, R1m = 1.0,
                                 R1obs = 1.0, B1 = 1.0, B0 = 0.0)),
    (QMTMAMT(; SPGR_ACQ...), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1000.0, R1f = 1.0, R1m = 1.0,
                               R1obs = 1.0, B1 = 1.0, B0 = 0.0)),
    (QMTSledPike(; SPGR_ACQ...), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1000.0, R1f = 1.0, R1m = 1.0,
                                   R1obs = 1.0, B1 = 1.0, B0 = 0.0)),
    (QMTCW(offset = [1e3, 2e3, 4e3, 8e3, 16e3, 1e3, 2e3, 4e3, 8e3, 16e3, 0.0], B1cw = [fill(1.5, 5); fill(3.0, 5); 0.0]),
     (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1000.0, R1f = 1.0, R1m = 1.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0)),
    (IVIM(b = [0.0, 10, 20, 30, 50, 80, 100, 150, 200, 300, 400, 600, 800]), (S0 = 1000.0, f = 0.1, Dstar = 0.02, D = 1.0e-3)),
    (StickZeppelin(; DWI_ACQ...), (S0 = 1000.0, vax = 0.6, Dax = 1.9e-3, theta = 0.7, phi = 0.3)),
    (StickZeppelinBall(; DWI_ACQ...), (S0 = 1000.0, vax = 0.6, viso = 0.1, Dax = 1.9e-3, theta = 0.7, phi = 0.3, Diso = 3.0e-3)),
    (BallStick(; DWI_ACQ...), (S0 = 1000.0, f = 0.5, d = 1.2e-3, theta = 0.7, phi = 0.3)),
    (WatsonNODDI(; DWI_ACQ...), (S0 = 1000.0, vic = 0.6, viso = 0.1, ODI = 0.2, theta = 0.7, phi = 0.3, Dpar = 1.7e-3, Diso = 3.0e-3)),
    (BinghamNODDI(; DWI_ACQ...), (S0 = 1000.0, vic = 0.6, viso = 0.1, ODI = 0.2, betafraction = 0.5, theta = 0.7, phi = 0.3, psi = 0.8, Dpar = 1.7e-3, Diso = 3.0e-3)),
    (WatsonNODDI(; DWI_ACQ..., extraneurite = zeppelin), (S0 = 1000.0, vic = 0.6, viso = 0.1, ODI = 0.2, theta = 0.7, phi = 0.3, Dpar = 1.7e-3, Diso = 3.0e-3)),
    (BinghamNODDI(; DWI_ACQ..., extraneurite = zeppelin), (S0 = 1000.0, vic = 0.6, viso = 0.1, ODI = 0.2, betafraction = 0.5, theta = 0.7, phi = 0.3, psi = 0.8, Dpar = 1.7e-3, Diso = 3.0e-3)),
    (SMT(b = SMT_B), (S0 = 1000.0, vax = 0.45, Dax = 1.8e-3)),
    (SMTFreeWater(b = SMT_B), (S0 = 1000.0, vax = 0.45, Dax = 1.8e-3, viso = 0.2, Diso = 3.0e-3)),
    (SMTT2(b = repeat([0.0, 1000, 2500, 4500], 4), TE = repeat([0.06, 0.1, 0.15, 0.2]; inner = 4)),
     (S0 = 1000.0, vax = 0.45, Dax = 1.8e-3, T2ax = 0.09, T2ex = 0.05)),
    (DTI(; DWI_ACQ...), DTI_TRUTH),
    (DKI(; DWI_ACQ...), DKI_TRUTH),
]

# The SD crlb predicts for parameter `k` over voxels whose true values differ (orientations drawn
# at random), from each voxel's predicted SDs (`sds`, crlb's `sd` for each): the root mean
# square, since the pooled estimates' variance is the voxels' mean variance when each is unbiased
pooledsd(sds, k) = sqrt(mean(s[k]^2 for s in sds))

# The parameters' part of a crlb or montecarlo result's named tuple (`c.fit`, `c.sd`, ...): the
# model's derived quantities come after the parameters (QMTSIR's MPF, DTI's FA, ...), and
# `c.cov` is over the parameters alone, so its size says how many there are
params_only(c, x) = NamedTuple{keys(x)[1:size(c.cov, 1)]}(x)

# Pulsed-MT SPGR by brute force (QMTYarnykh's independent reference): the sequence played TR
# after TR, from equilibrium, until it no longer changes (contracting by about e^(−R1·TR)·cos α a
# TR: 4000 TRs reach the steady state to rounding), with LinearAlgebra's matrix exponentials and
# the saturated steady state solved as a linear system; one image at a time. Returns the free
# pool's Mz just before the excitation, in units of M0f (the signal over M0f·sin α).
function spgr_bruteforce(; offset, B1e, tm, ts, TR, FA, lineshape, PSR, kmf, T2f, T2m, R1f, R1m, B1 = 1.0, B0 = 0.0, _...)
    kfm = kmf * PSR
    A = [-(R1f + kfm) kmf; kfm -(R1m + kmf)]
    M0 = [1.0, PSR]
    ω1² = (2π * 42.577478518 * B1 * B1e)^2
    W = B1e == 0 ? zeros(2, 2) : π * ω1² * [lorentzian(T2f, offset - B0) 0; 0 lineshape(T2m, offset - B0)]
    Mss = (W - A) \ ([R1f 0; 0 R1m] * M0)
    free(M, t) = exp(A * t) * (M - M0) + M0
    α = B1 * deg2rad(FA)
    M = copy(M0)
    for _ in 1:4000
        M = [cos(α) * M[1], M[2]]                           # excitation: the free pool only
        M = free(M, TR - tm - ts)
        M = exp((A - W) * tm) * (M - Mss) + Mss             # the MT pulse
        M = free(M, ts)
    end
    return M[1]
end

# Pulsed-MT SPGR by the two-pool Bloch equations (QMTMAMT's independent reference, either RF solver):
# Portnoy & Stanisz's Eqs. 1a-1d (Magn Reson Med 2007;58:144) integrated by fourth-order
# Runge–Kutta, with no matrix exponential and no ODE package, from the model's acquisition (its
# offsets, B1e, timings and MT pulse shape) and θ, every parameter by name, the free pool turned
# clockwise (blochmcconnell.jl, section 1):
#   dMx/dt  =  Δω·My − Mx/T2f                     dMzf/dt = −ω1·My + R1f·(1 − Mzf) − kfm·Mzf + kmf·Mzm
#   dMy/dt  = −Δω·Mx + ω1·Mzf − My/T2f            dMzm/dt = R1m·(PSR − Mzm) − (W + kmf)·Mzm + kfm·Mzf
# with W = π·ω1²·g(Δ) during the MT pulse, Δ = offset − B0, and Δω = −2π·Δ (the free pool
# resonating B0 − offset above the pulse). One TR as played: the
# excitation and spoiling, free recovery, the MT pulse segment by segment (dt = 2.5e-7 s), spoiled,
# free recovery for ts. The excitation instant by default (the free pool's Mz times cos α:
# QMTMAMT's), or with `excitation`, a pulse played as its segments, held (on resonance, −B0
# from the free pool), scaled to the image's flip angle, the macromolecular pool saturated at
# s²·Wexc meanwhile (`Wexc` its rate as given, s the scale: QMTMAMT's Graham rate), the signal its
# transverse magnetization at its end. The TR is an affine map of (Mzf, Mzm), found from three
# starting states, and the steady state is its fixed point (not the model's 2×2 formula). Returns
# the signals. About 0.1 s for seven images. Against QMTMAMT (a block pulse at 1 to 5 kHz;
# measured 2026-11-28): 9.1e-8, 5.7e-9 and 3.6e-10 at dt = 1, 0.5 and 0.25 µs, 16 times smaller
# per halving, RK4's fourth order, so what is left is the integration's own error.
function mamt_rk4(m, θ; dt = 2.5e-7, excitation = nothing, Wexc = 0.0)
    (; PSR, kmf, T2f, T2m, M0f, R1f, R1m, B1, B0) = θ
    kfm = kmf * PSR
    out = zeros(length(m.offset))
    for j in eachindex(out)
        α, Δ = B1 * deg2rad(m.FA[j]), m.offset[j] - B0
        gm = m.lineshape(T2m, Δ)
        f(x, ω1, Δω, W) = SVector(Δω * x[2] - x[1] / T2f, -Δω * x[1] + ω1 * x[3] - x[2] / T2f,
                                 -ω1 * x[2] + R1f * (1 - x[3]) - kfm * x[3] + kmf * x[4],
                                 R1m * (PSR - x[4]) - (W + kmf) * x[4] + kfm * x[3])
        function run(x, ω1, T, h; Δω = 0.0, W = 0.0)
            n = max(1, round(Int, T / h)); h = T / n
            for _ in 1:n
                k1 = f(x, ω1, Δω, W); k2 = f(x + h / 2 * k1, ω1, Δω, W)
                k3 = f(x + h / 2 * k2, ω1, Δω, W); k4 = f(x + h * k3, ω1, Δω, W)
                x += h / 6 * (k1 + 2k2 + 2k3 + k4)
            end
            return x
        end
        # segment k's amplitude: B1e (the pulse's root mean square) times its flip over the
        # shape's root mean square, signed by its phase (0 or 180°)
        K = length(m.mtpulse.flip); τ = m.tm[j] / K
        amp(k) = m.mtpulse.flip[k] * cosd(m.mtpulse.phase[k]) / sqrt(sum(abs2, m.mtpulse.flip) / K)
        ω1e = 2π * 42.577478518 * B1 * m.B1e[j]
        Wmt(ω1) = m.B1e[j] == 0 ? 0.0 : π * ω1^2 * gm
        Te = excitation === nothing ? 0.0 : sum(excitation.duration)
        # the excitation from (Mzf, Mzm) with no transverse magnetization: the state after it
        function excite(z)
            excitation === nothing && return SVector(0.0, sin(α) * z[1], cos(α) * z[1], z[2])
            s = B1 * m.FA[j] / sum(excitation.flip .* cosd.(excitation.phase))
            x = SVector(0.0, 0.0, z[1], z[2])
            for k in eachindex(excitation.flip)
                ω1 = s * deg2rad(excitation.flip[k]) * cosd(excitation.phase[k]) / excitation.duration[k]
                x = run(x, ω1, excitation.duration[k], dt; Δω = 2π * B0, W = s^2 * Wexc)
            end
            return x
        end
        function trmap(z)
            x = excite(z)
            x = SVector(0.0, 0.0, x[3], x[4])                                     # spoiled
            x = run(x, 0.0, m.TR[j] - Te - m.tm[j] - m.ts[j], 1e-5)               # free recovery
            for k in 1:K
                ω1 = ω1e * amp(k)
                x = run(x, ω1, τ, dt; Δω = -2π * Δ, W = Wmt(ω1))                  # the MT pulse
            end
            x = SVector(0.0, 0.0, x[3], x[4])                                     # spoiled
            x = run(x, 0.0, m.ts[j], 1e-5)
            return SVector(x[3], x[4])
        end
        z0 = trmap(SVector(0.0, 0.0))
        P = hcat(trmap(SVector(1.0, 0.0)) - z0, trmap(SVector(0.0, 1.0)) - z0)
        z = (I - P) \ z0
        x = excite(z)
        out[j] = M0f * sqrt(x[1]^2 + x[2]^2)
    end
    return out
end

# SIR signal straight from the matrix form (Dortch et al., MRM 2018, Eq. 1), with matrix
# exponentials, extended to start TD at Mz = Z·M0 instead of 0, with Z = diag(Mzf_td0, Mzm_td0):
#   Mz(TI, TD) = {exp(A·TI)·S·[I − exp(A·TD)·(I − Z)] + [I − exp(A·TI)]}·M0.
# An independent check of the closed-form solution in `signal!(out, ::QMTSIR, p)`.
function sir_matrix(TI, TD; PSR, R1f, Sf, M0f, kmf, R1m, Sm, Mzf_td0 = 0.0, Mzm_td0 = 0.0,
                    magnitude = true)
    kfm = kmf * PSR
    A = [-(R1f + kfm) kmf; kfm -(R1m + kmf)]
    M0 = [M0f, PSR * M0f]
    S = Diagonal([Sf, Sm])
    Z = Diagonal([Mzf_td0, Mzm_td0])
    return map(TI, TD) do ti, td
        Mz = (exp(A * ti) * S * (I - exp(A * td) * (I - Z)) + (I - exp(A * ti))) * M0
        magnitude ? abs(Mz[1]) : Mz[1]
    end
end
