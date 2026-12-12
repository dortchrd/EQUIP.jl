# =================================================================================================
# Mono-exponential T2 decay, in two forms, with or without an offset
#
#   T2Decay         S = S0·exp(−TE/T2)          the time constant T2
#   R2Decay         S = S0·exp(−R2·TE)          the rate R2 = 1/T2
#   T2DecayOffset   S = S0·exp(−TE/T2) + C      plus a constant offset C
#   R2DecayOffset   S = S0·exp(−R2·TE) + C
#
# Also T2* (R2*) from gradient-echo data, in the simple mono-exponential case. Diffusion has its
# own model, ADCDecay (diffusion/adc_decay.jl): the same equation in b and ADC.
#
# Assumptions: one T2 in the voxel; in a multi-echo spin echo, perfect refocusing (with
# imperfect refocusing pulses the later echoes carry stimulated echoes, which this model takes
# for slower decay); T1 recovery at the fixed TR in S0 (builtin.jl).
#
# Each model written with @mrimodel (macro.jl), the equation once: R2Decay's signal of one
# observation; the others call it, the time forms with R2 = 1/T2 (`R2Decay(TE; S0, R2 = 1 / T2)`),
# the offset forms adding C. Fit the form you will report: each voxel's estimate converts exactly
# (R2 = 1/T2), but its standard error and averages over voxels do not (mean(T2) ≠ 1/mean(R2)).
#
# The rate form is the more robust: on a nearly flat curve (T2 much longer than the echo times)
# the time form runs off to a huge T2, the rate form towards R2 = 0. Both are bounded by default
# (T2 at most 2.5 s, R2 at least 0.4 s⁻¹: builtin.jl), so such voxels end on the bound, where
# `onbound` flags them; a fit's call widens the bound.
#
# Why T2Decay starts from the data (`:loglinear`, loglinear.jl) and R2Decay from a number: the
# solver's steps are linearizations in the fitted parameter. ln S is a straight line in R2, so a
# step from any constant lands near the answer. In T2 a step goes through R2 = 1/T2,
# ΔT2 = −T2²·ΔR2, so an exact rate step gives T2_new = T2·(2 − T2/T2*), T2* the answer: towards
# a longer T2 each step at most doubles it, and towards a shorter one a step from beyond 2·T2*
# overshoots below zero. A start near the answer avoids both.
#
# The offset forms are a common approximation for the noise floor of magnitude images. The real
# floor depends on the signal level (Rician bias), so a constant is not the right model: for
# that, fit with `likelihood = :rician`, or fit the model's Rician mean, `RicianMean(m)`.
# =================================================================================================

"""
    R2Decay(; TE)

Mono-exponential decay with a rate: `S = S0·exp(-R2·TE)`. Also R2* from gradient-echo data (the
simple mono-exponential case).

- acquisition: `TE` (s), one per observation
- free by default: `S0`, `R2` (1/s, at least 0.4 by default)

Starts at `R2 = 1/mean(TE)`. The more robust of the two forms. R2's lower bound, 0.4 s⁻¹ by
default (T2 at most 2.5 s, as [`T2Decay`](@ref)): data that do not decay end there, flagged by
[`onbound`](@ref); widen it with `fit(m, data; R2 = Free(lower = 0))`. With an offset:
[`R2DecayOffset`](@ref).

```julia
m = R2Decay(TE = 0.01:0.01:0.32)
```
"""
@mrimodel R2Decay(TE; S0 = Free(start = :scale, lower = 0),
                      R2 = Free(start = 1 / mean(TE), lower = _R2MIN)) =
    S0 * exp(-R2 * TE)

"""
    T2Decay(; TE)

Mono-exponential decay with a time constant: `S = S0·exp(-TE/T2)`. Also T2* from gradient-echo
data (the simple mono-exponential case).

- acquisition: `TE` (s), one per observation
- free by default: `S0`, `T2` (s, at most 2.5 by default)

Each voxel starts from the log-linear fit to its data (`:loglinear`, run on 1/T2: OLS, then WLS
weighted by the predicted signal); a start in the call (`T2 = Free(start = ...)`) overrides it.
The time form needs it: its steps go through 1/T2, so from a constant start they crawl towards
a long T2 and overshoot a short one, where R2Decay's do not.

T2's upper bound, 2.5 s by default, is longer than any tissue's (CSF's is about 2 s). Data that
do not decay are best fitted by T2 → ∞; they end on the bound instead, where [`onbound`](@ref)
flags them (`onbound(res).T2`), as R2Decay's R2 at its bound 0.4 s⁻¹ is. For longer T2s
(phantoms of water), widen it: `fit(m, data; T2 = Free(upper = 10))`. Prefer [`R2Decay`](@ref)
when T2 can be much longer than the echo times: its steps are straight lines in ln S. With an
offset: [`T2DecayOffset`](@ref).

```julia
m = T2Decay(TE = 0.01:0.01:0.32)
```
"""
@mrimodel T2Decay(TE; S0 = Free(start = :scale, lower = 0),
                      T2 = Free(start = :loglinear, lower = _TMIN, upper = _T2MAX)) =
    R2Decay(TE; S0, R2 = 1 / T2)

"""
    R2DecayOffset(; TE)

[`R2Decay`](@ref) plus a constant offset: `S = S0·exp(-R2·TE) + C`.

A common approximation for the noise floor of magnitude images, which keeps the signal from
decaying to zero. It is not the correct model: the noise floor (Rician bias) depends on the
signal level, not a constant.

- acquisition: `TE` (s), one per observation
- free by default: `S0`, `R2` (1/s, at least 0.4 by default, as [`R2Decay`](@ref)'s; widen with
  `R2 = Free(lower = 0)`), `C` (fix a known offset with `C = value`)

```julia
m = R2DecayOffset(TE = 0.01:0.01:0.32)
```
"""
@mrimodel R2DecayOffset(TE; S0 = Free(start = :scale, lower = 0),
                            R2 = Free(start = 1 / mean(TE), lower = _R2MIN),
                            C = Free(start = 0.0)) =
    R2Decay(TE; S0, R2) + C

"""
    T2DecayOffset(; TE)

[`T2Decay`](@ref) plus a constant offset: `S = S0·exp(-TE/T2) + C`.

A common approximation for the noise floor of magnitude images, which keeps the signal from
decaying to zero. It is not the correct model: the noise floor (Rician bias) depends on the
signal level, not a constant.

- acquisition: `TE` (s), one per observation
- free by default: `S0`, `T2` (s, at most 2.5 by default, as [`T2Decay`](@ref)'s; widen with
  `T2 = Free(upper = 10)`), `C` (fix a known offset with `C = value`)

```julia
m = T2DecayOffset(TE = 0.01:0.01:0.32)
```
"""
@mrimodel T2DecayOffset(TE; S0 = Free(start = :scale, lower = 0),
                            T2 = Free(start = mean(TE), lower = _TMIN, upper = _T2MAX),
                            C = Free(start = 0.0)) =
    R2Decay(TE; S0, R2 = 1 / T2) + C
