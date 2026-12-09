# =================================================================================================
# Mono-exponential diffusion decay: one apparent diffusion coefficient per voxel
#
#   S = S0·exp(−b·ADC)
#
# (the apparent diffusion coefficient of Le Bihan et al., Radiology 1986;161:401). The same
# equation as R2Decay (relaxometry/t2_decay.jl), in b and ADC.
#
# Assumptions: one Gaussian compartment, so the decay is mono-exponential (in brain, up to about
# b = 1000 s/mm²; above it the decay slows, ADCKurtosis's case); no perfusion term (the images at
# b below about 200 s/mm² carry IVIM's, which raises the ADC: leave them out, or fit IVIM); the
# T2 weighting at the fixed TE, and whatever else is the same in every image, in S0
# (builtin.jl). The data: one gradient direction, or the trace-weighted image (the geometric
# mean of three orthogonal directions), whose ADC is the mean diffusivity for Gaussian diffusion.
#
# Written with @mrimodel (macro.jl): the signal of one observation, and its parameters.
# =================================================================================================

"""
    ADCDecay(; b)

Mono-exponential diffusion decay: `S = S0·exp(-b·ADC)`, one apparent diffusion coefficient per
voxel (e.g. from trace-weighted images). The same equation as [`R2Decay`](@ref), with
diffusion's names and units.

- acquisition: `b` (s/mm²), one per observation; include b = 0 or not
- free by default: `S0` (the signal at b = 0), `ADC` (mm²/s; about 0.7e-3 in brain tissue,
  3e-3 in free water at body temperature), from 0 to 4e-3 mm²/s: above free water, so data
  whose decay is lost in the noise end on the bound (`onbound`) instead of running away. The
  bound is for b in s/mm²; with other units, or to remove it:
  `fit(m, data; ADC = Free(upper = Inf))`.

Starts at `ADC = 1/mean(b)`, which does not depend on the units of `b`.

```julia
m = ADCDecay(b = [0, 250, 500, 750, 1000])
```
"""
@mrimodel ADCDecay(b; S0 = Free(start = :scale, lower = 0),
                      ADC = Free(start = 1 / mean(b), lower = 0, upper = _DMAX)) =
    S0 * exp(-b * ADC)
