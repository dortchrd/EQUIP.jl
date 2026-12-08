# =================================================================================================
# Multiple flip angle (variable flip angle) T1: the spoiled gradient echo signal, in two forms,
# T1MFA (the time constant T1) and R1MFA (the rate R1 = 1/T1)
#
#   S = M0·sin(α)·(1 − E1) / (1 − cos(α)·E1),   E1 = exp(−TR/T1) = exp(−R1·TR),   α = B1·FA
#
# Each form written with @mrimodel (macro.jl): its signal for one observation, in its own
# quantity, and its parameters. Fit the quantity you will report. Tested from the default starts
# (T1 = 1 s, R1 = 1/s), 200 voxels at SNR 100: both forms recover T1 from 0.05 to 4 s (the T1
# form used to fail at 0.05 and 0.2 s, stepping to T1 ≈ 0; the solver now rejects such steps).
# The R1 form needs 1.5–2× more iterations for long T1 (4–20 s).
# =================================================================================================

"""
    T1MFA(; FA, TR)

Multiple flip angle T1 mapping with a spoiled gradient echo:

    S = M0·sin(α)·(1 - E1) / (1 - cos(α)·E1),   E1 = exp(-TR/T1),   α = B1·FA

- acquisition: `FA` (degrees), one per observation; `TR` (s), one number for all observations
  or one per observation
- parameters: `M0`, `T1` (s, at most 5 by default, as [`T1IR`](@ref)'s; widen it with
  `fit(m, data; T1 = Free(upper = 10))`), and `B1` (relative flip angle), fixed at 1 by
  default. Pass a B1 map with `fit(m, data; B1 = b1map)`.

Rate version: [`R1MFA`](@ref).

```julia
m = T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015)
```
"""
@mrimodel function T1MFA(FA, TR; M0 = Free(start = :scale, lower = 0),
                         T1 = Free(start = 1.0, lower = _TMIN, upper = _T1MAX),
                         B1 = Fixed(1.0; lower = 0))   # a flip-angle scale: ≥ 0 when estimated
    sinα, cosα = sincos(B1 * deg2rad(FA))            # the actual flip angle, in radians
    E1 = exp(-TR / T1)
    return M0 * sinα * (1 - E1) / (1 - cosα * E1)
end

# One TR for every flip angle: the keyword constructor passes the fields on to `T1MFA(FA, TR)`;
# when TR is a single number, Julia picks this method (the most specific), which repeats it once
# per flip angle.
T1MFA(FA, TR::Real) = T1MFA(FA, fill(TR, length(FA)))

"""
    R1MFA(; FA, TR)

[`T1MFA`](@ref) with the rate R1 = 1/T1 (`E1 = exp(-R1·TR)`).

- acquisition: `FA` (degrees), one per observation; `TR` (s), one number for all observations
  or one per observation
- parameters: `M0`, `R1` (1/s, at least 0.2 by default; widen it with `R1 = Free(lower = 0)`),
  and `B1` (relative flip angle), fixed at 1 by default

```julia
m = R1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015)
```
"""
@mrimodel function R1MFA(FA, TR; M0 = Free(start = :scale, lower = 0),
                         R1 = Free(start = 1.0, lower = _R1MIN),
                         B1 = Fixed(1.0; lower = 0))
    sinα, cosα = sincos(B1 * deg2rad(FA))
    E1 = exp(-R1 * TR)
    return M0 * sinα * (1 - E1) / (1 - cosα * E1)
end

R1MFA(FA, TR::Real) = R1MFA(FA, fill(TR, length(FA)))    # one TR for every flip angle
