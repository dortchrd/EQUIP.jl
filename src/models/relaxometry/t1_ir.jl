# =================================================================================================
# Inversion recovery, in two forms: the time constant T1 (T1IR, T1IRTD) and the rate R1 = 1/T1
# (R1IR, R1IRTD)
#
#   T1IR, R1IR       long repetition time: S = M0·[Sf·exp(−TI/T1) + 1 − exp(−TI/T1)]
#   T1IRTD, R1IRTD   any delay TD between readout and inversion, modelled explicitly
#                    (Li et al., Magn Reson Med 2010;64:491, Eq. 1)
#
# All four share the parameters M0, Sf (inversion efficiency, −1 = perfect) and T1 or R1: T1IR is
# T1IRTD with full recovery before each inversion (Mz(TD) = 1), so its Sf means the same.
#
# Each model written with @mrimodel (macro.jl): its signal for one observation, in its own
# quantity, and its parameters. Fit the form you will report, so its standard errors and CRLB
# come out directly.
#
# Magnitude data has local minima: a fit can settle with the signal null in the wrong place.
# From a single start (T1 = 1 s, R1 = 1/s), 200 voxels at SNR 100, both forms failed in most or
# all voxels when T1 was very short or very long compared with the TIs (T1IR at 0.05 and 4 s,
# T1IRTD at 0.05–0.1 s and about half at 4 s; the T1 form also at T1IR 0.1 s and T1IRTD
# 0.2–0.3 s). So every voxel first tries 30 values of T1 spanning the TIs and starts from the
# best (`T1 = Free(start = BestOf(_t1grid(TI)), ...)`: computed once per fit, from the model's
# TIs; `_t1grid` is in builtin.jl, log-spaced from 1/5 of the shortest TI to 5× the longest).
# Tested with T1 from 0.05 to 4 s at SNR 20 and 100, both forms: at most 2 of 200 voxels failed
# in any case, for about 1 µs more per voxel. The R1 forms try the same values as rates, so both
# forms start from the same place. A start in the call replaces it: `T1 = Free(start = 0.2)`, a
# start map, or other values, `T1 = Free(start = BestOf(...))`.
#
# Long T1, low SNR (T1IR, T1 = 4 s, TIs up to 3.2 s, SNR 20, 2000 voxels): the two forms agree
# except in 15 voxels whose noisy data are best fitted with T1 running off to infinity (an almost
# straight line); both forms stop there with status MaxIterations. Without the grid the forms
# disagreed in 371 voxels, each stuck in a different local minimum. Since 2026-11-09 T1 is at
# most 5 s by default (R1 at least 0.2 s⁻¹; builtin.jl), so such voxels end on that bound instead.
# =================================================================================================


"""
    T1IR(; TI, magnitude = true)

Inversion recovery with a long repetition time, so Mz has fully recovered before each
inversion:

    S = M0·[Sf·exp(-TI/T1) + 1 - exp(-TI/T1)] = M0·(1 - (1 - Sf)·exp(-TI/T1))

its absolute value for magnitude data. `Sf` is the inversion efficiency (-1 = perfect, the
familiar `M0·(1 - 2·exp(-TI/T1))`), as in [`T1IRTD`](@ref), which this is for a long TD.

- acquisition: `TI` (s), one per observation
- option: `magnitude` (true: fit |S| for magnitude images; false: signed S)
- parameters: `M0`, `Sf` (from -1.2 to 0), `T1` (s, at most 5 by default: above CSF's, so a
  recovery too slow for the TIs ends on the bound, flagged by `onbound`; widen it with
  `fit(m, data; T1 = Free(upper = 10))`)

Rate version: [`R1IR`](@ref).
"""
@mrimodel function T1IR(TI, magnitude = true;
                        M0 = Free(start = :scale, lower = 0),
                        Sf = Free(start = -0.95, lower = -1.2, upper = 0),
                        T1 = Free(start = BestOf(_t1grid(TI)), lower = _TMIN, upper = _T1MAX))
    E = exp(-TI / T1)
    S = M0 * (Sf * E + 1 - E)                    # T1IRTD's equation with Mz(TD) = 1
    return magnitude ? abs(S) : S                # |S| for magnitude images
end

"""
    R1IR(; TI, magnitude = true)

[`T1IR`](@ref) with the rate R1 = 1/T1: `S = M0·[Sf·exp(-R1·TI) + 1 - exp(-R1·TI)]`.

- acquisition: `TI` (s), one per observation
- option: `magnitude` (true: fit |S| for magnitude images; false: signed S)
- parameters: `M0`, `Sf` (from -1.2 to 0), `R1` (1/s, at least 0.2 by default, T1 at most 5 s
  as T1IR's; widen it with `R1 = Free(lower = 0)`)
"""
@mrimodel function R1IR(TI, magnitude = true;
                        M0 = Free(start = :scale, lower = 0),
                        Sf = Free(start = -0.95, lower = -1.2, upper = 0),
                        R1 = Free(start = BestOf(1 ./ _t1grid(TI)), lower = _R1MIN))
    E = exp(-R1 * TI)
    S = M0 * (Sf * E + 1 - E)
    return magnitude ? abs(S) : S
end

# -------------------------------------------------------------------------------------------------
"""
    T1IRTD(; TI, TD, magnitude = true)

Inversion recovery with the delay `TD` between the readout and the next inversion modelled
explicitly, so TD can be short and can vary (Li et al., Magn Reson Med 2010;64:491, Eq. 1):

    S = M0·[Sf·Mz(TD)·exp(-TI/T1) + 1 - exp(-TI/T1)]
    Mz(TD) = 1 - (1 - Mz_td0)·exp(-TD/T1)

The readout (e.g. a spin echo or fast spin echo) is assumed to leave Mz = 0; Mz recovers for TD,
the inversion pulse multiplies it by Sf (-1 = perfect inversion), and it recovers for TI. With
Sf = -1 this is the familiar `M0·(1 - 2·exp(-TI/T1) + exp(-(TI+TD)/T1))`. For a long TD it
reduces to [`T1IR`](@ref), with the same parameters.

`Mz_td0` (an extension of Li's equation, which is the case `Mz_td0 = 0`) is Mz at the start of
TD as a fraction of M0. Use it to test the assumption that the readout saturates Mz, as
`Mzf_td0` does for [`QMTSIR`](@ref).

- acquisition: `TI` (s), one per observation; `TD` (s), one number for all observations or one
  per observation
- option: `magnitude` (true: fit |S| for magnitude images; false: signed S)
- free by default: `M0`, `Sf` (inversion efficiency, -1 = perfect), `T1` (s, at most 5 by
  default, as T1IR's; widen it with `fit(m, data; T1 = Free(upper = 10))`)
- fixed by default: `Mz_td0 = 0`

Rate version: [`R1IRTD`](@ref).

```julia
m = T1IRTD(TI = [0.03, 0.1, 0.3, 0.6, 1.2, 2.4], TD = [0.5, 3.0, 1.0, 0.2, 2.0, 0.05])
m = T1IRTD(TI = [0.03, 0.1, 0.3, 0.6, 1.2, 2.4], TD = 1.0)     # one TD for all
```
"""
@mrimodel function T1IRTD(TI, TD, magnitude = true;
                          M0 = Free(start = :scale, lower = 0),
                          Sf = Free(start = -0.95, lower = -1.2, upper = 0),
                          T1 = Free(start = BestOf(_t1grid(TI)), lower = _TMIN, upper = _T1MAX),
                          Mz_td0 = Fixed(0.0))   # Mz at TD's start (of M0): 0 = saturated
    Mz_td = 1 - (1 - Mz_td0) * exp(-TD / T1)     # Mz at the end of TD (fraction of M0)
    E = exp(-TI / T1)
    S = M0 * (Sf * Mz_td * E + 1 - E)            # Li 2010, Eq. 1
    return magnitude ? abs(S) : S
end

# One TD for every TI: the keyword constructor passes the fields on to `T1IRTD(TI, TD, magnitude)`;
# when TD is a single number, Julia picks this method (the most specific), which repeats it once
# per TI.
T1IRTD(TI, TD::Real, magnitude::Bool) = T1IRTD(TI, fill(TD, length(TI)), magnitude)

"""
    R1IRTD(; TI, TD, magnitude = true)

[`T1IRTD`](@ref) with the rate R1 = 1/T1:

    S = M0·[Sf·Mz(TD)·exp(-R1·TI) + 1 - exp(-R1·TI)]
    Mz(TD) = 1 - (1 - Mz_td0)·exp(-R1·TD)

- acquisition: `TI` (s), one per observation; `TD` (s), one number or one per observation
- option: `magnitude` (true: fit |S| for magnitude images; false: signed S)
- free by default: `M0`, `Sf`, `R1` (1/s, at least 0.2 by default; widen it with
  `R1 = Free(lower = 0)`)
- fixed by default: `Mz_td0 = 0`
"""
@mrimodel function R1IRTD(TI, TD, magnitude = true;
                          M0 = Free(start = :scale, lower = 0),
                          Sf = Free(start = -0.95, lower = -1.2, upper = 0),
                          R1 = Free(start = BestOf(1 ./ _t1grid(TI)), lower = _R1MIN),
                          Mz_td0 = Fixed(0.0))
    Mz_td = 1 - (1 - Mz_td0) * exp(-R1 * TD)
    E = exp(-R1 * TI)
    S = M0 * (Sf * Mz_td * E + 1 - E)            # Li 2010, Eq. 1
    return magnitude ? abs(S) : S
end

R1IRTD(TI, TD::Real, magnitude::Bool) = R1IRTD(TI, fill(TD, length(TI)), magnitude)   # one TD
