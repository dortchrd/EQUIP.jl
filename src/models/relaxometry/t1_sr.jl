# =================================================================================================
# Saturation recovery, in two forms: T1SR (the time constant T1) and R1SR (the rate R1 = 1/T1)
#
#   S = M0·(1 − exp(−TD/T1)) = M0·(1 − exp(−R1·TD)),   TD the delay after saturation
#
# (the method of the first T1 map: Pykett & Mansfield, Phys Med Biol 1978;23:961).
#
# Assumptions: the saturation leaves Mz = 0; the signal is proportional to Mz at TD, the
# readout's own weighting the same at every TD and so in M0 (builtin.jl).
#
# Each form written with @mrimodel (macro.jl), the equation once: R1SR's signal of one
# observation; T1SR calls it with R1 = 1/T1 (`R1SR(TD; M0, R1 = 1 / T1)`). The macro writes what
# a hand-written model has (the struct, `parameters`, `signal!`'s loop); `newmodel(T1SR)` writes
# it out. Both start at T1 = 1 s.
# =================================================================================================

"""
    R1SR(; TD)

[`T1SR`](@ref) with the rate R1 = 1/T1: `S = M0·(1 - exp(-R1·TD))`.

- acquisition: `TD` (s), the delay after saturation, one per observation
- parameters: `M0`, `R1` (1/s, at least 0.2 by default; widen with `R1 = Free(lower = 0)`)

```julia
m = R1SR(TD = [0.1, 0.25, 0.5, 1.0, 2.0, 4.0])
```
"""
@mrimodel R1SR(TD; M0 = Free(start = :scale, lower = 0),
                   R1 = Free(start = 1.0, lower = _R1MIN)) =
    M0 * (1 - exp(-R1 * TD))

"""
    T1SR(; TD)

Saturation recovery: `S = M0·(1 - exp(-TD/T1))`.

- acquisition: `TD` (s), the delay after saturation, one per observation
- parameters: `M0`, `T1` (s, at most 5 by default, as [`T1IR`](@ref)'s; widen with
  `fit(m, data; T1 = Free(upper = 10))`)

Rate version: [`R1SR`](@ref).

```julia
m = T1SR(TD = [0.1, 0.25, 0.5, 1.0, 2.0, 4.0])
```
"""
@mrimodel T1SR(TD; M0 = Free(start = :scale, lower = 0),
                   T1 = Free(start = 1.0, lower = _TMIN, upper = _T1MAX)) =
    R1SR(TD; M0, R1 = 1 / T1)
