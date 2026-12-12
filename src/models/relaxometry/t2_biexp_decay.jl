# =================================================================================================
# Bi-exponential T2 decay: two components with different T2, e.g. a short-T2 pool (myelin water)
# and a long-T2 pool (intra- and extracellular water)
#
#   T2BiexpDecay   S = S0·[fshort·exp(−TE/T2short) + (1 − fshort)·exp(−TE/T2long)]
#   R2BiexpDecay   S = S0·[fshort·exp(−R2short·TE) + (1 − fshort)·exp(−R2long·TE)]
#
# Each written with @mrimodel (macro.jl), the equation once: R2BiexpDecay's signal of one
# observation; T2BiexpDecay calls it with the rates 1/T2short and 1/T2long. No offset version: the
# fit is hard enough already.
#
# A hard fit: four strongly correlated parameters, and a mono-exponential curve has many
# descriptions (with fshort = 0, T2short can be anything; with T2short = T2long, fshort can).
# The two components can also swap: (fshort, T2short, T2long) and (1 − fshort, T2long, T2short)
# give the same signal. The fit itself does not keep T2short < T2long, so after the fit the
# shorter T2 is reported as T2short (`relabel`, below).
#
# Assumptions: as T2Decay's (perfect refocusing; T1 recovery in S0), and two pools that do not
# exchange water during the echo train.
# =================================================================================================

"""
    R2BiexpDecay(; TE)

[`T2BiexpDecay`](@ref) with rates, R2short = 1/T2short and R2long = 1/T2long:

    S = S0·[fshort·exp(-R2short·TE) + (1 - fshort)·exp(-R2long·TE)]

`R2short` is the rate of the short-T2 component (the larger rate); after the fit the larger
rate is reported as `R2short`, as for the T2 version.

- acquisition: `TE` (s), one per observation
- free by default: `S0`, `fshort` (0 to 1), `R2short`, `R2long` (1/s, each at least 0.4 by
  default, as [`R2Decay`](@ref)'s; widen with `R2long = Free(lower = 0)`)

Starts at `R2short = 4/mean(TE)`, `R2long = 1/(2·mean(TE))`, `fshort = 0.2`.

```julia
m = R2BiexpDecay(TE = 0.01:0.01:0.32)
```
"""
@mrimodel R2BiexpDecay(TE; S0 = Free(start = :scale, lower = 0),
                           fshort = Free(start = 0.2, lower = 0, upper = 1),
                           R2short = Free(start = 4 / mean(TE), lower = _R2MIN),
                           R2long = Free(start = 1 / (2 * mean(TE)), lower = _R2MIN)) =
    S0 * (fshort * exp(-R2short * TE) + (1 - fshort) * exp(-R2long * TE))

# The larger rate (the shorter T2) reported as R2short, as for the T2 version.
function relabel(::R2BiexpDecay, θ)
    allfree = haskey(θ, :fshort) && haskey(θ, :R2short) && haskey(θ, :R2long)
    if allfree && θ.R2short < θ.R2long
        return merge(θ, (fshort = 1 - θ.fshort, R2short = θ.R2long, R2long = θ.R2short))
    end
    return θ
end

"""
    T2BiexpDecay(; TE)

Bi-exponential decay with time constants, e.g. myelin water (short T2) and intra- and
extracellular water (long T2):

    S = S0·[fshort·exp(-TE/T2short) + (1 - fshort)·exp(-TE/T2long)]

- acquisition: `TE` (s), one per observation
- free by default: `S0`, `fshort` (fraction of S0 in the short-T2 component, 0 to 1),
  `T2short`, `T2long` (s, each at most 2.5 by default, as [`T2Decay`](@ref)'s; widen with
  `T2long = Free(upper = 10)`)

Starts at `T2short = mean(TE)/4`, `T2long = 2·mean(TE)`, `fshort = 0.2`. The two components
can swap (the same signal with `1 - fshort`), so after the fit the shorter T2 is reported as
`T2short`, when `fshort`, `T2short` and `T2long` are all free. Rate version:
[`R2BiexpDecay`](@ref).

```julia
m = T2BiexpDecay(TE = 0.01:0.01:0.32)
```
"""
@mrimodel T2BiexpDecay(TE; S0 = Free(start = :scale, lower = 0),
                           fshort = Free(start = 0.2, lower = 0, upper = 1),
                           T2short = Free(start = mean(TE) / 4, lower = _TMIN, upper = _T2MAX),
                           T2long = Free(start = 2 * mean(TE), lower = _TMIN, upper = _T2MAX)) =
    R2BiexpDecay(TE; S0, fshort, R2short = 1 / T2short, R2long = 1 / T2long)

# The shorter T2 reported as T2short, when the components came out swapped. Only when all three
# are free: a fixed one pins the labels, and swapping would change the signal.
function relabel(::T2BiexpDecay, θ)
    allfree = haskey(θ, :fshort) && haskey(θ, :T2short) && haskey(θ, :T2long)
    if allfree && θ.T2short > θ.T2long
        return merge(θ, (fshort = 1 - θ.fshort, T2short = θ.T2long, T2long = θ.T2short))
    end
    return θ
end
