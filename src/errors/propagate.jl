# =================================================================================================
# propagate: crlb's bias, SD and RMSE for any quantity computed from the fitted parameters
#
#   propagate(c, p -> 1 / p.T1)                          R1 from a T1 fit
#   propagate(c, p -> (kfm = p.PSR * p.kmf, f = p.PSR / (1 + p.PSR)))   several, by name
#
# The delta method, as crlb computes a model's own derived quantities (`derived`, crlb.jl's
# `_derivedcrlb`), with any function in their place: the noise-free fit's value g(θ̂), its bias
# against g at the truth, SD √(∇g C ∇gᵀ) and the covariance ∇g C ∇gᵀ between several (C crlb's
# covariance, ∇g taken with dual numbers), and with `secondorder = true` the noise's own,
# ∇g·b + ½ tr(∇²g C); or, when crlb was given `draws`, at its draws (crlb.jl's `_drawn`). After
# the fact, from a result: one crlb, then as many functions as wanted.
# =================================================================================================

"""
    Propagation

What [`propagate`](@ref) returns: for the quantity `g` computes, `fit` (g at the noise-free
fit, where the noisy fits center), `truth` (g at the true values), `bias` (with crlb's
`secondorder = true`, the noise's own too, kept apart in `noisebias`), `sd`, `rmse`,
`relbias`, `relsd`, `relrmse` (divided by |truth|), and `cov`, the covariance between the
quantities. Each a number when `g` returns a number, a named tuple by name when it returns a
named tuple (`r.sd.R1`); `crlb` is the result it was propagated from. From a crlb with
`draws`, each covariance is over the draws where both quantities are finite: where those
differ between quantities, the matrix need not be positive semidefinite.

```julia
m = T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015)
c = crlb(m, (M0 = 1000.0, T1 = 1.0, B1 = 1.0); snr = 100)
R1(p) = 1 / p.T1
r = propagate(c, R1)
r.truth, r.sd, r.relsd         # R1 (1/s), its SD, its relative SD
```
"""
struct Propagation{N,B,C<:CRLBResult}
    fit::N
    truth::N
    bias::N
    sd::N
    rmse::N
    relbias::N
    relsd::N
    relrmse::N
    cov::Matrix{Float64}
    noisebias::B               # nothing, or the noise's own bias to second order (in `bias`)
    crlb::C
end

"""
    propagate(c::CRLBResult, g) -> Propagation

The bias, SD and RMSE that crlb predicts for a quantity computed from the fitted parameters:
`g` takes every parameter by name (a named tuple: the free ones as fitted, the fixed ones at the
fit's values) and returns a number, or a named tuple of numbers for several quantities at once.
By the delta method, from `c`'s covariance, as for a model's own [`derived`](@ref) quantities
(the same numbers for those): SD √(∇g C ∇gᵀ), the bias g(θ̂) − g(truth) (what a fixed value
assumed wrong does to g), and with `crlb(...; secondorder = true)` the noise's own,
∇g·b + ½ tr(∇²g C); `cov` holds the covariance between several. First order otherwise, as crlb:
how far off that can be, DKI's AK, 22% short in a crossing at SNR 100, where the parameters' SDs
hold (docs/validation.md, DTI and DKI against DIPY). When `c` was computed with `draws = n`, g
is computed at its n draws of the parameters instead, as its derived quantities are: the bias
and SD of g itself under crlb's Gaussian, its curvature included. [`montecarlo`](@ref) is the
reference (compute g from `mc.result`'s estimates). For a sweep, `propagate.(s.results, Ref(g))`.

```julia
m = T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015)
c = crlb(m, (M0 = 1000.0, T1 = 1.0, B1 = 1.0); snr = 100, secondorder = true)
propagate(c, p -> 1 / p.T1)                    # R1: its noise bias, SD and RMSE (1/s)
m4 = QMTSIR(; SIR_5POINT...)
c4 = crlb(m4, nominal(m4, :SIR_WM_I); snr = 200, kmf = Free())
propagate(c4, p -> (kfm = p.PSR * p.kmf, f = p.PSR / (1 + p.PSR)))   # the forward rate, the
                                               # macromolecular fraction; r.sd.f, r.cov
```
"""
function propagate(c::CRLBResult, g)
    F = _freenames(c)
    P = length(F)
    fixed = map(_tie, c.fixed)                      # the fit's fixed values, ties as ties

    # g of the free values θ (a static vector, of dual numbers for the derivatives), as a
    # named tuple of numbers: a number becomes `(value = x,)` and is given back as a number
    function gθ(θ)
        x = g(_params(Val(F), θ, fixed))
        x isa Real && return (value = x,)
        x isa NamedTuple && all(v -> v isa Real, values(x)) && return x
        throw(ArgumentError("propagate: `g` returns a number or a named tuple of numbers " *
            "(`p -> 1 / p.T1`, `p -> (R1 = 1 / p.T1, R2 = 1 / p.T2)`); got $(typeof(x))"))
    end

    # g at the noise-free fit and at the truth
    θ̂ = SVector{P,Float64}(Tuple(c.fit[F]))
    ĝ = map(Float64, gθ(θ̂))
    G = keys(ĝ)
    xt = g(resolve(c.model, c.truth))                # g at the true values
    scalar = xt isa Real                             # a number in, numbers out
    gt = map(Float64, scalar ? (value = xt,) : xt)

    C = SMatrix{P,P,Float64}(c.cov)
    finite = all(isfinite, C)
    if c.draws !== nothing && finite
        # At crlb's draws, centred as its derived quantities' are (crlb.jl's `_derivedcrlb`): the
        # draws' mean less ĝ, the noise's own bias, kept apart only with `secondorder`
        b2 = c.noisebias === nothing ? nothing : SVector{P,Float64}(Tuple(c.noisebias[F]))
        sd, μ, Cg = _bydraws(gθ, ĝ, b2 === nothing ? θ̂ : θ̂ + b2, C, c.draws)
        nb = b2 === nothing ? nothing : map(-, μ, ĝ)
        e = _quantityerrors(μ, gt, sd, nothing)
    else
        # Its covariance and SD by the delta method (Inf when crlb's is)
        ∇g = ForwardDiff.jacobian(θ -> SVector(values(gθ(θ))), θ̂)    # length(G) × P
        Cg = finite ? Matrix(∇g * C * ∇g') : fill(Inf, length(G), length(G))
        sd = NamedTuple{G}(Tuple(finite ? sqrt.(max.(diag(Cg), 0)) : fill(Inf, length(G))))

        # The noise's own bias, when crlb computed the parameters' (`secondorder = true`), from
        # the image noise's covariance; with uncertain inputs too, c.cov holds theirs as well
        nb = if c.noisebias === nothing
            nothing
        else
            c.uncertain === nothing || throw(ArgumentError("propagate of a crlb with both " *
                "`secondorder` and `uncertain`: not yet (its covariance holds the inputs' too)"))
            b2 = SVector{P,Float64}(Tuple(c.noisebias[F]))
            NamedTuple{G}(Tuple(_derivednoisebias(gθ, θ̂, ∇g, b2, C)))
        end
        e = _quantityerrors(ĝ, gt, sd, nb)           # bias, RMSE, relative (crlb.jl)
    end

    # Each as `g` gave it: a number for a number, else the named tuple
    function out(x)
        x === nothing && return nothing
        return scalar ? x.value : x
    end
    return Propagation(out(ĝ), out(gt), out(e.bias), out(sd), out(e.rmse), out(e.relbias),
                       out(e.relsd), out(e.relrmse), Cg, out(nb), c)
end

# At the REPL: one row per quantity, its true and noise-free-fit values and errors.
function Base.show(io::IO, ::MIME"text/plain", r::Propagation)
    f(x) = isfinite(x) ? string(round(x; sigdigits = 4)) : string(x)
    pct(x) = isfinite(x) ? string(round(100 * x; sigdigits = 3), "%") : string(x)
    c = r.crlb
    how = c.draws === nothing ? "by the delta method" :
          "at $(c.draws) draws of the parameters from crlb's Gaussian"
    print(io, "propagate for ", nameof(typeof(c.model)), ": crlb's ",
          _noisetext(c.σ, c.Σ, c.averages), ", ", how,
          r.noisebias === nothing ? "" : "; bias with the noise's own, to second order")

    as(x) = x isa NamedTuple ? x : (value = x,)
    nb = r.noisebias === nothing ? nothing : as(r.noisebias)
    header = ("quantity", "true", "noise-free fit", "bias",
              (nb === nothing ? () : ("noise bias",))..., "rel bias", "SD", "rel SD", "RMSE",
              "rel RMSE")
    rows = [(string(n), f(as(r.truth)[n]), f(as(r.fit)[n]), f(as(r.bias)[n]),
             (nb === nothing ? () : (f(nb[n]),))..., pct(as(r.relbias)[n]), f(as(r.sd)[n]),
             pct(as(r.relsd)[n]), f(as(r.rmse)[n]), pct(as(r.relrmse)[n])) for n in keys(as(r.fit))]

    _print_table(io, header, rows)
end

# On one line: the model and the quantities.
Base.show(io::IO, r::Propagation) =
    print(io, "Propagation(", nameof(typeof(r.crlb.model)), ": ",
          r.fit isa NamedTuple ? join(keys(r.fit), ", ") : "one quantity", ")")
