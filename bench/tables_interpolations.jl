# =================================================================================================
# EQUIP's one-variable tables against the interpolation packages
#
#     julia --project=bench bench/tables_interpolations.jl        (a few minutes)
#
# The question (the owner, 2026-12-03, "Yes to both": the rule "established numerical libraries
# wherever possible unless our own implementation provides a meaningful performance or
# functionality advantage", and why Chebyshev in one place, Lagrange in another): could a package
# replace EQUIP's own one-variable tables? Three tables, each read in fits:
#   G      the super-Lorentzian's G(x), as ln(G·e^(x²/2)) against t = ln x, t = −14 … 3.5, h = 0.01
#          (lineshapes.jl): EQUIP's quintic Hermite from the exact value and two derivatives
#   stick  the Watson stick's 21 kₗ(β) at once, β = 0 … 12.85, h = 0.05 (dispersion.jl): the same,
#          its values static vectors
#   R      the Rician factor R(s), s = 0 … 40, h = 0.01 (rician.jl): EQUIP's four-point Lagrange
#          from the values alone (no derivatives tabulated)
# against DataInterpolations' QuinticHermiteSpline (the same method as EQUIP's, from the same
# values and derivatives; for R, its CubicSpline from the values) and Interpolations' cubic
# B-spline from the values (twice continuously differentiable, as the quintic Hermite). For each:
# the error of the value and its first two derivatives against the exact function at random
# points, then the time of one evaluation in plain numbers, with a dual number of 6 partials (a
# fit's), and with nested duals (crlb's), and what each allocates.
#
# Measured 2026-12-03 (DataInterpolations 10.1.5, Interpolations 0.16.3; one thread):
#   accuracy, the largest error relative to the largest value (value, f′, f″):
#     G      EQUIP quintic 8.9e-15, 1.2e-11, 1.0e-8; DataInterpolations quintic the same;
#            Interpolations cubic 1.8e-9, 2.3e-6, 6.9e-4
#     stick  EQUIP quintic 2.5e-14, 5.1e-12, 1.2e-9; DataInterpolations quintic the same;
#            Interpolations cubic 2.5e-5, 4.0e-3, 0.78 (crlb needs the second derivative)
#     R      (the value, by region of s: [0, 0.01), [0.01, 0.5), [0.5, 11.5), [11.5, 12.5), [12.5, 40))
#            EQUIP's old Lagrange 1.0e-8, 5.5e-9, 1.9e-9, 4.1e-13, 4.0e-12; the packages' cubic
#            splines 9.8e-6, 1.2e-6, 2.1e-10, 4.1e-13, 4.2e-12 (their end condition, zero
#            curvature, against R″(0) = 2); EQUIP's quintic table (h = 0.02, with R′ and R″)
#            1.2e-12, 1.2e-12, 3.9e-13, 4.4e-13, 3.3e-12, the quadrature's own level
#   speed, plain / 6 partials / nested (ns); none allocates:
#     G      EQUIP 17 / 24 / 28; DataInterpolations 31 / 60 / 45; Interpolations 14 / 40 / 19
#     stick  EQUIP 30 / 85 / 129; DataInterpolations 90 / 392 / 283; Interpolations 34 / 155 / 85
#     R      EQUIP quintic 17 / 23 / 28; old Lagrange 11 / 45 / 27; DataInterpolations 19 / 40 / 34;
#            Interpolations 14 / 47 / 20
#   licenses: both MIT, their dependencies MIT (Interpolations adds 10 packages to EQUIP's, its
#   SparseArrays already EQUIP's through Optim; DataInterpolations 21, PrettyTables among them)
# Kept: EQUIP's quintic table for G and the stick. DataInterpolations' quintic Hermite is the same
# method and as accurate, but 2.5× (G) to 4.6× (stick) slower with a fit's dual numbers: it runs
# them through the basis, where EQUIP's chain rule keeps the interpolation in plain numbers (the
# difference that had cost a NODDIConvolved fit 25%, tables.jl's header). Interpolations' cubic
# spline, from the values alone, misses the second derivatives crlb uses (6.9e-4, 0.78) at these
# spacings. R moved from its Lagrange table onto the quintic table: 1000× more accurate near 0
# (1e-8 → 1.2e-12), one kind of table instead of two, the hand-written Lagrange gone; slower in
# plain numbers (11 → 17 ns, once per image an iteration of a Rician fit: under 1%), faster with
# dual numbers (45 → 23 ns). Results: Rician crlb within 2.8e-10, a Rician fit 6e-16.
# =================================================================================================
using EQUIP, StaticArrays, ForwardDiff, BenchmarkTools, Printf, Random
using ForwardDiff: Dual, value, partials
import DataInterpolations as DI
import Interpolations as IP

# --- the three tables, each made by EQUIP and by the packages from the same points ---------------
# (constants, so that each reader compiles for its table's type: a non-constant global costs every
# candidate a dynamic dispatch, and what it allocates is then the box, not the reader's)
const G = EQUIP._SL_TABLE
const tG = range(G.x0; step = G.h, length = length(G.v))
const S = EQUIP._STICK_TABLE
const tS = range(S.x0; step = S.h, length = length(S.v))
# R: the old table's points (s = 0, 0.01, …, 40, values alone), from the quadrature
const tR = 0.0:0.01:40.0
const vR = EQUIP._ricianR.(tR)

const dG = DI.QuinticHermiteSpline(collect(G.d2.v), collect(G.d1.v), collect(G.v.v), collect(tG))
const iG = IP.cubic_spline_interpolation(tG, collect(G.v.v))
# the stick's 21 values: DataInterpolations from a vector of static vectors, Interpolations too
const dS = try
    DI.QuinticHermiteSpline(collect(S.d2.v), collect(S.d1.v), collect(S.v.v), collect(tS))
catch e
    println("DataInterpolations' QuinticHermiteSpline with static-vector values: ", sprint(showerror, e)[1:min(end, 200)])
    nothing
end
const iS = IP.cubic_spline_interpolation(tS, collect(S.v.v))
const dR = DI.CubicSpline(vR, collect(tR))
const iR = IP.cubic_spline_interpolation(tR, vR)

# readers: value, first and second derivative
ours(tab, x, m) = EQUIP._interp(tab, x, Val(m))
oursR(s) = EQUIP._ricianRtable(s)                       # EQUIP's now: the quintic table
# EQUIP's until 2026-12-03: four-point Lagrange on the old points
function lagrangeR(s)
    u = s / 0.01
    k = clamp(floor(Int, u), 1, length(vR) - 3)
    t = u - k
    @inbounds y0, y1, y2, y3 = vR[k], vR[k+1], vR[k+2], vR[k+3]
    return (-t * (t - 1) * (t - 2) / 6) * y0 + ((t + 1) * (t - 1) * (t - 2) / 2) * y1 +
           (-(t + 1) * t * (t - 2) / 2) * y2 + ((t + 1) * t * (t - 1) / 6) * y3
end
dival(itp, x, m) = m == 0 ? itp(x) : DI.derivative(itp, x, m)
ipval(itp, x, m) = m == 0 ? itp(x) : m == 1 ? IP.gradient(itp, x)[1] : IP.hessian(itp, x)[1]

# --- accuracy ---------------------------------------------------------------------------------------
rng = Xoshiro(1)
function errors(exact, readers, lo, hi; n = 2000)
    xs = [lo + rand(rng) * (hi - lo) for _ in 1:n]
    ex = [exact(x) for x in xs]
    out = Dict{String,NTuple{3,Float64}}()
    for (name, r) in readers
        r === nothing && continue
        out[name] = ntuple(3) do m
            e = maximum(i -> maximum(abs.(r(xs[i], m - 1) .- ex[i][m])), 1:n)
            e / maximum(i -> maximum(abs.(ex[i][m])), 1:n)       # relative to the largest exact value
        end
    end
    return out
end
println("== accuracy: the largest error over 2000 random points, relative to the largest value (value, f′, f″)")
for (label, res) in (
    ("G (ln G·e^(x²/2) in ln x)", errors(EQUIP._slnode, (("EQUIP quintic Hermite", (x, m) -> ours(G, x, m)),
            ("DataInterpolations quintic Hermite", (x, m) -> dival(dG, x, m)), ("Interpolations cubic B-spline", (x, m) -> ipval(iG, x, m))),
            G.x0, last(tG) - G.h)),
    ("stick (21 kₗ(β))", errors(EQUIP._stickk, (("EQUIP quintic Hermite", (x, m) -> ours(S, x, m)),
            ("DataInterpolations quintic Hermite", dS === nothing ? nothing : (x, m) -> dival(dS, x, m)),
            ("Interpolations cubic B-spline", (x, m) -> ipval(iS, x, m))), S.x0, last(tS) - S.h)))
    println(label)
    for (name, e) in sort(collect(res))
        @printf("   %-36s %.1e   %.1e   %.1e\n", name, e...)
    end
end
# R: the value only (as R is read), against the quadrature, by region of s: near 0 R ≈ s² − s⁴,
# where a spline's end condition (zero curvature) misses R″(0) = 2
regions = ((0.0, 0.01), (0.01, 0.5), (0.5, 11.5), (11.5, 12.5), (12.5, 39.9))
ptsR = Dict(r => [r[1] + rand(rng) * (r[2] - r[1]) for _ in 1:150] for r in regions)
exR = Dict(r => EQUIP._ricianR.(ptsR[r]) for r in regions)
println("R (Rician factor; the value, against the quadrature), by region of s:")
println(" "^39, join((@sprintf("%-14s", "[$(r[1]), $(r[2]))") for r in regions)))
for (name, f) in (("EQUIP quintic Hermite (h = 0.02)", oursR), ("EQUIP's old four-point Lagrange", lagrangeR),
                  ("DataInterpolations cubic spline", s -> dR(s)), ("Interpolations cubic B-spline", s -> iR(s)))
    println("   ", rpad(name, 36), join((@sprintf("%-14.1e", maximum(abs.(f.(ptsR[r]) .- exR[r]))) for r in regions)))
end

# --- speed -------------------------------------------------------------------------------------------
D6(x) = Dual{:fit}(x, ntuple(i -> float(i == 1), 6))                       # a fit's: 6 partials
DD(x) = Dual{:outer}(Dual{:inner}(x, 1.0), Dual{:inner}(1.0, 0.0))         # crlb's: nested
allocs(f, x) = (f(x); @allocated f(x))                                      # behind a function barrier
function timings(label, readers, x)
    println(label)
    for (name, f) in readers
        f === nothing && continue
        tp = @belapsed $f($x)
        d = D6(x); td = @belapsed $f($d)
        n = DD(x); tn = try; @belapsed $f($n); catch; NaN; end
        a = allocs(f, d)
        @printf("   %-36s plain %6.1f ns   6 partials %6.1f ns   nested %6.1f ns   allocates %d bytes\n",
                name, 1e9tp, 1e9td, 1e9tn, a)
    end
end
println("\n== speed: one evaluation (the value; BenchmarkTools' minimum)")
timings("G at t = ln(0.3)", (("EQUIP quintic Hermite", x -> EQUIP._interp(G, x)), ("DataInterpolations quintic Hermite", x -> dG(x)),
                              ("Interpolations cubic B-spline", x -> iG(x))), log(0.3))
timings("stick at β = 3.7", (("EQUIP quintic Hermite", x -> EQUIP._interp(S, x)),
                              ("DataInterpolations quintic Hermite", dS === nothing ? nothing : x -> dS(x)),
                              ("Interpolations cubic B-spline", x -> iS(x))), 3.7)
timings("R at s = 2.3", (("EQUIP quintic Hermite (h = 0.02)", oursR), ("EQUIP's old four-point Lagrange", lagrangeR),
                          ("DataInterpolations cubic spline", x -> dR(x)),
                          ("Interpolations cubic B-spline", x -> iR(x))), 2.3)
