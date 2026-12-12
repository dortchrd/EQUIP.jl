# =================================================================================================
# EQUIP's Chebyshev tables (src/numerics/tables.jl) against FastChebInterp.jl
#
#     julia --project=bench bench/tables_fastchebinterp.jl        (about a minute)
#
# The question (the owner, 2026-12-01): could FastChebInterp replace src/numerics/tables.jl's Chebyshev
# series (about 50 lines: nodes, coefficients, Clenshaw in two and three variables)? The same
# function, degrees and box: Graham's rate for the default excitation (QMTMAMT's), log T2m over
# 1-50 µs by Δ over ±500 Hz, degrees 16 × 8.
#
# Measured 2026-12-01 (FastChebInterp 1.3.1):
#   - accuracy against the exact sum, 200 random points: EQUIP 1.4e-6, FastChebInterp 1.5e-6
#   - plain numbers: 161 against 98 ns (FastChebInterp 1.6× faster)
#   - a fit's case, T2m a dual number (6 partials) and Δ (B0, a map) plain: 218 against 1900 ns,
#     FastChebInterp 8.7× slower: it takes the point as one SVector, so both coordinates become
#     dual numbers and every inner sum runs in them, where EQUIP puts the fixed variable innermost
#     and its sums stay plain (the reason for that ordering, tables.jl's header)
#   - both allocation-free
#   - its dependencies: FFTW, whose library is GPL (v2 or later), where EQUIP is MIT
# Kept: src/numerics/tables.jl's series.
# =================================================================================================
using EQUIP, FastChebInterp, StaticArrays, ForwardDiff, BenchmarkTools, Printf, Random
using EQUIP: superlorentzian
using ForwardDiff: Dual
sp = EQUIP._PowerSpectrum(sincpulse(1, 1e-3; tbw = 4, hann = true))
ours = EQUIP._GrahamTable(sp, superlorentzian)
exact(lT2, Δ) = EQUIP._grahamrate(sp, superlorentzian, exp(lT2), Δ)
lb, ub = SVector(log(1e-6), -500.0), SVector(log(50e-6), 500.0)
fci = chebinterp(x -> exact(x[1], x[2]), (16, 8), lb, ub)             # FastChebInterp, same orders
# accuracy against the exact sum at random points
rng = Xoshiro(1)
pts = [(lb[1] + rand(rng) * (ub[1] - lb[1]), lb[2] + rand(rng) * (ub[2] - lb[2])) for _ in 1:200]
ex = [exact(p...) for p in pts]
eo = maximum(abs(ours(exp(p[1]), p[2]) - e) / abs(e) for (p, e) in zip(pts, ex))
ef = maximum(abs(fci(SVector(p...)) - e) / abs(e) for (p, e) in zip(pts, ex))
@printf("largest relative error against the exact sum (200 points): EQUIP %.1e, FastChebInterp %.1e\n", eo, ef)
# speed: plain numbers; and a fit's case, T2m a dual number (6 partials), Δ (B0, a map) plain
lT2, Δ = log(12e-6), 120.0
D6 = Dual{:t}(lT2, ntuple(i -> float(i == 1), 6))
c = ours.c
x, y = EQUIP._tounit(lT2, log(1e-6), log(50e-6)), EQUIP._tounit(Δ, -500.0, 500.0)
xd = EQUIP._tounit(D6, log(1e-6), log(50e-6))
@printf("Float64:            EQUIP %6.1f ns, FastChebInterp %6.1f ns\n",
        1e9 * @belapsed(EQUIP._chebeval($c, ($x, $y))), 1e9 * @belapsed($fci(SVector($lT2, $Δ))))
@printf("T2m a dual (6):     EQUIP %6.1f ns, FastChebInterp %6.1f ns (its point promoted: both coordinates dual)\n",
        1e9 * @belapsed(EQUIP._chebeval($c, ($xd, $y))), 1e9 * @belapsed($fci(SVector($D6, $Δ))))
al(f, a...) = (f(a...); @allocated f(a...))                      # arguments passed, not captured globals
oursd(c, xd, y) = EQUIP._chebeval(c, (xd, y))
fcid(p, d, Δ) = p(SVector(d, Δ))
@printf("allocations:        EQUIP %d bytes, FastChebInterp %d bytes (dual)\n", al(oursd, c, xd, y), al(fcid, fci, D6, Δ))
@printf("values agree: EQUIP %.10e, FastChebInterp %.10e (plain); derivatives %.6e, %.6e\n",
        EQUIP._chebeval(c, (x, y)), fci(SVector(lT2, Δ)),
        ForwardDiff.partials(EQUIP._chebeval(c, (xd, y)), 1), ForwardDiff.partials(fci(SVector(D6, Δ)), 1))
