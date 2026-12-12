# =================================================================================================
# SIR's PSR against the macromolecular pool's saturation by the inversion, Sm, and its R1, R1m
#
#     julia --project=. bench/magnetizationtransfer/sir_sm.jl        (under a minute)
#
# The question (the owner, 2026-11-30, after mamt_gbloch.jl part 7 gave Sm 0.46 for the 1-ms block
# with the super-Lorentzian at T2m 12 µs, against QMTSIR's 0.83 from the Gaussian): "I'm pretty
# sure our PSRs would be much, much larger if we use that Sm, which kind of points to maybe the
# line shape is off. I can't think of anything else in the model that is wrong that would account
# for that." Noise-free fits, white matter (SIR_WM_II's R1f and Sf, kmf 12.5 /s), the 4-point
# scheme (Dortch 2018, kmf fixed at 12.5) and a dense one (24 TIs, 5 ms-5 s, TD 3 s, kmf free):
#   A. data that give PSR P with Sm 0.83, refitted with gBloch's Sm (0.45: T2m 12 µs and white
#      matter's exchange; 0.38: 15 µs)
#   B. truth PSR 0.15, Sm 0.45, R1m faster than R1f, fitted the standard way (Sm 0.83, R1m = R1f)
#   C. truth MPF 0.212 (PSR 0.269, the white matter of Assländer et al., Imaging Neurosci 2024,
#      unconstrained qMT with gBloch), Sm 0.45, R1m 1-8 /s, fitted the standard way; and the
#      residuals of the dense fit
#
# Measured 2026-11-30:
#   A. PSR up 30-34% with 0.45, 37-43% with 0.38, either scheme: 0.12 → 0.157, 0.15 → 0.197,
#      0.20 → 0.267 (MPF 0.21). PSR goes as 1/(Sf − Sm).
#   B. A fast R1m lowers the standard fit's PSR further, not back: 0.115 at R1m = R1f, 0.079 at
#      4 /s, 0.052 at 8 /s (4-point; the dense scheme alike), the apparent R1f up (1.30 at 4 /s).
#   C. MPF 0.212 with Sm 0.45 and R1m 4 /s comes out PSR 0.12-0.14 (MPF 0.11-0.12), apparent R1f
#      1.1-1.5 /s (true R1f 0.55-1.0): standard white-matter SIR values. The dense fit's residuals
#      1e-9 of M0f: one TD's recovery is a biexponential, which the standard model's five
#      parameters fit exactly, so SIR's data cannot tell (PSR, Sm, R1m) apart. So SIR agreeing
#      with saturation methods does not settle the lineshape: a smaller Sm and a faster R1m bias
#      its PSR in opposite directions and can cancel. Breaking the tie needs a measurement that
#      moves Sm alone (two inversion pulses of different durations) or R1m alone.
# =================================================================================================

using EQUIP, Printf
using EQUIP: noisefree

m4 = QMTSIR(; SIR_4POINT...)                                        # kmf fixed at 12.5
TIs = exp10.(range(log10(0.005), log10(5.0), 24))
mdense = QMTSIR(TI = TIs, TD = fill(3.0, length(TIs)))              # kmf free
SCHEMES = (("4-point, kmf fixed", m4, (;)), ("dense, kmf free", mdense, (kmf = Free(),)))
base = merge(nominal(m4, :SIR_WM_II), (kmf = 12.5,))
noisefree(m, θ) = simulate(m, θ; noise = :gaussian, snr = 1e9, n = 1)
mpf(p) = p / (1 + p)

println("A. data giving PSR P with Sm 0.83, refitted with gBloch's Sm")
for (name, m, kw) in SCHEMES, P in (0.10, 0.12, 0.15, 0.20)
    Y = noisefree(m, merge(base, (PSR = P,)))
    f(Sm) = fit(m, Y; Sm, kw...).params.PSR[1]
    p83, p45, p38 = f(0.83), f(0.45), f(0.38)
    @printf("  %-18s PSR %.3f with 0.83 → %.3f (MPF %.3f, %+.0f%%) with 0.45, %.3f (%+.0f%%) with 0.38\n",
            name, p83, p45, mpf(p45), 100(p45 / p83 - 1), p38, 100(p38 / p83 - 1))
end
println("B. truth PSR 0.15, Sm 0.45, R1m as given; fitted with Sm 0.83, R1m = R1f")
for (name, m, kw) in SCHEMES, R1m in (1.0, 2.0, 4.0, 8.0)
    r = fit(m, noisefree(m, merge(base, (PSR = 0.15, Sm = 0.45, R1m))); kw...).params
    @printf("  %-18s R1m %.0f /s: PSR %.3f, apparent R1f %.2f\n", name, R1m, r.PSR[1], r.R1f[1])
end
println("C. truth MPF 0.212 (PSR 0.269), Sm 0.45; fitted with Sm 0.83, R1m = R1f")
for (name, m, kw) in SCHEMES, R1f in (1.0, 0.55), R1m in (1.0, 2.0, 4.0, 8.0)
    θ = merge(base, (PSR = 0.269, Sm = 0.45, R1f, R1m))
    Y = noisefree(m, θ)
    r = fit(m, Y; kw...)
    p = r.params
    fitted = merge(base, (PSR = p.PSR[1], R1f = p.R1f[1], Sf = p.Sf[1], M0f = p.M0f[1]), haskey(p, :kmf) ? (kmf = p.kmf[1],) : (;))
    res = maximum(abs, vec(Y) .- vec(noisefree(m, fitted)))
    @printf("  %-18s R1f %.2f, R1m %.0f /s: PSR %.3f (MPF %.3f), apparent R1f %.2f, largest residual %.0e of M0f\n",
            name, R1f, R1m, p.PSR[1], mpf(p.PSR[1]), p.R1f[1], res)
end
