# =================================================================================================
# The checks behind montecarlo's verdict rules: when the fits are too few to judge crlb, how tails
# differ from spread, and what bounds, unconverged fits and second order's advice do to the
# verdict. Part 1 draws fits from known distributions against crlb's SD = 1, bias = 0; part 2
# runs montecarlo on cases where crlb is known to hold or fail and prints what the verdict weighs.
#
# Use the same seeds for all settings of a comparison to isolate the effect of each change.
# =================================================================================================

using EQUIP, Random, Statistics, Printf

# --- Part 1: fits from known distributions ------------------------------------------------------

# The earlier rule's acceptance of crlb (SD 1, bias 0): within the tolerance, or 3 standard errors
held_before(x) = (k = length(x); s = std(x);
                  abs(1 / s - 1) <= max(0.10, 3 / sqrt(2(k - 1))) &&
                  abs(mean(x)) / s <= max(0.2, 3 / sqrt(k)))
rng = Xoshiro(1)
println("how often the earlier rule let crlb hold (2000 sets of fits a cell)")
@printf("%-14s", "fits"); foreach(k -> @printf("%8d", k), (100, 200, 300, 500, 1000)); println()
for (label, s, b) in (("SD 20% off", 1.2, 0.0), ("SD 30% off", 1.3, 0.0), ("bias 0.3 SD", 1.0, 0.3))
    @printf("%-14s", label)
    for k in (100, 200, 300, 500, 1000)
        @printf("%8.3f", count(_ -> held_before(b .+ s .* randn(rng, k)), 1:2000) / 2000)
    end
    println()
end

# Compare the middle of the fits with their full spread.
robust(x) = 1.4826 * median(abs.(x .- median(x)))
# Add a small group far out to see how much it moves each measure.
mix(k, s, ε, at) = [rand(rng) < ε ? at + 0.5randn(rng) : s * randn(rng) for _ in 1:k]
println("\nthe robust SD (crlb's SD = 1), mean of 400 sets of 2000 fits")
for (label, gen) in (("Gaussian, SD 1.3", k -> 1.3randn(rng, k)),
                     ("Gaussian, SD 0.8", k -> 0.8randn(rng, k)),
                     ("SD 1, 2% at +7", k -> mix(k, 1.0, 0.02, 7.0)),
                     ("SD 1, 0.5% at +7", k -> mix(k, 1.0, 0.005, 7.0)),
                     ("SD 1.3, 2% at +9", k -> mix(k, 1.3, 0.02, 9.0)))
    sets = [gen(2000) for _ in 1:400]
    @printf("%-18s SD %.3f  robust SD %.3f\n", label, mean(std, sets), mean(robust, sets))
end

# --- Part 2: montecarlo on known cases ----------------------------------------------------------

# Compare with the prediction actually judged, which may include a remedy.
function report(label, mc)
    println("\n== ", label, ": ", count(s -> s != EQUIP.NotFitted && s != EQUIP.InvalidData,
            mc.result.status), " fitted, ", round(100 * mc.converged; digits = 2), "% converged")
    for p in keys(mc.sd)
        c = EQUIP._judgedcrlb(mc, p)
        @printf("  %-6s SD/crlb %6.3f  robust/crlb %6.3f  bias off %6.3f", p, mc.sd[p] / c.sd[p],
                mc.robustsd[p] / c.sd[p], (c.bias[p] - mc.bias[p]) / mc.sd[p])
        @printf("  far %5.2f%%  bound %5.1f%%  %s\n", 100 * mc.far[p], 100 * mc.onbound[p],
                mc.verdict[p])
    end
end

m16 = QMTSIR(; SIR_16POINT...)
θl = nominal(m16, :SIR_lesion)
# Keep the tissue and noise draws fixed while changing SNR or the solver.
lesion(; kw...) = montecarlo(m16, θl; noise = :gaussian, kmf = Free(), rng = MersenneTwister(1),
                             kw...)
for snr in (50, 100, 150, 200)
    report("16-point SIR, lesion, kmf fitted, SNR $snr", lesion(; snr, n = 2000, starts = :model))
end
report("the same, SNR 100, 200 copies", lesion(; snr = 100, n = 200, starts = :model))
report("the same, SNR 100, one iteration from the truth",
       lesion(; snr = 100, n = 2000, solver = EQUIP.LM(maxiter = 1)))
ms = SMTFreeWater(b = [0, 500, 1000, 2000, 3000, 4500])
report("SMT with free water near zero, SNR 100",
       montecarlo(ms, (S0 = 1000.0, vax = 0.6, Dax = 2.2e-3, viso = 0.02, Diso = 3.0e-3);
                  noise = :gaussian, snr = 100, n = 2000, rng = MersenneTwister(1)))
mi = IVIM(b = [0, 10, 20, 50, 100, 200, 400, 600, 800, 1000])
θi = (S0 = 1000.0, f = 0.05, Dstar = 10e-3, D = 0.8e-3)
report("IVIM, SNR 30", montecarlo(mi, θi; noise = :gaussian, snr = 30, n = 2000,
                                  rng = MersenneTwister(1)))
report("IVIM, SNR 30, second order", montecarlo(mi, θi; noise = :gaussian, snr = 30, n = 2000,
                                                rng = MersenneTwister(1), secondorder = true))
