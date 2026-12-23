# =================================================================================================
# The checks behind montecarlo's verdict rules: when the fits are too few to judge crlb, how tails
# differ from spread, and what bounds, unconverged fits and second order's advice do to the
# verdict. Part 1 draws fits from known distributions against crlb's SD = 1, bias = 0; part 2
# runs montecarlo on cases where crlb is known to hold or fail and prints what the verdict weighs.
# Use the same seeds for all settings of a comparison to isolate the effect of each change.
#
#   julia -t 4 --project=test bench/crlb_review/verdict_checks.jl     (about 1 minute)
#
# Measured 2026-12-23 on crlb-verdict after the review (6f021e2), 4 threads:
# Few copies. Under the first rule (a difference counted only beyond 3 standard errors too), a
#   crlb SD 20% off held with 100 fitted copies 81% of the time, with 200 35%, with 300 12%, with
#   500 0.9%; 30% off held 39% of the time with 100; a bias 0.3 SD off held 50% with 100. From
#   500 copies the 3 standard errors (9.5% of an SD, 0.13 SD of a mean) are inside the tolerances
#   and never bind: hence verdicts from 500 fitted copies, none below.
# Tails against spread. The first rule called tails wherever more than 0.5% of the fits lay
#   beyond 4 robust SDs: the lesion at SNR 50 too, where the bulk is off as well (robust SD/crlb:
#   PSR 1.58, MPF 1.55, R1f 1.18; kmf 0.83, 16% of its fits on the bound at 1), and free water
#   near zero (viso's robust SD a tenth of crlb's, 47% of its fits on the bound at 0). Synthetic:
#   a Gaussian of SD 1.3 or 0.8 has a robust SD of 1.3 or 0.8 (spread); 2% or 0.5% of the fits
#   at +7 SD move it to 1.023 or 1.003 (tails); both together (bulk SD 1.3, 2% at +9) to 1.335
#   (spread). Fits far out pull the robust SD up a little: in the lesion at SNR 100 (SD 1.2–2.0 ×
#   crlb's) PSR's ranged 1.06–1.11 × crlb's over 12 runs, MPF's 1.07–1.13 × the draws' SD, so
#   the bulk's tolerance is 15%, not the SD's 10% (at 10%, 5 of 12 runs called MPF spread).
#   Fits far out can only widen the SD, so tails needs a wider SD as well (the review): with free
#   water 0.1 at SNR 150 viso's SD is 0.66 × crlb's, its robust SD 0.95 ×, 26% of its fits on
#   the bound at 0 and none far out: spread (tails under the second rule).
# Unconverged fits. One iteration from the truth (0% converged) gave PSR, M0f and MPF "holds" in
#   the lesion at SNR 100, where the converged fits' PSR SD is twice crlb's: verdicts need 99% of
#   all copies converged. Fits from realistic runs converge at 99.78–100%.
# Second order's advice, given wherever crlb is first order. In the lesion at SNR 200 PSR's bias
#   is 0.204 SD off at first order and 0.020 with second order (with the data from Sm = 0.75
#   against the 0.83 assumed, 0.206, mended the same way); at SNR 150, beside kmf's tails, -0.21
#   to -0.28 SD and -0.05 to +0.01 with it (4 seeds, not printed here). In IVIM at SNR 30 S0's
#   bias (-0.32 SD, beside f, D and D* off) turns to +0.27 SD: the run with second order says
#   "bias off" without the suggestion.
# Remedies. DTI at SNR 20 (FA, AD, RD within 3% with draws); at exact isotropy FA has no
#   delta-method SD, and the draws' SD is within 0.2% of the fits', their bias within 0.05 SD
#   (holds with draws; "-" before the review); DTI at SNR 10, least squares on magnitude data
#   (the tensor holds with noise = :rician, FA with draws and noise = :rician); DKI crossing at
#   SNR 100 (AK's bias -0.22 SD by the delta method, +0.05 with draws).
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
# A bound narrows the SD while the bulk still spreads as predicted: not tails
report("SMT with free water 0.1, SNR 150",
       montecarlo(ms, (S0 = 1000.0, vax = 0.6, Dax = 2.2e-3, viso = 0.1, Diso = 3.0e-3);
                  noise = :gaussian, snr = 150, n = 2000, rng = MersenneTwister(1)))
# At exact isotropy the delta method has no SD for FA; the draws predict it
md = DTI(b = [zeros(6); fill(1000.0, 30)], g = uniformdirections(36))
report("DTI, isotropic, SNR 20",
       montecarlo(md, (S0 = 1000.0, Dxx = 0.82e-3, Dyy = 0.82e-3, Dzz = 0.82e-3, Dxy = 0.0,
                       Dxz = 0.0, Dyz = 0.0); noise = :gaussian, snr = 20, n = 2000,
                  rng = MersenneTwister(1)))
mi = IVIM(b = [0, 10, 20, 50, 100, 200, 400, 600, 800, 1000])
θi = (S0 = 1000.0, f = 0.05, Dstar = 10e-3, D = 0.8e-3)
report("IVIM, SNR 30", montecarlo(mi, θi; noise = :gaussian, snr = 30, n = 2000,
                                  rng = MersenneTwister(1)))
report("IVIM, SNR 30, second order", montecarlo(mi, θi; noise = :gaussian, snr = 30, n = 2000,
                                                rng = MersenneTwister(1), secondorder = true))
