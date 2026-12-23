# =================================================================================================
# montecarlo's verdict on crlb: the numbers it weighs, for five cases, and what it costs a run.
# crlb's SD against the fits' (as the validation judges it: within 10%), its bias against theirs
# (within 0.2 SD), the robust SD (1.4826 × the median absolute deviation) and the fits far out
# (beyond 4 robust SDs of the median), and the same two differences for the remedy crlb where it
# was computed; then the time of the run and of the verdict's parts.
#
# Run with Julia on four threads in the test environment. Use the same noise seed at each SNR
# so the comparison measures how the fits change as the noise falls.
# =================================================================================================

using EQUIP, Random, Statistics

# Put both predictions beside the measured spread to show what the extra options change.
function report(label, mc)
    println("\n== ", label, ": ", mc.n, " fits, ", round(100 * mc.converged; digits = 2),
            "% converged")
    println(rpad("quantity", 9), lpad("crlb/SD-1", 10), lpad("bias off", 10), lpad("rob/CR", 9),
            lpad("far", 8), lpad("bound", 8), lpad("remedy: SD, bias", 20), "  verdict")
    c, r = mc.crlb, mc.remedy
    for p in keys(mc.sd)
        # Express both differences relative to the fits' SD, as in the agreement test.
        sdoff(x) = round(x.sd[p] / mc.sd[p] - 1; digits = 3)
        biasoff(x) = round((x.bias[p] - mc.bias[p]) / mc.sd[p]; digits = 3)
        println(rpad(string(p), 9), lpad(sdoff(c), 10), lpad(biasoff(c), 10),
                lpad(round(mc.robustsd[p] / EQUIP._judgedcrlb(mc, p).sd[p]; digits = 3), 9),
                lpad(round(100 * mc.far[p]; digits = 2), 8),
                lpad(round(100 * mc.onbound[p]; digits = 2), 8),
                lpad(r === nothing ? "-" : string(sdoff(r), ", ", biasoff(r)), 20), "  ",
                mc.verdict[p])
    end
end

m16 = QMTSIR(; SIR_16POINT...)
θl = nominal(m16, :SIR_lesion)
mv = T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015)
md = DTI(b = [zeros(6); fill(1000.0, 30)], g = uniformdirections(36))
θd = (S0 = 1000.0, Dxx = 0.9e-3, Dyy = 0.82e-3, Dzz = 0.74e-3, Dxy = 0.0, Dxz = 0.0, Dyz = 0.0)
mt = T2Decay(TE = 0.01:0.01:0.32)
cases = (
    ("16-point SIR, lesion, kmf fitted, SNR 100",
     n -> montecarlo(m16, θl; noise = :gaussian, snr = 100, n, kmf = Free(), starts = :model,
                     rng = MersenneTwister(1))),
    ("16-point SIR, lesion, kmf fitted, SNR 200",
     n -> montecarlo(m16, θl; noise = :gaussian, snr = 200, n, kmf = Free(), starts = :model,
                     rng = MersenneTwister(1))),
    ("the same, secondorder = true",
     n -> montecarlo(m16, θl; noise = :gaussian, snr = 200, n, kmf = Free(), starts = :model,
                     rng = MersenneTwister(1), secondorder = true)),
    ("VFA T1, SNR 100",
     n -> montecarlo(mv, (M0 = 1000.0, T1 = 1.0, B1 = 1.0); noise = :gaussian, snr = 100, n,
                     starts = :model, rng = MersenneTwister(1))),
    ("DTI, grey matter, SNR 20",
     n -> montecarlo(md, θd; noise = :gaussian, snr = 20, n, starts = :model,
                     rng = MersenneTwister(1))),
    ("T2 decay, least squares on magnitude data, SNR 20",
     n -> montecarlo(mt, (S0 = 1.0, T2 = 0.08); noise = :rician, snr = 20, n, starts = :model,
                     rng = MersenneTwister(1))),
)
for (label, run) in cases
    report(label, run(2000))
end

println("\n== cost at 10 000 fits (after compiling)")
for (label, run) in cases[[1, 2, 5]]
    run(10_000)
    t = minimum(@elapsed(run(10_000)) for _ in 1:3)
    mc = run(10_000)
    tb = minimum(@elapsed(EQUIP.onbound(mc.result)) for _ in 1:3)
    tr = minimum(@elapsed(foreach(p -> EQUIP._robust(Float64.(mc.result.params[p])),
                                  keys(mc.result.params))) for _ in 1:3)
    println(rpad(label, 45), " run ", round(1e3 * t; digits = 1), " ms; onbound ",
            round(1e3 * tb; digits = 2), " ms; robust SDs (parameters) ",
            round(1e3 * tr; digits = 2), " ms; remedy ",
            mc.remedy === nothing ? "none" : "computed")
end
