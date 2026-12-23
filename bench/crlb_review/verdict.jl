# =================================================================================================
# montecarlo's verdict on crlb: the numbers it weighs, for five cases, and what it costs a run.
# crlb's SD against the fits' (as the validation judges it: within 10%), its bias against theirs
# (within 0.2 SD), the robust SD (1.4826 × the median absolute deviation) and the fits far out
# (beyond 4 robust SDs of the median), and the same two differences for the remedy crlb where it
# was computed; then the time of the run and of the verdict's parts.
#
#   julia -t 4 --project=test bench/crlb_review/verdict.jl     (about 3 minutes: mostly compiling)
#
# Measured 2026-12-23 on the crlb-verdict branch, 4 threads, 2000 fits a case (Gaussian noise,
# the model's starts):
#   16-point SIR, lesion, kmf fitted, SNR 100: crlb's SD 16–49% below the fits' for PSR, R1f, Sf,
#     kmf, MPF; the robust SD within 9% of crlb's; 0.85–2.75% of the fits far out: tails. M0f
#     holds. The fits far out are all at fast exchange (kmf above about 60 s⁻¹, PSR near 0.095,
#     against 20 and 0.05; scratch check, not printed here).
#   the same at SNR 200: SDs within 6%; PSR's bias 0.204 SD off at first order ("bias off: try
#     secondorder = true"), 0.03 with second order (montecarlo with it: holds); 0–0.15% far out.
#   VFA T1 (6 angles) at SNR 100: holds at first order (T1's 2.6% bias is 0.11 SD).
#   DTI, grey matter, SNR 20: the tensor holds; FA's SD 33% too large and its bias 0.95 SD off by
#     the delta method; with draws (`mc.remedy`) it holds.
#   T2 decay, least squares on magnitude data, SNR 20: T2's bias 1.3 SD off with crlb for Gaussian
#     noise, 0.03 SD with noise = :rician.
# The robust SD alone does not tell tails from spread: a few percent of fits far out move it by
# 5–10% (MPF's, at SNR 100, 11% from the draws' SD), against the SD's tolerance of 10%. The
# fraction far out does not depend on the SD's size (6 in 100 000 for Gaussian estimates).
# Cost at 10 000 fits: the run, verdict and remedy included, 36–69 ms; of it the robust SDs
# 0.5–0.8 ms, `onbound` 0.06 ms (4 ms before it checked each map whole). Second order is pointed
# to, not tried: in the validation group (test/runtests.jl validation) its one QMTMAMT remedy took
# 85 s to compile, DKI's 12 s, and the group 598 s against main's 452 s; without it, 447 s.
# =================================================================================================

using EQUIP, Random, Statistics

function report(label, mc)
    println("\n== ", label, ": ", mc.n, " fits, ", round(100 * mc.converged; digits = 2),
            "% converged")
    println(rpad("quantity", 9), lpad("crlb/SD-1", 10), lpad("bias off", 10), lpad("robust", 9),
            lpad("far", 8), lpad("bound", 8), lpad("remedy: SD, bias", 20), "  verdict")
    c, r = mc.crlb, mc.remedy
    for p in keys(mc.sd)
        sdoff(x) = round(x.sd[p] / mc.sd[p] - 1; digits = 3)
        biasoff(x) = round((x.bias[p] - mc.bias[p]) / mc.sd[p]; digits = 3)
        println(rpad(string(p), 9), lpad(sdoff(c), 10), lpad(biasoff(c), 10),
                lpad(round(c.sd[p] / mc.robustsd[p] - 1; digits = 3), 9),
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
