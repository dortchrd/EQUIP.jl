# =================================================================================================
# Can the profile condition be ProtocolDesign's default? The optimizer suite's designs beyond the
# lesion (bench/design/problems.jl: SIR 4 and 8 points with kmf fixed, T1 by inversion recovery
# with a TD per point at 4 and 6 points, myelin water's biexponential T2, pulsed MT by Yarnykh's
# model), each fit starting as `fit` starts it (`starts = :model`, so the profile's fits also
# start from the model's grids). Each design searched three ways, the same 4 starts and seed:
#
#   crlb          no profile, crlb's pick (today's default)
#   profile       `profile = 0.5`, crlb's pick
#   auto          `profile = 0.5`, the starts' protocols chosen by fits (montecarlo(r))
#
# then each pick scored by fits on two seeds shared by all (the design's objective, 10,000 fits
# a scenario, Gaussian noise), with crlb's verdicts at the first seed.
#
# 2026-12-24 (4 threads, 20 minutes, 13 of them MT's profile search). The search's time without
# and with the profile, whether crlb's pick passes it, crlb's objective at its pick, and each
# pick's objective by fits (mean of the two seeds):
#
#                         time (s)          crlb's pick   crlb's     by fits:
#                         crlb   profile    profile       objective  crlb      profile   auto
#   SIR 4-point            2       12  6×   passes        0.243      0.245     0.244     0.244
#   SIR 8-point           35      137  4×   passes        0.258      0.268     0.268     0.268
#   T1 IR, 4-point         0.3      2  6×   fails         0.00132    0.00237   0.00158   0.00158
#   T1 IR, 6-point         1        8  9×   passes        0.00126    0.122     0.122     0.122
#   T2 biexp, 8 echoes     0.3     12 42×   fails, none   1.21       183       109       103
#   pulsed MT, 6 images    2      757 418×  fails, none   4.73       1.04e6    1.38e6    8.1e4
#
# - Where crlb holds (SIR with kmf fixed: every verdict `:holds`), the profile changes nothing and
#   costs 4–6× the search.
# - Where crlb's pick has a valley near it (T1 at 4 points, the biexponential), the profile's
#   picks are better by fits (33%, 40%), the choice by fits a little more (44%).
# - Where no protocol passes (biexponential, MT), the search minimizes the shortfall instead,
#   42–418× slower; MT's own pick is worse by fits, the choice among its starts 13× better.
# - Where every candidate fails far from the minimum (T1 at 6 points: T1 biased in the third
#   tissue, 8.6% error by fits against crlb's 0.9%, all four starts alike; MT: the fits fail,
#   every verdict inconclusive), neither the profile nor the choice fixes it: only the fits'
#   verdicts and scores show it. Auto (profile, then fits) was never worse than crlb's pick.
#
# Run from the repository folder (4 threads):
#   julia -t auto --project=test bench/design/auto/profiledefault.jl [NAME ...]
#
# Runs with EQUIP at 0e5108e: it uses options removed since (docs/decisions.md, 2026-12-26).
# =================================================================================================

using EQUIP, Random, Printf, Statistics

const FOUR = [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]
# Scan time (s) of an SIR or inversion recovery protocol: each point's TI and TD, 0.3 s readout
st(m) = sum(m.TI .+ m.TD .+ 0.3)
sirkw = (snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
         constraints = m -> m.TI .+ m.TD .- 0.5, scantime = st)
const WM = (PSR = 0.15, kmf = 20.0, T2f = 0.040, T2m = 12e-6, M0f = 1.0, R1m = 1.0, R1obs = 1.1,
            B1 = 1.0, B0 = 0.0)
const LES = merge(WM, (PSR = 0.08, T2f = 0.070, R1obs = 0.85))

# The suite's problems (problems.jl), as (name, the design's keywords but `profile`)
problem(name) = name == :sir4 ?
    (QMTSIR(; SIR_4POINT..., magnitude = false),
     scenarios(QMTSIR, FOUR; kmf = 12.5, starts = :model), sirkw) :
    name == :sir8 ?
    (QMTSIR(TI = collect(range(0.02, 2.0, 8)), TD = fill(1.0, 8), magnitude = false),
     scenarios(QMTSIR, FOUR; kmf = 12.5, starts = :model), sirkw) :
    name in (:t1_4, :t1_6) ? let n = name == :t1_4 ? 4 : 6
        (T1IRTD(TI = collect(range(0.05, 2.0, n)), TD = fill(1.0, n)),
         scenarios(T1IRTD, nominal(T1IRTD; T1 = 1.0); vary = (T1 = [0.6, 1.0, 1.5, 2.0],),
                   starts = :model),
         (snr = 200, acquisition = (TI = (0.01, 5.0), TD = (0.01, 5.0)), scantime = st,
          weights = (M0 = 0, Sf = 0, T1 = 1)))
    end :
    name == :t2 ?
    (T2BiexpDecay(TE = collect(range(0.01, 0.2, 8))),
     scenarios(T2BiexpDecay, (S0 = 1.0, fshort = 0.15, T2short = 0.02, T2long = 0.08);
               vary = (fshort = [0.05, 0.25],), starts = :model),
     (snr = 200, acquisition = (TE = (0.005, 0.3),), scantime = m -> 1.0)) :
    (QMTYarnykh(offset = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3], B1e = fill(6.0, 6), tm = 0.012,
                ts = 0.002, TR = 0.030, FA = 10),
     scenarios(QMTYarnykh, [WM, LES]; starts = :model),
     (snr = 100, acquisition = (offset = (1e3, 50e3), B1e = (1.0, 12.0)),
      constraints = m -> 25.6 .- m.B1e .^ 2 .* m.tm ./ m.TR, scantime = m -> 1.0))

# Where crlb's verdict is not `:holds`: "parameter verdict (scenario)", or "every one holds"
function notholding(mc)
    out = String[]
    for (k, q) in enumerate(mc.results), (p, v) in pairs(q.verdict)
        v === :holds || push!(out, "$p $v ($k)")
    end
    return isempty(out) ? "every one holds" : join(out, ", ")
end

# One problem: the three searches, then each pick on the yardstick
function measure(name)
    m, ss, kw = problem(name)
    off = ProtocolDesign(m, ss; kw...)
    on = ProtocolDesign(m, ss; kw..., profile = 0.5)
    println("== ", name, ": ", length(ss), " scenarios, ", length(off.lower), " dimensions")
    flush(stdout)
    for d in (off, on)                   # compiled first, so the times compare the searches
        design(d; starts = 1, generations = 2, rng = Xoshiro(9))
    end
    montecarlo(off, m; noise = :gaussian, n = 100, rng = Xoshiro(9))
    t1 = @elapsed r1 = design(off; starts = 4, rng = Xoshiro(1))
    t2 = @elapsed r2 = design(on; starts = 4, rng = Xoshiro(1))
    t3 = @elapsed c = montecarlo(r2; noise = :gaussian, rng = Xoshiro(2))
    flagged = EQUIP._profilefailures(off, r1.protocol, 0.5)
    @printf("  searches: crlb %.0f s, profile %.0f s (%.1f×), fits %.0f s; crlb's pick %s \
             the profile\n", t1, t2, t2 / t1, t3, isempty(flagged) ? "passes" : "FAILS")
    @printf("  crlb's objective: crlb's pick %.4g, profile's %.4g; the starts by fits %s\n",
            r1.value, r2.value, join(map(v -> @sprintf("%.4g", v), c.values), " "))
    for (label, p) in (("crlb", r1.protocol), ("profile", r2.protocol), ("auto", c.protocol))
        y = [montecarlo(off, p; noise = :gaussian, rng = Xoshiro(s)) for s in (101, 102)]
        v = map(q -> q.value, y)
        @printf("  %-8s by fits %.4g [%.4g–%.4g]; %s\n", label, mean(v), minimum(v),
                maximum(v), notholding(y[1]))
        println("      ", join((string(k, " ", round.(getfield(p, k); digits = 3))
                                for k in keys(kw.acquisition)), "  "))
    end
    flush(stdout)
end

const ALL = (:sir4, :sir8, :t1_4, :t1_6, :t2, :mt)
for name in (isempty(ARGS) ? ALL : Symbol.(ARGS))
    measure(name)
end
