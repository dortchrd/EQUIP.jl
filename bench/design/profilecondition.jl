# =================================================================================================
# The profile condition in ProtocolDesign (`profile = 0.5`), checked against its prototype
# (branch design-profile-proto, bench/design/profile/): SIR's PSR with kmf free, SNR 100, the
# lesion or white matter (SIR_WM_I). For 5, 6 and 8 points, `design` with the condition (4
# starts, rounded to 10 ms, as the prototype's grid); each start's protocol scored by crlb and by
# Monte Carlo (10 000 fits that start by the model's rules, relative MSE of PSR × scan time, two
# noise seeds), as the prototype's.
#
# 2026-12-23, branch design-profile (Monte Carlo of each start's protocol rounded to 10 ms, seed 1
# / seed 2; the prototype's, searched on the 10 ms grid: lesion 3.7–7.6, white matter 0.34–0.43):
#   lesion  5 points: 26.3 / 25.0, 10.3, 8.2, 4.5 (unrounded 19.5, 9.9, 7.1, 4.1; at 1 ms the same)
#           6 points: 3.8 / 4.6, 3.1, 4.1, 4.2;  8 points: 5.3, 4.9, 5.6 / 6.5, 4.9 / 5.5
#   white matter: 5 points 0.41–0.45, 6 points 0.38–0.40, 8 points 0.34–0.38; all converged
# The lesion's 5-point starts keep the condition (ρ = 0.50–0.52 at +3 SDs) and still spread up to
# 19.5: their profile stays flat out to 10 SDs (D 4.5–5.5, as every protocol the condition
# admits) and differs only farther out, where the good ones rise again (D 8.8–20.7 at 20 SDs) and
# the worst dips (4.2 at 15 SDs). The search's own choice, the lowest crlb (1.110), was the worst.
#
# Run from the repository folder (about 5 minutes per tissue on 4 threads):
#   julia -t 4 --project=test bench/design/profilecondition.jl lesion
#   julia -t 4 --project=test bench/design/profilecondition.jl wm
#
# Runs with EQUIP at 6affc6e: it uses `profile`, removed since (docs/decisions.md, 2026-12-26).
# =================================================================================================

using EQUIP, Random, Statistics, Printf
using EQUIP: BestOf

const TISSUE = isempty(ARGS) ? "lesion" : ARGS[1]
const θ = nominal(QMTSIR, TISSUE == "wm" ? :SIR_WM_I : :SIR_lesion)
const SNR = 100
const KSTARTS = [2.0, 5.0, 12.0, 30.0, 80.0]

# Scan time (s): each point's TI and TD, and 0.3 s of readout
scantime(m) = sum(m.TI .+ m.TD .+ 0.3)

# The objective with the condition: PSR alone weighted, kmf free and started from BestOf in the
# profile's fits
function profiledesign(N)
    m = QMTSIR(TI = collect(range(0.02, 2.0, N)), TD = fill(1.0, N), magnitude = false)
    s = Scenario(QMTSIR, θ; kmf = Free(start = BestOf(KSTARTS)))
    return ProtocolDesign(m, s; snr = SNR, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                          scantime, constraints = m -> m.TI .+ m.TD .- 0.5,
                          weights = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0), profile = 0.5)
end

# Monte Carlo's relative MSE of PSR × T, its standard error, and the fits converged
function mcscore(m, seed)
    mc = montecarlo(m, θ; noise = :gaussian, snr = SNR, n = 10_000, kmf = Free(),
                    starts = :model, rng = MersenneTwister(seed))
    P = Float64.(mc.result.params.PSR)
    e2 = ((P .- θ.PSR) ./ θ.PSR) .^ 2 .* scantime(m)
    return mean(e2), std(e2) / sqrt(length(e2)), mc.converged
end

println("tissue: $TISSUE, SNR $SNR, profile = 0.5")
for N in (5, 6, 8)
    d = profiledesign(N)
    t = @elapsed r = design(d; starts = 4, rng = Xoshiro(N), round = 0.01)
    @printf("%d points: design %.0f s, %d evaluations; best %.3f, rounded %.3f\n", N, t,
            r.evaluations, r.value, r.rounded_value)
    for (i, p) in enumerate(r.startprotocols)
        m = QMTSIR(TI = max.(round.(p.TI; digits = 2), 0.01),
                   TD = max.(round.(p.TD; digits = 2), 0.01), magnitude = false)
        e1, se1, conv = mcscore(m, 1)
        e2, _, _ = mcscore(m, 2)
        @printf("  start %d: crlb %.3f (rounded %.3f)  MC %.2f ± %.2f / %.2f  %.1f%% converged\n",
                i, r.starts[i], d(m), e1, se1, e2, 100 * conv)
    end
end
