# =================================================================================================
# Shared by the scripts in bench/design/profile/: the problem (SIR in a tissue, kmf free, PSR's
# relative MSE × scan time at SNR 100, TI + TD ≥ 0.5 s) and the three ways a protocol is scored
# there: crlb, the noise-free profile of PSR, and Monte Carlo.
#
# The profile: PSR fixed at the truth plus z of the protocol's crlb SDs, the other free
# parameters fitted to the noise-free signal, D(z) the misfit over σ². Near the truth D = z²
# (crlb's quadratic); where D stays low far out, another tissue fits the signal nearly as well,
# which crlb, a local expansion, cannot see. D scales with SNR²: one profile covers every SNR.
# =================================================================================================
using EQUIP, Random, Statistics, Printf
using EQUIP: init, fit!

# The tissue, the scripts' first argument: lesion (the default) or wm (Dortch 2018's white
# matter I, slow exchange)
const TISSUE = isempty(ARGS) ? "lesion" : ARGS[1]
TISSUE in ("lesion", "wm") || error("the tissue is lesion or wm, not $TISSUE")
const θ = nominal(QMTSIR, TISSUE == "wm" ? :SIR_WM_I : :SIR_lesion)
const SNR = 100
const σ = θ.M0f / SNR                            # one σ for every observation

# SIR-FSE's scan time: TI + TD + the readout (0.3 s) for each point
scantime(m) = sum(m.TI .+ m.TD .+ 0.3)

# A protocol from the search's values: the N TIs, then the N TDs; signed data (real-valued)
sir(x, N) = QMTSIR(TI = x[1:N], TD = x[N+1:2N], magnitude = false)

# A protocol as prescribed: each value rounded to 10 ms (the search's own optimum, unrounded,
# puts points 1e-5 s apart, which crlb credits with information no scanner would deliver)
r10(x) = max.(round.(x; digits = 2), 0.01)

# crlb's objective for N points, as ProtocolDesign has it: PSR's relative MSE × scan time
designobjective(N) =
    ProtocolDesign(QMTSIR(TI = collect(range(0.02, 2.0, N)), TD = fill(1.0, N), magnitude = false),
                   Scenario(QMTSIR, θ; kmf = Free()); snr = SNR,
                   acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)), scantime,
                   constraints = m -> m.TI .+ m.TD .- 0.5,
                   weights = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0))

# crlb's score of a protocol, first order or with the noise's bias to second order
function crlbscore(m; secondorder = false)
    c = crlb(m, θ; snr = SNR, kmf = Free(), secondorder)
    return (c.sd.PSR^2 + c.bias.PSR^2) / θ.PSR^2 * scantime(m), c.sd.PSR
end

# The kmf starts of the profile's fits: the search's few, and the full check's many
const KSTARTS = [2.0, 5.0, 12.0, 30.0, 80.0]
const KSTARTS_FULL = [1.2, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 30.0, 50.0, 80.0, 130.0, 200.0, 400.0]

# D at PSR = truth + z SDs for each z, the best fit over the kmf starts: one cache, one voxel
# per (z, start), PSR fixed and kmf's start given per voxel, the others starting at the truth.
# Each start is fitted: BestOf would keep only the start that fits best before fitting.
function profileD(m, sd, zs, kstarts = KSTARTS)
    ψ = [θ.PSR + z * sd for z in zs for _ in kstarts]
    k0 = [k for _ in zs for k in kstarts]
    c = init(m; PSR = Fixed(max.(ψ, 1e-4)), kmf = Free(start = k0), R1f = Free(start = θ.R1f),
             Sf = Free(start = θ.Sf), M0f = Free(start = θ.M0f))
    y = signal(m, θ)
    D = [fit!(c, y; voxel = v).sse / σ^2 for v in eachindex(ψ)]
    S = length(kstarts)
    return [minimum(D[(i-1)*S+1:i*S]) for i in eachindex(zs)]
end

# The full profile, z from -4 to 10 crlb SDs (PSR above 0.002), and its lowest D beyond 3 SDs
function fullprofile(m, sd)
    zs = [z for z in -4:0.5:10 if θ.PSR + z * sd > 0.002]
    D = profileD(m, sd, zs, KSTARTS_FULL)
    return zs, D, minimum(D[abs.(zs) .>= 3])
end

# Monte Carlo's score: 10 000 noisy copies fitted as `fit` starts them; each copy's squared
# relative error of PSR times T (their mean is the score), PSR's verdict, the share of fits
# converged and PSR's median
function mcscore(m, seed)
    mc = montecarlo(m, θ; noise = :gaussian, snr = SNR, n = 10_000, kmf = Free(),
                    starts = :model, rng = MersenneTwister(seed))
    P = Float64.(mc.result.params.PSR)
    return (e2 = ((P .- θ.PSR) ./ θ.PSR) .^ 2 .* scantime(m), verdict = mc.verdict.PSR,
            converged = mc.converged, median = median(P))
end

# One single-start search over N points' TIs and TDs (10 ms to 10 s), each protocol scored as
# prescribed (rounded to 10 ms) by `score`; returns the rounded optimum and design's result
function search(score, constraints, N, seed)
    r = design(x -> score(r10(x)), fill(0.01, 2N), fill(10.0, 2N); constraints, starts = 1,
               rng = Xoshiro(seed))
    return r10(r.protocol), r
end

# A protocol checked three ways, printed and returned: crlb's score (first and second order),
# the full profile's lowest D beyond 3 SDs, and Monte Carlo's score (seed 1 with its standard
# error; seed 2, independent noise, a check), with PSR's verdict, the share converged and the
# median of PSR's fits (the truth 0.05)
function check(label, m)
    crlb1, sd = crlbscore(m)
    crlb2, _ = crlbscore(m; secondorder = true)
    Dfar = fullprofile(m, sd)[3]
    mc, mc2 = mcscore(m, 1), mean(mcscore(m, 2).e2)
    mc1, se1 = mean(mc.e2), std(mc.e2) / sqrt(length(mc.e2))
    @printf("%-17s T %5.1f  crlb %.3f / %.3f  D>3SD %5.1f  MC %.2f ± %.2f / %.2f", label,
            scantime(m), crlb1, crlb2, Dfar, mc1, se1, mc2)
    @printf("  MC/crlb %6.1f  %s, %.1f%% converged, median %.3f\n", mc1 / crlb1, mc.verdict,
            100 * mc.converged, mc.median)
    flush(stdout)
    return (; label, m, T = scantime(m), crlb1, crlb2, Dfar, mc1, se1, mc2)
end

# The published schemes, signed: 16 points (kmf free) and 5 points
const REFERENCES = [("16-point scheme", QMTSIR(; SIR_16POINT..., magnitude = false)),
                    ("5-point scheme", QMTSIR(; SIR_5POINT..., magnitude = false))]

# A protocol's settings, sorted, on one line
settings(m) = join(("($(m.TI[i]), $(m.TD[i]))" for i in sortperm(collect(zip(m.TI, m.TD)))),
                   " ")
