# =================================================================================================
# :wmean (likelihood = :rician) with something fixed wrong: its weights come from its own previous
# fit, so with a residual they move its answer and, moving with the noise, its SD. Its chain of fits
# differentiated (the unweighted fit, then two weighted passes), against crlb's weighted fit and
# Monte Carlo.
#
#   julia -t auto --project=test bench/crlb_review/wmean_weights.jl   (about 4 minutes, 4 threads)
#
# Measured 2026-12-13 on b6fe23e: at SNR 20, T2 +48.0% (crlb's weighted fit), +54.0% (the chain),
# montecarlo +54.8 ± 0.07%; SD 13.1%, 15.7% (weights held), 13.9% (the chain), montecarlo 14.06%.
# Since then crlb gives NaN in this case (docs/decisions.md, 2026-12-13), and its column shows it.
# =================================================================================================

using EQUIP, Random, LinearAlgebra, ForwardDiff
using EQUIP: ricianmean, ricianvar, RicianMean

TE = collect(0.01:0.01:0.32)
m = T2DecayOffset(; TE)
S(θ, C) = θ[1] .* exp.(-TE ./ θ[2]) .+ C
μ(θ, C, σ) = ricianmean.(abs.(S(θ, C)), σ)
w(θ, C, σ) = 1 ./ ricianvar.(abs.(S(θ, C)), σ)

FG(θ, y, C) = ForwardDiff.jacobian(t -> S(t, C), θ)' * (y .- S(θ, C))
Fw(θ, θp, y, C, σ) = ForwardDiff.jacobian(t -> μ(t, C, σ), θ)' * (w(θp, C, σ) .* (y .- μ(θ, C, σ)))

# Solve F(θ) = 0 by Newton from θ (the Jacobian of F by ForwardDiff: the exact Hessian of the cost)
function solve(F, θ)
    for _ in 1:100
        δ = -(ForwardDiff.jacobian(F, θ) \ F(θ))
        θ = θ + δ
        norm(δ ./ θ) < 1e-14 && break
    end
    return θ
end

pct(x, t) = round(100 * (x - t) / t; digits = 2)
r2(x) = round(x; digits = 2)
println(rpad("case", 26), rpad("fit: crlb", 11), rpad("chain", 9), rpad("MC mean ± se", 16),
        rpad("SD crlb", 9), rpad("fixed w", 9), rpad("chain", 8), "MC SD ± se")
for (C, Cfit) in ((0.1, 0.0), (0.05, 0.0), (0.1, 0.1)), snr in (10, 20, 50)
    θt = (S0 = 1.0, T2 = 0.05, C = C)
    σ = 1 / snr
    Astar = abs.(S([1.0, 0.05], C))
    y0 = ricianmean.(Astar, σ)                   # the noise-free data: the magnitudes' mean
    V = Diagonal(ricianvar.(Astar, σ))

    c = crlb(m, θt; σ, likelihood = :rician, method = :wmean, C = Cfit)
    fr = fit(m, y0; likelihood = :rician, σ, method = :wmean, C = Cfit)   # the estimator itself

    # each stage by EQUIP's own fit, then refined by Newton (the fit's tolerance to rounding)
    vals(r) = [r.params.S0, r.params.T2]
    mm = RicianMean(m; σ)
    θG = solve(θ -> FG(θ, y0, Cfit), vals(fit(m, y0; C = Cfit)))
    θ1 = solve(θ -> Fw(θ, θG, y0, Cfit, σ), vals(fit(mm, y0; weights = w(θG, Cfit, σ), C = Cfit)))
    θ2 = solve(θ -> Fw(θ, θ1, y0, Cfit, σ), vals(fit(mm, y0; weights = w(θ1, Cfit, σ), C = Cfit)))
    @assert isapprox(θ2[2], fr.params.T2; rtol = 1e-6) (θ2, fr.params)

    FGθ = ForwardDiff.jacobian(θ -> FG(θ, y0, Cfit), θG)
    dG = -(FGθ \ ForwardDiff.jacobian(y -> FG(θG, y, Cfit), y0))
    function stage(θ, θp, dp)
        Fθ = ForwardDiff.jacobian(t -> Fw(t, θp, y0, Cfit, σ), θ)
        Fy = ForwardDiff.jacobian(y -> Fw(θ, θp, y, Cfit, σ), y0)
        Fp = ForwardDiff.jacobian(p -> Fw(θ, p, y0, Cfit, σ), θp)
        return -(Fθ \ (Fy + Fp * dp)), -(Fθ \ Fy)
    end
    d1, _ = stage(θ1, θG, dG)
    d2, d2fixed = stage(θ2, θ1, d1)
    sdchain = sqrt((d2 * V * d2')[2, 2])
    sdfixed = sqrt((d2fixed * V * d2fixed')[2, 2])

    mc = montecarlo(m, θt; snr, noise = :rician, likelihood = :rician, method = :wmean, n = 40_000,
                    rng = MersenneTwister(12), C = Cfit)
    t = 0.05
    println(rpad("C=$C fit C=$Cfit snr $snr", 26), rpad(pct(c.fit.T2, t), 11),
            rpad(pct(θ2[2], t), 9),
            rpad("$(pct(mc.mean.T2, t)) ± $(r2(100 * mc.se_mean.T2 / t))", 16),
            rpad(r2(100 * c.sd.T2 / t), 9), rpad(r2(100 * sdfixed / t), 9),
            rpad(r2(100 * sdchain / t), 8), r2(100 * mc.sd.T2 / t), " ± ",
            r2(100 * mc.se_sd.T2 / t))
end
