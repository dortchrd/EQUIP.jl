# =================================================================================================
# The maximum-likelihood fit (likelihood = :rician, method = :ml) with something fixed wrong near
# the noise floor: crlb's noise-free fit against the likelihood's pseudo-truth (where the expected
# score is zero), and crlb's second-order mean against Monte Carlo; then :mean, for contrast.
#
#   julia -t auto --project=test bench/crlb_review/ml_pseudotruth.jl   (about 5 minutes, 4 threads)
#
# Measured 2026-12-13 on b6fe23e, before `_mlpseudotruth`, when crlb's fit was the first-order
# one (θ0): T2 decay, an offset of 0.1 fitted as 0, SNR 20: θ0 +62.0%, θ* +55.1%, θ0 + b2
# +62.8%, θ* + b2 +55.75%, montecarlo +55.8 ± 0.07% (docs/decisions.md, 2026-12-13). On later
# code crlb's fit is θ*, and the θ0 column shows it.
# =================================================================================================

using EQUIP, Random, LinearAlgebra, ForwardDiff
using EQUIP: _ricianmoments

TE = collect(0.01:0.01:0.32)
m = T2DecayOffset(; TE)
A(θ, C) = θ[1] .* exp.(-TE ./ θ[2]) .+ C            # the fit's signal (S0, T2), C fixed

# The exact pseudo-truth: Newton on the expected log-likelihood's gradient, from θ0
function pseudotruth(θ0, Cfit, Astar, σ; steps = 30)
    θ = copy(θ0)
    step1 = nothing
    for it in 1:steps
        a = A(θ, Cfit)
        J = ForwardDiff.jacobian(t -> A(t, Cfit), θ)
        H2 = [ForwardDiff.hessian(t -> A(t, Cfit)[i], θ) for i in eachindex(a)]
        mo = [_ricianmoments(a[i] / σ, Astar[i] / σ) for i in eachindex(a)]
        g = sum(J[i, :] * mo[i].u / σ for i in eachindex(a))
        H = sum(mo[i].v / σ^2 * J[i, :] * J[i, :]' + mo[i].u / σ * H2[i] for i in eachindex(a))
        δ = -(H \ g)
        it == 1 && (step1 = θ + δ)
        θ = θ + δ
        norm(δ ./ θ) < 1e-13 && break
    end
    return θ, step1
end

pct(x, t) = round(100 * (x - t) / t; digits = 2)

println("T2DecayOffset truth S0 = 1, T2 = 50 ms, offset C; fit: C fixed at 0 (wrong) or at C ",
        "(right);")
println("32 echoes 10–320 ms; Rician ML; Monte Carlo n = 40000; T2's values as % of the truth")
println(rpad("case", 26), rpad("θ0 (crlb)", 11), rpad("θ*", 9), rpad("θ0+1 Newton", 13),
        rpad("θ0+b2", 9), rpad("θ*+b2", 9), rpad("MC mean ± se", 16), rpad("crlb SD", 9), "MC SD")
for (C, Cfit) in ((0.1, 0.0), (0.05, 0.0), (0.1, 0.1)), snr in (5, 10, 20, 50)
    θt = (S0 = 1.0, T2 = 0.05, C = C)
    σ = 1 / snr
    Astar = abs.(A([1.0, 0.05], C))
    c = crlb(m, θt; σ, likelihood = :rician, method = :ml, C = Cfit, secondorder = true)
    θ0 = [c.fit.S0, c.fit.T2]
    b2 = [c.noisebias.S0, c.noisebias.T2]
    θs, θn = pseudotruth(θ0, Cfit, Astar, σ)
    mc = montecarlo(m, θt; snr, noise = :rician, likelihood = :rician, method = :ml, n = 40_000,
                    rng = MersenneTwister(11), C = Cfit)
    t = 0.05
    println(rpad("C=$C fit C=$Cfit snr $snr", 26),
            rpad(pct(θ0[2], t), 11), rpad(pct(θs[2], t), 9), rpad(pct(θn[2], t), 13),
            rpad(pct(θ0[2] + b2[2], t), 9), rpad(pct(θs[2] + b2[2], t), 9),
            rpad("$(pct(mc.mean.T2, t)) ± $(round(100 * mc.se_mean.T2 / t; digits = 2))", 16),
            rpad(round(100 * c.sd.T2 / t; digits = 2), 9), round(100 * mc.sd.T2 / t; digits = 2),
            "  conv ", round(mc.converged; digits = 3))
end

# The contrast: :mean (least squares on the Rician mean) under the same wrong offset
r2(x) = round(x; digits = 2)
for (C, Cfit) in ((0.1, 0.0),), snr in (10, 20, 50)
    θt = (S0 = 1.0, T2 = 0.05, C = C)
    c = crlb(m, θt; σ = 1 / snr, likelihood = :rician, method = :mean, C = Cfit, secondorder = true)
    mc = montecarlo(m, θt; snr, noise = :rician, likelihood = :rician, method = :mean, n = 40_000,
                    rng = MersenneTwister(13), C = Cfit)
    t = 0.05
    println("C=$C fit C=$Cfit snr $snr: θ0 ", pct(c.fit.T2, t), "  θ0+b2 ",
            pct(c.fit.T2 + c.noisebias.T2, t), "  MC ", pct(mc.mean.T2, t), " ± ",
            r2(100 * mc.se_mean.T2 / t), " | SD crlb ", r2(100 * c.sd.T2 / t), "  MC ",
            r2(100 * mc.sd.T2 / t), " ± ", r2(100 * mc.se_sd.T2 / t))
end
