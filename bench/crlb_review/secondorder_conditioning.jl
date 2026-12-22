# =================================================================================================
# The second-order noise bias when two parameters' derivatives nearly align: crlb's, against
# references made apart from EQUIP's code. Two echoes, where Box's bias has a closed form
# (T2 = ΔTE/log(A₁/A₂)), at spacings from 10 ms to 1 µs, by least squares and Rician ML; and
# Box's formula in 256-bit arithmetic from hand-written signals (T2 decay and biexponential
# protocols, from ordinary to nearly degenerate). The condition number is H's with J's columns
# scaled to one.
#
#   julia -t 1 --project=test bench/crlb_review/secondorder_conditioning.jl     (about 1 minute)
#
# Measured 2026-12-22. On e4edcf5 (C from an explicit inverse) the error grew about as the
# square of the condition number: 2e-10 of the bias at 1e5, 5e-4 at 1e7, 0.7 at 2.6e8 (two
# echoes 20 µs apart), 1e2 at 4e9. Since the fix (docs/decisions.md, 2026-12-22) it grows about
# as the number itself: 1e-11, 4e-9, 4e-8 and 7e-7. The realistic protocols: MWF's biexponential
# (32 echoes, 10 ms) 290, two T2s of 70 and 90 ms at SNR 1e4 1.3e6, where e4edcf5 was 2.5e-6 of
# the bias off and the fix 2e-10.
# =================================================================================================

using EQUIP, Printf, LinearAlgebra, ForwardDiff
setprecision(BigFloat, 256)

# Box (1971) for an exact least-squares fit, W = I, Σ = σ²I: b = −½(JᵀJ)⁻¹Jᵀd, dᵢ = tr(C∇²gᵢ),
# C = σ²(JᵀJ)⁻¹, all in BigFloat. Returns b and the SDs.
function boxbig(g, θ, σ)
    θb = BigFloat.(θ)
    J = ForwardDiff.jacobian(g, θb)
    C = σ^2 * inv(J' * J)
    d = [tr(C * ForwardDiff.hessian(t -> g(t)[i], θb)) for i in axes(J, 1)]
    return -(J' * J) \ (J' * d) / 2, sqrt.(diag(C))
end

# The condition number of JᵀJ with J's columns scaled to one
function scaledcond(J)
    sJ = J * Diagonal(1 ./ sqrt.(vec(sum(abs2, J; dims = 1))))
    return cond(sJ' * sJ)
end

# Two echoes: T2 = Δ/log(A₁/A₂), its bias ½σ² tr(∇²T2(A)) (the test's form)
function twoecho(te, t, σ)
    a, b = 1 ./ (t.S0 .* exp.(-te ./ t.T2)) .^ 2
    r = t.T2 / (te[2] - te[1])
    return σ^2 * t.T2 * r * (r * (a + b) + (a - b) / 2)
end

# Hand-written signals for the 256-bit reference
mono(te) = θ -> θ[1] .* exp.(-te ./ θ[2])
biexp(te) = θ -> θ[1] .* (θ[2] .* exp.(-te ./ θ[3]) .+ (1 - θ[2]) .* exp.(-te ./ θ[4]))

t = (S0 = 1000.0, T2 = 0.08)
println("Two echoes around 80 ms, S0 1000, T2 80 ms, σ 0.001: crlb's T2 bias against the closed")
println("form, its error relative to the bias and in SDs")
@printf("%10s %10s %12s %12s %10s %10s %10s %10s\n", "ΔTE", "cond", "bias, µs", "SD, ms",
        "LS rel", "LS SD", "ML rel", "ML SD")
for Δ in (10e-3, 1e-3, 100e-6, 20e-6, 5e-6, 1e-6)
    te = [0.08 - Δ / 2, 0.08 + Δ / 2]
    m = T2Decay(TE = te)
    ref = twoecho(te, t, 0.001)
    ls = crlb(m, t; σ = 0.001, secondorder = true)
    ml = crlb(m, t; σ = 0.001, secondorder = true, likelihood = :rician)
    err(r) = abs(r.noisebias.T2 - ref)
    @printf("%10.0e %10.1e %12.6f %12.4f %10.1e %10.1e %10.1e %10.1e\n", Δ,
            scaledcond(ForwardDiff.jacobian(mono(te), [t.S0, t.T2])), ref * 1e6, ls.sd.T2 * 1e3,
            err(ls) / abs(ref), err(ls) / ls.sd.T2, err(ml) / abs(ref), err(ml) / ml.sd.T2)
end

println("\nBox's formula in 256 bits against crlb (least squares, the fitted model's own data)")
@printf("%-50s %10s %10s %10s %10s\n", "case", "cond", "max rel", "max SD", "max |b|/SD")
te32, te11, te48 = 0.01:0.01:0.32, 0.08 .+ (-5:5) .* 1e-6, 0.005:0.005:0.24
cases = [
    ("T2, 32 echoes 10–320 ms, SNR 50", T2Decay(TE = collect(te32)), mono(te32),
     (S0 = 1000.0, T2 = 0.08), 20.0),
    ("T2, 11 echoes 1 µs apart, σ 0.001", T2Decay(TE = collect(te11)), mono(te11),
     (S0 = 1000.0, T2 = 0.08), 0.001),
    ("biexp (MWF), 32 echoes 10 ms, SNR 200", T2BiexpDecay(TE = collect(te32)), biexp(te32),
     (S0 = 1000.0, fshort = 0.15, T2short = 0.02, T2long = 0.08), 5.0),
    ("biexp, 32 echoes 10 ms, T2s 40 and 60 ms, SNR 1000", T2BiexpDecay(TE = collect(te32)),
     biexp(te32), (S0 = 1000.0, fshort = 0.5, T2short = 0.04, T2long = 0.06), 1.0),
    ("biexp, 48 echoes 5 ms, T2s 70 and 90 ms, SNR 1e4", T2BiexpDecay(TE = collect(te48)),
     biexp(te48), (S0 = 1000.0, fshort = 0.5, T2short = 0.07, T2long = 0.09), 0.1),
]
for (name, m, g, θ, σ) in cases
    bb, sb = boxbig(g, collect(values(θ)), σ)
    bref, sdref = Float64.(bb), Float64.(sb)
    r = crlb(m, θ; σ, secondorder = true)
    b = collect(values(r.noisebias))
    @printf("%-50s %10.1e %10.1e %10.1e %10.2e\n", name,
            scaledcond(ForwardDiff.jacobian(g, collect(values(θ)))),
            maximum(abs.(b .- bref) ./ abs.(bref)), maximum(abs.(b .- bref) ./ sdref),
            maximum(abs.(bref) ./ sdref))
end
