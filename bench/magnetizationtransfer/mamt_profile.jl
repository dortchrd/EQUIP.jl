# =================================================================================================
# bench/magnetizationtransfer/mamt_profile.jl: where a QMTMAMT fit's time goes
#
#     julia -t 1 --project=test bench/magnetizationtransfer/mamt_profile.jl       (about a minute)
#
# The question (the owner, 2026-11-30: "profile"): after the recipe (mamt_tolerance.jl,
# mamt_step.jl), a fit is about three iterations, each one evaluation of the signal in dual
# numbers (the Jacobian: five partials, PSR, kmf, T2f, T2m, M0f) and one or two in plain numbers.
# Where does an evaluation's time go? Per MT image, the pulse's K segments: each an exponential
# of the 5×5 generator (StaticArrays' Padé, its order chosen by the norm of H·τ, mostly the
# precession Δω·τ) and a 5×5 product. Measured three ways: the whole evaluation; Julia's sampling
# profiler over it, by function; and the pieces alone, at the generator of each offset.
#
# Measured 2026-11-30, before the mirrored segments and _expaffine (one thread, a cloud container): one Jacobian 24.3 ms at 25 µs (2.4 µs a
# segment), 4.1 ms at 200 µs (3.3 µs a segment: higher Padé orders, squarings); the profiler (40
# Jacobians at 25 µs): 99% of the samples in the pulses' maps, 88% in their exponentials (of
# which the Padé's solve 29%), 11% the segments' products, the generators 0.1%, all the rest
# (the sequence, the steady state, the fit's sums) 1%. One 5×5 exponential in dual numbers of
# five partials: 1.5 µs (Padé 5, ‖H·τ‖ ≤ 0.25) to 3.5 µs (Padé 13 and two squarings, 16 kHz at
# 200 µs), about 6× its plain-number cost (0.3-0.4 µs); one 5×5 product 0.16 µs. So a faster
# MAMT is a faster or rarer exponential, not anything else.
# After both (a symmetric pulse's mirror segments sharing their exponential, and `_expaffine` on
# the pairs): one Jacobian 6.7 ms at 25 µs, 1.24 ms at 200 µs; one exponential 0.79-1.87 µs
# against StaticArrays' 1.44-3.53; the profiler: 98% in the pulses' maps, 73% in `_expaffine` (of
# which its 4×4 solve 24%), 25% the segments' products, 2% the rest.
# =================================================================================================

using EQUIP, ForwardDiff, LinearAlgebra, Printf, Profile, StaticArrays
using EQUIP: jacobian

off = [1e3, 2e3, 4e3, 8e3, 16e3]
lab(τ) = (offset = [off; off; 0.0], mtpulse = gaussianpulse(500, 25e-3; raster = τ), mtflip = [fill(500, 5); fill(1000, 5); 0],
          ts = 0.003, TR = 0.050, FA = 10)
θ = merge(nominal(QMTMAMT(; lab(25e-6)...)), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1000.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0))
fixed = (R1obs = θ.R1obs, B1 = θ.B1, B0 = θ.B0)
best(f, n = 20) = (f(); minimum(@elapsed(f()) for _ in 1:n))

println("== one evaluation, one thread: plain numbers (the signal) and dual numbers with five partials (the fit's Jacobian)")
for τ in (25e-6, 200e-6)
    m = QMTMAMT(; lab(τ)...)
    K = length(m.mtpulse.flip)
    ts, tj = best(() -> signal(m, θ)), best(() -> jacobian(m, θ; fixed...))
    @printf("   MT pulse at %3.0f µs, %4d segments × 10 MT images: signal %6.2f ms, Jacobian %6.2f ms; per segment %5.2f µs, %5.2f µs\n",
            1e6τ, K, 1e3ts, 1e3tj, 1e6ts / 10K, 1e6tj / 10K)
end

# the pieces alone: the generator of each offset, as the fit sees it (rates dual, the pulse's
# amplitude and the offset plain: B1 and B0 are fixed maps), its exponential and one product
const D = ForwardDiff.Dual{Nothing,Float64,5}
d(x, j) = D(x, ForwardDiff.Partials(ntuple(i -> Float64(i == j), 5)))
r = (R2f = d(25.0, 3), R1f = d(1.0, 1), kfm = d(3.0, 1), kmf = d(20.0, 2), R1m = d(1.0, 1), PSR = d(0.15, 1))
W = d(50.0, 4)
println("\n== the pieces, one 5×5 at a time, dual numbers with five partials (the fit's), the pulse's peak amplitude")
println("   step     offset   ‖H·τ‖₁   exp(H·τ)  _expaffine   its Padé                5×5 product  plain-number exp")
for τ in (25e-6, 200e-6), Δ in off
    H = EQUIP._blochmcconnell(1500.0, 0.0, 2π * Δ, W, r) * τ
    Hp = map(ForwardDiff.value, H)
    nA = maximum(sum(abs.(ForwardDiff.value.(H)); dims = 1))
    padé = nA <= 0.015 ? "3" : nA <= 0.25 ? "5" : nA <= 0.95 ? "7" : nA <= 2.1 ? "9" : @sprintf("13, %d squarings", max(0, ceil(Int, log2(nA / 5.4))))
    G = exp(H)
    te = best(() -> exp(H), 2000)
    Ha, hb = H[SOneTo(4), SOneTo(4)], H[SOneTo(4), 5]
    ta = best(() -> EQUIP._expaffine(Ha, hb), 2000)
    tm = best(() -> G * G, 20000)
    tp = best(() -> exp(Hp), 2000)
    @printf("   %3.0f µs  %5.0f Hz  %7.2f   %6.2f µs  %6.2f µs    %-22s %6.3f µs   %6.3f µs\n", 1e6τ, Δ, nA, 1e6te, 1e6ta, padé, 1e6tm, 1e6tp)
end

# the sampling profiler over the fit's Jacobian at 25 µs: the share of samples in each function
m = QMTMAMT(; lab(25e-6)...)
jacobian(m, θ; fixed...)
Profile.clear()
Profile.init(n = 10^7, delay = 1e-4)
@profile for _ in 1:40
    jacobian(m, θ; fixed...)
end
data = Profile.fetch(include_meta = false)
lidict = Profile.getdict(data)
# each sample (a stack, ended by a 0) counted once for each of the functions it holds (inlined frames included)
function shares(names)
    counts = Dict(n => 0 for n in names); hit = Set{String}(); ns = 0
    for ip in data
        if ip == 0
            ns += 1
            for n in hit; counts[n] += 1; end
            empty!(hit)
            continue
        end
        for fr in get(lidict, ip, Base.StackTraces.StackFrame[])
            f = String(fr.func)
            f in names && push!(hit, f)
        end
    end
    return counts, ns
end
c, ns = shares(("_playedpulse", "_expaffine", "_blochmcconnell", "\\", "_solve", "_lu", "lu"))
solve = max(c["\\"], c["_solve"], c["_lu"], c["lu"])
println("\n== the profiler, the Jacobian at 25 µs (40 evaluations, $ns samples): the share of samples, inclusive")
@printf("   the pulses' maps (_playedpulse)                      %5.1f%%\n", 100c["_playedpulse"] / ns)
@printf("     their exponentials (_expaffine)                    %5.1f%%\n", 100c["_expaffine"] / ns)
@printf("       of which the Padé's solve, (V − U) \\ (V + U)    %5.1f%%\n", 100solve / ns)
@printf("     the generators (_blochmcconnell)                   %5.1f%%\n", 100c["_blochmcconnell"] / ns)
@printf("     the rest of the maps, mostly the segments' product %5.1f%%\n", 100(c["_playedpulse"] - c["_expaffine"] - c["_blochmcconnell"]) / ns)
@printf("   outside the maps (the sequence, steady state, fit's sums) %5.1f%%\n", 100(ns - c["_playedpulse"]) / ns)
