# =================================================================================================
# design's differential evolution (jDE) varied: its bound repair, on the two SIR designs, 50 runs
#
#     julia -t 4 --project=bench bench/design/jde_variants.jl        (about 2 minutes)
#
# Why design's search misses the 8-point design's best basin (bench/design/optimizers.jl). Its jDE
# copied, a trial past a bound repaired three ways: onto the bound (design's), halfway between the
# parent and the bound, either at random; then design's own Nelder–Mead.
# Measured 2026-12-01: best / median / within 0.1% of the best known, of 50:
#   4-point  clamp 0.243255 / 0.243255 / 50     half 0.243255 / 0.243313 / 34    mix 0.243255 / 0.243255 / 50
#   8-point  clamp 0.266242 / 0.268900 / 0       half 0.264995 / 0.279160 / 0     mix 0.262851 / 0.268787 / 0
# And design's search with more generations, 16 runs at D = 16: 500, 1000, 2000 generations (80 000
# to 320 000 evaluations): best 0.2673, 0.2659, 0.2659; none within 0.1% of 0.2576. So neither
# its budget nor its bound repair alone; the clamp is what wins the 4-point design.
# =================================================================================================
using EQUIP, Random, Printf, Statistics
tissues = [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]
ss = scenarios(QMTSIR, tissues; kmf = 12.5)
sir(m) = ProtocolDesign(m, ss; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                        constraints = m -> m.TI .+ m.TD .- 0.5, scantime = m -> sum(m.TI .+ m.TD .+ 0.3))
function jde(d, rng, NP, generations, repair)
    lo, hi = d.lower, d.upper; D = length(lo)
    pop = [lo .+ rand(rng, D) .* (hi .- lo) for _ in 1:NP]
    score = [EQUIP._rank(d, x) for x in pop]
    F, CR = fill(0.5, NP), fill(0.9, NP); trial = zeros(D)
    for _ in 1:generations
        for i in 1:NP
            Fi = rand(rng) < 0.1 ? 0.1 + 0.9 * rand(rng) : F[i]
            CRi = rand(rng) < 0.1 ? rand(rng) : CR[i]
            a, b, c = EQUIP._three_others(rng, NP, i)
            jr = rand(rng, 1:D)
            for j in 1:D
                t = rand(rng) < CRi || j == jr ? pop[a][j] + Fi * (pop[b][j] - pop[c][j]) : pop[i][j]
                if t < lo[j] || t > hi[j]
                    bnd = t < lo[j] ? lo[j] : hi[j]
                    mode = repair === :mix ? (rand(rng) < 0.5 ? :clamp : :half) : repair
                    t = mode === :clamp ? bnd : (pop[i][j] + bnd) / 2
                end
                trial[j] = t
            end
            st = EQUIP._rank(d, trial)
            if !isless(score[i], st); pop[i] .= trial; score[i], F[i], CR[i] = st, Fi, CRi; end
        end
        EQUIP._converged(score) && break
    end
    i = argmin(score); x, s, _ = EQUIP._nelder_mead(d, pop[i], score[i]); return s[1] > 0 ? Inf : s[2]
end
for (name, d0, gens, best) in (("4-point (D = 8)", sir(QMTSIR(; SIR_4POINT..., magnitude = false)), 500, 0.243255),
                              ("8-point (D = 16)", sir(QMTSIR(TI = collect(range(0.02, 2.0, 8)), TD = fill(1.0, 8), magnitude = false)), 500, 0.257599))
    D = length(d0.lower)
    for repair in (:clamp, :half, :mix)
        v = fill(NaN, 50)
        t = @elapsed Threads.@threads :dynamic for s in 1:50; v[s] = jde(copy(d0), Xoshiro(s), 10D, gens, repair); end
        @printf("%-17s %-6s best %.6f  median %.6f  within 0.1%% of %.6f: %2d of 50   (%.0f s on 4 threads)\n",
                name, repair, minimum(v), median(v), best, count(<=(best * 1.001), v), t)
    end
end
