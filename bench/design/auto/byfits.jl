# =================================================================================================
# Two changes to `design(d; by = :auto)`'s plan, from what its checks measured while it was built
# (docs/decisions.md, 2026-12-25): the fit's starts moved ×1.3 must stay inside the bounds, and
# crlb's pick is checked even where its verdict holds. T1 by inversion recovery (T1IRTD), the
# score by fits (relative MSE × T) of:
#
#   A. the refined protocol of a 4-point, four-tissue design (T1 0.6–2 s, SNR 200; the fit from
#      the model's starts, Sf −0.95 and T1 from its grid), with Sf's start moved alone (2000 fits
#      a tissue), and with the truth's Sf moved, the fit's start the default (1000): a second
#      solution, there in tissue too
#   B. crlb's pick of a 3-point, one-tissue design (T1 1 s, SNR 15; the fit from the truth, the
#      scenario's default), where crlb's verdict holds, beside the search by fits' protocol: the
#      check as first built (every start ×1.3, Sf's clamped onto −1.2), Sf alone on −1.2, the
#      check as now (Sf ÷1.3), and the truth's Sf moved, the fit's start −0.95: no failure in
#      tissue
#   C. what the checks cost beside crlb's check at the pick: SIR's four tissues, kmf fixed
#
# 2026-12-25 (4 threads, about 2 minutes):
#
#   A (refined: TI 0.01, 0.011, 0.832, 4.997 s; TD 1.152, 0.987, 5.0, 0.01 s)
#     Sf's start      −0.95    −1.05    −1.15    −1.2 (×1.3, on the bound)   −0.73 (÷1.3)
#     score           0.00146  1.91     2.12     2.12                        3.30
#     (at −1.05 the T1 = 1 s tissue's fits all reach another solution: T1 +34.5%, Sf −0.16)
#     the truth's Sf  −1.0     −0.95    −0.9     −0.85    −0.8
#     refined         0.0169   0.00139  0.00151  0.00163  6.24 (T1 = 1 s: RMSE 66%)
#     template        0.0767   0.0290   0.0299   0.0308   0.0318
#   B                score   timings moved  first built  Sf alone  as now  the truth's Sf moved
#                                                        on −1.2           −0.85  −0.8   −0.75
#     crlb's pick    0.128   0.128–0.128    3.40         0.128     0.128   0.149  0.161  0.175
#     search by fits 0.0775  0.0775–0.103   0.108        0.110     0.130   0.118  0.144  0.170
#   C  SIR, four tissues: crlb's check at its pick 0.1 s, the checks 1.3 s (the search 13 s);
#      0.247, timings moved 0.247–0.251, starts moved 0.247: crlb holds and the pick passes
#
# So in A the check finds a failure real fits meet (a tissue whose inversion is worse than the
# start assumes), and in B one they do not: there the check failed only with Sf's start on the
# bound and the others moved too (Sf on the bound alone passes, and Sf ÷1.3 with the others ×1.3
# passes). Hence ÷1.3 where ×1.3 crosses a bound; and the checks on crlb's pick too, which B's
# pick passes once the start stays inside.
#
# Run from the repository folder (4 threads, about 2 minutes):
#   julia -t auto --project=test bench/design/auto/byfits.jl
#
# Runs with EQUIP at 0e5108e: it uses options removed since (docs/decisions.md, 2026-12-26).
# =================================================================================================

using EQUIP, Random, Printf

st(m) = sum(m.TI .+ m.TD .+ 0.3)
const ACQ = (TI = (0.01, 5.0), TD = (0.01, 5.0))
const W = (M0 = 0, Sf = 0, T1 = 1)
# A scenario with one role replaced (k => r)
with(s, k, r) = EQUIP.Scenario(s.model, s.truth, merge(s.roles, NamedTuple{(k,)}((r,))), s.starts,
                               s.wrong, s.attruth, s.weights, s.given, s.likelihood, s.method)
sfstart(s, v) = with(s, :Sf, Free(start = v, lower = -1.2, upper = 0))
# Sf's start moved alone where the fit starts from the truth: Sf no longer among those at truth
sfalone(s, v) = EQUIP.Scenario(s.model, s.truth, sfstart(s, v).roles, s.starts, s.wrong,
                               Tuple(k for k in s.attruth if k !== :Sf), s.weights, s.given,
                               s.likelihood, s.method)
# The check as first built: every start ×1.3, clamped onto a bound where it crossed one
oldstart(x::Real, lo, hi) = clamp(1.3 * x, lo, hi)
oldstart(x::EQUIP.BestOf, lo, hi) = EQUIP.BestOf(clamp.(1.3 .* x.values, lo, hi))
oldstart(x::Function, lo, hi) = m -> oldstart(x(m), lo, hi)
oldstart(x, lo, hi) = x
oldrole(r) = r isa Free ? Free(start = oldstart(r.start, something(r.lower, -Inf),
                                                something(r.upper, Inf)),
                               lower = r.lower, upper = r.upper) : r
oldmoved(s) = EQUIP.Scenario(s.model, s.truth, map(oldrole, s.roles), s.starts, s.wrong, (),
                             s.weights, s.given, s.likelihood, s.method)
score(d, p, ss, n, seed) = EQUIP._montecarlo(d, p, ss; noise = :gaussian, n,
                                             rng = Xoshiro(seed)).value
four(sf) = scenarios(T1IRTD, nominal(T1IRTD; T1 = 1.0, Sf = sf);
                     vary = (T1 = [0.6, 1.0, 1.5, 2.0],), starts = :model)
row(label, xs) = println(rpad(label, 18), join((@sprintf("%-9.3g", x) for x in xs), ""))

# A: the refined protocol, Sf's start moved, then the truth's Sf moved
m4 = T1IRTD(TI = collect(range(0.05, 2.0, 4)), TD = fill(1.0, 4))
d4(sf) = ProtocolDesign(m4, four(sf); snr = 200, acquisition = ACQ, scantime = st, weights = W)
refined = T1IRTD(TI = [0.01, 0.011, 0.832, 4.997], TD = [1.152, 0.987, 5.0, 0.01])
dA = d4(-0.95)
row("A Sf's start", [score(dA, refined, [sfstart(s, v) for s in dA.scenarios], 2000, 7)
                     for v in (-0.95, -1.05, -1.15, -1.2, -0.95 / 1.3)])
for (label, p) in (("A refined", refined), ("A template", m4))
    row(label, [score(d4(sf), p, d4(sf).scenarios, 1000, 7)
                for sf in (-1.0, -0.95, -0.9, -0.85, -0.8)])
end

# B: crlb's pick where crlb holds, and the search by fits' protocol
m3 = T1IRTD(TI = [0.05, 1.0, 2.0], TD = fill(1.0, 3))
d3(sf) = ProtocolDesign(m3, Scenario(m3, nominal(T1IRTD; T1 = 1.0, Sf = sf)); snr = 15,
                        acquisition = ACQ, scantime = st, weights = W)
seed = (final = UInt64(1), moved = UInt64(2))
for (label, p) in (("B crlb's pick", T1IRTD(TI = [0.01, 0.851, 4.9], TD = [0.87, 3.553, 0.01])),
                   ("B search by fits",
                    T1IRTD(TI = [0.01, 0.655, 3.679], TD = [1.146, 3.638, 0.01])))
    dB = d3(-0.95)
    f = montecarlo(dB, p; n = 10_000, rng = Xoshiro(seed.final))
    ch, _ = EQUIP._checks(dB, p, f, 0.001, seed)
    old = score(dB, p, oldmoved.(dB.scenarios), 10_000, seed.final)
    alone = score(dB, p, [sfalone(s, -1.2) for s in dB.scenarios], 10_000, seed.final)
    # the truth's Sf moved, the fit's Sf from −0.95 (the default), the rest from the truth
    intissue = [score(d3(sf), p, [sfalone(s, -0.95) for s in d3(sf).scenarios], 10_000, 1)
                for sf in (-0.85, -0.8, -0.75)]
    row(label, [f.value, ch.moved..., old, alone, ch.startsmoved, intissue...])
end

# C: the checks' cost where crlb holds
mS = QMTSIR(; EQUIP.SIR_4POINT..., magnitude = false)
sS = scenarios(QMTSIR, [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]; kmf = 12.5)
dS = ProtocolDesign(mS, sS; snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                    scantime = m -> sum(m.TI .+ m.TD .+ 0.3))
pS = QMTSIR(TI = [0.01, 0.01, 0.279, 1.03], TD = [4.212, 0.73, 2.743, 0.01], magnitude = false)
fS = montecarlo(dS, pS; n = 10_000, rng = Xoshiro(1)); EQUIP._checks(dS, pS, fS, 0.001, seed)
t1 = @elapsed fS = montecarlo(dS, pS; n = 10_000, rng = Xoshiro(1))
t2 = @elapsed chS, _ = EQUIP._checks(dS, pS, fS, 0.001, seed)
@printf("C crlb's check %.1f s, the checks %.1f s; %.3f, timings moved %.3f–%.3f, " *
        "starts moved %.3f\n", t1, t2, fS.value, chS.moved..., chS.startsmoved)
