# =================================================================================================
# test/integration/design.jl: Protocol design: ProtocolDesign's objective (Eq. 5) at Dortch et
# al., MRM 2018, Table 2, and design's search (named optimize_protocol until 2026-11-09); a
# model's own acquisition rule kept by the search (pulsed MT's TR ≥ tm + ts); derived quantities
# weighted (by draws), and data from another model (`simulate_with`); the objective by fits
# (`montecarlo(d, p)`); the check of the search by fits, and the polish by them.
#
# Part of EQUIP's tests (test/runtests.jl runs it, after test/setup.jl). Alone, from the repository:
#     julia -t auto --project=test test/runtests.jl design
# =================================================================================================

@testset "ProtocolDesign and design: Dortch 2018 Table 2 by search; a model's own acquisition rule" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    tissues = (:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion)
    # Eq. 5 with the MATLAB code's settings, as in the crlb tests: signed signal, t_FSE 0.3 s,
    # SNR 200, the bounds of its biased fits; TR ≥ 0.8 s (TI + TD ≥ 0.5 s), times 10 ms–10 s
    bounds4 = (PSR = Free(lower = 0, upper = 1), R1f = Free(lower = 0, upper = 3),
               Sf = Free(lower = -1.05, upper = 0), M0f = Free(lower = 0, upper = 10))
    st(m) = sum(m.TI .+ m.TD .+ 0.3)
    g(m) = m.TI .+ m.TD .- 0.5
    space = (TI = (0.01, 10.0), TD = (0.01, 10.0))
    m4 = QMTSIR(; SIR_4POINT..., magnitude = false)
    m5 = QMTSIR(; SIR_5POINT..., magnitude = false)
    s4 = [Scenario(QMTSIR, nominal(QMTSIR, t); kmf = 12.5, bounds4...) for t in tissues]
    s5 = [Scenario(QMTSIR, nominal(QMTSIR, t); kmf = Free()) for t in tissues]
    d4 = ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, constraints = g)
    d5 = ProtocolDesign(m5, s5; snr = 200, acquisition = space, scantime = st, constraints = g)
    # the objective: Eq. 5 at the Table 2 schemes, as crlb gives it, both covariances
    # (over the parameters: QMTSIR's derived MPF, after them in crlb's tables, left out)
    eq5(m, ss; cov = :sandwich) = maximum(sum(abs2, values(params_only(c, c.relrmse))) for c in (crlb(m, s; snr = 200, cov) for s in ss)) * st(m)
    @test d4(m4) ≈ 0.243395 rtol = 2e-6
    @test d4(m4) ≈ eq5(m4, s4) rtol = 1e-12
    @test d5(m5) ≈ 1.602062 rtol = 2e-6
    @test d5(m5) ≈ eq5(m5, s5) rtol = 1e-12
    d4b = ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, cov = :biased)
    @test d4b(m4) ≈ eq5(m4, s4; cov = :biased) rtol = 1e-12
    # the same as x (the TIs, then the TDs), without allocation; one cache for the 4 tissues
    x4 = [m4.TI; m4.TD]
    @test d4(x4) == d4(m4) && length(d4.groups) == 1
    allocs(d, x) = @allocated d(x)
    allocs(d4, x4)
    @test_noalloc allocs(d4, x4) == 0
    # a broken constraint: Inf; the options: weights, a budget, another aggregate, a shared TD
    @test d4([0.01, 0.01, 0.278, 0.1, 4.171, 0.684, 2.73, 0.01]) == Inf     # TI + TD < 0.5
    # a free parameter on its bound in a noise-free fit: Inf, not the SD 0 crlb holds it at (here
    # WM_I's Sf on −1.05; the noisy fits fall on both sides of the truth, −1.0), whatever its
    # value without the bound; a truth on its fit's bound refused, every protocol being Inf
    xp = [6.755, 0.025, 1.467, 0.3, 6.587, 7.531, 1.878, 7.917]
    mp = QMTSIR(; TI = xp[1:4], TD = xp[5:8], magnitude = false)
    @test :Sf in crlb(mp, s4[1]; snr = 200).onbound && d4(xp) == Inf
    s4p = [Scenario(QMTSIR, nominal(QMTSIR, t); kmf = 12.5, bounds4...,
                    Sf = Free(lower = -1.5, upper = 0)) for t in tissues]
    @test isfinite(ProtocolDesign(m4, s4p; snr = 200, acquisition = space, scantime = st,
                                  constraints = g)(xp))
    @test occursin("on a bound", msg(() -> ProtocolDesign(m4,
        [Scenario(QMTSIR, nominal(QMTSIR, :SIR_WM_I); kmf = 12.5, Sf = Free(lower = -1.0, upper = 0))];
        snr = 200, acquisition = space, scantime = st)))
    cs = [crlb(m4, s; snr = 200) for s in s4]
    dw = ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, weights = (R1f = 0, Sf = 0, M0f = 0))
    @test dw(m4) ≈ maximum(c.relrmse.PSR^2 for c in cs) * st(m4) rtol = 1e-12
    db = ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, budget = st(m4))
    @test db(m4) ≈ d4(m4) / st(m4) rtol = 1e-12             # B = T: Eq. 5 without × T
    dm = ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, aggregate = v -> sum(v) / length(v))
    @test dm(m4) ≈ sum(sum(abs2, values(params_only(c, c.relrmse))) for c in cs) / 4 * st(m4) rtol = 1e-12
    # a scenario's Inf (here a parameter on its bound) is the protocol's, whatever the aggregate:
    # the median of the four would hide it
    @test ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, aggregate = median)(xp) == Inf
    # x of the wrong length; every weight 0; a negative number of generations: refused
    @test_throws DimensionMismatch d4(x4[1:7])
    @test_throws ArgumentError d4(ZeroBased(x4))                 # read from 1, unchecked
    @test occursin("every weight is 0", msg(() -> ProtocolDesign(m4, s4; snr = 200,
        acquisition = space, scantime = st, weights = (PSR = 0, R1f = 0, Sf = 0, M0f = 0))))
    ng = msg(() -> design(d4; crlbonly = true, generations = -1))
    @test occursin("`generations`", ng) && occursin("-1", ng)
    # a parameter of weight 0 adds nothing, even where its truth is 0 (its relative error 0/0)
    mo = T2DecayOffset(TE = collect(range(0.001, 0.5; length = 32)))
    so = Scenario(mo, (S0 = 1.0, T2 = 0.05, C = 0.0))
    do0 = ProtocolDesign(mo, [so]; snr = 50, acquisition = (TE = (0.001, 0.5),),
                         scantime = m -> sum(m.TE), weights = (C = 0.0,))
    @test isfinite(do0(collect(mo.TE)))
    m4s = QMTSIR(TI = m4.TI, TD = 2.5, magnitude = false)
    dsh = ProtocolDesign(m4s, s4; snr = 200, acquisition = space, shared = (:TD,), scantime = st)
    @test length(dsh.lower) == 5 && dsh([m4.TI; 2.5]) == dsh(m4s)
    @test dsh(m4s) ≈ eq5(m4s, s4) rtol = 1e-12
    # the points the rearrangement step moves (search.jl's `_points`): 4 points, the TIs at x[1:4]
    # and the TDs at x[5:8] (offsets 0 and 4, as x4 above); a shared field (one value for every
    # point) is no point's own, so a move leaves it
    @test EQUIP._points(d4) == (4, [0, 4]) && EQUIP._points(dsh) == (4, [0])
    # the search's bound repair (search.jl's `_repair`): a trial value past a bound put back at
    # random between that bound and the challenged member's own value (0.3 here), not on the bound
    # (on the bound, the 8-point SIR's runs settled where they should not: bench/design/why8.jl)
    rr = MersenneTwister(1)
    below, above = [EQUIP._repair(-1.0, 0.0, 1.0, 0.3, rr) for _ in 1:100], [EQUIP._repair(2.0, 0.0, 1.0, 0.3, rr) for _ in 1:100]
    @test all(v -> 0 <= v <= 0.3, below) && all(v -> 0.3 <= v <= 1, above) && length(unique(below)) == 100
    @test EQUIP._repair(0.7, 0.0, 1.0, 0.3, rr) == 0.7
    # the rearrangement step (search.jl): T1 by inversion recovery with a TD per point (Li et al.,
    # MRM 2010), 6 points, T1 0.6-2 s. This protocol, polished, has 3 points at the shortest TI
    # (0.01 s) and 2 near 0.9 s (TD 5 s), 0.1% above the best known, which has 4 and 1 (0.0012618875:
    # the best of 600 runs, bench/design/rearrange.jl, a regression value). Nelder–Mead keeps the
    # arrangement; the step moves one point (run 6 of that benchmark, its values rounded to the ms)
    d6 = ProtocolDesign(T1IRTD(TI = collect(range(0.05, 2.0, 6)), TD = fill(1.0, 6)),
                        scenarios(T1IRTD, nominal(T1IRTD; T1 = 1.0); vary = (T1 = [0.6, 1.0, 1.5, 2.0],));
                        snr = 200, acquisition = (TI = (0.01, 5.0), TD = (0.01, 5.0)),
                        scantime = m -> sum(m.TI .+ m.TD .+ 0.3), weights = (M0 = 0, Sf = 0, T1 = 1))
    x6 = [0.01, 0.974, 0.01, 0.837, 5.0, 0.01, 1.256, 5.0, 1.25, 5.0, 0.01, 1.251]   # the TIs, then the TDs
    xp, sp, _ = EQUIP._polish(d6, x6, EQUIP._rank(d6, x6))
    xr, sr, _ = EQUIP._rearrange(d6, xp, sp)
    @test count(<(0.02), xp[1:6]) == 3 && count(<(0.02), xr[1:6]) == 4
    @test sp[2] > 1.0009 * 0.0012618875
    @test sr[2] ≈ 0.0012618875 rtol = 1e-5
    # the search reaches the paper's optima (Fopt4 0.2433, Fopt5 1.6020, the GA's before
    # rounding) from random protocols only (the templates, Table 2's own schemes, are not in the
    # search: until 2026-12-03 start 1 included them, which handed it the answer), and the rounded
    # protocols are no worse than Table 2's own
    r4 = design(d4; crlbonly = true, starts = 2, rng = MersenneTwister(1))
    @test r4.value <= 0.2433 && r4.rounded_value <= d4(m4)
    @test all(g(r4.rounded) .>= 0) && issorted(r4.protocol.TI)
    @test r4.rounded_value ≈ d4(r4.rounded) rtol = 1e-12   # the order of the points aside
    @test all(x -> isinteger(round(1000x; digits = 9)), [r4.rounded.TI; r4.rounded.TD])  # the ms
    r5 = design(d5; crlbonly = true, starts = 4, rng = MersenneTwister(2))
    @test r5.value <= 1.6021 && r5.rounded_value <= 1.6021
    # repeatable
    @test design(d4; crlbonly = true, starts = 2, generations = 50, rng = MersenneTwister(3)).x ==
          design(d4; crlbonly = true, starts = 2, generations = 50, rng = MersenneTwister(3)).x
    # the rounded protocol from every start at the best: two of the 4-point SIR's 50 starts
    # (MersenneTwister(1), 2026-12-02), both at its optimum (0.243255 and 0.243259), whose roundings
    # to the ms differ (0.243316 and 0.243286, the first the lower before rounding): the better
    # rounding kept, whichever comes first
    xa = [0.01, 0.01, 0.278181, 1.010179, 4.182074, 0.712169, 2.717352, 0.01]
    xb = [0.01, 0.01, 0.278562, 1.017759, 4.208359, 0.714105, 2.729754, 0.01]
    sa, sb = EQUIP._rounded(d4, xa, 0.001)[2], EQUIP._rounded(d4, xb, 0.001)[2]
    @test EQUIP._atbest(EQUIP._rank(d4, xb), EQUIP._rank(d4, xa)) && sb[2] < sa[2]
    @test EQUIP._bestrounded(d4, [xa, xb], 0.001)[2] == sb == EQUIP._bestrounded(d4, [xb, xa], 0.001)[2]
    # each start's protocol kept, in the order of its value: the best of them is the result
    @test length(r4.startprotocols) == 2
    @test d4(r4.startprotocols[argmin(r4.starts)]) ≈ r4.value rtol = 1e-12
    # the protocol given in start 1 only when asked: one generation, no polish, so the result is
    # the start's best member; with Table 2's scheme among them it is no worse than Table 2's
    # value, and the printout says start 1 was not random
    one = (starts = 1, generations = 1, polish = false, round = nothing)
    r0 = design(d4; crlbonly = true, one..., rng = MersenneTwister(4))
    ri = design(d4; crlbonly = true, one..., rng = MersenneTwister(4), includeprotocol = true)
    @test !r0.startincluded && ri.startincluded && ri.value <= d4(m4) < r0.value
    @test occursin("start 1 included the protocol given", sprint(show, MIME"text/plain"(), ri))
    # `tuning` reaches the search: without the rearrangement step the same protocol here (on the
    # 4-point SIR every one-point move leaves 3 settings for 4 parameters, singular), for fewer
    # evaluations (the step's 12 moves, each scored once)
    ra = design(d4; crlbonly = true, starts = 1, generations = 50, rng = MersenneTwister(3))
    rb = design(d4; crlbonly = true, starts = 1, generations = 50, rng = MersenneTwister(3),
                tuning = (rearrange = false,))
    @test rb.x == ra.x && rb.evaluations == ra.evaluations - 12
    # local mating's window (`tuning`'s `neighbors`): with 4, a trial's three others within ±2
    nb = [EQUIP._three_neighbors(MersenneTwister(k), 100, 50, 4) for k in 1:50]
    @test all(t -> allunique(t) && all(j -> 1 <= abs(j - 50) <= 2, t), nb)
    # in one call, ProtocolDesign's keywords and the search's together: the same search
    x3 = design(d4; crlbonly = true, starts = 2, generations = 50, rng = MersenneTwister(3)).x
    @test design(m4, s4; crlbonly = true, snr = 200, acquisition = space, scantime = st, constraints = g,
                 starts = 2, generations = 50, rng = MersenneTwister(3)).x == x3
    # a model's own rule between acquisition fields, which bounds cannot express, kept by the
    # search as a constraint: pulsed MT's TR ≥ tm + ts. The search builds its candidates with the
    # model's positional constructor, which skips the keyword constructor's check: before
    # 2026-11-28 a candidate with TR < tm + ts had finite signals, and this search returned
    # TR = 5 ms for the 12-ms MT pulse as its optimum (Ramani's model: Yarnykh's rule and path)
    θmt = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.0, R1m = 1.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0)
    mr = QMTRamani(offset = [2e3, 8e3, 0.0], B1e = [6.0, 6.0, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
    dr = ProtocolDesign(mr, [Scenario(QMTRamani, θmt; kmf = 20.0, T2f = 0.04, T2m = 12e-6)]; snr = 800,
                        acquisition = (TR = (0.005, 0.1),), shared = (:TR,), scantime = p -> sum(p.TR))
    @test isfinite(dr([0.030])) && dr([0.010]) == Inf
    allocs(dr, [0.030])
    @test_noalloc allocs(dr, [0.030]) == 0
    rr = design(dr; crlbonly = true, starts = 2, generations = 60, rng = MersenneTwister(1))
    @test all(p -> all(p.TR .>= p.tm .+ p.ts), (rr.protocol, rr.rounded))
    s = sprint(show, MIME"text/plain"(), r4)
    @test startswith(s, "DesignResult for QMTSIR, 4 points: value 0.2432") && occursin("\n  rounded:  TI = [0.01, 0.01,", s)
    @test sprint(show, d4) == "ProtocolDesign(QMTSIR, 4 points: TI ∈ [0.01, 10.0], TD ∈ [0.01, 10.0]; 4 scenarios)"
    # mistakes
    @test occursin("give `scantime", msg(() -> ProtocolDesign(m4, s4; snr = 200, acquisition = space)))
    # keywords it does not take: Julia's own error
    @test_throws MethodError ProtocolDesign(m4, s4; snr = 200, vary = space, scantime = st)
    @test occursin("give `acquisition`", msg(() -> ProtocolDesign(m4, s4; snr = 200, scantime = st)))
    @test occursin("has no field `TR`", msg(() -> ProtocolDesign(m4, s4; snr = 200, acquisition = (TR = (0.1, 1.0),), scantime = st)))
    @test occursin("not a per-observation field", msg(() -> ProtocolDesign(m4, s4; snr = 200, acquisition = (magnitude = (0, 1),), scantime = st)))
    # a field with one value per point (`_perpoint`): N numbers, not N flags, which the search
    # would fill with numbers
    @test EQUIP._perpoint([0.1, 0.2, 0.3, 0.4], 4) && !EQUIP._perpoint([true, false, true, false], 4)
    @test !EQUIP._perpoint([0.1, 0.2], 4) && !EQUIP._perpoint(0.1, 4)
    @test occursin("(lower, upper)", msg(() -> ProtocolDesign(m4, s4; snr = 200, acquisition = (TI = (1.0, 0.1),), scantime = st)))
    @test occursin("`snr` or `σ`", msg(() -> ProtocolDesign(m4, s4; acquisition = space, scantime = st)))
    @test occursin("not a free parameter", msg(() -> ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, weights = (kmf = 1,))))
    # values by name are named tuples (`_byname`): a single entry without its comma is the value
    @test occursin("`weights = (PSR = 1, R1f = 0)`", msg(() -> ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, weights = 1)))
    @test occursin("`acquisition` takes values by name", msg(() -> ProtocolDesign(m4, s4; snr = 200, acquisition = (0.01, 10.0), scantime = st)))
    @test occursin("the scenario is for QMTSIR", msg(() -> ProtocolDesign(T2Decay(TE = TD5), s4; snr = 200, acquisition = (TE = (0.01, 1.0),), scantime = sum)))
    @test occursin("is 0 in a scenario's truth", msg(() -> ProtocolDesign(m4, [Scenario(QMTSIR, nominal(QMTSIR, :SIR_WM_I; PSR = 0.0))];
                                                                          snr = 200, acquisition = space, scantime = st)))
end

# A derived quantity that changes with the acquisition, the first echo's signal.
@mrimodel DesignEcho(TE; S0 = Free(start = :scale, lower = 0)) = S0 * exp(-TE / 0.08)
EQUIP.derived(m::DesignEcho, p) = (firstecho = p.S0 * exp(-m.TE[1] / 0.08),)

@mrimodel DesignDelay(TR; S0 = Free(start = :scale, lower = 0)) = S0 * exp(-TR / 0.08)

@testset "ProtocolDesign for derived quantities (draws), and with data from another model" begin
    a = DesignEcho(TE = [0.01, 0.02, 0.03])
    b = DesignEcho(TE = [0.1, 0.2, 0.3])
    se = Scenario(a, (S0 = 1.0,))
    de = ProtocolDesign(a, se; σ = 0.001, acquisition = (TE = (0.001, 0.5),),
                        scantime = m -> 1.0, weights = (firstecho = 1,))
    ce = crlb(b, se; σ = 0.001, secondorder = true, draws = 2000)
    @test de(b.TE) ≈ ce.relrmse.firstecho^2 rtol = 1e-12

    # Only the data's model has an MT pulse: its 12 ms pulse and 2 ms delay must fit in each
    # protocol's TR (`_acquisitionviolation`), though the fitted model has no such rule
    mt = QMTRamani(offset = [2e3, 8e3, 0.0], B1e = [6.0, 6.0, 0.0], tm = 0.012,
                   ts = 0.002, TR = 0.030, FA = 10)
    tm = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.0,
          R1m = 1.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0)
    delay = DesignDelay(TR = fill(0.03, 3))
    ddly = ProtocolDesign(delay, Scenario(delay, (S0 = 1.0,)); σ = 0.001,
                          acquisition = (TR = (0.005, 0.1),), scantime = m -> 1.0,
                          simulate_with = mt => tm)
    @test ddly(fill(0.01, 3)) == Inf && isfinite(ddly(fill(0.03, 3)))

    # The data's model rebuilt for a protocol with another number of points: refused before its
    # signal is written into the fit's buffer
    ds = EQUIP._DataSource(a, delay, (S0 = 1.0,))
    @test_throws DimensionMismatch EQUIP._datamodel(ds, DesignEcho(TE = [0.01, 0.02]))

    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    tissues = (:SIR_WM_I, :SIR_GM)
    st(m) = sum(m.TI .+ m.TD .+ 0.3)
    space = (TI = (0.01, 10.0), TD = (0.01, 10.0))
    m4 = QMTSIR(; SIR_4POINT..., magnitude = false)
    m4b = QMTSIR(TI = [0.01, 0.1, 0.5, 2.0], TD = fill(2.0, 4), magnitude = false)
    s4 = [Scenario(QMTSIR, nominal(QMTSIR, t); kmf = 12.5) for t in tissues]
    PD(; kw...) = ProtocolDesign(m4, s4; snr = 200, acquisition = space, scantime = st, kw...)

    # A derived quantity weighted (QMTSIR's MPF): each scenario's value is crlb's with the
    # second-order bias and the same draws, (bias² + SD²)/MPF², at every protocol; the free
    # parameters not named weigh 0. Named with a parameter, the two add, the parameter's bias
    # with its second-order part too
    relmse(c, n, t) = (c.bias[n]^2 + c.sd[n]^2) / t^2
    dq = PD(weights = (MPF = 1,), draws = 300)
    dqp = PD(weights = (MPF = 1, PSR = 2))
    for m in (m4, m4b)
        v, vp = dq(m), dqp(m)
        for (j, t) in enumerate(tissues)
            θ = nominal(QMTSIR, t)
            c = crlb(m, s4[j]; snr = 200, secondorder = true, draws = 300)
            c2 = crlb(m, s4[j]; snr = 200, secondorder = true, draws = 2000)
            @test dq.values[j] ≈ relmse(c, :MPF, derived(m, θ).MPF) rtol = 1e-12
            @test dqp.values[j] ≈ relmse(c2, :MPF, derived(m, θ).MPF) +
                                  2 * relmse(c2, :PSR, θ.PSR) rtol = 1e-12
        end
        @test v == maximum(dq.values) * st(m) && vp == maximum(dqp.values) * st(m)
    end
    # A copy for another task gives the same; the search runs on it, its protocol in the search's
    # order
    @test copy(dq)(m4) == dq(m4) && copy(dq)([m4b.TI; m4b.TD]) == dq(m4b)
    r = design(dq; crlbonly = true, starts = 1, generations = 2, polish = false, round = nothing,
               rng = MersenneTwister(1))
    @test isfinite(r.value) && r.value == dq(r.x)
    @test dq(r.protocol) == r.value

    # Each b kept with its gradient direction (Float32 directions too): the protocol, each start's
    # and the rounded one score as their x
    md = DTI(b = [zeros(3); fill(1000.0, 15)], g = [uniformdirections(3); uniformdirections(15)])
    md = EQUIP._with_precision(md, Float32)
    td = nominal(DTI; S0 = 1000, MD = 0.8e-3, FA = 0.7, direction = (1, 0, 0))
    fd = ProtocolDesign(md, Scenario(md, td); snr = 20, acquisition = (b = (0.0, 3000.0),),
                        scantime = m -> 1.0, weights = (FA = 1,), draws = 100)
    @test fd(md) == fd(md.b)
    rd = design(fd; crlbonly = true, starts = 2, popsize = 6, generations = 1, polish = false,
                round = 10, rng = MersenneTwister(1))
    @test isfinite(rd.value) && fd(rd.protocol) == rd.value == fd(rd.x)
    @test fd(rd.rounded) == rd.rounded_value
    @test map(fd, rd.startprotocols) == rd.starts

    # Noise per point: the protocol not sorted either, each point keeping its σ
    dw = ProtocolDesign(m4, s4; σ = [0.005, 0.01, 0.015, 0.02], acquisition = space, scantime = st)
    xw = [reverse(m4.TI); reverse(m4.TD)]
    @test EQUIP._sortedprotocol(dw, xw).TI == xw[1:4]

    # Data from another model: a mono-exponential fit to bi-exponential data, the echo times
    # each protocol's, so that its value is crlb's with the data's model at that protocol. On
    # parameters alone, still without allocation
    te = collect(0.01:0.01:0.32)
    mt = T2Decay(TE = te)
    θb = (S0 = 1000.0, fshort = 0.2, T2short = 0.02, T2long = 0.08)
    sm = [Scenario(T2Decay, (S0 = 1000.0, T2 = 0.08))]
    dd = ProtocolDesign(mt, sm; snr = 100, acquisition = (TE = (0.005, 0.5),),
                        scantime = m -> 1.0, simulate_with = T2BiexpDecay(TE = te) => θb)
    for m in (mt, T2Decay(TE = collect(range(0.005, 0.5, 32))))
        c = crlb(m, sm[1]; snr = 100, simulate_with = T2BiexpDecay(TE = m.TE) => θb)
        @test dd(m) ≈ relmse(c, :S0, 1000.0) + relmse(c, :T2, 0.08) rtol = 1e-12
    end
    allocs(d, x) = @allocated d(x)
    allocs(dd, te)
    @test_noalloc allocs(dd, te) == 0
    # one for each scenario, `nothing` for the fitted model's own data
    d2 = ProtocolDesign(mt, [sm; sm]; snr = 100, acquisition = (TE = (0.005, 0.5),),
                        scantime = m -> 1.0, simulate_with = [T2BiexpDecay(TE = te) => θb, nothing])
    own = ProtocolDesign(mt, sm; snr = 100, acquisition = (TE = (0.005, 0.5),), scantime = m -> 1.0)
    @test d2(mt) == max(dd(mt), own(mt)) && length(d2.groups) == 2

    # mistakes
    @test occursin("or a derived quantity of QMTSIR (MPF)", msg(() -> PD(weights = (FA = 1,))))
    @test occursin("cov = :sandwich", msg(() -> PD(weights = (MPF = 1,), cov = :biased)))
    @test occursin("`weights` names none", msg(() -> PD(draws = 100)))
    @test occursin("an integer of at least 2", msg(() -> PD(weights = (MPF = 1,), draws = 1)))
    @test occursin("every weight is 0", msg(() -> PD(weights = (MPF = 0,))))
    @test occursin("`MPF` is 0 in a scenario's truth", msg(() -> ProtocolDesign(m4,
        [Scenario(QMTSIR, nominal(QMTSIR, :SIR_WM_I; PSR = 0.0); kmf = 12.5,
                  PSR = Free(lower = -1, upper = 1))];
        snr = 200, acquisition = space, scantime = st, weights = (MPF = 1,))))
    @test occursin("the sandwich only", msg(() -> ProtocolDesign(mt, sm; snr = 100,
        acquisition = (TE = (0.005, 0.5),), scantime = m -> 1.0, cov = :biased,
        simulate_with = T2BiexpDecay(TE = te) => θb)))
    @test occursin("one for each of the 1", msg(() -> ProtocolDesign(mt, sm; snr = 100,
        acquisition = (TE = (0.005, 0.5),), scantime = m -> 1.0,
        simulate_with = [T2BiexpDecay(TE = te) => θb, nothing])))
end

@testset "design where no protocol meets the constraints" begin
    # scantime is not defined outside the constraints: the search must not call it there
    m = T2Decay(TE = collect(0.01:0.01:0.32))
    limit = sum(m.TE) + 1
    gap(p) = sum(p.TE) - limit
    impossible = ProtocolDesign(m, Scenario(m, (S0 = 1.0, T2 = 0.08)); snr = 100,
        acquisition = (TE = (0.005, 0.1),), constraints = gap, scantime = p -> sqrt(gap(p)))
    r = design(impossible; crlbonly = true, starts = 1, popsize = 4, generations = 0, polish = false,
               round = nothing, rng = Xoshiro(1))
    @test r.value == Inf
end

@testset "montecarlo of a design: the objective by fits" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    # `starts = :model`: as the design starts every fit, whatever the scenarios say
    ss = scenarios(QMTSIR, (:SIR_WM_I, :SIR_lesion); kmf = 12.5, starts = :model)
    m = QMTSIR(; EQUIP.SIR_4POINT..., magnitude = false)
    acq = (TI = (0.01, 10.0), TD = (0.01, 10.0))
    st(m) = sum(m.TI .+ m.TD .+ 0.3)
    σ0 = 1 / 200                                             # M0f = 1: SNR 200
    w = (PSR = 1, R1f = 0.5, Sf = 0, M0f = 0)
    d = ProtocolDesign(m, ss; σ = σ0, acquisition = acq, scantime = st, weights = w)
    n = 600                                                  # enough for a verdict (500)

    # Each scenario fitted as montecarlo fits it, its noise from one draw of the rng; the value
    # weighted, the worst taken and multiplied by T, as d(p) does with crlb's
    c = montecarlo(d, m; noise = :gaussian, n, rng = Xoshiro(1))
    seeds = rand(Xoshiro(rand(Xoshiro(1), UInt64)), UInt64, 2)
    mcs = [montecarlo(m, ss[k]; σ = σ0, noise = :gaussian, n, rng = Xoshiro(seeds[k]))
           for k in 1:2]
    vk = [mc.relrmse.PSR^2 + 0.5 * mc.relrmse.R1f^2 for mc in mcs]
    @test c.values == vk
    @test c.value == maximum(vk) * st(m)
    @test c.results[2].sd == mcs[2].sd
    @test montecarlo(d, m; noise = :gaussian, n, rng = Xoshiro(1)).value == c.value
    # where crlb holds (SNR 200, kmf fixed), the fits agree with d(p) within their noise (a
    # variance from 600 copies: about 6%)
    @test c.value ≈ d(m) rtol = 0.15
    @test all(r -> r.verdict.PSR === :holds, c.results)

    # A budget: the noise scaled by √(T/B), no × T; the aggregate the design's
    db = ProtocolDesign(m, ss; σ = σ0, acquisition = acq, scantime = st, weights = w,
                        budget = 2 * st(m), aggregate = sum)
    cb = montecarlo(db, m; noise = :gaussian, n, rng = Xoshiro(1))
    mb = montecarlo(m, ss[1]; σ = sqrt(0.5 * σ0^2), noise = :gaussian, n, rng = Xoshiro(seeds[1]))
    @test cb.values[1] == mb.relrmse.PSR^2 + 0.5 * mb.relrmse.R1f^2
    @test cb.value == sum(cb.values)

    # A broken constraint: Inf, nothing fitted; the noise the design's unless given
    dc = ProtocolDesign(m, ss; σ = σ0, acquisition = acq, scantime = st, weights = w,
                        constraints = m -> m.TI .+ m.TD .- 0.5)
    bad = QMTSIR(TI = [0.01, 0.01, 0.278, 1.007], TD = fill(0.01, 4), magnitude = false)
    cc = montecarlo(dc, bad; noise = :gaussian, n)
    @test cc.value == Inf && all(isinf, cc.values) && cc.results === nothing
    @test montecarlo(dc, bad).value == Inf
    @test occursin("`noise` must be", msg(() -> montecarlo(dc, bad; noise = :poisson)))
    @test occursin("`noise` must be", msg(() -> ProtocolDesign(m, ss; σ = σ0, acquisition = acq,
                                                                scantime = st, noise = :poisson)))

    # Data from another model, under the protocol scored
    s1 = Scenario(m, nominal(QMTSIR, :SIR_WM_I); kmf = 12.5)
    θ9 = merge(nominal(QMTSIR, :SIR_WM_I), (kmf = 9.0,))
    dd = ProtocolDesign(m, s1; σ = σ0, acquisition = acq, scantime = st, weights = w,
                        simulate_with = m => θ9)
    p2 = QMTSIR(TI = [0.02, 0.05, 0.3, 1.0], TD = fill(1.0, 4), magnitude = false)
    cd = montecarlo(dd, p2; noise = :gaussian, n, rng = Xoshiro(1))
    @test cd.results[1].data.first.TI == p2.TI && cd.results[1].data.second == θ9
    @test isfinite(cd.value)

    # A derived quantity weighted: its relative MSE alone (the free parameters not named weigh 0)
    md = DTI(b = [zeros(3); fill(1000.0, 15)], g = [uniformdirections(3); uniformdirections(15)])
    td = nominal(DTI; S0 = 1000, MD = 0.8e-3, FA = 0.7, direction = (1, 0, 0))
    dq = ProtocolDesign(md, Scenario(md, td); snr = 30, acquisition = (b = (0.0, 3000.0),),
                        scantime = m -> 1.0, weights = (FA = 1,))
    cq = montecarlo(dq, md; noise = :gaussian, n, rng = Xoshiro(1))
    @test cq.value == cq.results[1].relrmse.FA^2

    # The noise the fits have: the design's, unless given
    dr = ProtocolDesign(m, ss; σ = σ0, acquisition = acq, scantime = st, weights = w,
                        noise = :rician)
    @test dr.noise === :rician && d.noise === :gaussian
    @test occursin("noise rician", sprint(show, dr))
    mr = montecarlo(dr, m; n = 50, rng = Xoshiro(2))
    @test mr.value == montecarlo(d, m; noise = :rician, n = 50, rng = Xoshiro(2)).value
    @test mr.results[1].noise === :rician
end

@testset "design for an objective of your own: known optima, constraints, the start, rounding" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    # a bowl with its minimum at (7 kHz, 3.3 µT, 45 ms), offset, B1e and TR say: where the search
    # must land (f builds its protocol from x itself; here there is none to build)
    bowl(x) = ((x[1] - 7e3) / 1e3)^2 + (x[2] - 3.3)^2 + ((x[3] - 0.045) / 0.01)^2
    lo, hi = [1e3, 1.0, 0.02], [20e3, 12.0, 0.1]
    r = design(bowl, lo, hi; starts = 2, rng = MersenneTwister(1), round = [100, 0.1, nothing])
    @test r.protocol ≈ [7e3, 3.3, 0.045] rtol = 1e-6
    @test r.rounded[1] == 7e3 && r.rounded[2] ≈ 3.3 && r.rounded[3] == r.protocol[3]   # the third kept
    @test r.value ≈ bowl(r.protocol) && r.rounded_value ≈ bowl(r.rounded)
    @test startswith(sprint(show, MIME("text/plain"), r), "DesignResult for an objective of 3 values")
    # a maximum searched as a negative minimum: the starts at the best are counted (the count
    # was written for Eq. 5's positive values, `v ≤ 1.01·value`, and gave 0 here)
    rn = design(x -> bowl(x) - 10, lo, hi; starts = 2, rng = MersenneTwister(1))
    @test occursin("2 of 2 at the best (within 0.01%)\n", sprint(show, MIME("text/plain"), rn))
    # 8 starts by default, whatever the threads; from 4 starts on, the rule of three: none of 8
    # found a better optimum, so a start would find one with probability below 3/8 (95%)
    r8 = design(bowl, lo, hi; rng = MersenneTwister(5), generations = 30)
    @test length(r8.starts) == 8
    @test occursin("fewer than 38% of starts (95% confidence)", sprint(show, MIME("text/plain"), r8))
    # `tuning`: a value past a bound placed on it (`:clamp`, the search's before 2026-12-02) finds the
    # bowl's minimum too; a name not among the settings, or a value a setting does not take: errors
    rcl = design(bowl, lo, hi; starts = 2, rng = MersenneTwister(1), tuning = (outofbounds = :clamp,))
    @test rcl.protocol ≈ [7e3, 3.3, 0.045] rtol = 1e-6
    @test occursin("no setting named `keep`", msg(() -> design(bowl, lo, hi; tuning = (keep = 5,))))
    @test occursin("`outofbounds` must be", msg(() -> design(bowl, lo, hi; tuning = (outofbounds = :reflect,))))
    # a constraint moves the optimum onto it, offset ≤ 5 kHz; it is checked first, so f is never
    # called where it is broken (this f would throw there: a rule f's protocol's constructor
    # refuses, as pulsed MT's TR ≥ tm + ts, is safe as a constraint)
    rc = design(x -> x[1] > 5e3 ? error("f called where the constraint is broken") : bowl(x), lo, hi;
                constraints = x -> 5e3 - x[1], starts = 2, rng = MersenneTwister(2))
    @test rc.protocol[1] ≈ 5e3 rtol = 1e-5
    @test rc.rounded == rc.protocol && rc.rounded_value == rc.value     # round = nothing by default
    # the start is one member of the first population: here the minimum itself, so one
    # generation finds 0; NaN where a protocol is no good reads as Inf
    rs = design(x -> x[2] > 10 ? NaN : bowl(x), lo, hi; start = [7e3, 3.3, 0.045], starts = 1,
                generations = 1, polish = false, rng = MersenneTwister(3))
    @test rs.value == 0
    @test EQUIP._rank(rs.design, [7e3, 11.0, 0.045]) == (0.0, Inf)
    # the rounding's single steps are bounded: from a point far from the minimum (offset 2 kHz, the
    # minimum's 7 kHz) on a 0.001 grid, each step improves and the steps crawled, 5 million to reach
    # it (2026-12-02: a pulsed-MT rounding ran for minutes); now at most 100 passes of 2D steps,
    # after the 2^D ways down or up
    xf, sf, nf = EQUIP._rounded(rs.design, [2e3, 3.3, 0.045], 0.001)
    @test nf <= 1 + 2^3 + 100 * 2 * 3 && sf[2] < bowl([2e3, 3.3, 0.045])
    # an objective of your own has no points: no rearrangement step, no evaluations for it
    @test EQUIP._rearrange(rs.design, rs.x, (0.0, 0.0)) == (rs.x, (0.0, 0.0), 0)
    # the error paths, each naming what it is about
    @test occursin("value 2's bounds", msg(() -> design(bowl, [1e3, 5.0], [2e3, 1.0])))
    @test occursin("have 2 and 3 values", msg(() -> design(bowl, [1e3, 1.0], hi)))
    @test occursin("`start` has 2", msg(() -> design(bowl, lo, hi; start = [7e3, 3.3])))
    @test occursin("one per value (3)", msg(() -> design(bowl, lo, hi; round = [100, 0.1])))
end

@testset "design's check by fits: crlb's protocol confirmed, or polished by fits" begin
    st(m) = sum(m.TI .+ m.TD .+ 0.3)
    shown(r) = sprint(show, MIME"text/plain"(), r)

    # crlb holds (one T2, SNR 100): its protocol is the result, the very one of the search alone,
    # confirmed on the 3 tissues given and 100 drawn within the range, where the fits' errors are
    # crlb's; the worst tissue is one with a long or a short T2
    echoes = T2Decay(TE = [0.01, 0.03, 0.06, 0.1])
    range2 = scenarios(T2Decay, (S0 = 1.0, T2 = 0.08); vary = (T2 = [0.03, 0.15],), midpoint = true)
    d2 = ProtocolDesign(echoes, range2; snr = 100, acquisition = (TE = (0.005, 0.3),),
                        scantime = m -> 1.0, weights = (S0 = 0, T2 = 1))
    r2 = design(d2; starts = 2, rng = Xoshiro(1))
    alone = design(d2; starts = 2, rng = Xoshiro(1), crlbonly = true)
    @test r2.x == alone.x && r2.rounded.TE == alone.rounded.TE && alone.fits === nothing
    @test !r2.fits.polished && r2.fits.tissues == 100
    @test r2.fits.pick.ratio ≈ 1 rtol = 0.1
    @test r2.fits.crlb ≈ r2.rounded_value rtol = 0.01      # the design's own objective
    @test r2.fits.errors.T2 ≈ r2.fits.crlberrors.T2 rtol = 0.05
    @test keys(r2.fits.errors) == (:S0, :T2)               # every estimate's, weighted or not
    @test occursin("check ratio $(EQUIP._short(r2.fits.pick.ratio))", shown(r2))
    @test occursin("confirmed", shown(r2)) && occursin("rechecked", shown(r2))
    @test occursin("tissues:  the 3 given and 100 at random, T2 0.03 to 0.15", shown(r2))
    @test keys(r2.fits.worst.tissue) == (:T2,) && 0.03 <= r2.fits.worst.tissue.T2 <= 0.15
    @test r2.fits.worst.errors.T2 > r2.fits.errors.T2 && occursin(r"worst: .* at T2 0", shown(r2))
    @test !occursin("by fits", shown(alone))

    # crlb wrong: T1 from magnitude images, which another T1 with the first points' sign turned
    # can fit alike. Its protocol scores many times its prediction, the polished one near its own;
    # on the ms, repeated exactly from the same seed
    m1 = T1IRTD(TI = collect(range(0.05, 2.0, 4)), TD = fill(1.0, 4))
    range1 = scenarios(T1IRTD, nominal(T1IRTD; T1 = 1.0); midpoint = true,
                       vary = (T1 = [0.6, 2.0], Sf = [-1.0, -0.8]))
    d1 = ProtocolDesign(m1, range1; snr = 200, acquisition = (TI = (0.01, 5.0), TD = (0.01, 5.0)),
                        scantime = st, weights = (M0 = 0, Sf = 0, T1 = 1))
    r1 = design(d1; starts = 2, generations = 200, rng = Xoshiro(1))
    @test r1.fits.polished && r1.fits.pick.value > 5 * r1.fits.pick.crlb
    @test r1.fits.value < r1.fits.pick.value / 5 && r1.fits.value < 2 * r1.fits.crlb
    @test r1.value == d1(r1.protocol) && r1.rounded_value == d1(r1.rounded)
    @test all(x -> isinteger(round(1000x; digits = 9)), [r1.rounded.TI; r1.rounded.TD])
    @test occursin("polished by fits: crlb's value", shown(r1))
    @test design(d1; starts = 2, generations = 200, rng = Xoshiro(1)).rounded.TI == r1.rounded.TI

    # the score is the objective of the tissues given, or of the random ones where it is larger
    between = EQUIP._randomtissues(d1, Xoshiro(2))
    s = EQUIP._scorebyfits(d1, between, r1.rounded, UInt64(3))
    @test length(s.values) == length(d1.scenarios) + 100
    @test s.value ≈ maximum(s.values) * st(r1.rounded) rtol = 1e-12
    @test s.crlb == max(d1(r1.rounded), between(r1.rounded))
    @test s.errors.T1^2 ≈ sum(s.values[end-99:end]) / 100 rtol = 1e-10

    # the tissues given one by one: they alone are checked, and the printout says how to do more
    dg = ProtocolDesign(echoes, [Scenario(T2Decay, (S0 = 1.0, T2 = t)) for t in (0.05, 0.1)];
                        snr = 100, acquisition = (TE = (0.005, 0.3),), scantime = m -> 1.0)
    rg = design(dg; starts = 1, generations = 50, rng = Xoshiro(1))
    @test isempty(dg.ranges) && rg.fits.tissues == 2
    @test occursin("the 2 given (give ranges", shown(rg)) && length(rg.fits.worst.tissue) == 1

    # an estimate no better than 0 (K from two shells at SNR 5) is said so
    dk = ProtocolDesign(ADCKurtosis(b = [0.0, 1000.0, 2000.0]),
                        Scenario(ADCKurtosis, (S0 = 1.0, ADC = 1e-3, K = 0.5)); snr = 5,
                        acquisition = (b = (0.0, 2000.0),), scantime = m -> 1.0,
                        weights = (S0 = 0, ADC = 0, K = 1))
    @test_logs (:warn, r"does not measure `K`") match_mode = :any design(dk; starts = 1,
        generations = 20, rng = Xoshiro(1))
end

@testset "design's check by fits: the worst tissue decides, as the design's aggregate says" begin
    st(m) = sum(m.TI .+ m.TD .+ 0.3)
    space = (TI = (0.01, 10.0), TD = (0.01, 10.0))
    psr = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0)
    sir(TI, TD) = QMTSIR(; TI, TD, magnitude = false)

    # crlb's protocol for brain and lesion together, kmf free: right nearly everywhere in the
    # ranges, and wrong in the lesion at their corner, which the mean of random tissues hides (it
    # was confirmed, with a PSR error of 95% there)
    pick = sir([0.01, 0.012, 0.055, 0.469, 0.573], [0.49, 2.332, 2.685, 1.631, 0.01])
    wide = scenarios(QMTSIR, nominal(QMTSIR); midpoint = true, kmf = Free(),
                     vary = (PSR = [0.03, 0.2], R1f = [0.4, 1.5], kmf = [5, 30], Sf = [-1, -0.85]))
    dw = ProtocolDesign(pick, wide; snr = 800, acquisition = space, scantime = st, weights = psr)
    between = EQUIP._randomtissues(dw, Xoshiro(1))
    s = EQUIP._scorebyfits(dw, between, pick, UInt64(1))
    @test s.ratio > 10 && !EQUIP._holds(s) && s.errors.PSR < 0.1
    worst = EQUIP._worsttissue(dw, between, s, pick, UInt64(2))
    @test worst.tissue == (PSR = 0.03, R1f = 0.4, Sf = -0.85, kmf = 30.0)
    @test worst.errors.PSR > 0.7 && worst.crlberrors.PSR < 0.2

    # of two protocols, the one better in the worst tissue wins, though the other has the better
    # mean; the other way round for a design that asks for the mean
    three = [Scenario(T2Decay, (S0 = 1.0, T2 = t)) for t in (0.03, 0.06, 0.2)]
    protocols = [T2Decay(TE = [0.005, 0.005, 0.05, 0.08]), T2Decay(TE = [0.005, 0.005, 0.03, 0.18])]
    kw = (; acquisition = (TE = (0.005, 0.3),), scantime = m -> 1.0, weights = (S0 = 0, T2 = 1))
    function chosen(aggregate)
        d = ProtocolDesign(protocols[1], three; snr = 200, aggregate, kw...)
        return EQUIP._best([EQUIP._scorebyfits(d, nothing, p, UInt64(1)) for p in protocols])
    end
    @test chosen(maximum) == 2 && chosen(v -> sum(v) / length(v)) == 1

    # so the polish does not return a protocol worse in the worst tissue than crlb's own (T2 in
    # noise-floor data: chosen by the mean, it was 10% worse)
    five = [Scenario(T2Decay, (S0 = 1.0, T2 = t)) for t in range(0.03, 0.15, 5)]
    echoes = T2Decay(TE = [0.01, 0.03, 0.06, 0.1])
    d5 = ProtocolDesign(echoes, five; snr = 15, noise = :rician, kw...)
    r5 = design(d5; starts = 4, rng = Xoshiro(1))
    alone = design(d5; starts = 4, rng = Xoshiro(1), crlbonly = true)
    worstby(p) = montecarlo(d5, p; n = 20_000, rng = Xoshiro(2)).value
    @test r5.fits.pick.ratio > 1.25 && worstby(r5.rounded) < 1.03 * worstby(alone.rounded)

    # an aggregate for the tissues given alone (a weight for each, one of them, a sum) scores
    # those only, and the printout says so; one for any tissues scores the random ones too
    @test all(f -> EQUIP._foranytissues(f, 17), (maximum, v -> sum(v) / length(v),
                                                 v -> partialsort(v, cld(length(v), 2))))
    @test !any(f -> EQUIP._foranytissues(f, 3), (sum, v -> v[2], v -> sum([1, 1, 3] .* v)))
    range2 = scenarios(T2Decay, (S0 = 1.0, T2 = 0.08); vary = (T2 = [0.03, 0.15],), midpoint = true)
    dv = ProtocolDesign(echoes, range2; snr = 100, aggregate = v -> sum([1, 1, 3] .* v), kw...)
    rv = design(dv; starts = 1, generations = 50, rng = Xoshiro(1))
    @test rv.fits.crlb == rv.rounded_value && rv.fits.tissues == 100
    @test occursin("scored on the 3 alone", sprint(show, MIME"text/plain"(), rv))

    # the worst tissue whose fit fixes what another's frees, a weight on it given by name; two fits
    # of one tissue have no true values to tell them apart
    lesion = nominal(QMTSIR, :SIR_lesion)
    mixed = [Scenario(QMTSIR, lesion; kmf = 12.5), Scenario(QMTSIR, lesion; kmf = Free())]
    dx = ProtocolDesign(pick, mixed; snr = 200, acquisition = space, scantime = st, weights = psr)
    fixed, freed = [EQUIP._worsttissue(dx, nothing, (; values), pick, UInt64(1))
                    for values in ([1.0, 0.0], [0.0, 1.0])]
    @test !haskey(fixed.errors, :kmf) && haskey(freed.errors, :kmf) && fixed.tissue == (;)

    # a parameter measured in most tissues and not in the worst one is said so, and where
    f = (errors = (PSR = 0.05,), crlberrors = (PSR = 0.05,),
         worst = (tissue = (PSR = 0.03, kmf = 30.0), errors = (PSR = 1.2,), crlberrors = (PSR = 0.1,)))
    @test_logs (:warn, r"`PSR`.*PSR 0.03, kmf 30.0") EQUIP._warnunmeasured(dw, f, (), 1)
    missing = merge(f, (errors = (PSR = NaN,),))
    @test_logs (:warn, r"`PSR`.*not finite") EQUIP._warnunmeasured(dw, missing, (), 1)
end

@testset "design's check by fits: aggregates and individual tissue errors" begin
    m = T2Decay(TE = [0.005, 0.02, 0.05, 0.08])
    tissues = [Scenario(T2Decay, (S0 = 1.0, T2 = t)) for t in (0.3, 0.06, 0.08)]
    kw = (; snr = 100, acquisition = (TE = (0.005, 0.4),), scantime = m -> 1.0,
          weights = (S0 = 0, T2 = 1))

    # A tissue-specific loss can accept a longer vector by ignoring entries after its weights.
    firstthree(v) = maximum(v[1:3])
    weighted(v) = sum(w * x for (w, x) in zip((1.0, 2.0, 0.0), v))
    @test !EQUIP._foranytissues(firstthree, 3) && !EQUIP._foranytissues(weighted, 3)
    @test !EQUIP._foranytissues(v -> max(first(v), last(v)), 3)
    @test EQUIP._foranytissues(v -> last(sort!(v)), 3)

    # The aggregate can sort its argument in place. The first tissue still has the largest error.
    d = ProtocolDesign(m, tissues; kw..., aggregate = v -> last(sort!(v)))
    s = EQUIP._scorebyfits(d, nothing, m, UInt64(1))
    @test argmax(s.values) == 1 && s.value == maximum(s.values)
    worst = EQUIP._worsttissue(d, nothing, s, m, UInt64(2))
    @test worst.tissue.T2 == 0.3 && worst.errors.T2 > 0.05

    # A loss above a target: both methods meet it, so no polish is needed.
    target = ProtocolDesign(m, tissues; kw..., aggregate = v -> max(0.0, maximum(v) - 0.01))
    hit = EQUIP._scorebyfits(target, nothing, m, UInt64(1))
    @test hit.value == hit.crlb == 0 && EQUIP._holds(hit)
    @test !EQUIP._holds((ratio = EQUIP._ratio(1.0, 0.0),))

    # A scale error dominates the objective in tissue 2. Tissue 1's T2 error of 125% is hidden
    # by both the worst total and the RMS across tissues.
    ss = [Scenario(T2Decay, (S0 = 1.0, T2 = t)) for t in (0.08, 0.1)]
    data = [m => (S0 = 1.0, T2 = 0.18), m => (S0 = 1.5, T2 = 0.1)]
    mixed = ProtocolDesign(m, ss; kw..., snr = 300, weights = (S0 = 10, T2 = 1),
                           simulate_with = data)
    r = @test_logs (:warn, r"`T2`.*scenario 1.*125%") design(mixed; starts = 1,
        generations = 10, rng = Xoshiro(1))
    @test r.fits.errors.T2 < 1 && r.fits.worst.tissue.T2 == 0.1
end

@testset "design's check by fits: the fits' starts, the random tissues, false gains" begin
    # every fit starts as `fit` starts it: not at the truth (`Scenario`'s default), whose bounds
    # and own starts stay
    sir = QMTSIR(TI = [0.02, 0.1, 0.5, 1.0, 2.0], TD = fill(1.0, 5), magnitude = false)
    lesion = nominal(QMTSIR, :SIR_lesion)
    made(s) = ProtocolDesign(sir, s; snr = 100, scantime = m -> sum(m.TI .+ m.TD),
                             acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0))).scenarios[1]
    a = made(Scenario(QMTSIR, lesion; kmf = Free(), PSR = Free(upper = 0.5),
                      R1f = Free(start = 0.7)))
    own = parameters(QMTSIR)
    @test a.roles.PSR == Free(start = own.PSR.start, lower = 0.0, upper = 0.5)
    @test a.roles.kmf.start == own.kmf.value && a.roles.kmf.lower == own.kmf.lower
    @test a.roles.R1f.start == 0.7 && a.roles.M0f.start === :scale && isempty(a.attruth)
    @test a.roles == made(Scenario(QMTSIR, lesion; kmf = Free(), PSR = Free(upper = 0.5),
                                   R1f = Free(start = 0.7), starts = :model)).roles

    # tissues at random: each varied value within its range, the rest as given; B1, known to the
    # fit (fixed at each tissue's own), follows the truth; kmf, assumed 12.5 whatever the
    # tissue, does not
    kw = (; snr = 100, acquisition = (FA = (1.0, 60.0),), scantime = m -> 1.0)
    flips = T1MFA(FA = [3.0, 10.0, 20.0], TR = 0.02)
    db = ProtocolDesign(flips, scenarios(T1MFA, nominal(T1MFA; T1 = 1.0);
                                         vary = (T1 = [0.5, 3.0], B1 = [0.8, 1.2])); kw...)
    @test db.ranges == (T1 = (0.5, 3.0), B1 = (0.8, 1.2))
    ts = EQUIP._randomtissues(db, Xoshiro(1)).scenarios
    @test length(ts) == 100 && all(s -> 0.5 <= s.truth.T1 <= 3.0 && s.truth.M0 == 1.0, ts)
    @test all(s -> s.roles.B1.value == s.truth.B1, ts) && allunique(s.truth.B1 for s in ts)
    dk = ProtocolDesign(sir, scenarios(QMTSIR, lesion; vary = (kmf = [10.0, 30.0],), kmf = 12.5);
                        snr = 100, acquisition = (TI = (0.01, 10.0),), scantime = m -> 1.0)
    ks = EQUIP._randomtissues(dk, Xoshiro(1)).scenarios
    @test all(s -> s.roles.kmf.value == 12.5 && 10 <= s.truth.kmf <= 30, ks)
    # several tissues with a range: each random one has the others' values of one of them
    two = scenarios(QMTSIR, (:SIR_WM_I, :SIR_lesion); vary = (PSR = [0.05, 0.2],))
    dm = ProtocolDesign(sir, two; snr = 100, acquisition = (TI = (0.01, 10.0),),
                        scantime = m -> 1.0)
    R1s = Set(s.truth.R1f for s in EQUIP._randomtissues(dm, Xoshiro(1)).scenarios)
    @test R1s == Set(nominal(QMTSIR, t).R1f for t in (:SIR_WM_I, :SIR_lesion))

    # a score by fits far below crlb's, or where the data determine nothing, is not a gain: such a
    # protocol (four points at one setting, for four parameters) is never fitted
    @test EQUIP._toogood(0.05, 1.0) && EQUIP._toogood(3.0, Inf) && EQUIP._toogood(NaN, 1.0)
    @test !EQUIP._toogood(0.2, 1.0) && !EQUIP._toogood(50.0, 1.0)
    o = EQUIP._FitsObjective(dk, 0.001, UInt64(1))
    @test EQUIP._rank(o, fill(0.5, 5)) == (0.0, Inf)
    # random protocols: within the bounds, the constraints met; none where nothing meets them
    limited = ProtocolDesign(flips, Scenario(T1MFA, nominal(T1MFA; T1 = 1.0));
                             constraints = m -> 30.0 .- m.FA, kw...)
    xs = EQUIP._randomvalues(limited, Xoshiro(1))
    @test length(xs) == 300 && all(x -> all(1 .<= x .<= 30), xs)
    nothingmeets = ProtocolDesign(flips, Scenario(T1MFA, nominal(T1MFA; T1 = 1.0));
                                  constraints = m -> -1.0, kw...)
    @test isempty(EQUIP._randomvalues(nothingmeets, Xoshiro(1)))
    @test design(nothingmeets; starts = 1, generations = 2, rng = Xoshiro(1)).fits === nothing
end
