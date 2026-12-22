# =================================================================================================
# test/integration/derived.jl: Derived quantities: in crlb and montecarlo (the delta method), truths given by them
# (nominal, fromderived) with the eigen derivatives, presets, Scenario, simulate and sweeps;
# propagate, the same for any function of the parameters; and both by draws (`draws`).
#
# Part of EQUIP's tests (test/runtests.jl runs it, after test/setup.jl). Alone, from the repository:
#     julia -t auto --project=test test/runtests.jl derived
# =================================================================================================

@testset "Derived quantities in crlb and montecarlo: after the parameters, by the delta method" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    te = collect(0.01:0.01:0.16)
    # R2 = 1/T2 after the parameters in every named tuple: its SD SD(T2)/T2² (the delta
    # method), its bias the change in 1/T2 when the fit assumes something wrong; the
    # parameters' own numbers, covariance, cond and cor as without it
    m = DerivedT2(TE = te)
    θ = (S0 = 1000.0, T2 = 0.05)
    c, c0 = crlb(m, θ; snr = 100), crlb(BlockT2(TE = te), θ; snr = 100)    # (BlockT2: none)
    @test keys(c.sd) == (:S0, :T2, :R2) && keys(c0.sd) == (:S0, :T2)
    @test c.sd.S0 == c0.sd.S0 && c.sd.T2 == c0.sd.T2 && vcov(c) == vcov(c0)
    @test c.sd.R2 ≈ c.sd.T2 / θ.T2^2 rtol = 1e-12
    @test c.fit.R2 ≈ 20 && c.bias.R2 == 0 && c.relsd.R2 ≈ c.sd.R2 / 20
    @test stderror(c) == stderror(c0) && cond(c) == cond(c0) && cor(c) == cor(c0)
    cb = crlb(m, θ; snr = 100, S0 = 950.0)          # S0 assumed 5% low: T2 biased, R2 with it
    @test keys(cb.sd) == (:T2, :R2)
    @test cb.fit.R2 ≈ 1 / cb.fit.T2 rtol = 1e-12
    @test cb.bias.R2 ≈ 1 / cb.fit.T2 - 20 rtol = 1e-10
    @test cb.rmse.R2 ≈ hypot(cb.bias.R2, cb.sd.R2)
    @test occursin("derived from the parameters", sprint(show, MIME"text/plain"(), c))
    @test !occursin("derived", sprint(show, MIME"text/plain"(), c0))
    # in a sweep's table, a row per derived quantity, with its true value
    s = crlb(m, θ; snr = [50, 100])
    @test length(s.rows) == 6 && s.rows[3].parameter == :R2 && s.rows[3].truth ≈ 20
    @test s.rows[6].sd ≈ c.sd.R2 rtol = 1e-12
    # montecarlo: the same statistics of each copy's 1/T2, against crlb's
    mc = montecarlo(m, θ; snr = 100, noise = :gaussian, n = 2000, rng = MersenneTwister(41))
    r2 = 1 ./ mc.result.params.T2
    @test keys(mc.sd) == keys(c.sd) && keys(mc.crlb.sd) == keys(c.sd)
    @test mc.mean.R2 ≈ mean(r2) && mc.sd.R2 ≈ std(r2) && mc.bias.R2 ≈ mean(r2) - 20
    @test mc.se_sd.R2 ≈ mc.sd.R2 / sqrt(2 * 1999)
    @test abs(mc.sd.R2 / c.sd.R2 - 1) < 4 * mc.se_sd.R2 / c.sd.R2
    @test length(stderror(mc)) == 2 && size(vcov(mc)) == (2, 2)
    @test occursin("derived from each copy's fit", sprint(show, MIME"text/plain"(), mc))
    sm = montecarlo(m, θ; snr = [50, 100], noise = :gaussian, n = 200, rng = MersenneTwister(43))
    @test length(sm.rows) == 6 && sm.rows[3].parameter == :R2 && sm.rows[3].truth ≈ 20
    # a derived quantity named as a parameter: refused
    @test occursin("the name of a parameter", msg(() -> crlb(ClashT2(TE = te), θ; snr = 100)))
    # DTI (a rotated tensor, eigenvalues 1.7, 0.4, 0.3e-3 mm²/s): the seven quantities by the
    # delta method, ∇g·C·∇gᵀ with ∇g through `derived` (written out here); MD, FA, AD and RD
    # within Monte Carlo's standard errors of the fits' SDs. (V1 is not compared: each fit's is
    # folded into the upper hemisphere, which crlb's derivative does not see.)
    bv = [fill(0.0, 6); fill(1000.0, 30)]
    md = DTI(; diffusionencoding(bv, reduce(hcat, [fill([0.0, 0.0, 0.0], 6); collect.(uniformdirections(30))]))...)
    Q = Matrix(qr(randn(MersenneTwister(8), 3, 3)).Q)
    D = Q * Diagonal([1.7e-3, 0.4e-3, 0.3e-3]) * Q'
    θd = (S0 = 1000.0, Dxx = D[1, 1], Dyy = D[2, 2], Dzz = D[3, 3], Dxy = D[1, 2], Dxz = D[1, 3], Dyz = D[2, 3])
    cd = crlb(md, θd; snr = 30)
    names = (:MD, :FA, :AD, :RD, :V1x, :V1y, :V1z)
    @test keys(cd.sd) == (keys(θd)..., names...) && length(stderror(cd)) == 7
    ∇ = ForwardDiff.jacobian(x -> collect(values(derived(md, NamedTuple{keys(θd)}(Tuple(x))))), collect(values(θd)))
    sdd = sqrt.(diag(∇ * vcov(cd) * ∇'))
    @test all(j -> isapprox(cd.sd[names[j]], sdd[j]; rtol = 1e-10), 1:7)
    @test all(k -> cd.bias[k] == 0 && cd.fit[k] ≈ derived(md, θd)[k], names)
    mcd = montecarlo(md, θd; snr = 30, noise = :gaussian, n = 3000, rng = MersenneTwister(42))
    for k in (:MD, :FA, :AD, :RD)
        @test abs(mcd.sd[k] / cd.sd[k] - 1) < 4 * mcd.se_sd[k] / cd.sd[k]
    end
end

@testset "Truths from derived quantities (nominal), and derivatives where eigenvalues are equal" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    FD = EQUIP.ForwardDiff
    n = fiberdirection(0.3, 1.2)
    # DTI: an axially symmetric tensor from (MD, FA) or (AD, RD) and its axis; `derived` gives
    # them back, V1 the axis (in the upper hemisphere)
    bv = [fill(0.0, 6); fill(1000.0, 30); fill(2000.0, 30)]
    G = reduce(hcat, [fill([0.0, 0.0, 0.0], 6); collect.(uniformdirections(30)); collect.(uniformdirections(30))])
    mt = DTI(; diffusionencoding(bv[1:36], G[:, 1:36])...)
    θ = nominal(DTI; S0 = 1000.0, MD = 0.8e-3, FA = 0.7, direction = n)
    d = derived(mt, θ)
    @test keys(θ) == keys(parameters(DTI)) && θ.S0 == 1000
    @test d.MD ≈ 0.8e-3 rtol = 1e-12
    @test d.FA ≈ 0.7 rtol = 1e-12
    @test d.RD ≈ d.MD - (d.AD - d.MD) / 2 rtol = 1e-10
    @test abs([d.V1x, d.V1y, d.V1z] ⋅ collect(n)) ≈ 1 rtol = 1e-12
    θx = nominal(mt; AD = 1.7e-3, RD = 0.35e-3, direction = (2, 0, 0))     # any length
    @test θx == (S0 = 1.0, Dxx = 1.7e-3, Dyy = 0.35e-3, Dzz = 0.35e-3, Dxy = 0.0, Dxz = 0.0, Dyz = 0.0)
    # what it refuses, and what it says
    @test occursin("give the direction", msg(() -> nominal(DTI; MD = 0.8e-3, FA = 0.7)))
    @test occursin("MD and FA together", msg(() -> nominal(DTI; MD = 0.8e-3, direction = n)))
    @test occursin("not both", msg(() -> nominal(DTI; MD = 0.8e-3, FA = 0.7, AD = 1e-3, RD = 1e-4, direction = n)))
    @test occursin("unknown `Fa`", msg(() -> nominal(DTI; Fa = 0.7)))
    @test occursin("oblate", msg(() -> nominal(DTI; AD = 0.3e-3, RD = 0.5e-3, direction = n)))
    @test occursin("0 ≤ FA < 1", msg(() -> nominal(DTI; MD = 0.8e-3, FA = 1.0, direction = n)))
    @test occursin("three finite numbers", msg(() -> nominal(DTI; MD = 0.8e-3, FA = 0.7, direction = (0, 0, 0))))
    @test occursin("give one or the other", msg(() -> nominal(DTI; MD = 0.8e-3, FA = 0.7, direction = n, Dxx = 1e-3)))
    @test occursin("unknown parameter `FA`", msg(() -> nominal(T2Decay; T2 = 0.08, FA = 0.7)))  # no hook
    # DKI: D as DTI's; W isotropic from MKT alone, the same whatever the axis (V1111 = MD²·MKT,
    # V1122 = MD²·MKT/3), or axially symmetric about it from MK, AK and RK, given back
    mk = DKI(; diffusionencoding(bv, G)...)
    θi = nominal(DKI; S0 = 1000.0, AD = 1.7e-3, RD = 0.35e-3, direction = (1, 0, 0), MKT = 1.0)
    MD2 = ((1.7e-3 + 0.7e-3) / 3)^2
    @test θi.V1111 ≈ MD2 && θi.V2222 ≈ MD2 && θi.V1122 ≈ MD2 / 3 && abs(θi.V1123) < 1e-12 * MD2
    @test derived(mk, θi).MKT ≈ 1 rtol = 1e-12
    θi2 = nominal(DKI; S0 = 1000.0, AD = 1.7e-3, RD = 0.35e-3, direction = n, MKT = 1.0)
    V(p) = [p[k] for k in keys(p)[8:22]]
    @test V(θi2) ≈ V(θi) rtol = 1e-10
    θk = nominal(DKI; S0 = 1000.0, AD = 1.7e-3, RD = 0.35e-3, direction = n, MK = 1.0, AK = 0.8, RK = 1.3)
    dk = derived(mk, θk)
    @test all(k -> isapprox(dk[k], (MK = 1.0, AK = 0.8, RK = 1.3)[k]; rtol = 1e-10), (:MK, :AK, :RK))
    @test dk.AD ≈ 1.7e-3 rtol = 1e-12
    @test dk.RD ≈ 0.35e-3 rtol = 1e-12
    W = V(θk) ./ dk.MD^2                     # symmetric about n: the same K at each angle to it
    W4(x) = EQUIP._kurtosisweights(x) ⋅ W
    u = normalize(cross(collect(n), [1.0, 0, 0])); w = cross(collect(n), u)
    ring = [W4(cos(0.4) .* collect(n) .+ sin(0.4) .* (cos(φ) .* u .+ sin(φ) .* w)) for φ in 0:0.5:3]
    @test maximum(ring) - minimum(ring) < 1e-10 * maximum(abs, ring)
    @test occursin("the kurtosis: give MKT", msg(() -> nominal(DKI; AD = 1.7e-3, RD = 0.35e-3, direction = n, MK = 1.0)))
    @test occursin("outside [−3/7, 10]", msg(() -> nominal(DKI; AD = 1.7e-3, RD = 0.35e-3, direction = n, MK = 11.0, AK = 1.0, RK = 1.0)))
    # MK, AK and RK need a principal direction: an isotropic D (to `_EIGTOL`) is refused, MKT
    # taken; just above the tolerance, the round trip along (1, 1, 1), where the eigensolver's
    # own axes for an isotropic D made the indices' map singular
    for D in ((MD = 0.8e-3, FA = 0.0), (AD = 1e-3, RD = 1e-3), (MD = 0.8e-3, FA = 1e-7))
        @test occursin("need a principal direction", msg(() -> nominal(DKI; D..., direction = (1, 1, 1), MK = 1.0, AK = 0.8, RK = 1.3)))
        @test derived(mk, nominal(DKI; S0 = 1000.0, D..., direction = (1, 1, 1), MKT = 0.9)).MKT ≈ 0.9 rtol = 1e-12
    end
    d3 = derived(mk, nominal(DKI; S0 = 1000.0, MD = 0.8e-3, FA = 1e-5, direction = (1, 1, 1), MK = 1.0, AK = 0.8, RK = 1.3))
    @test all(k -> isapprox(d3[k], (MK = 1.0, AK = 0.8, RK = 1.3)[k]; rtol = 1e-8), (:MK, :AK, :RK))
    @test occursin("no value for `V1111`", msg(() -> nominal(DKI; AD = 1.7e-3, RD = 0.35e-3, direction = n)))
    # the eigensolver's derivatives (perturbation theory, `_symeigen`): DTI's quantities against
    # central differences for a rotated tensor with distinct eigenvalues, and for an exactly
    # prolate one (λ2 = λ3), where differentiating the closed form gave NaN; second
    # derivatives through nested duals; an oblate one (λ1 = λ2): AD, RD and V1 NaN (e1 is not
    # defined), MD and FA not
    Q = Matrix(qr(randn(MersenneTwister(8), 3, 3)).Q)
    el(D) = [D[1, 1], D[2, 2], D[3, 3], D[1, 2], D[1, 3], D[2, 3]]
    mat(x) = SMatrix{3,3}(x[1], x[4], x[5], x[4], x[2], x[6], x[5], x[6], x[3])
    q(x) = collect(values(first(EQUIP._tensorindices(mat(x)))))
    central(f, x, h) = reduce(hcat, [(f(x .+ h .* (1:6 .== k)) .- f(x .- h .* (1:6 .== k))) ./ 2h for k in 1:6])
    for λ in ([1.7e-3, 0.4e-3, 0.3e-3], [1.7e-3, 0.4e-3, 0.4e-3])
        x = el(Q * Diagonal(λ) * Q')
        J = FD.jacobian(q, x)
        @test all(isfinite, J)
        @test J ≈ central(q, x, 1e-10) rtol = 1e-6
    end
    x3 = el(Q * Diagonal([1.7e-3, 0.4e-3, 0.3e-3]) * Q')
    gad(x) = FD.gradient(y -> q(y)[3], x)
    @test FD.jacobian(gad, x3) ≈ central(gad, x3, 1e-10) rtol = 1e-6
    Jo = FD.jacobian(q, el(Q * Diagonal([1.7e-3, 1.7e-3, 0.4e-3]) * Q'))
    @test all(isfinite, Jo[1:2, :]) && all(isnan, Jo[3:7, :])
    # DKI at its axially symmetric truth (D prolate, W symmetric about the axis): MK, AK and
    # RK differentiable, against central differences in random directions; with W made
    # asymmetric, MK's and RK's derivatives NaN (the basis in D's equal pair matters), AK's not
    names = keys(θk)[2:22]
    x0 = [θk[k] for k in names]
    ind(x) = (r = derived(mk, merge(θk, NamedTuple{names}(Tuple(x)))); [r.MK, r.AK, r.RK, r.AD, r.RD])
    J = FD.jacobian(ind, x0)
    rng = MersenneTwister(5)
    for _ in 1:3
        v = randn(rng, 21) .* abs.(x0 .+ 1e-4 * maximum(abs, x0))
        @test J * v ≈ (ind(x0 .+ 1e-6 .* v) .- ind(x0 .- 1e-6 .* v)) ./ 2e-6 rtol = 1e-7
    end
    θa = merge(θk, (V2223 = 0.1 * θk.V1111,))
    Ja = FD.jacobian(ind, [θa[k] for k in names])
    @test all(isnan, Ja[1, :]) && all(isnan, Ja[3, :]) && all(isfinite, Ja[2, :])
    # G1 and G2 without their cancellation: DIPY's forms where those are accurate, and their
    # limits at b = c; RK where λ2 and λ3 are 1e-7 apart, its value at equality (DIPY's form: 3% off)
    G1d(a, b, c) = (a + b + c)^2 / (18b * (b - c)^2) * (2b + (c^2 - 3b * c) / sqrt(b * c))
    G2d(a, b, c) = (a + b + c)^2 / (3 * (b - c)^2) * ((b + c) / sqrt(b * c) - 2)
    @test EQUIP._G1(1.7, 0.4, 0.3) ≈ G1d(1.7, 0.4, 0.3) rtol = 1e-12
    @test EQUIP._G2(1.7, 0.4, 0.3) ≈ G2d(1.7, 0.4, 0.3) rtol = 1e-12
    @test EQUIP._G1(1.7, 0.4, 0.4) ≈ (1.7 + 0.8)^2 / (24 * 0.16) rtol = 1e-14
    @test EQUIP._G2(1.7, 0.4, 0.4) ≈ (1.7 + 0.8)^2 / (12 * 0.16) rtol = 1e-14
    θn = merge(θi, (Dzz = 0.35e-3 * (1 - 1e-7),))
    @test derived(mk, θn).RK ≈ derived(mk, θi).RK rtol = 1e-6
    # crlb at the axially symmetric truth, along x (V's off-diagonal elements and the pairs
    # fixed at the truth's: P = 10, as the DKI test set's): MK, AK and RK finite (NaN before),
    # against 400 fits
    θxk = nominal(DKI; S0 = 1000.0, AD = 1.7e-3, RD = 0.35e-3, direction = (1, 0, 0), MK = 1.0, AK = 0.8, RK = 1.3)
    fixk = NamedTuple{(:V1112, :V1113, :V1222, :V2223, :V1333, :V2333, :V1123, :V1223, :V1233, :V1122, :V1133, :V2233)}(
        map(k -> θxk[k], (:V1112, :V1113, :V1222, :V2223, :V1333, :V2333, :V1123, :V1223, :V1233, :V1122, :V1133, :V2233)))
    ck = crlb(mk, θxk; snr = 200, fixk...)
    @test all(k -> isfinite(ck.sd[k]) && ck.sd[k] > 0, (:MK, :AK, :RK, :AD, :RD))
    Yk = simulate(mk, θxk; snr = 200, n = 400, noise = :gaussian, rng = MersenneTwister(33))
    dkf = derived(fit(mk, Yk; fixk...))
    for k in (:MK, :AK, :RK)
        @test 0.85 < std(dkf[k]) / ck.sd[k] < 1.15
    end
end

@testset "The truth by derived quantities: tissue presets, Scenario, simulate, sweeps" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    bv = [fill(0.0, 6); fill(1000.0, 30); fill(2000.0, 30)]
    G = reduce(hcat, [fill([0.0, 0.0, 0.0], 6); collect.(uniformdirections(30)); collect.(uniformdirections(30))])
    mt = DTI(; diffusionencoding(bv[1:36], G[:, 1:36])...)
    mk = DKI(; diffusionencoding(bv, G)...)
    # the presets (Lätt et al. 2013, Table 1): MD and FA for DTI, the axially symmetric
    # tensor's RD within 4% of the table's; MK and RK for DKI, with AK given in the call
    rd = (DKI_CC_splenium = 0.31e-3, DKI_CC_genu = 0.36e-3, DKI_CC_body = 0.38e-3,
          DKI_PLIC = 0.45e-3, DKI_centrum_semiovale = 0.47e-3, DKI_corona_radiata = 0.56e-3,
          DKI_frontal_WM = 0.66e-3, DKI_thalamus = 0.73e-3, DKI_putamen = 0.73e-3, DKI_caudate = 0.80e-3)
    for (name, r) in pairs(rd)
        d = derived(mt, nominal(DTI, name; S0 = 1000.0, direction = (1, 0, 0)))
        @test d.MD ≈ tissue(name).MD rtol = 1e-12
        @test d.FA ≈ tissue(name).FA rtol = 1e-12
        @test d.RD ≈ r rtol = 0.04
    end
    dk = derived(mk, nominal(DKI, :DKI_CC_splenium; S0 = 1000.0, direction = (1, 0, 0), AK = 0.8))
    @test all(k -> isapprox(dk[k], (MK = 1.32, AK = 0.8, RK = 2.72)[k]; rtol = 1e-10), (:MK, :AK, :RK))
    @test occursin("give AK too", msg(() -> nominal(DKI, :DKI_CC_splenium; direction = (1, 0, 0))))
    # whole GM and WM with every index (Maiter et al., Sci Rep 2021;11:8857), no AK in the call:
    # the tensors made from them give the published values back; free water (DKI_CSF): isotropic,
    # MD 3.0e-3 mm²/s, no kurtosis
    for name in (:DKI_GM, :DKI_WM)
        d = derived(mk, nominal(DKI, name; S0 = 1000.0, direction = (1, 0, 0)))
        @test all(k -> isapprox(d[k], tissue(name)[k]; rtol = 1e-10), (:MD, :FA, :MK, :AK, :RK))
    end
    dc = derived(mk, nominal(DKI, :DKI_CSF; S0 = 1000.0, direction = (1, 0, 0)))
    @test dc.MD ≈ 3.0e-3 && dc.AD ≈ dc.RD && abs(dc.FA) < 1e-12
    @test all(k -> abs(dc[k]) < 1e-12, (:MK, :AK, :RK, :MKT))
    @test derived(mt, nominal(DTI, :DKI_CC_splenium; FA = 0.5, direction = (1, 0, 0))).FA ≈ 0.5   # the keyword wins
    @test occursin("no value for `T2`", msg(() -> nominal(T2Decay(TE = [0.01, 0.02]), :DKI_thalamus)))
    # a truth by derived quantities: a Scenario keeps it as given (`given`), with its
    # parameters; simulate and crlb take it, the same as by its parameters
    spec = (S0 = 1000.0, MD = 0.8e-3, FA = 0.7, direction = fiberdirection(0.3, 1.2))
    θ = nominal(DTI; spec...)
    s = Scenario(DTI, spec)
    @test s.truth == Scenario(DTI, θ).truth && s.given == spec
    @test simulate(mt, spec; snr = 50, noise = :rician, n = 3, rng = MersenneTwister(2)) ==
          simulate(mt, θ; snr = 50, noise = :rician, n = 3, rng = MersenneTwister(2))
    @test crlb(mt, spec; snr = 50).sd == crlb(mt, θ; snr = 50).sd
    @test scenarios(DTI, spec).results[1].truth == s.truth          # (a named tuple: a tissue)
    # a sweep over FA: MD and the direction held as given, each setting the crlb of its own
    # truth; montecarlo's too; a parameter varied as before
    sw = crlb(mt, spec; snr = 50, vary = (FA = [0.3, 0.6],))
    @test [r.fit.FA for r in sw.results] ≈ [0.3, 0.6] && all(r -> r.fit.MD ≈ 0.8e-3, sw.results)
    @test sw.results[2].sd == crlb(mt, merge(spec, (FA = 0.6,)); snr = 50).sd
    @test count(r -> r.parameter == :FA, sw.rows) == 2 && sw.settings[1] == (FA = 0.3,)
    msw = montecarlo(mt, spec; snr = 50, noise = :gaussian, n = 50, vary = (FA = [0.3, 0.6],), rng = MersenneTwister(3))
    @test [r.crlb.fit.FA for r in msw.results] ≈ [0.3, 0.6]
    @test crlb(mt, spec; snr = 50, vary = (S0 = [500.0, 1000.0],)).results[2].sd == crlb(mt, θ; snr = 50).sd
    # refused: a derived quantity varied with a truth given by parameters (what would stay
    # fixed?); a name the model does not take; `scenarios`' vary, which takes parameters
    @test occursin("given by its parameters", msg(() -> crlb(mt, θ; snr = 50, vary = (FA = [0.3],))))
    @test occursin("the derived quantities it takes", msg(() -> crlb(mt, spec; snr = 50, vary = (Fa = [0.3],))))
    @test occursin("takes parameters", msg(() -> scenarios(DTI, spec; vary = (FA = [0.3],))))
    # data from another model, by derived quantities: DTI fitted to DKI's signal with K = 1
    # (b to 2000 s/mm²): the kurtosis the tensor leaves out biases MD down and FA up
    m66 = DTI(; diffusionencoding(bv, G)...)
    θk = merge(spec, (MKT = 1.0,))
    cw = crlb(m66, θ; snr = 50, simulate_with = mk => θk)
    @test cw.bias.MD < 0 && cw.bias.FA > 0
    @test cw.bias == crlb(m66, θ; snr = 50, simulate_with = mk => nominal(DKI; θk...)).bias
end

@testset "propagate: crlb's errors for any function of the parameters" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    # The derived path's numbers, exactly, for DTI's FA and MD (with the noise's own bias too)
    dirs = uniformdirections(30)
    gd = vcat(fill(SVector(1.0, 0, 0), 6), dirs)
    md = DTI(b = vcat(fill(0.0, 6), fill(1000.0, 30)), g = gd)
    θd = (S0 = 1000.0, Dxx = 1.7e-3, Dyy = 0.4e-3, Dzz = 0.3e-3, Dxy = 0.0, Dxz = 0.0, Dyz = 0.0)
    cd = crlb(md, θd; snr = 20, secondorder = true)
    rd = propagate(cd, p -> (FA = derived(md, p).FA, MD = derived(md, p).MD))
    @test isapprox(rd.sd.FA, cd.sd.FA; rtol = 1e-12) && isapprox(rd.bias.FA, cd.bias.FA; rtol = 1e-12)
    @test isapprox(rd.sd.MD, cd.sd.MD; rtol = 1e-12) && isapprox(rd.noisebias.MD, cd.noisebias.MD; rtol = 1e-12)
    # By hand: a linear function's SD from crlb's covariance; two quantities give it back whole
    m = T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015)
    θ = (M0 = 1000.0, T1 = 1.0, B1 = 1.0)
    c = crlb(m, θ; snr = 100)
    @test propagate(c, p -> 2p.M0 + 3p.T1).sd ≈ sqrt(([2 3] * c.cov * [2, 3])[1]) rtol = 1e-12
    @test propagate(c, p -> (M0 = p.M0, T1 = p.T1)).cov ≈ c.cov rtol = 1e-12
    # R1 = 1/T1: SD(T1)/T1², and the noise's bias −b(T1)/T1² + Var(T1)/T1³ (g' = −1/T1²,
    # g'' = 2/T1³ at T1 = 1); a number in, numbers out
    c2 = crlb(m, θ; snr = 100, secondorder = true)
    r = propagate(c2, p -> 1 / p.T1)
    @test r.sd isa Float64 && isapprox(r.sd, c2.sd.T1; rtol = 1e-12)
    @test isapprox(r.noisebias, -c2.noisebias.T1 + c2.cov[2, 2]; rtol = 1e-10) && r.bias == r.noisebias
    # A fixed value is the fit's: B1 assumed 1.05 against a true 1.0
    rb = propagate(crlb(m, θ; snr = 100, B1 = 1.05), p -> (B1 = p.B1,))
    @test rb.fit.B1 == 1.05 && rb.truth.B1 == 1.0 && rb.bias.B1 ≈ 0.05 && rb.sd.B1 == 0
    # Against montecarlo, the macromolecular fraction f = PSR/(1 + PSR) from the 4-point SIR at
    # SNR 200 (crlb's own PSR within 0.5% of montecarlo there): SD and bias within 3 standard
    # errors (measured: SD 1.005 of the prediction, bias z = −0.5). (Where crlb's own
    # parameters are off, f's are as much: the 5-point fit with kmf estimated, PSR's SD 33%
    # above crlb's at SNR 200, f's 21%: docs/design.md, "Step 7".)
    m4 = QMTSIR(; SIR_4POINT...)
    θ4 = nominal(m4, :SIR_WM_I)
    g(p) = p.PSR / (1 + p.PSR)
    rf = propagate(crlb(m4, θ4; snr = 200, secondorder = true), g)
    mc = montecarlo(m4, θ4; snr = 200, noise = :gaussian, n = 20_000, rng = MersenneTwister(6))
    f = mc.result.params.PSR ./ (1 .+ mc.result.params.PSR)
    @test abs(std(f) - rf.sd) < 3 * std(f) / sqrt(2 * (length(f) - 1))
    @test abs(mean(f) - g(θ4) - rf.bias) < 3 * std(f) / sqrt(length(f))
    # Shown by name; mistakes
    @test occursin("R1", sprint(show, MIME"text/plain"(), propagate(c, p -> (R1 = 1 / p.T1,))))
    @test occursin("a number or a named tuple of numbers", msg(() -> propagate(c, p -> "T1")))
    @test occursin("not yet", msg(() -> propagate(crlb(m, θ; snr = 100, B1 = 1.05, secondorder = true,
                                                        uncertain = (B1 = 0.03,)), g -> g.T1)))
end

@testset "draws: the derived quantities at draws of the parameters from crlb's Gaussian" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    # DTI near isotropy at SNR 20: the parameters' numbers as without draws; FA's bias the draws'
    # mean less its true value (its rise near isotropy, which first order leaves out: about +0.04,
    # montecarlo's +0.043, test/validation/agreement.jl); the same twice; propagate gives crlb's
    dirs = uniformdirections(30)
    md = DTI(b = vcat(fill(0.0, 6), fill(1000.0, 30)), g = vcat(fill(SVector(1.0, 0, 0), 6), dirs))
    θd = (S0 = 1000.0, Dxx = 0.9e-3, Dyy = 0.82e-3, Dzz = 0.74e-3, Dxy = 0.0, Dxz = 0.0, Dyz = 0.0)
    a = crlb(md, θd; snr = 20)
    b = crlb(md, θd; snr = 20, draws = 2000)
    @test all(p -> a.sd[p] == b.sd[p] && a.bias[p] == b.bias[p], keys(parameters(md)))
    @test vcov(a) == vcov(b) && a.draws === nothing && b.draws == 2000
    @test a.bias.FA == 0 && 0.035 < b.bias.FA < 0.05 && b.sd.FA < a.sd.FA
    @test b.sd == crlb(md, θd; snr = 20, draws = 2000).sd && b.noisebias === nothing
    r = propagate(b, p -> (FA = derived(md, p).FA, MD = derived(md, p).MD))
    @test isapprox(r.sd.FA, b.sd.FA; rtol = 1e-12) && isapprox(r.bias.FA, b.bias.FA; rtol = 1e-12)
    @test isapprox(r.sd.MD, b.sd.MD; rtol = 1e-12) && r.noisebias === nothing
    # With secondorder: centred on the fit plus the noise's bias, the draws' part kept apart
    b2 = crlb(md, θd; snr = 20, draws = 2000, secondorder = true)
    @test b2.bias.FA ≈ b2.noisebias.FA rtol = 1e-12          # (the noise-free fit is exact)
    @test isapprox(propagate(b2, p -> derived(md, p).FA).noisebias, b2.noisebias.FA; rtol = 1e-12)
    # A linear function: the draws' SD within their sampling error of the exact one (2000 draws:
    # about 1.6%), their mean on the noise-free fit's value
    m = T1MFA(FA = [2, 5, 10, 15, 20, 30], TR = 0.015)
    θ = (M0 = 1000.0, T1 = 1.0, B1 = 1.0)
    lin(p) = 2p.M0 + 3p.T1
    rl = propagate(crlb(m, θ; snr = 100, draws = 2000), lin)
    @test isapprox(rl.sd, propagate(crlb(m, θ; snr = 100), lin).sd; rtol = 0.05)
    @test abs(rl.bias) < 4 * rl.sd / sqrt(2000)
    # A sweep and the scenario sets take it; shown by name
    @test all(x -> x.draws == 500, crlb(md, θd; snr = [20, 50], draws = 500).results)
    @test occursin("2000 draws", sprint(show, MIME"text/plain"(), b))
    @test occursin("2000 draws", sprint(show, MIME"text/plain"(), rl))

    # A quantity undefined (NaN) at the noise-free fit alone, finite at every draw and at the
    # truth: its bias the draws' mean less the truth, as a quantity's defined everywhere
    decay = T2Decay(TE = collect(0.01:0.01:0.32))
    t = (S0 = 1000.0, T2 = 0.08)
    c = crlb(decay, t; snr = 50, draws = 2000, simulate_with = decay => (S0 = 800.0, T2 = 0.08))
    missingfit = propagate(c, p -> p.S0 == c.fit.S0 ? NaN : p.S0)
    @test isnan(missingfit.fit) && missingfit.bias == propagate(c, p -> p.S0).bias

    # The draws themselves (`_drawn`). Eight parameters whose SDs run over 9 orders (as DKI's S0
    # and kurtosis terms do), correlated: drawn as given (C's own eigenvalues, accurate only to its
    # largest entry, gave one variance 23% short here). A parameter with SD 0 (held on a bound)
    # stays at its value. A quantity not finite at more than 1% of the draws is NaN; at fewer, its
    # numbers are the rest's.
    sds = 10.0 .^ range(1, -8; length = 8)
    C = Diagonal(sds) * cor(randn(Xoshiro(2), 8, 16); dims = 2) * Diagonal(sds)
    _, Cq = EQUIP._drawn(θ -> NamedTuple{Tuple(Symbol.("p", 1:8))}(Tuple(θ)), SVector{8}(zeros(8)),
                         C, 20_000)
    @test all(abs.(diag(Cq) ./ diag(C) .- 1) .< 0.05)
    μh, Ch = EQUIP._drawn(θ -> (a = θ[1], b = θ[2]), SVector(1.0, 2.0), [1.0 0; 0 0], 1000)
    @test μh[2] == 2 && Ch[2, 2] == 0 && Ch[1, 2] == 0

    # Nearby covariances give nearby draws (a design compares protocols by them): uncorrelated,
    # then correlated by 1e-4, the first parameter's variance the same to 1e-3 (the eigenvectors
    # of [1 ε; ε 1] turn by 45° as ε leaves 0, and drew it anew: 2.5% apart). Perfectly correlated
    # (not positive definite): drawn all the same, the second twice the first.
    ab(θ) = (a = θ[1], b = θ[2])
    _, C0 = EQUIP._drawn(ab, SVector(0.0, 0.0), [1.0 0; 0 1], 2000)
    _, Cε = EQUIP._drawn(ab, SVector(0.0, 0.0), [1.0 1e-4; 1e-4 1], 2000)
    @test isapprox(Cε[1, 1], C0[1, 1]; rtol = 1e-3)
    _, C1 = EQUIP._drawn(ab, SVector(0.0, 0.0), [1.0 2; 2 4], 2000)
    @test isapprox(C1[2, 2], 4 * C1[1, 1]; rtol = 1e-8) && isapprox(C1[1, 2]^2, C1[1, 1] * C1[2, 2]; rtol = 1e-8)
    above(θ, t) = (q = θ[1] > t ? NaN : θ[1],)                  # not finite above t
    @test isnan(first(EQUIP._drawn(θ -> above(θ, 1.5), SVector(0.0), fill(1.0, 1, 1), 2000))[1])
    @test isfinite(first(EQUIP._drawn(θ -> above(θ, 3.5), SVector(0.0), fill(1.0, 1, 1), 2000))[1])

    # Mistakes
    @test occursin("at least 2", msg(() -> crlb(md, θd; snr = 20, draws = 1)))
    @test occursin("at least 2", msg(() -> crlb(md, θd; snr = 20, draws = 2.5)))
    @test occursin("`uncertain`", msg(() -> crlb(m, θ; snr = 100, B1 = 1.05, uncertain = (B1 = 0.03,),
                                             draws = 100)))
end

@testset "propagate from the images: a quantity calculated, not fitted (MTR)" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    # two MT images and one reference (the MT pulse off), the same noise σ in each
    m = QMTYarnykh(offset = [2e3, 8e3, 0.0], B1e = [6.0, 6.0, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
    g(y) = mtr(y; reference = 3)[1:2]
    S = signal(m, θ)
    R, σ = S[3], 1.0 / 400                                   # snr = 400: σ = M0f/400
    e = propagate(m, θ, g; snr = 400)
    # MTR = 1 − S/R by hand: SD (σ/R)·√(1 + (S/R)²), and the two MT images' covariance through
    # their one reference, S₁S₂σ²/R⁴
    @test e.truth ≈ 1 .- S[1:2] ./ R
    @test e.sd ≈ (σ / R) .* sqrt.(1 .+ (S[1:2] ./ R) .^ 2) rtol = 1e-12
    @test e.cov[1, 2] ≈ S[1] * S[2] * σ^2 / R^4 rtol = 1e-12
    # how MTR moves with the truth's parameters, against central differences of the prediction
    h = 1e-6
    fd(k) = (g(signal(m, merge(θ, NamedTuple{(k,)}((θ[k] + h,))))) .- g(signal(m, merge(θ, NamedTuple{(k,)}((θ[k] - h,)))))) ./ (2h)
    @test e.sensitivity.PSR ≈ fd(:PSR) rtol = 1e-7
    @test e.sensitivity.B1 ≈ fd(:B1) rtol = 1e-7
    # g's value in its own shape: a number gives numbers
    e1 = propagate(m, θ, y -> mtr(y[1], y[3]); snr = 400)
    @test e1.sd ≈ e.sd[1] rtol = 1e-12
    @test e1.sensitivity.PSR ≈ e.sensitivity.PSR[1] rtol = 1e-12
    # the error path
    @test occursin("`g` returns", msg(() -> propagate(m, θ, y -> "MTR"; snr = 400)))
end

@testset "qMT's names: MPF derived, truths by it" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    # MPF = PSR/(1 + PSR) in crlb, after the parameters, by the delta method: its SD PSR's over
    # (1 + PSR)², the derivative written out
    m = QMTSIR(; SIR_5POINT...)
    θ = nominal(m, :SIR_WM_I)
    c = crlb(m, θ; snr = 200, kmf = Free())
    @test keys(c.sd)[end] === :MPF && c.fit.MPF ≈ θ.PSR / (1 + θ.PSR)
    @test c.sd.MPF ≈ c.sd.PSR / (1 + θ.PSR)^2 rtol = 1e-10
    # SIR with its inversion pulse: Sm reported too, made from T2m, B1 and B0 as the signal
    # makes it. A fit with a B1 map gives an Sm map, saturationefficiency at each voxel's B1
    blk = blockpulse(180, 1e-3)
    mp = QMTSIR(; SIR_5POINT..., pulse = blk)
    θp = nominal(mp, :SIR_WM_I)
    Sm(b1) = saturationefficiency(blk, θp.T2m; B1 = b1, Δ = θp.B0)
    b1 = [0.85, 1.0, 1.1]
    res = fit(mp, permutedims(reduce(hcat, [signal(mp, merge(θp, (B1 = b,))) for b in b1])); B1 = b1, kmf = θp.kmf)
    @test derived(res).Sm ≈ Sm.(b1) rtol = 1e-12
    @test derived(res).MPF ≈ fill(θp.PSR / (1 + θp.PSR), 3) rtol = 1e-8
    # in the fit's precision, one voxel or a dataset, though Sm is computed with the pulse's
    # Float64 waveform (a regression: a one-voxel Float32 fit returned Sm in Float64)
    y32 = Float32.(signal(mp, θp))
    d1 = derived(fit(mp, y32; precision = Float32, kmf = θp.kmf))
    dn = derived(fit(mp, repeat(permutedims(y32), 2); precision = Float32, kmf = θp.kmf))
    @test d1.Sm isa Float32 && d1.MPF isa Float32
    @test eltype(dn.Sm) === Float32 && eltype(dn.MPF) === Float32
    # crlb: Sm's error from B1's (`uncertain`), |dSm/dB1|·SD(B1) with dSm/dB1 by central
    # differences: B1 moves Sm directly, nothing fitted between (a regression: crlb took a
    # derived quantity's error through the fitted parameters only, Sm's SD 0). MPF's as before,
    # from PSR's alone. B1 assumed 5% high: Sm's bias Sm(1.05) − Sm(1)
    cu = crlb(mp, θp; snr = 200, uncertain = (B1 = 0.03,))
    @test cu.sd.Sm ≈ abs(Sm(1 + 1e-6) - Sm(1 - 1e-6)) / 2e-6 * 0.03 rtol = 1e-8
    @test crlb(mp, θp; snr = 200).sd.Sm == 0
    @test cu.sd.MPF ≈ cu.sd.PSR / (1 + θp.PSR)^2 rtol = 1e-10
    @test crlb(mp, θp; snr = 200, B1 = 1.05).bias.Sm ≈ Sm(1.05) - Sm(1.0) rtol = 1e-10
    # montecarlo, each copy's Sm from its own B1: its SD as crlb's within 3 standard errors
    # (0.00918 measured at n = 4000 against 0.00925)
    mc = montecarlo(mp, θp; snr = 200, noise = :gaussian, uncertain = (B1 = 0.03,), n = 2000, rng = MersenneTwister(1))
    @test abs(mc.sd.Sm - cu.sd.Sm) < 3 * mc.se_sd.Sm
    # nominal takes it, back to PSR, for every MT model (QMTYarnykh's here)
    ms = QMTYarnykh(; SPGR_ACQ...)
    q = nominal(ms; MPF = 0.13)
    @test q.PSR ≈ 0.13 / 0.87 && derived(ms, resolve(ms, q)).MPF ≈ 0.13
    @test occursin("MPF = 1.2", msg(() -> nominal(m; MPF = 1.2)))
    # a name that is neither a parameter nor MPF (another convention's: the guide's "qMT's names"
    # says which of EQUIP's it is) is refused, the message naming it
    @test occursin("`f`", msg(() -> nominal(m; f = 0.12)))
    @test occursin("unknown `PRS`", msg(() -> nominal(m; MPF = 0.12, PRS = 0.1)))   # beside MPF too
end
