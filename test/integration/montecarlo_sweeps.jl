# =================================================================================================
# test/integration/montecarlo_sweeps.jl: montecarlo, with crlb alongside; sweeps over noise and true values; scenarios side by
# side and data from another model; crlb's verdict against the fits.
#
# Part of EQUIP's tests (test/runtests.jl runs it, after test/setup.jl). Alone, from the repository:
#     julia -t auto --project=test test/runtests.jl montecarlo_sweeps
# =================================================================================================

@testset "montecarlo: measured bias, SD and RMSE, with crlb alongside" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    mt = T2Decay(TE = collect(0.01:0.01:0.32))
    θt = (S0 = 1000.0, T2 = 0.08)
    mc = montecarlo(mt, θt; σ = 10.0, n = 4000, noise = :gaussian, rng = MersenneTwister(3))
    @test mc.n == 4000 && mc.converged == 1 && mc.noise === :gaussian && mc.σ == fill(10.0, 32)
    @test length(mc.result.params.T2) == 4000
    # the statistics, by hand from the estimates
    x = mc.result.params.T2
    @test mc.mean.T2 ≈ mean(x) && mc.sd.T2 ≈ std(x) && mc.bias.T2 ≈ mean(x) - 0.08
    @test mc.rmse.T2 ≈ sqrt(mean(abs2, x .- 0.08)) && mc.relsd.T2 ≈ std(x) / 0.08
    @test mc.se_mean.T2 ≈ std(x) / sqrt(4000) && mc.se_sd.T2 ≈ std(x) / sqrt(2 * 3999)
    # nothing fixed wrong: the mean at the truth, the SD at the CRLB (within 4 standard errors)
    for p in (:S0, :T2)
        @test abs(mc.bias[p]) < 4 * mc.se_mean[p]
        @test abs(mc.sd[p] - mc.crlb.sd[p]) < 4 * mc.se_sd[p]
    end
    # the same generator and seed, the same result; the crlb attached is crlb's
    @test montecarlo(mt, θt; σ = 10.0, n = 4000, noise = :gaussian, rng = MersenneTwister(3)).sd == mc.sd
    @test mc.crlb.sd == crlb(mt, θt; σ = 10.0).sd
    # a fixed value wrong (kmf 12.5; WM I has 5): the fits center on crlb's noise-free fit,
    # not on the truth, with crlb's SD
    m4 = QMTSIR(; SIR_4POINT...)
    θ = nominal(m4, :SIR_WM_I)
    mq = montecarlo(m4, θ; snr = 200, n = 4000, noise = :gaussian, kmf = 12.5, rng = MersenneTwister(4))
    @test mq.relbias.PSR < -0.13
    for p in keys(mq.sd)
        @test abs(mq.mean[p] - mq.crlb.fit[p]) < 4 * mq.se_mean[p]
        @test abs(mq.sd[p] - mq.crlb.sd[p]) < 4 * mq.se_sd[p]
    end
    # compare on the same estimates gives montecarlo's statistics (one true value), the
    # relative bias with the bias's sign, also for Sf's negative truth
    cq = compare(mq.result, θ)
    for r in cq.rows
        p = r.parameter
        @test r.bias ≈ mq.bias[p] rtol = 1e-10
        @test r.relbias ≈ mq.relbias[p] rtol = 1e-10
        @test r.sd ≈ mq.sd[p] rtol = 1e-10
        @test r.rmse ≈ mq.rmse[p] rtol = 1e-10
    end
    @test θ.Sf < 0 && sign(only(r.relbias for r in cq.rows if r.parameter == :Sf)) == sign(mq.bias.Sf) != 0
    # the correlations of the estimates: measured (Statistics' cor, as vcov's scaled), and
    # near crlb's within 4 standard errors, (1 − r²)/√n
    Rm, Rp = cor(mq), cor(mq.crlb)
    @test Rm ≈ vcov(mq) ./ (sqrt.(diag(vcov(mq))) * sqrt.(diag(vcov(mq)))') rtol = 1e-12
    @test all(abs.(Rm - Rp) .< 4 .* (1 .- Rp .^ 2) ./ sqrt(4000) .+ 1e-12)
    # the noise, the user's choice (no default, checked before anything runs); the fit's
    # changes and options (precision) as for `fit`
    @test montecarlo(m4, θ; noise = :rician, snr = 200, n = 50).noise === :rician
    @test montecarlo(m4, θ; noise = :gaussian, snr = 200, n = 50).noise === :gaussian
    @test occursin("give the noise's distribution", msg(() -> montecarlo(m4, θ; snr = 200, n = 50)))
    @test occursin("must be :rician or :gaussian", msg(() -> montecarlo(m4, θ; noise = :magnitude, snr = 200, n = 50)))
    m32 = montecarlo(m4, θ; noise = :rician, snr = 200, n = 200, kmf = 5.0, precision = Float32)
    @test eltype(m32.result.params.PSR) == Float32 && m32.crlb.bias.PSR == 0
    # display
    s = sprint(show, MIME"text/plain"(), mq)
    @test occursin(r"^montecarlo for QMTSIR, 4 observations, σ = 0.005, gaussian noise: 4000 noisy copies, [0-9.]+% converged", s)
    @test occursin("fixed in the fit: kmf = 12.5 (true 5.0)", s)
    @test occursin(r"\n  parameter +true +mean +rel bias +crlb +SD +crlb +SD/crlb +rel RMSE +crlb\n", s)
    @test repr(mq) == "MonteCarloResult(QMTSIR: PSR, R1f, Sf, M0f, MPF; n = 4000)"
    # mistakes
    @test occursin("at least 2", msg(() -> montecarlo(mt, θt; noise = :rician, σ = 10.0, n = 1)))
    @test occursin("one voxel", msg(() -> montecarlo(mt, (S0 = fill(1000.0, 3), T2 = 0.08); noise = :rician, σ = 10.0)))
    @test montecarlo(mt, θt; noise = :rician, σ = fill(10.0, 32), n = 50).σ == fill(10.0, 32)   # σ per observation
    @test occursin("`snr`, `σ` or `Σ`", msg(() -> montecarlo(mt, θt; noise = :rician)))
    @test occursin("mask", msg(() -> montecarlo(mt, θt; noise = :rician, σ = 10.0, mask = trues(2))))
    @test occursin("missing: T2", msg(() -> montecarlo(mt, (S0 = 1000.0,); noise = :rician, σ = 10.0)))
end

@testset "sweeps: crlb and montecarlo over noise levels and true values" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    m4 = QMTSIR(; SIR_4POINT...)
    θ = nominal(m4, :SIR_WM_II)                                   # kmf = 10
    # crlb against the true kmf, the fit keeping 12.5 (Dortch 2018 Fig. 2B): one crlb each
    s = crlb(m4, θ; snr = 200, kmf = 12.5, vary = (kmf = 5.0:2.5:20.0,))
    @test s isa Sweep && length(s) == 7 && eltype(s) <: CRLBResult
    @test s.settings[1] == (kmf = 5.0,) && s.settings[end] == (kmf = 20.0,)
    @test s[3].bias == crlb(m4, (; θ..., kmf = 10.0); snr = 200, kmf = 12.5).bias
    @test s[4].bias.PSR == 0                                      # true kmf = the assumed 12.5
    # each setting as crlb! gives it, without the truth checked again (numbers varied) or
    # with it (a tie varied); cond as crlb's
    @test s[2].sd == crlb!(CRLBCache(m4, θ; kmf = 12.5), (; θ..., kmf = 7.5); snr = 200).sd
    @test cond(s[2]) == cond(crlb(m4, (; θ..., kmf = 7.5); snr = 200, kmf = 12.5))
    @test cond.(s.results)[2] == cond(s[2])
    st = crlb(m4, (; θ..., R1m = 1.0); snr = 200, vary = (R1m = [:R1f, 1.2],))
    @test st[1].bias == crlb(m4, (; θ..., R1m = 1.0); snr = 200, R1m = 1.0, vary = (R1m = [θ.R1f],)).results[1].bias
    @test st[2].sd == crlb!(CRLBCache(m4, (; θ..., R1m = 1.0)), (; θ..., R1m = 1.2); snr = 200).sd
    @test [r.fixed.kmf for r in s] == fill(12.5, 7)               # the fit never changes
    @test length(s.rows) == 7 * 5 && s.rows[1].kmf == 5.0 && s.rows[1].parameter === :PSR    # 4 parameters and MPF
    @test s.rows[1].truth == 0.12 && s.rows[1].relbias == s[1].relbias.PSR
    # over the SNR: the SD scales as 1/SNR (first order in σ), the bias not at all
    t = crlb(m4, θ; snr = [100, 200, 400], kmf = 12.5)
    @test t.settings == [(snr = 100,), (snr = 200,), (snr = 400,)]
    @test t[1].sd.PSR ≈ 2 * t[2].sd.PSR rtol = 1e-12
    @test t[1].bias == t[3].bias && t[1].bias.PSR < 0
    # every combination, the first keyword varying slowest
    u = crlb(m4, θ; snr = [100, 200], vary = (kmf = [5.0, 10.0], Sm = [0.8, 0.83]))
    @test length(u) == 8 && u.settings[1] == (snr = 100, kmf = 5.0, Sm = 0.8)
    @test u.settings[2] == (snr = 100, kmf = 5.0, Sm = 0.83) && u.settings[end] == (snr = 200, kmf = 10.0, Sm = 0.83)
    # several parameters as a vector of pairs: the same settings, in the same order
    u2 = crlb(m4, θ; snr = [100, 200], vary = (kmf = [5.0, 10.0], Sm = [0.8, 0.83]))
    @test u2.settings == u.settings && [r.sd for r in u2] == [r.sd for r in u]
    @test occursin("vary = (kmf = 5:2.5:20,)", msg(() -> crlb(m4, θ; snr = 200, vary = 5:10)))
    @test occursin("Got a pair", msg(() -> crlb(m4, θ; snr = 200, vary = :kmf => 5:2.5:20)))   # pairs: not since 2026-11-13
    # a name that is neither a parameter nor an option: one error, naming both lists
    @test occursin("`fit` is neither a parameter", msg(() -> crlb(m4, θ; snr = 200, fit = (kmf = 5.0,))))
    @test occursin("`fits` is neither a parameter", msg(() -> crlb(m4, θ; snr = 200, fits = (a = (;),))))
    @test occursin("neither a parameter of QMTSIR", msg(() -> crlb(m4, θ; snr = 200, kfm = 5.0)))
    @test occursin("nor an option of montecarlo", msg(() -> montecarlo(m4, θ; noise = :rician, snr = 200, kfm = 5.0)))
    @test occursin("nor an option of jacobian", msg(() -> jacobian(m4, θ; snr = 200)))
    # montecarlo sweeps: each setting is the one-case run from the same seed, and every
    # setting sees the same noise, so adding a setting changes no other result
    a = montecarlo(m4, θ; noise = :rician, snr = [100, 200], n = 500, rng = MersenneTwister(1))
    b = montecarlo(m4, θ; noise = :rician, snr = [100, 200, 400], n = 500, rng = MersenneTwister(1))
    @test a[1].sd == b[1].sd && a[2].sd == b[2].sd
    @test a[2].sd == montecarlo(m4, θ; noise = :rician, snr = 200, n = 500, rng = MersenneTwister(1)).sd
    @test a[1].crlb.sd == crlb(m4, θ; snr = 100).sd
    # the bias curve measured matches crlb's (Gaussian noise; within 4 standard errors)
    v = montecarlo(m4, θ; snr = 200, n = 2000, noise = :gaussian, kmf = 12.5,
                   vary = (kmf = [5.0, 20.0],), rng = MersenneTwister(2))
    for r in v, p in keys(r.mean)
        @test abs(r.mean[p] - r.crlb.fit[p]) < 4 * r.se_mean[p]
    end
    @test v.rows[1].crlb_relbias == v[1].crlb.relbias.PSR && v.rows[1].se_sd == v[1].se_sd.PSR
    # display
    sc = sprint(show, MIME"text/plain"(), s)
    @test startswith(sc, "crlb sweep for QMTSIR, 4 observations: 7 settings of kmf, σ = 0.005, covariance: sandwich")
    @test occursin("fixed in the fit: kmf = 12.5, R1m = :R1f", sc)
    @test occursin(r"\n  kmf +parameter +noise-free fit +rel bias +rel SD +rel RMSE\n  5.0 +PSR ", sc)
    sm = sprint(show, MIME"text/plain"(), v)
    @test startswith(sm, "montecarlo sweep for QMTSIR, 4 observations: 2 settings of kmf, " *
                         "2000 noisy copies each, gaussian noise")
    @test occursin(r"converged +does crlb hold\?", sm)
    @test repr(s) == "Sweep(7 crlb results: kmf)" && repr(a) == "Sweep(2 montecarlo results: snr)"
    # mistakes
    @test occursin("not a parameter", msg(() -> crlb(m4, θ; snr = 200, vary = (kab = [1.0],))))
    @test occursin("vector or a range", msg(() -> crlb(m4, θ; snr = 200, vary = (kmf = 5.0,))))
    @test occursin("vector or a range", msg(() -> montecarlo(m4, θ; noise = :rician, snr = 200, vary = (kmf = Float64[],))))
end

@testset "scenarios side by side, and data from another model" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    m5 = QMTSIR(; SIR_5POINT...)
    θ = nominal(m5, :SIR_WM_I)                                    # kmf = 5
    fs = (fixed = Scenario(m5, θ; kmf = 12.5), free = Scenario(m5, θ; kmf = Free()))
    # crlb: one result per scenario, each as alone; the scenarios vary fastest
    s = crlb(m5, fs; snr = 200)
    @test s.settings == [(fit = :fixed,), (fit = :free,)]
    @test s[1].bias == crlb(m5, θ; snr = 200, kmf = 12.5).bias && s[2].sd == crlb(m5, fs.free; snr = 200).sd
    @test keys(s[2].fit) == (:PSR, :R1f, :Sf, :M0f, :kmf, :MPF) && s.rows[end].fit === :free
    t = crlb(m5, fs; snr = [100, 200])
    @test t.settings[1:2] == [(snr = 100, fit = :fixed), (snr = 100, fit = :free)]
    # montecarlo: the same noisy copies fitted each way (a paired comparison): each equals
    # the run with that one scenario and the same generator
    v = montecarlo(m5, fs; noise = :rician, snr = 200, n = 300, rng = MersenneTwister(1))
    @test v[2].sd == montecarlo(m5, θ; noise = :rician, snr = 200, n = 300, kmf = Free(), rng = MersenneTwister(1)).sd
    @test v[1].sd == montecarlo(m5, θ; noise = :rician, snr = 200, n = 300, kmf = 12.5, rng = MersenneTwister(1)).sd
    sv = sprint(show, MIME"text/plain"(), v)
    @test occursin("fixed in fit `fixed`: kmf = 12.5 (true 5.0)", sv) && occursin("fixed in fit `free`: R1m = :R1f", sv)
    @test occursin(r"\n  fixed +PSR ", sv) && occursin(r"\n  free +PSR ", sv)
    @test occursin("the scenario is for QMTSIR", msg(() -> crlb(T2Decay(TE = TD5), fs; σ = 1.0)))
    # data from another model: a mono-exponential fit to bi-exponential data. The bias is
    # against the reference values given (here the long T2); crlb's noise-free fit is the
    # fit of the noise-free bi-exponential signal
    te = collect(0.01:0.01:0.32)
    mt, mb = T2Decay(TE = te), T2BiexpDecay(TE = te)
    θb = (S0 = 1000.0, fshort = 0.2, T2short = 0.02, T2long = 0.08)
    ref = (S0 = 1000.0, T2 = 0.08)
    c = crlb(mt, ref; snr = 100, simulate_with = mb => θb)
    @test c.fit.T2 ≈ fit(mt, signal(mb, θb)).params.T2 rtol = 1e-8
    @test c.bias.T2 == c.fit.T2 - 0.08 && c.fit.T2 < 0.08 && c.σ[1] == 10   # snr: the data's S0
    @test occursin("data from T2BiexpDecay: S0 = 1000.0, fshort = 0.2", sprint(show, MIME"text/plain"(), c))
    # Monte Carlo (Gaussian noise: the Rician floor at the late echoes would lengthen T2)
    mc = montecarlo(mt, ref; snr = 100, n = 3000, noise = :gaussian, simulate_with = mb => θb,
                    rng = MersenneTwister(2))
    @test abs(mc.mean.T2 - c.fit.T2) < 4 * mc.se_mean.T2
    @test abs(mc.sd.T2 - c.sd.T2) < 4 * mc.se_sd.T2
    @test montecarlo(mt, ref; noise = :rician, snr = 100, n = 50, simulate_with = mb => θb).noise === :rician
    # vary changes the data's truth; the reference stays
    w = crlb(mt, ref; snr = 100, simulate_with = mb => θb, vary = (fshort = [0.1, 0.3],))
    @test w[1].fit.T2 > w[2].fit.T2 && w[1].truth == ref && w[2].data.second.fshort == 0.3
    @test occursin("not a parameter of T2BiexpDecay",
                   msg(() -> crlb(mt, ref; snr = 100, simulate_with = mb => θb, vary = (T2 = [0.07],))))
    # mistakes
    @test occursin("the sandwich only", msg(() -> crlb(mt, ref; snr = 100, simulate_with = mb => θb, cov = :biased)))
    @test occursin("observations", msg(() -> crlb(mt, ref; snr = 100, simulate_with = T2BiexpDecay(TE = te[1:10]) => θb)))
    @test occursin("simulate_with = model => truth", msg(() -> crlb(mt, ref; snr = 100, simulate_with = mb)))
    # the kernel with another data model allocates nothing either
    plan = CRLBCache(mt, ref)
    tr, tb = EQUIP._crlb_truth(mt, ref), EQUIP._crlb_truth(mb, θb)
    allocs(p, a, b) = @allocated EQUIP._crlb!(p, mt, a, 100.0, mb, b)
    allocs(plan, tr, tb)
    @test_noalloc allocs(plan, tr, tb) == 0
end

@testset "does crlb hold? its verdict against the fits" begin
    # The rules, on made-up numbers (crlb's SD 1, bias 0): crlb's SD within 10% of the fits', its
    # bias within 0.2 of their SD; off, through tails (the bulk's robust SD within 15% of crlb's)
    # or throughout (the bulk off too, wider or narrower); judged only from enough fitted and
    # converged copies (`judged`)
    cr = (sd = (x = 1.0,), bias = (x = 0.0,))
    function verdict(sd, bias, robust; judged = true, remedy = nothing)
        agree = EQUIP._agrees(cr, :x, (x = sd,), (x = bias,))
        return EQUIP._verdict(cr, remedy, agree, (x = sd,), (x = bias,), (x = robust,), judged, :x)
    end
    @test verdict(1.05, 0.15, 1.0) === :holds && verdict(0.95, -0.15, 1.0) === :holds
    @test verdict(1.5, 0.0, 1.5) === :spread && verdict(1.5, 0.0, 1.1) === :tails
    @test verdict(1.8, 0.0, 1.3) === :spread               # tails, and the bulk off as well
    @test verdict(0.6, 0.0, 0.3) === :spread               # narrower: fits piled on a bound
    @test verdict(1.0, 0.3, 1.0) === :bias && verdict(NaN, 0.0, 1.0) === :none
    @test verdict(1.0, 0.0, 1.0; judged = false) === :inconclusive
    @test verdict(1.0, 0.3, 1.0; remedy = (sd = (x = 1.0,), bias = (x = 0.25,))) === :options
    # after crlb as given fails, the bulk is judged against the remedy's SD (T2 at SNR 5, Rician)
    @test verdict(3.0, 0.0, 2.4; remedy = (sd = (x = 2.5,), bias = (x = 0.0,))) === :tails
    # Either threshold can fail independently. The bias and SD use the fits' scale,
    # while the robust SD uses the judged prediction's.
    @test verdict(1.11, 0.22, 1.0) === :holds
    @test verdict(1.11, 0.23, 1.0) === :bias
    @test verdict(1.12, 0.0, 1.149) === :tails && verdict(1.12, 0.0, 1.151) === :spread
    @test verdict(0.8, 0.0, 0.95) === :spread
    @test verdict(0.0, 0.0, 0.0) === :none
    @test verdict(1.5, 0.0, 1.0; remedy = (sd = (x = NaN,), bias = (x = NaN,))) === :none
    # The median is 10 and the MAD is 1. Only the last value is beyond four robust SDs.
    @test EQUIP._robust([7.0, 9.0, 10.0, 11.0, 16.0]) == (1.4826, 1 / 5)
    @test all(isnan, EQUIP._robust([1.0, NaN, 2.0]))
    @test EQUIP._MINFITS == 500 && EQUIP._MINCONVERGED == 0.99

    # The 16-point scheme with kmf fitted, in a lesion (docs/validation.md, "SIR qMT against
    # qMRLab"): at SNR 100 some fits run along the misfit's shallow valley
    # toward either slow or fast exchange, and
    # crlb's SD is off through tails, the bulk of the fits as crlb predicts; at SNR 200 the SDs
    # hold, PSR's bias with second order (pointed to, not tried: then given, it holds)
    m16 = QMTSIR(; SIR_16POINT...)
    s = montecarlo(m16, nominal(m16, :SIR_lesion); noise = :gaussian, snr = [100, 200], n = 2000,
                   kmf = Free(), starts = :model, rng = MersenneTwister(1))
    lo, hi = s[1], s[2]
    @test all(p -> lo.verdict[p] === :tails, (:PSR, :R1f, :Sf, :kmf, :MPF)) && lo.verdict.M0f === :holds
    @test lo.sd.PSR > 1.5 * lo.crlb.sd.PSR && abs(lo.robustsd.PSR / lo.crlb.sd.PSR - 1) < 0.15
    @test lo.far.PSR > 0.01 && hi.far.PSR < 0.005
    @test hi.verdict.PSR === :bias && hi.remedy === nothing
    @test all(p -> hi.verdict[p] === :holds, (:R1f, :Sf, :M0f, :kmf, :MPF))
    h2 = montecarlo(m16, nominal(m16, :SIR_lesion); noise = :gaussian, snr = 200, n = 2000,
                    kmf = Free(), starts = :model, rng = MersenneTwister(1), secondorder = true)
    @test all(==(:holds), h2.verdict) && h2.sd == hi.sd
    @test lo.onbound.kmf == count(EQUIP.onbound(lo.result).kmf) / 2000 && isnan(lo.onbound.MPF)
    @test [r.verdict for r in s.rows if r.parameter === :PSR] == [:tails, :bias]
    # the printouts: each verdict, what it means, the options that mend crlb
    t = sprint(show, MIME"text/plain"(), lo)
    @test occursin(r"\n  PSR +off: tails +1\.\d+ +\d\.\d+%", t)
    @test occursin(r"\ntails: .*15%", t) && !occursin("\nspread:", t)
    @test occursin(r"MPF +off: tails with draws = 2000", t)
    @test EQUIP._judgedcrlb(lo, :M0f) === lo.crlb && EQUIP._judgedcrlb(lo, :MPF) === lo.remedy
    th = sprint(show, MIME"text/plain"(), hi)
    @test occursin(r"\n  PSR +bias off: try secondorder = true +0\.9", th) && occursin("\nbias off: ", th)
    sweep = sprint(show, MIME"text/plain"(), s)
    @test occursin(r"100 +PSR .*off: tails", sweep) && occursin(r"200 +PSR .*bias off", sweep)
    @test count("\ntails:", sweep) == 1 && count("\nbias off:", sweep) == 1

    # A least-squares fit of magnitude data at SNR 20: the noise floor biases T2, which crlb's
    # prediction for Gaussian noise leaves out and the Rician mean (noise = :rician) predicts
    mt = T2Decay(TE = collect(0.01:0.01:0.32))
    θt = (S0 = 1.0, T2 = 0.08)
    r = montecarlo(mt, θt; noise = :rician, snr = 20, n = 2000, rng = MersenneTwister(1))
    @test r.verdict.T2 === :options && r.crlb.noise === :gaussian && r.remedy.noise === :rician
    @test occursin(r"\n  T2 +holds with noise = :rician ", sprint(show, MIME"text/plain"(), r))
    @test occursin("\nholds with:", sprint(show, MIME"text/plain"(), r))
    # Independent observations, even when given as a covariance. A full covariance
    # with off-diagonal entries rules out the Rician prediction.
    Σ = Matrix((θt.S0 / 20)^2 * I, 32, 32)
    bycov(C) = montecarlo(mt, θt; noise = :rician, Σ = C, n = 2000, rng = MersenneTwister(1))
    diagmc, corr = bycov(Σ), bycov(Σ .+ 0.01^2)
    @test diagmc.verdict.T2 === :options && diagmc.remedy.sd.T2 ≈ r.remedy.sd.T2
    @test !occursin("correlated", first(split(sprint(show, MIME"text/plain"(), diagmc), '\n')))
    @test corr.verdict.T2 === :bias && corr.remedy === nothing

    # The Rician remedy must preserve the floor of magnitude averages.
    avg = montecarlo(mt, θt; noise = :rician, snr = 10, averages = 4, averaging = :magnitude,
                     n = 2000, rng = MersenneTwister(1))
    @test avg.verdict.T2 === :options && avg.remedy.averaging === :magnitude
    @test avg.remedy.averages == fill(4, 32) && avg.remedy.bias.T2 > r.remedy.bias.T2

    # The weighted mean has no second-order prediction. Check the whole message, including
    # the shared notes and the sweep's description of the noise model.
    w = montecarlo(T2Decay(TE = collect(0.01:0.01:0.08)), (S0 = 1.0, T2 = 0.08);
                   noise = :rician, snr = [11, 100], n = 500, likelihood = :rician,
                   method = :wmean, rng = MersenneTwister(6))
    tw = sprint(show, MIME"text/plain"(), w)
    @test w[1].verdict.T2 === :bias && w[2].verdict.T2 === :holds
    @test occursin(":wmean", tw) && !occursin("Gaussian", tw) && !occursin("secondorder", tw)

    # crlb holding as it is: no remedy computed
    rg = montecarlo(mt, θt; noise = :gaussian, snr = 200, n = 2000, rng = MersenneTwister(1))
    @test all(==(:holds), rg.verdict) && rg.remedy === nothing

    # DTI's FA in grey matter at SNR 20: the delta method misses its rise near isotropy and its
    # SD; draws catch both; the tensor's elements hold as crlb has them
    md = DTI(b = [zeros(6); fill(1000.0, 30)], g = uniformdirections(36))
    θd = (S0 = 1000.0, Dxx = 0.9e-3, Dyy = 0.82e-3, Dzz = 0.74e-3, Dxy = 0.0, Dxz = 0.0, Dyz = 0.0)
    rd = montecarlo(md, θd; noise = :gaussian, snr = 20, n = 2000, rng = MersenneTwister(1))
    @test rd.verdict.FA === :options && rd.remedy.draws == 2000 && rd.remedy.noisebias === nothing
    @test all(p -> rd.verdict[p] === :holds, keys(θd))
    @test occursin(r"\n  FA +holds with draws = 2000 ", sprint(show, MIME"text/plain"(), rd))
    # At exact isotropy FA has no derivative. Draws still predict its spread and bias.
    iso = merge(θd, (Dxx = θd.Dyy, Dzz = θd.Dyy))
    ri = montecarlo(md, iso; noise = :gaussian, snr = 20, n = 2000, rng = MersenneTwister(1))
    @test isnan(ri.crlb.sd.FA) && ri.verdict.FA === :options
    @test abs(ri.remedy.sd.FA / ri.sd.FA - 1) < 0.10
    @test abs(ri.remedy.bias.FA - ri.bias.FA) < 0.2 * ri.sd.FA
    # the same at SNR 10 from magnitude data, fitted by least squares: each quantity names the
    # options that mend it, the noise floor for a tensor element, both for FA
    rr = montecarlo(md, θd; noise = :rician, snr = 10, n = 2000, rng = MersenneTwister(1))
    tr = sprint(show, MIME"text/plain"(), rr)
    @test rr.verdict.FA === :options && rr.remedy.noise === :rician && rr.remedy.draws == 2000
    @test occursin(r"\n  FA +holds with draws = 2000, noise = :rician ", tr)
    @test all(p -> rr.verdict[p] in (:holds, :options), keys(rr.verdict))
    @test !occursin(r"\n  D[xyz]{2} +holds with draws", tr)
end

@testset "does crlb hold? not judged, bulk off, bounds, the bias's advice" begin
    m16 = QMTSIR(; SIR_16POINT...)
    θl = nominal(m16, :SIR_lesion)
    mc(; kw...) = montecarlo(m16, θl; noise = :gaussian, kmf = Free(), rng = MersenneTwister(1), kw...)
    # Too few copies to show a difference of 10%: inconclusive, and no remedy computed (crlb is
    # 16–49% off here, which 200 copies could let pass)
    few = mc(; snr = 100, n = 200, starts = :model)
    @test all(==(:inconclusive), few.verdict) && few.remedy === nothing
    tf = sprint(show, MIME"text/plain"(), few)
    @test occursin(r"\ninconclusive: 200 .*500", tf) && occursin("99% of all copies", tf)
    # Fits stopped short of the misfit's minimum (one iteration from the truth) are not the
    # estimates crlb describes; their spread can look like crlb's (PSR, M0f) where the converged
    # fits' does not
    stopped = mc(; snr = 100, n = 600, solver = EQUIP.LM(maxiter = 1))
    @test stopped.converged == 0 && all(==(:inconclusive), stopped.verdict)
    @test stopped.remedy === nothing
    @test occursin(r"\ninconclusive: 0\.0% .*99%", sprint(show, MIME"text/plain"(), stopped))
    # Masked and invalid copies count against convergence, but neither was fitted.
    status = [EQUIP.NotFitted, EQUIP.InvalidData, EQUIP.MaxIterations, EQUIP.ConvergedX]
    @test EQUIP._fitted((result = (; status),)) == 2
    # Rounding a failed convergence rate up to 99% would contradict the verdict.
    borderline = (result = stopped.result, converged = 0.9899, verdict = stopped.verdict,
                  onbound = (;))
    @test occursin("98.99%", sprint(EQUIP._print_meanings, [borderline]))
    # In a sweep report the maximum over settings once, only above one percent.
    bounds(x) = (verdict = (T2 = :spread,), onbound = (T2 = x, S0 = 0.01))
    note = sprint(EQUIP._print_meanings, [bounds(0.04), bounds(0.02)])
    @test occursin("T2 4.0%", note) && !occursin("S0", note)
    # Neither draws nor a floor correction is available with uncertain inputs.
    unc = montecarlo(m16, θl; snr = 20, noise = :rician, uncertain = (kmf = 1.0,),
                     n = 2000, rng = MersenneTwister(1))
    @test unc.verdict.MPF === :spread && unc.remedy === nothing
    @test !haskey(unc.verdict, :kmf)
    # At SNR 50 the bulk is off too, wider (PSR's robust SD 1.6 × crlb's, MPF's 1.5) or narrower
    # (kmf's 0.8, 16% of its fits on the bound at 1): spread, not tails
    lo = mc(; snr = 50, n = 2000, starts = :model)
    @test all(p -> lo.verdict[p] === :spread, (:PSR, :MPF, :kmf)) && lo.verdict.M0f === :holds
    @test lo.robustsd.PSR > 1.3 * lo.crlb.sd.PSR && lo.robustsd.kmf < 0.9 * lo.crlb.sd.kmf
    tl = sprint(show, MIME"text/plain"(), lo)
    @test occursin(r"\non bound: .*kmf 16\.0%", tl) && occursin(r"\nspread: .*15%", tl)

    # Free water near zero in white matter: half the fits of viso stop on its bound at 0, which
    # narrows them (robust SD a tenth of crlb's) and Dax's with them (half crlb's, though Dax's
    # own fits are not on a bound): spread, with the bound named
    ms = SMTFreeWater(b = [0, 500, 1000, 2000, 3000, 4500])
    sw = montecarlo(ms, (S0 = 1000.0, vax = 0.6, Dax = 2.2e-3, viso = 0.02, Diso = 3.0e-3);
                    noise = :gaussian, snr = 100, n = 2000, rng = MersenneTwister(1))
    @test sw.verdict.viso === :spread && sw.onbound.viso > 0.3 && sw.verdict.Dax === :spread
    @test sw.onbound.Dax < 0.01
    @test occursin(r"\non bound: viso 4\d\.\d%", sprint(show, MIME"text/plain"(), sw))
    # With more free water the robust SD agrees, yet the bound still narrows the SD.
    narrow = montecarlo(ms, merge(sw.truth, (viso = 0.1,)); noise = :gaussian, snr = 150,
                        n = 2000, rng = MersenneTwister(1))
    @test narrow.sd.viso < 0.75 * narrow.crlb.sd.viso && narrow.onbound.viso > 0.2
    @test abs(narrow.robustsd.viso / narrow.crlb.sd.viso - 1) < 0.15
    @test narrow.verdict.viso === :spread && iszero(narrow.far.viso)

    # IVIM at SNR 30: S0's bias is off beside f, D and D* off with tails and spread, whose fits
    # far out move it too. Second order is suggested, and given, does not mend it (-0.32 SD at
    # first order, +0.27 at second): the verdict stays, the suggestion goes
    mi = IVIM(b = [0, 10, 20, 50, 100, 200, 400, 600, 800, 1000])
    θi = (S0 = 1000.0, f = 0.05, Dstar = 10e-3, D = 0.8e-3)
    iv(; kw...) = montecarlo(mi, θi; noise = :gaussian, snr = 30, n = 2000, rng = MersenneTwister(1),
                             kw...)
    i1, i2 = iv(), iv(; secondorder = true)
    @test i1.verdict.S0 === :bias && i1.verdict.Dstar === :spread && i2.verdict.S0 === :bias
    @test occursin(r"\n  S0 +bias off: try secondorder = true +0\.9", sprint(show, MIME"text/plain"(), i1))
    t2 = sprint(show, MIME"text/plain"(), i2)
    @test occursin(r"\n  S0 +bias off +0\.9", t2) && !occursin("secondorder", t2)
end
