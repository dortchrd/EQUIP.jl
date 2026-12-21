# =================================================================================================
# test/validation/agreement.jl: does crlb predict what Monte Carlo measures? montecarlo at 10,000
# copies (the paper's number) against its own crlb (`mc.crlb`, with `secondorder = true`, so the
# noise's own bias is predicted too), every parameter's bias and SD, as
#
#     z = (measured − predicted) / the Monte Carlo's standard error
#
# Under agreement z is about standard normal: with the 88 values asserted here, one beyond 3
# happens by chance in about one run in five (0.27% each, on a new random stream: another Julia's
# randn), beyond 4 in one run in 180; so 4 is the line (the disagreements asserted below: 7.7, 31).
# Measured 2026-11-13 (docs/design.md, "Step 6, built and measured"), with these seeds: |z| at
# most 1.9 wherever agreement is asserted.
#
#   1. Unbiased, nearly linear (T2 decay, Gaussian noise, SNR 50): crlb's SD is the bound the fit
#      reaches. (First order alone is 4 SE off for S0 at T2 = 20 ms, +0.2%: the second order is
#      what closes it.)
#   2. Dortch et al., Magn Reson Med 2018;80:1824, Fig. 1's comparison: the 4-point SIR with kmf
#      assumed 12.5 s⁻¹ (biased by the assumption: PSR −14% in WM I), Table 1's four tissues, Rician
#      magnitudes fitted by least squares, SNR 200 at thermal equilibrium.
#   3. Where first order ends: the 4-point in WM I agrees from SNR 100, not at 25 (PSR's bias
#      −18.9% against −15.9% predicted, its SD 0.95 of crlb's); the 5-point with kmf fitted (five
#      parameters from five points) agrees from SNR 800, not at 200 (PSR's SD 1.28 of crlb's, z
#      31; 1.04 at 400). Below those, montecarlo is the reference, as crlb's docstring says.
#   4. A quantity calculated from the images, not fitted (MTR, `propagate(m, θ, g)` against the
#      same calculated on simulated copies): the SDs and the covariance, at a reference SNR of 25,
#      100,000 copies.
#   5. A pulsed-MT fit, QMTMAMT with a shaped MT pulse (the lab's protocol, the pulse's segments
#      from `mamtsegments`, five parameters fitted): agrees at a reference SNR of 1760 (snr 12,800
#      on M0f); at the lab's 110 (snr 800), T2f's SD is 2.8 times crlb's (its crlb SD 33% of its
#      value) and kmf's 1.1 times, while PSR's, T2m's and M0f's are within 2% (measured 2026-12-04
#      with the guide's fitting recipe, 2000 copies; docs/design.md item 6, "Fitted end to end").
#      2000 copies, first order (its testset says why).
#   6. Derived quantities by draws (`draws = 2000`), where the delta method is off: DTI's FA near
#      isotropy and DKI's kurtosis in a crossing, against 4000 fits.
#
# Moved from bench/agreement.jl (its printout, made assertions). Part of EQUIP's validation group,
# run apart (about two minutes):
#     julia -t auto --project=test test/runtests.jl agreement
# =================================================================================================

const _NMC = 10_000

# How many Monte Carlo standard errors the measured bias and SD are from crlb's, per parameter,
# and the largest of them
_zbias(mc, p) = (mc.bias[p] - mc.crlb.bias[p]) / mc.se_mean[p]
_zsd(mc, p) = (mc.sd[p] - mc.crlb.sd[p]) / mc.se_sd[p]
_zmax(mc) = maximum(p -> max(abs(_zbias(mc, p)), abs(_zsd(mc, p))), keys(mc.sd))

@testset "agreement: unbiased, nearly linear (T2 decay, Gaussian noise, SNR 50)" begin
    m = T2Decay(TE = collect(0.01:0.01:0.32))
    for T2 in (0.02, 0.08, 0.2)
        mc = montecarlo(m, (S0 = 1000.0, T2 = T2); snr = 50, noise = :gaussian, secondorder = true,
                        n = _NMC, rng = MersenneTwister(1))
        @test mc.converged == 1 && _zmax(mc) < 4
    end
end

@testset "agreement: Dortch et al. 2018, Fig. 1 (4-point SIR, kmf assumed, Rician, SNR 200)" begin
    m = QMTSIR(; SIR_4POINT...)
    s = montecarlo(m, scenarios(QMTSIR, [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]; kmf = 12.5);
                   noise = :rician, snr = 200, secondorder = true, n = _NMC, rng = MersenneTwister(2018))
    for (st, mc) in zip(s.settings, s.results)
        @test mc.converged == 1 && _zmax(mc) < 4
    end
    @test s.results[1].relbias.PSR < -0.1          # the assumption's bias, measured and predicted
end

@testset "agreement: where first order ends (SIR as the SNR falls)" begin
    m4, m5 = QMTSIR(; SIR_4POINT...), QMTSIR(; SIR_5POINT...)
    four = montecarlo(m4, nominal(m4, :SIR_WM_I); noise = :rician, kmf = 12.5,
                      snr = [25, 50, 100, 200, 400], secondorder = true, n = _NMC,
                      rng = MersenneTwister(2020))
    @test all(mc -> _zmax(mc) < 4, four.results[3:5])                  # SNR 100 to 400
    @test _zmax(four.results[1]) > 5                                    # SNR 25: PSR off
    five = montecarlo(m5, nominal(m5, :SIR_WM_I); noise = :rician, kmf = Free(),
                      snr = [200, 400, 800, 1600], secondorder = true, n = _NMC,
                      rng = MersenneTwister(2019))
    @test all(mc -> _zmax(mc) < 4, five.results[3:4])                   # SNR 800 and 1600
    r200 = five.results[1]
    @test r200.sd.PSR / r200.crlb.sd.PSR > 1.15                         # SNR 200: PSR's SD
end

@testset "agreement: QMTMAMT with a shaped MT pulse (the lab's protocol), where first order holds and where it ends" begin
    off = [1e3, 2e3, 4e3, 8e3, 16e3]
    m = mamtsegments(QMTMAMT(; offset = [off; off; 0.0], mtflip = [fill(500, 5); fill(1000, 5); 0], ts = 0.003, TR = 0.050,
                             FA = 10, mtpulse = gaussianpulse(500, 25e-3; raster = 5e-6)))
    θ = merge(nominal(m), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0))
    # 2000 copies and first order: crlb's second order compiles for 3 minutes through the matrix
    # exponentials, and at snr 12,800 its bias, at most 0.02 SD, is below the standard error here
    # (|z| at most 2.6 measured)
    s = montecarlo(m, θ; noise = :gaussian, snr = [800, 12800], n = 2000, rng = MersenneTwister(2026))
    @test s.results[2].converged == 1 && _zmax(s.results[2]) < 4        # snr 12,800
    r = s.results[1]                                                     # snr 800
    @test r.sd.T2f / r.crlb.sd.T2f > 2 && r.sd.PSR / r.crlb.sd.PSR < 1.05
end

@testset "agreement: a quantity calculated from the images (MTR), the delta method" begin
    # Two MT images against one reference at a reference SNR of 25 (snr = 200 on M0f), Gaussian
    # noise, 100,000 copies simulated and their MTRs calculated: the SDs within 2% of propagate's
    # (measured 2026-11-27: ratios 0.995 and 1.006), and the covariance between the two, through
    # their one reference, within 5% (about 7 Monte Carlo standard errors). The ratio's own bias,
    # −S·σ²/R³ to second order, is resolved here (|z| > 3) but about 1% of the SD; propagate gives
    # no bias (its second order was trimmed on 2026-11-28; on branch `mtr`).
    m = QMTYarnykh(offset = [2e3, 8e3, 0.0], B1e = [6.0, 6.0, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
    g(y) = mtr(y; reference = 3)[1:2]
    e = propagate(m, θ, g; snr = 200)
    Y = simulate(m, θ; snr = 200, noise = :gaussian, n = 100_000, rng = Xoshiro(3))
    X = reduce(hcat, (g(Y[c, :]) for c in 1:size(Y, 1)))
    @test all(abs.(vec(std(X; dims = 2)) ./ e.sd .- 1) .< 0.02)
    @test cov(X[1, :], X[2, :]) ≈ e.cov[1, 2] rtol = 0.05
end

@testset "agreement: derived quantities by draws (DTI's FA near isotropy, DKI's kurtosis in a crossing)" begin
    # crlb's derived quantities at 2000 draws of the parameters from its Gaussian, against 4000
    # fits where the delta method is off: DTI's FA in grey matter at SNR 20 (its SD 19% long, its
    # bias, +0.043, left out: z −17 and 67) and DKI's AK and RK in a 60/40 crossing at 90° at SNR
    # 100 (21% and 8% short: z 19 and 7). Measured 2026-12-20: the draws' |z| at most 1.7. Their
    # z counts both standard errors, the fits' and the draws'.
    zdraws(mc, c, q) = max(abs(mc.sd[q] - c.sd[q]) / sqrt(mc.se_sd[q]^2 + c.sd[q]^2 / (2 * (c.draws - 1))),
                           abs(mc.bias[q] - c.bias[q]) / sqrt(mc.se_mean[q]^2 + c.sd[q]^2 / c.draws))
    zdelta(mc, c, q) = abs(mc.sd[q] - c.sd[q]) / mc.se_sd[q]
    dirs = uniformdirections(30)
    b0 = fill(SVector(1.0, 0, 0), 6)
    mdti = DTI(b = [fill(0.0, 6); fill(1000.0, 30)], g = [b0; dirs])
    θdti = (S0 = 1000.0, Dxx = 0.9e-3, Dyy = 0.82e-3, Dzz = 0.74e-3, Dxy = 0.0, Dxz = 0.0, Dyz = 0.0)
    mc = montecarlo(mdti, θdti; snr = 20, noise = :gaussian, n = 4000, rng = Xoshiro(1))
    c = crlb(mdti, θdti; snr = 20, draws = 2000)
    @test mc.converged == 1 && all(q -> zdraws(mc, c, q) < 4, (:MD, :FA))
    @test zdelta(mc, crlb(mdti, θdti; snr = 20), :FA) > 4

    # The crossing: two fibres (along x, 60%, and y, 40%), each 60% intracellular and 40%
    # extracellular Gaussian compartments (docs/validation.md's); D their mean, V the spread of
    # their fourth moments, V_ijkl = Σ f·m(D_c) − m(D), m(D)_ijkl = DᵢⱼDₖₗ + DᵢₖDⱼₗ + DᵢₗDⱼₖ
    mdki = DKI(b = [fill(0.0, 6); fill(1000.0, 30); fill(2000.0, 30)], g = [b0; dirs; dirs])
    Di, De = Diagonal([1.2, 0.2, 0.2]) * 1e-3, Diagonal([2.4, 0.8, 0.8]) * 1e-3
    swap = [0 1 0; 1 0 0; 0 0 1]
    comps = [(0.36, Di), (0.24, De), (0.24, swap * Di * swap), (0.16, swap * De * swap)]
    D = sum(f * Dc for (f, Dc) in comps)
    mom(D, i, j, k, l) = D[i, j] * D[k, l] + D[i, k] * D[j, l] + D[i, l] * D[j, k]
    V(i, j, k, l) = sum(f * mom(Dc, i, j, k, l) for (f, Dc) in comps) - mom(D, i, j, k, l)
    vnames = filter(n -> startswith(string(n), "V"), keys(parameters(mdki)))
    θdki = merge((S0 = 1000.0, Dxx = D[1, 1], Dyy = D[2, 2], Dzz = D[3, 3], Dxy = D[1, 2],
                  Dxz = D[1, 3], Dyz = D[2, 3]),
                 NamedTuple{vnames}(Tuple(V(parse.(Int, collect(string(v)[2:5]))...) for v in vnames)))
    mc = montecarlo(mdki, θdki; snr = 100, noise = :gaussian, n = 4000, rng = Xoshiro(1))
    c = crlb(mdki, θdki; snr = 100, draws = 2000)
    @test mc.converged == 1 && all(q -> zdraws(mc, c, q) < 4, (:MK, :AK, :RK))
    @test zdelta(mc, crlb(mdki, θdki; snr = 100), :AK) > 4
end
