# =================================================================================================
# test/unit/models.jl: The models' signals, against their equations and their limits: noise-free recovery for every
# built-in model, lengths, construction, QMTSIR against the matrix form (Dortch et al., MRM 2018,
# Eq. 1), T1IRTD's limits (Li et al., MRM 2010, Eq. 1), the time and rate forms, the compartments
# against Gauss–Legendre quadrature and closed forms.
#
# Part of EQUIP's tests (test/runtests.jl runs it, after test/setup.jl). Alone, from the repository:
#     julia -t auto --project=test test/runtests.jl models
# =================================================================================================

@testset "noise-free recovery from default starts: $(nameof(typeof(m)))" for (m, truth) in CASES
    y = signal(m, truth)
    for T in (Float64, Float32)
        r = fit!(init(m; precision = T), y)
        @test isconverged(r)
        for (name, v) in pairs(r.params)        # only the free parameters are returned
            @test v ≈ truth[name] rtol = (T == Float64 ? 1e-6 : 1e-3)
        end
    end
end

@testset "signal! checks lengths when called directly: $(nameof(typeof(m)))" for (m, truth) in CASES
    n = nobs(m)
    @test signal!(zeros(n), m, truth) ≈ signal(m, truth)
    @test_throws DimensionMismatch signal!(zeros(n + 1), m, truth)   # would read past the end
    @test_throws DimensionMismatch signal!(zeros(n - 1), m, truth)
end

@testset "models: keyword construction, single TD/TR, lengths, precision" begin
    # one number stands for every observation
    m = T1MFA(FA = [2, 5, 10], TR = 0.015)
    @test m.TR == [0.015, 0.015, 0.015] && nobs(m) == 3
    @test QMTSIR(TI = [0.01, 0.1], TD = 2.5).TD == [2.5, 2.5]
    @test QMTSIR(TI = [0.01, 0.1], TD = 2.5).magnitude                      # default option
    @test !QMTSIR(TI = [0.01, 0.1], TD = 2.5, magnitude = false).magnitude
    # ranges and integer vectors are accepted ...
    @test nobs(T2Decay(TE = 0.01:0.01:0.1)) == 10
    # nobs allocates nothing (crlb calls it for every noise level)
    mq = QMTSIR(; SIR_4POINT...)
    nobs(mq)
    @test_noalloc @allocated(nobs(mq)) == 0
    @test occursin("TI has 2 values and TD has 3", sprint(showerror, try nobs(QMTSIR(TI = [0.01, 0.1], TD = [1.0, 2.0, 3.0])) catch e; e end))
    # ... and init converts the acquisition to plain vectors of the working precision
    c = init(QMTSIR(TI = 0.01:0.01:0.05, TD = 2); precision = Float32)
    @test c.model.TI isa Vector{Float32} && c.model.TD == fill(2.0f0, 5) && c.model.magnitude
    # mistakes are caught
    @test_throws UndefKeywordError QMTSIR(TD = 2.5)                         # TI missing
    @test_throws DimensionMismatch init(QMTSIR(TI = [0.1, 1.0], TD = [1.0, 2.0, 3.0]))
    @test_throws DimensionMismatch fit!(init(CASES[1][1]), ones(5))         # wrong data length
end

@testset "QMTSIR matches the matrix form, also with nonzero start values" begin
    TI = [0.010, 0.015, 0.020, 0.050, 0.100, 0.200, 0.500, 1.0, 2.0, 5.0]
    θ = (PSR = 0.15, R1f = 1.0, Sf = -0.95, M0f = 1000.0, kmf = 14.5, R1m = 1.2, Sm = 0.83,
         Mzf_td0 = 0.0, Mzm_td0 = 0.0)
    for TD in (0.01, 1.0, 2.5, 5.0), mag in (true, false)
        @test signal(QMTSIR(TI = TI, TD = TD, magnitude = mag), θ) ≈
              sir_matrix(TI, fill(TD, length(TI)); θ..., magnitude = mag)
    end
    # random parameters, including Mz left over from the readout (start values ≠ 0)
    rng = MersenneTwister(7)
    for _ in 1:200
        θr = (PSR = 0.3 * rand(rng), R1f = 0.3 + 2 * rand(rng), Sf = -1.1 * rand(rng), M0f = 1000 * rand(rng),
              kmf = 1 + 40 * rand(rng), R1m = 0.3 + 3 * rand(rng), Sm = rand(rng),
              Mzf_td0 = 0.4 * rand(rng) - 0.2, Mzm_td0 = 0.4 * rand(rng) - 0.2)
        @test signal(QMTSIR(TI = TI5, TD = TD5, magnitude = false), θr) ≈
              sir_matrix(TI5, TD5; θr..., magnitude = false) rtol = 1e-10
    end
    # special cases with known answers
    m = QMTSIR(TI = TI5, TD = TD5, magnitude = false)
    θ0 = merge(defaults(m), (PSR = 0.12, R1f = 1.0, Sf = -0.95, M0f = 1000.0))
    # no macromolecular pool (PSR = 0): single-pool inversion recovery (Li et al. 2010, Eq. 1)
    @test signal(m, merge(θ0, (PSR = 0.0, Mzf_td0 = 0.1))) ≈
          @. 1000 * (-0.95 * (1 - 0.9 * exp(-TD5)) * exp(-TI5) + 1 - exp(-TI5))
    # exchange off: a tiny kmf gives single-pool inversion recovery; kmf = 0 gives NaN
    @test signal(m, merge(θ0, (kmf = 1e-12,))) ≈
          @. 1000 * (-0.95 * (1 - exp(-TD5)) * exp(-TI5) + 1 - exp(-TI5))
    @test all(isnan, signal(m, merge(θ0, (kmf = 0.0,))))
    # start at equilibrium and no inversion: nothing changes
    @test signal(m, merge(θ0, (Sf = 1.0, Sm = 1.0, Mzf_td0 = 1.0, Mzm_td0 = 1.0))) ≈ fill(1000.0, 5)
end

@testset "QMTSIREqualR1: the one line against the matrix form, its limits and derivatives" begin
    # The matrix form (Dortch et al. 2018, Eq. 1, test/setup.jl) with R1m = R1f and both pools
    # saturated at the start of TD: random parameters, signed and magnitude
    rng = MersenneTwister(9)
    for _ in 1:200
        θ = (PSR = 0.3 * rand(rng), R1f = 0.3 + 2 * rand(rng), Sf = -1.1 * rand(rng), M0f = 1000 * rand(rng),
             kmf = 40 * rand(rng), Sm = rand(rng))
        for mag in (false, true)
            @test signal(QMTSIREqualR1(TI = TI5, TD = TD5, magnitude = mag), θ) ≈
                  sir_matrix(TI5, TD5; θ..., R1m = θ.R1f, magnitude = mag) rtol = 1e-10
        end
    end
    m = QMTSIREqualR1(TI = TI5, TD = TD5, magnitude = false)
    θ = (PSR = 0.12, R1f = 1.0, Sf = -0.95, M0f = 1000.0, kmf = 12.5, Sm = 0.83)
    # no exchange (kmf = 0, where QMTSIR's form divides by zero), no macromolecular pool, or both
    # pools inverted alike: inversion recovery, Li et al. 2010 Eq. 1 written out
    li = @. 1000 * (-0.95 * (1 - exp(-TD5)) * exp(-TI5) + 1 - exp(-TI5))
    @test signal(m, merge(θ, (kmf = 0.0,))) ≈ li
    @test signal(m, merge(θ, (PSR = 0.0,))) ≈ li
    @test signal(m, merge(θ, (Sm = -0.95,))) ≈ li
    # the fit's derivatives (dual numbers): QMTSIR's with its defaults, R1m tied to R1f in the
    # values (`jacobian` follows θ's ties: with R1m = 1.0 the R1f column would hold R1m still)
    q = QMTSIR(TI = TI5, TD = TD5, magnitude = false)
    θq = merge(θ, (R1m = :R1f, Mzf_td0 = 0.0, Mzm_td0 = 0.0))
    @test jacobian(m, θ) ≈ jacobian(q, θq) rtol = 1e-10
    @test jacobian(m, θ; kmf = Free()) ≈ jacobian(q, θq; kmf = Free()) rtol = 1e-10
    # one TD for every TI; the tissue presets and protocols are QMTSIR's
    @test QMTSIREqualR1(TI = [0.01, 0.1], TD = 2.5).TD == [2.5, 2.5]
    @test nominal(QMTSIREqualR1(; SIR_4POINT...), :SIR_WM_I) == (PSR = 0.2, R1f = 1.5, Sf = -1.0, M0f = 1.0, kmf = 5.0, Sm = 0.83)
end

@testset "qMT lineshapes and pulses: normalized, the super-Lorentzian's table, SIR's Sf and Sm" begin
    # each lineshape integrates to 1 over the angular offset: ∫ g d(2πΔ) = 4π ∫₀^∞ g dΔ, by the
    # trapezoid rule in ln Δ (the super-Lorentzian's ln(1/Δ) divergence integrable; below 1e-6 Hz
    # about 1e-11 of the whole), T2 = 12 µs; the Lorentzian's to 1e7 Hz against its arctangent
    v = range(log(1e-6), log(1e7); length = 4001)
    area(g) = 4π * sum(i -> (i in (1, length(v)) ? 0.5 : 1.0) * g(12e-6, exp(v[i])) * exp(v[i]), eachindex(v)) * step(v)
    @test area(gaussian) ≈ 1 rtol = 1e-8
    @test area(superlorentzian) ≈ 1 rtol = 1e-8
    @test area(lorentzian) ≈ (2 / π) * atan(2π * 1e7 * 12e-6) rtol = 1e-8
    @test gaussian(15e-6, 0.0) ≈ 15e-6 / sqrt(2π) && superlorentzian(12e-6, -3e3) == superlorentzian(12e-6, 3e3)
    # The super-Lorentzian's G(x) = g/T2 at x = 2π|Δ|T2: by quadrature and from the table, against
    # 25-digit values (QuadGK in BigFloat, rtol 1e-25, the u integral split at the magic angle;
    # computed 2026-11-26), from near resonance to far past the MT offsets used (both within 5e-14
    # of them, measured)
    ref = ((1e-6, 6.40691009505922401299), (1e-2, 2.16392593577816564919), (1.0, 0.0658473493416759753783),
           (5.0, 1.86586916378355878189e-8), (20.0, 4.58179051200014677726e-91))
    @test all(isapprox(EQUIP._slGexact(x), G; rtol = 1e-13) for (x, G) in ref)
    @test all(isapprox(EQUIP._slG(x), G; rtol = 1e-12) for (x, G) in ref)
    @test superlorentzian(12e-6, 1e3) ≈ 12e-6 * EQUIP._slGexact(2π * 1e3 * 12e-6) rtol = 1e-12
    # the table (quintic Hermite in t = ln x, spacing 0.01) against the quadrature over its range,
    # on its points, 1e-9 to either side, mid-cell and near its ends: G within 1e-12, its first
    # derivative in x (a dual number through the interpolant) within 1e-10, its second (nested
    # duals, as crlb's) within 1e-8 (1e-13, 6e-12 and 9e-10 measured, relative), the second
    # continuous across a point; outside it (x < 8e-7, x ≥ 33, 0, NaN), G by quadrature
    G, Gq = EQUIP._slG, EQUIP._slGexact
    D1(f, x) = ForwardDiff.derivative(f, x)
    D2(f, x) = ForwardDiff.derivative(y -> ForwardDiff.derivative(f, y), x)
    ts = [range(-13.999, 3.499; length = 301); [-14 + 0.01i + s for i in (1, 700, 1500, 1749) for s in (-1e-9, 0.0, 1e-9)];
          [-14 + 0.01(i + 0.5) for i in (0, 900, 1749)]]
    rel(a, b) = abs(a / b - 1)
    @test maximum(t -> rel(G(exp(t)), Gq(exp(t))), ts) < 1e-12
    @test maximum(t -> rel(D1(G, exp(t)), D1(Gq, exp(t))), ts) < 1e-10
    @test maximum(t -> rel(D2(G, exp(t)), D2(Gq, exp(t))), ts) < 1e-8
    xp = exp(-14 + 0.01 * 900)
    @test rel(D2(G, xp * (1 - 1e-12)), D2(G, xp * (1 + 1e-12))) < 1e-8
    @test all(G(x) == Gq(x) for x in (5e-7, 34.0, 40.0)) && G(0.0) == Inf && isnan(G(NaN))
    @test !hasmethod(setindex!, Tuple{typeof(EQUIP._SL_TABLE.v),Any,Int})     # read-only
    # SIR's Sm, the macromolecular pool's saturation, Gaussian on resonance: the 1-ms block
    # inversion at T2m = 15 µs gives Dortch et al. 2018's 0.83; −ln Sm is the pulse's ∫ω1²dt
    # times π·g(0), so the composite 90x-180y-90x (twice the block's energy at its amplitude)
    # gives Sm², and B1 = 1.1, 1.21 times −ln Sm
    blk = blockpulse(180, 1e-3)
    cmp = RFPulse([90, 180, 90], [0, 90, 0], [0.5e-3, 1e-3, 0.5e-3])
    Sm = saturationefficiency(blk, 15e-6)
    @test Sm ≈ 0.83 atol = 0.005
    @test saturationefficiency(cmp, 15e-6) ≈ Sm^2 rtol = 1e-12
    @test log(saturationefficiency(blk, 15e-6; B1 = 1.1)) ≈ 1.21 * log(Sm) rtol = 1e-12
    @test saturationefficiency(blk, 12e-6; Δ = 2e3, lineshape = superlorentzian) ≈ exp(-π * superlorentzian(12e-6, 2e3) * π^2 / 1e-3)
    # saturationrate, W = π·ω1²·g, any lineshape; without RF on resonance, where the super-Lorentzian
    # is infinite (an MT-off image at offset 0), zero, not 0·∞ = NaN
    @test saturationrate(1500.0, gaussian, 12e-6, 2e3) == π * 1500.0^2 * gaussian(12e-6, 2e3)
    @test saturationrate(0.0, superlorentzian, 12e-6, 0.0) === 0.0 && isinf(saturationrate(1500.0, superlorentzian, 12e-6, 0.0))
    # its derivatives by ForwardDiff, nested as crlb's second order takes them: in ω1, 2π·ω1·g and
    # 2π·g, at ω1 = 0 too (W finite there, so the guard stays out of it); in T2 against central
    # differences; and the guard's case, no RF on resonance, with B1 and T2m as dual numbers
    # (ω1 = γ·B1·B1e, B1e = 0): its Hessian zero, not NaN
    g = gaussian(12e-6, 2e3)
    dW(x) = ForwardDiff.derivative(w -> saturationrate(w, gaussian, 12e-6, 2e3), x)
    d2W(x) = ForwardDiff.derivative(dW, x)
    @test dW(1500.0) ≈ 2π * 1500.0 * g && dW(0.0) == 0 && d2W(0.0) ≈ 2π * g && d2W(1500.0) ≈ 2π * g
    W2(t) = saturationrate(1500.0, superlorentzian, t, 2e3)
    @test ForwardDiff.derivative(W2, 12e-6) ≈ (W2(12e-6 + 1e-10) - W2(12e-6 - 1e-10)) / 2e-10 rtol = 1e-6
    @test ForwardDiff.hessian(x -> saturationrate(x[1] * 0.0, superlorentzian, x[2], 0.0), [1.0, 12e-6]) == zeros(2, 2)
    # in a model's Hessian (crlb's second order): QMTCW with an MT-off image on resonance, B1 and B0
    # free, every second derivative finite
    mcw = QMTCW(offset = [2e3, 0.0], B1cw = [4.0, 0.0])
    θcw = merge(nominal(mcw), (R1obs = 1.0,))
    @test all(isfinite, EQUIP.hessian(mcw, θcw, signal(mcw, θcw) .+ 1e-3; B1 = Free(), B0 = Free()))
    # SIR's Sf, the free pool's Mz after the pulse: a block on resonance, cos(B1·180°); off
    # resonance, the Rabi formula, (Δω² + ω1²·cos(ωτ))/ω²; the composite against a product of
    # matrix exponentials of the rotations' generators (dM/dt = M × Ω: clockwise), and its
    # tolerance of B1 errors
    for B1 in (0.8, 1.0, 1.15)
        @test inversionefficiency(blk; B1) ≈ cosd(180 * B1) atol = 1e-14
    end
    ω1, Δω = π / 1e-3, 2π * 150.0
    ω = hypot(ω1, Δω)
    @test inversionefficiency(blk; Δ = 150.0) ≈ (Δω^2 + ω1^2 * cos(ω * 1e-3)) / ω^2 rtol = 1e-12
    function viaexp(p; B1, Δ)
        M = [0.0, 0.0, 1.0]
        for k in eachindex(p.flip)
            w1, φ = B1 * deg2rad(p.flip[k]) / p.duration[k], deg2rad(p.phase[k])
            Ωx, Ωy, Ωz = w1 * cos(φ), w1 * sin(φ), 2π * Δ
            M = exp([0 Ωz -Ωy; -Ωz 0 Ωx; Ωy -Ωx 0] * p.duration[k]) * M
        end
        return M[3]
    end
    @test maximum(abs(inversionefficiency(cmp; B1, Δ) - viaexp(cmp; B1, Δ)) for B1 in 0.7:0.1:1.3 for Δ in (-200.0, 0.0, 90.0)) < 1e-13
    @test inversionefficiency(cmp) ≈ -1 && inversionefficiency(cmp; B1 = 0.9) < inversionefficiency(blk; B1 = 0.9) - 0.04
    # dual numbers (a fitted B1 or T2m), against central differences; nothing allocated
    @test ForwardDiff.derivative(b -> inversionefficiency(cmp; B1 = b), 0.9) ≈
          (inversionefficiency(cmp; B1 = 0.9 + 1e-6) - inversionefficiency(cmp; B1 = 0.9 - 1e-6)) / 2e-6 rtol = 1e-6
    @test ForwardDiff.derivative(t -> saturationefficiency(blk, t; Δ = 2e3, lineshape = superlorentzian), 12e-6) ≈
          (saturationefficiency(blk, 12e-6 + 1e-11; Δ = 2e3, lineshape = superlorentzian) -
           saturationefficiency(blk, 12e-6 - 1e-11; Δ = 2e3, lineshape = superlorentzian)) / 2e-11 rtol = 1e-5
    ieallocs(p, B1) = @allocated inversionefficiency(p; B1)
    slallocs(T2, Δ) = @allocated superlorentzian(T2, Δ)
    ieallocs(cmp, 0.9); slallocs(12e-6, 2e3)
    @test_noalloc ieallocs(cmp, 0.9) == 0
    @test_noalloc slallocs(12e-6, 2e3) == 0
    # type-stable in Float32, the pulse's Float64 included in its result's type (CONTRIBUTING.md,
    # Precision; a regression: Union{Float32, Float64})
    @test @inferred(inversionefficiency(cmp; B1 = 0.9f0)) isa Float64
    # the 7 T composite inversion pulse (Dortch et al., NeuroImage 2013): 64 equal segments, 5.5 ms
    # by default, as calcSm_compPulse.m lists them; Sf against the group's RotationMf.m (Shen &
    # Saunders' rotation matrix, J Magn Reson 96:381, turned clockwise) applied in time order, on
    # and off resonance, and not even in Δ, so the sense of rotation shows; the group's design
    # script, which multiplied R = R·R_k and so played the last segment first, gives EQUIP's Sf at
    # −Δ, the same as the segments reversed (docs/decisions.md, 2026-12-06); Sm as
    # calcSm_compPulse.m computes it; at B1 = 0.5 (7 T's, over most of the brain), where a block
    # leaves Mz at 0, a near-perfect inversion, and Sm 0.760 at the paper's T2m; not a pulse
    # QMTMAMT plays
    c7 = composite7tpulse()
    @test length(c7.flip) == 64 && sum(c7.duration) ≈ 5.5e-3 && all(==(5.5e-3 / 64), c7.duration)
    @test (c7.flip[1], c7.phase[1], c7.flip[64], c7.phase[64]) == (13.402, -164.4, 14.8433, 175.883)
    @test findall(<(0.1), c7.flip) == [18, 19, 49]
    function rotationmf(al, be, th)        # RotationMf.m as written: al the axis's tilt from the
        th = -th                           # xy plane, be its phase, th the angle; clockwise
        Sa, Sb, St, Ca, Cb, Ct = sin(al), sin(be), sin(th), cos(al), cos(be), cos(th)
        S2a, S2b, S2ts = sin(2al), sin(2be), sin(th / 2)^2
        return [Sb^2*Ct+Cb^2*(Ca^2+Sa^2*Ct)  -Sa*St+S2b*Ca^2*S2ts          Sb*Ca*St+Cb*S2a*S2ts
                Sa*St+S2b*Ca^2*S2ts           Cb^2*Ct+Sb^2*(Ca^2+Sa^2*Ct)  -Cb*Ca*St+Sb*S2a*S2ts
               -Sb*Ca*St+Cb*S2a*S2ts          Cb*Ca*St+Sb*S2a*S2ts          Sa^2+Ca^2*Ct]
    end
    function segmentrotation(p, k; B1, Δ)  # segment k's matrix, as the design script builds it
        ω1, τ = B1 * deg2rad(p.flip[k]) / p.duration[k], p.duration[k]
        return rotationmf(atan(2π * Δ, ω1), deg2rad(p.phase[k]), hypot(ω1, 2π * Δ) * τ)
    end
    function sfmatlab(p; B1, Δ)            # in time order: M = R_k·M
        M = [0.0, 0.0, 1.0]
        for k in eachindex(p.flip)
            M = segmentrotation(p, k; B1, Δ) * M
        end
        return M[3]
    end
    function sfscript(p; B1, Δ)            # as the design script: R = R·R_k, then R(3,3)
        R = [1.0 0 0; 0 1 0; 0 0 1]
        for k in eachindex(p.flip)
            R = R * segmentrotation(p, k; B1, Δ)
        end
        return R[3, 3]
    end
    grid7t = [(B1, Δ) for B1 in (0.4, 0.6, 0.8, 1.0, 1.2)
                      for Δ in (-300.0, -100.0, 0.0, 100.0, 300.0)]
    @test maximum(abs(inversionefficiency(c7; B1, Δ) - sfmatlab(c7; B1, Δ))
                  for (B1, Δ) in grid7t) < 1e-12
    @test abs(inversionefficiency(c7; Δ = 300.0) - inversionefficiency(c7; Δ = -300.0)) > 0.03
    c7reversed = RFPulse(reverse(c7.flip), reverse(c7.phase), 5.5e-3)
    @test maximum(abs(sfscript(c7; B1, Δ) - inversionefficiency(c7; B1, Δ = -Δ))
                  for (B1, Δ) in grid7t) < 1e-12
    @test maximum(abs(sfscript(c7; B1, Δ) - inversionefficiency(c7reversed; B1, Δ))
                  for (B1, Δ) in grid7t) < 1e-12
    tp = 5.5e-3 / 64
    w1 = deg2rad.(c7.flip) / tp
    @test saturationefficiency(c7, 10e-6) ≈
          cumprod(exp.(-π * w1 .^ 2 * gaussian(10e-6, 0.0) * tp))[end] rtol = 1e-12
    @test inversionefficiency(c7; B1 = 0.5) < -0.999
    @test abs(inversionefficiency(blk; B1 = 0.5)) < 1e-12
    @test saturationefficiency(c7, 10e-6; B1 = 0.5) ≈ 0.7604 rtol = 1e-4
    @test_throws ArgumentError QMTMAMT(offset = [2e3, 0.0], mtpulse = c7, mtflip = [500, 0],
                                       ts = 0.002, TR = 0.030, FA = 10)
    # the stock shapes (qMRLab's, from Bernstein et al. 2004): properties, not the formulas again.
    # The net flip angle is the one asked; on a 5-µs raster by default; the Gaussian truncated at
    # 60 dB (its first segment 1.0e-3 of its peak), or its spectrum's FWHM the `bw` asked (by a
    # direct Fourier sum, 500 Hz on a 5-Hz grid); the sinc's band tbw/T wide (4.5% narrower,
    # truncated; 1% with the Hann window), its negative lobes at 180° (tbw = 4: half the
    # segments); the Hann window zero at the ends
    function fwhm(p)
        t = ((1:length(p.flip)) .- 0.5) .* p.duration[1]
        a = p.flip .* cosd.(p.phase)
        f = range(-20e3, 20e3; length = 8001)
        S = [abs(sum(a .* cis.(-2π * fk .* t))) for fk in f]
        h = S .>= maximum(S) / 2
        return f[findlast(h)] - f[findfirst(h)]
    end
    # the shapes on a 5-µs raster (fine enough to see their ends); the defaults, 25 µs for the
    # Gaussian (an MT pulse) and 20 µs for the sinc (an excitation)
    pg = gaussianpulse(500, 12e-3; raster = 5e-6)
    @test length(pg.flip) == 2400 && length(gaussianpulse(500, 12e-3).flip) == 480 && length(sincpulse(1, 1e-3).flip) == 50
    @test sum(pg.flip .* cosd.(pg.phase)) ≈ 500 rtol = 1e-14
    @test pg.flip[1] / maximum(pg.flip) ≈ 1e-3 rtol = 0.01
    @test fwhm(gaussianpulse(500, 10e-3; bw = 500)) ≈ 500 atol = 5
    ps = sincpulse(90, 2e-3)
    @test fwhm(ps) ≈ 2000 rtol = 0.05
    @test fwhm(sincpulse(90, 2e-3; hann = true)) ≈ 2000 rtol = 0.02
    @test count(==(180), ps.phase) == length(ps.phase) ÷ 2
    @test sum(ps.flip .* cosd.(ps.phase)) ≈ 90 rtol = 1e-12
    @test gaussianpulse(500, 12e-3; hann = true, raster = 5e-6).flip[1] / maximum(pg.flip) < 1e-9
    @test length(gaussianpulse(500, 12e-3; raster = 50e-6).flip) == 240
    # a pulse's segments: one flip, phase and duration each; durations > 0; a number split evenly
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    @test occursin("phase (1)", msg(() -> RFPulse([90, 90], [0], [1e-3, 1e-3])))
    @test occursin("-0.001", msg(() -> blockpulse(180, -1e-3)))
    @test occursin("-0.001", msg(() -> gaussianpulse(500, -1e-3)))     # a stock shape's too
    @test RFPulse([90, 180, 90], [0, 90, 0], 3e-3).duration == fill(1e-3, 3)
    # SIR with its inversion pulse: Sm not a parameter but made from it, T2m, B1 and B0 in its
    # place; the same signal as Sm given that value, in both SIR models; without the pulse, the
    # models (and the type's parameters) as before; tissue presets still apply (their Sm unused)
    for M in (QMTSIR, QMTSIREqualR1)
        mp, m0 = M(TI = TI5, TD = TD5, pulse = blk), M(TI = TI5, TD = TD5)
        @test keys(parameters(mp)) == Tuple(Iterators.flatten(n === :Sm ? (:T2m, :B1, :B0) : (n,) for n in keys(parameters(m0))))
        θp = merge(nominal(mp, :SIR_WM_I), (B1 = 0.9, B0 = 60.0, T2m = 12e-6))
        θ0 = merge(nominal(m0, :SIR_WM_I), (Sm = saturationefficiency(blk, 12e-6; B1 = 0.9, Δ = 60.0),))
        @test signal(mp, θp) == signal(m0, θ0)
        @test :Sm in keys(parameters(M)) && !(:B1 in keys(parameters(M)))
    end
    # its errors by name: PSR's slope on B1 is its slope on Sm times dSm/dB1 (the chain rule; the
    # slope on Sm from the model without the pulse, dSm/dB1 by central differences)
    mp, m0 = QMTSIR(; SIR_5POINT..., pulse = blk), QMTSIR(; SIR_5POINT...)
    θp = nominal(mp, :SIR_WM_I)
    θ0 = merge(nominal(m0, :SIR_WM_I), (Sm = saturationefficiency(blk, 15e-6),))
    dSm = (saturationefficiency(blk, 15e-6; B1 = 1 + 1e-6) - saturationefficiency(blk, 15e-6; B1 = 1 - 1e-6)) / 2e-6
    @test leakage(mp, θp).absolute.B1.PSR ≈ leakage(m0, θ0).absolute.Sm.PSR * dSm rtol = 1e-6
    @test crlb(mp, θp; snr = 200, uncertain = (B1 = 0.05,)).sd.PSR > crlb(mp, θp; snr = 200).sd.PSR
    @test occursin("RFPulse(1 segment, 1.0 ms)", sprint(show, MIME"text/plain"(), mp))
    @test EQUIP._jsonvalue(blk) == Dict("flip" => [180.0], "phase" => [0.0], "duration" => [1e-3])
end

@testset "QMTYarnykh: the lab's MATLAB, brute force, limits, the two pulse forms, B1 and B0" begin
    m = QMTYarnykh(; SPGR_ACQ...)
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0)
    # the lab's yarnykh_pulseMT.m (A. Smith, 2013), run in GNU Octave 9 (2026-11-26) with the same
    # values (kab = kfm = 3, the excitation 10° in radians, as its code takes it; B1e as a column:
    # given as a row, its `ga.*B1e.^2` expands to a matrix and every offset takes B1e(1)), the
    # Gaussian lineshape for the macromolecular pool (the MATLAB's super-Lorentzian is a rectangle
    # rule, 1e-4 off); its γ is 42.58 MHz/T, so B1e scaled to give the same ω1
    matlab = [0.46211402574358929, 0.50211831922905914, 0.51687069041057643, 0.53534459786136468, 0.59401812191124237,
              0.70943232855283989, 0.27361348865082347, 0.34007194275486763, 0.36441653179065386, 0.38202376858950554,
              0.43851954163236384, 0.65700597281971629]
    mg = QMTYarnykh(; SPGR_ACQ..., B1e = SPGR_ACQ.B1e .* (42.58 / 42.577478518), lineshape = gaussian)
    @test signal(mg, θ)[1:12] ./ sind(10) ≈ matlab rtol = 1e-12
    # against the sequence played TR after TR to its steady state (test/setup.jl), the
    # super-Lorentzian, every image, the MT-off one too
    y = signal(m, θ)
    bf = [spgr_bruteforce(; offset = m.offset[j], B1e = m.B1e[j], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10.0,
                          lineshape = superlorentzian, θ...) for j in 1:13]
    @test y ≈ sind(10) .* bf rtol = 1e-12
    # ... and where TR and ts change between images (the free recoveries, made once and reused
    # while the timings are the same, made again where they change)
    mv = QMTYarnykh(; offset = [1e3, 4e3, 4e3, 16e3, 0.0], B1e = [4.0, 4.0, 8.0, 8.0, 0.0], tm = 0.012,
                    ts = [0.002, 0.002, 0.004, 0.004, 0.002], TR = [0.030, 0.050, 0.050, 0.030, 0.030], FA = 10)
    @test signal(mv, θ) ≈ sind(10) .* [spgr_bruteforce(; offset = mv.offset[j], B1e = mv.B1e[j], tm = 0.012, ts = mv.ts[j],
                                       TR = mv.TR[j], FA = 10.0, lineshape = superlorentzian, θ...) for j in 1:5] rtol = 1e-12
    # no macromolecular pool and no MT pulse: the Ernst equation, sin α·(1 − E1)/(1 − cos α·E1)
    E1 = exp(-1.2 * 0.030)
    @test signal(m, merge(θ, (PSR = 0.0,)))[13] ≈ sind(10) * (1 - E1) / (1 - cosd(10) * E1) rtol = 1e-13
    # the MT pulse as its shape and flip angle: a block of flip angle θ over tm has B1e = (θ/tm)/γ
    θmt = rad2deg(4.0 * 2π * 42.577478518 * 0.012)                    # the flip angle that gives B1e = 4 µT
    mp = QMTYarnykh(; offset = SPGR_ACQ.offset[1:6], mtpulse = blockpulse(θmt, 0.012), mtflip = θmt, ts = 0.002, TR = 0.030, FA = 10)
    @test mp.B1e ≈ fill(4.0, 6) && mp.tm == fill(0.012, 6) && signal(mp, θ) ≈ y[1:6]
    # ... and a shape: its B1e the root mean square of its amplitude, scaled by mtflip/its own net flip
    ps = RFPulse([10, 20, 30, 20, 10], [0, 0, 0, 0, 0], 0.010)
    ms = QMTYarnykh(; offset = [2e3], mtpulse = ps, mtflip = 450, ts = 0.002, TR = 0.030, FA = 10)
    @test ms.B1e[1] ≈ (450 / 90) * sqrt(sum(abs2, deg2rad.([10, 20, 30, 20, 10]) ./ 0.002) / 5) / (2π * 42.577478518)
    # B1 scales the excitation and the MT pulse; B0 moves every offset
    m11 = QMTYarnykh(; SPGR_ACQ..., B1e = 1.1 .* SPGR_ACQ.B1e, FA = 11)
    @test signal(m, merge(θ, (B1 = 1.1,))) ≈ signal(m11, θ) rtol = 1e-13
    mb0 = QMTYarnykh(; SPGR_ACQ..., offset = SPGR_ACQ.offset .- 150)
    @test signal(m, merge(θ, (B0 = 150.0,))) ≈ signal(mb0, θ) rtol = 1e-13
    # R1f tied to R1obs by default: the two pools' slower recovery rate is R1obs
    q = resolve(m, merge(nominal(m), (PSR = 0.15, kmf = 20.0, R1obs = 1.1)))
    kfm = q.kmf * q.PSR
    @test minimum(eigvals([q.R1f + kfm -q.kmf; -kfm q.R1m + q.kmf])) ≈ 1.1 rtol = 1e-13
    # the closed-form 2×2 exponential against LinearAlgebra's: real eigenvalues, complex ones,
    # nearly equal ones (the series), and its derivative (a dual number) against central differences
    for X in ([-3.0 2.0; 0.5 -40.0], [-1.0 -2.0; 3.0 -0.5], [-2.0 1e-5; 1e-5 -2.0 + 1e-6], [-25.0 0.0; 0.0 -25.0])
        @test EQUIP._exp2x2(SMatrix{2,2}(X)) ≈ exp(X) rtol = 1e-13
    end
    f(t) = EQUIP._exp2x2(SMatrix{2,2}([-3.0 2.0; 0.5 -40.0] * t))[1, 2]
    @test ForwardDiff.derivative(f, 0.03) ≈ (f(0.03 + 1e-7) - f(0.03 - 1e-7)) / 2e-7 rtol = 1e-7
    # the fit's derivatives against central differences (the super-Lorentzian's table among them)
    J = jacobian(m, θ)
    for (k, name) in enumerate((:PSR, :kmf, :T2f, :T2m, :M0f))
        h = 1e-6 * θ[name]
        up, dn = signal(m, merge(θ, NamedTuple{(name,)}((θ[name] + h,)))), signal(m, merge(θ, NamedTuple{(name,)}((θ[name] - h,))))
        @test J[:, k] ≈ (up .- dn) ./ 2h rtol = 1e-6
    end
    out = zeros(13); qθ = resolve(m, θ); signal!(out, m, qθ)
    @test_noalloc @allocated(signal!(out, m, qθ)) == 0
    # the acquisition's checks: one MT pulse form; one value or one per image; TR ≥ tm + ts
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    base = (offset = [1e3, 2e3], ts = 0.002, TR = 0.030, FA = 10)
    @test occursin("B1e", msg(() -> QMTYarnykh(; base...)))
    @test occursin("not both", msg(() -> QMTYarnykh(; base..., B1e = 4.0, tm = 0.012, mtpulse = blockpulse(500, 0.012), mtflip = 500)))
    @test occursin("mtflip", msg(() -> QMTYarnykh(; base..., mtpulse = blockpulse(500, 0.012))))
    @test occursin("B1e has 3", msg(() -> QMTYarnykh(; base..., B1e = [4.0, 4.0, 4.0], tm = 0.012)))
    @test occursin("TR = 0.01", msg(() -> QMTYarnykh(; base..., TR = 0.010, B1e = 4.0, tm = 0.012)))
end

@testset "QMTMAMT (MAMT): the Bloch equations by RK4, the CW and far-off-resonance limits, the pulse's two forms" begin
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 0.95, B0 = 30.0)
    off, b1e = [1e3, 2e3, 5e3, 1e3, 2e3, 5e3, 0.0], [fill(4.0, 3); fill(8.0, 3); 0.0]
    # Portnoy & Stanisz's Eqs. 1a-1d integrated by RK4 (test/setup.jl: no matrix exponential, the
    # steady state as the TR's fixed point) near resonance, where the free pool's rotation matters,
    # with B1 and B0 away from nominal: a block pulse, and a shape that is asymmetric with a
    # negative lobe (phase 180°), so the segments' order and sign count (played in reverse, the
    # signal changes by up to 13%; with the lobe made positive, up to 6 times, its sharp edge
    # broadening the pulse's spectrum). 3.6e-10 and 3.2e-10 measured, the largest of the images
    mb = QMTMAMT(offset = off, B1e = b1e, tm = 0.012, ts = 0.002, TR = 0.030, FA = 10, excitation = nothing)
    @test signal(mb, θ) ≈ mamt_rk4(mb, θ) rtol = 1e-9
    a = [range(0.2, 1.0; length = 12); 0.6; 0.4; 0.3; 0.2]
    shape = RFPulse(10 .* a, [fill(0, 12); fill(180, 4)], 0.010)
    ma = QMTMAMT(offset = off, mtpulse = shape, mtflip = b1e ./ EQUIP._b1eperdegree(shape, :QMTMAMT), excitation = nothing, ts = 0.002,
                 TR = 0.030, FA = 10)                       # the shape at B1e = b1e
    @test signal(ma, θ) ≈ mamt_rk4(ma, θ) rtol = 1e-9
    # the continuous-wave limit: a block filling TR (ts = 0), long against T1, at a small flip
    # angle, is Henkelman's steady state (QMTCW, its closed form checked against the
    # linear system), near resonance too: for CW the free pool's transverse steady state makes its
    # saturation exactly the Lorentzian rate, which the pulsed approximations take everywhere
    # (2e-13 measured)
    o, b = [200.0, 1e3, 2e3, 5e3, 0.0], [2.0, 2.0, 4.0, 4.0, 0.0]
    mcw = QMTMAMT(offset = o, B1e = b, tm = 20.0, ts = 0.0, TR = 20.0, FA = 1, excitation = nothing)
    @test signal(mcw, θ) ./ sind(0.95) ≈ signal(QMTCW(offset = o, B1cw = b), θ) rtol = 1e-11
    # far from resonance, Yarnykh's model (the free pool's saturation as a rate, right where the
    # offset is large against ω1 and 1/T2f): above MAMT by a difference second order in ω1/Δω,
    # quadrupled when the offset halves (3.99 and 3.94 measured), under 3e-4 at 100 kHz
    d(o) = (acq = (offset = [o, o], B1e = [4.0, 8.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10);
            signal(QMTYarnykh(; acq...), θ) ./ signal(QMTMAMT(; acq..., excitation = nothing), θ) .- 1)
    @test all(0 .< d(100e3) .< 3e-4)
    @test d(50e3) ./ d(100e3) ≈ [4, 4] rtol = 0.03
    # the images without the MT pulse: Yarnykh's (the two pools' SPGR steady state, which the
    # sequence played TR by TR checks), at several flip angles and TRs (VFA images in one acquisition)
    v = (offset = [2e3, 0, 0, 0], B1e = [6.0, 0, 0, 0], tm = 0.012, ts = 0.002, TR = [0.030, 0.030, 0.015, 0.015], FA = [10, 10, 3, 20])
    @test signal(QMTMAMT(; v..., excitation = nothing), θ)[2:4] ≈ signal(QMTYarnykh(; v...), θ)[2:4] rtol = 1e-13
    # the MT pulse as its shape and flip angle (`mtpulse`, `mtflip`): played as given, scaled by
    # mtflip over its net flip angle (the negative lobe subtracted), so at twice its net flip, its
    # power-equivalent amplitude is twice its own root-mean-square amplitude, √(mean ω1ₖ²) with
    # ω1ₖ = αₖ/τₖ (the shape played as it is: the RK4 test above)
    net = 10 * (sum(a[1:12]) - sum(a[13:16]))
    ω1rms = sqrt(sum(abs2, deg2rad.(10 .* a) ./ (0.010 / 16)) / 16)
    mp = QMTMAMT(offset = off[1:3], mtpulse = shape, mtflip = 2 * net, ts = 0.002, TR = 0.030, FA = 10, excitation = nothing)
    @test mp.B1e ≈ fill(2 * ω1rms / (2π * 42.577478518), 3) rtol = 1e-13
    @test mp.tm ≈ fill(0.010, 3) rtol = 1e-14            # its duration (the segments' sum)
    @test mp.mtpulse === shape                           # the shape played, as given
    # the fit's derivatives (dual numbers through the 5×5 exponentials) against central
    # differences, B1 and B0 freed too (B0 through the rotation's Δω); steps of 1e-4 of each value,
    # since the exponentials' rounding (2.5e-13 at 100 kHz, against BigFloat) swamps smaller ones'
    # differences (1e-6 gave up to 1e-5); 2e-7 measured
    m = QMTMAMT(; SPGR_ACQ..., excitation = nothing)
    J = jacobian(m, θ; B1 = Free(), B0 = Free())
    for (k, name) in enumerate((:PSR, :kmf, :T2f, :T2m, :M0f, :B1, :B0))
        h = 1e-4 * θ[name]
        up, dn = signal(m, merge(θ, NamedTuple{(name,)}((θ[name] + h,)))), signal(m, merge(θ, NamedTuple{(name,)}((θ[name] - h,))))
        @test J[:, k] ≈ (up .- dn) ./ 2h rtol = 1e-6
    end
    # the shape's checks (the pulse forms' own are _interleavedacquisition's, tested with
    # QMTYarnykh): one per error path
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    base = (offset = [1e3, 0.0], mtflip = [500, 0], ts = 0.002, TR = 0.030, FA = 10)
    @test occursin("equal duration", msg(() -> QMTMAMT(; base..., mtpulse = RFPulse([10, 20], [0, 0], [1e-3, 2e-3]))))
    @test occursin("phases", msg(() -> QMTMAMT(; base..., mtpulse = RFPulse([10, 20], [0, 90], 2e-3))))
end

@testset "QMTMAMT's played excitation and its two RF solvers (segments, ODE): against RK4, each other, the limits" begin
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 0.95, B0 = 30.0)
    # Graham's spectral rate (rf.jl): a long block's is its CW rate, π·ω1²·g(Δ), the spectrum
    # narrow against the lineshape (a 50-ms block, the Gaussian at T2 = 12 µs, 5 kHz off); a
    # lineshape broad against the spectrum gives π·g(0)·∫ω1²dt/T (Parseval), which is
    # saturationefficiency's exponent (its own code: SIR's Sm)
    blk = blockpulse(90, 50e-3)
    ω1 = deg2rad(90) / 50e-3
    @test EQUIP._grahamrate(EQUIP._PowerSpectrum(blk), gaussian, 12e-6, 5e3) ≈ π * ω1^2 * gaussian(12e-6, 5e3) rtol = 1e-3
    sp = sincpulse(10, 1e-3; tbw = 4, hann = true)
    @test EQUIP._grahamrate(EQUIP._PowerSpectrum(sp), gaussian, 1e-7, 0.0) * 1e-3 ≈
          -log(saturationefficiency(sp, 1e-7; lineshape = gaussian)) rtol = 1e-3   # 9.8e-5 measured: the held
    # segments' power past the grid's ±101 kHz (their spectral copies); the CW limit's, 1.8e-4
    # its table (a Chebyshev series in log T2m and the offset, rf.jl): within the sum's own
    # accuracy inside its range (1.6e-6 measured; the sum within 1e-6 of a grid 8× finer), the sum
    # itself outside; its derivative in T2m (dual numbers through the polynomial) as the sum's
    gt = EQUIP._GrahamTable(EQUIP._PowerSpectrum(sincpulse(1, 1e-3; tbw = 4, hann = true)), superlorentzian)
    for t2 in (1.5e-6, 12e-6, 49e-6), Δ in (-470.0, 0.0, 260.0)
        @test gt(t2, Δ) ≈ EQUIP._grahamrate(gt.sp, superlorentzian, t2, Δ) rtol = 3e-6
    end
    @test gt(60e-6, 0.0) == EQUIP._grahamrate(gt.sp, superlorentzian, 60e-6, 0.0)
    @test gt(12e-6, 700.0) == EQUIP._grahamrate(gt.sp, superlorentzian, 12e-6, 700.0)
    @test ForwardDiff.derivative(t -> gt(t, -30.0), 12e-6) ≈ ForwardDiff.derivative(t -> EQUIP._grahamrate(gt.sp, superlorentzian, t, -30.0), 12e-6) rtol = 1e-5
    # an offset on the spectrum's grid, ±(k + ½)·h (h = 62.5 Hz for this 1-ms pulse), puts the
    # super-Lorentzian's singularity on a grid point: the integrand's limit there, 0, not rounding
    # times ∞ (the rate was −Inf, its derivative NaN); the rate as 1e-9 Hz away, its derivatives
    # finite; outside the table's ±500 Hz, a model's signal at such a B0
    for Δ in (-531.25, 31.25)
        @test -Δ in gt.sp.f
        rate(d) = EQUIP._grahamrate(gt.sp, superlorentzian, 12e-6, d)
        @test rate(Δ) ≈ rate(Δ + 1e-9) rtol = 1e-12
        @test isfinite(ForwardDiff.derivative(rate, Δ))
        @test isfinite(ForwardDiff.derivative(t -> EQUIP._grahamrate(gt.sp, superlorentzian, t, Δ), 12e-6))
    end
    # a pulse's map from a spoiled state (blochmcconnell.jl) by its two numerical methods, the segments'
    # exponentials and the ODE solver: a 12-ms block MT pulse at 6 µT, 5 kHz (one segment, so the
    # solver interpolates nothing); the 4×3 maps agree to the solver's tolerance
    r = (R2f = 25.0, R1f = 1.2, kfm = 3.0, kmf = 20.0, R1m = 1.0, PSR = 0.15)
    ω1e, gm = 2π * 42.577478518 * 6.0, superlorentzian(12e-6, 5e3)
    Gs = EQUIP._playedpulse(Val(:piecewise), 0.0, k -> ω1e, w -> π * w^2 * gm, 1, 0.012, 2π * 5e3, r)
    Go = EQUIP._playedpulse(Val(:continuous), 1e-12, k -> ω1e, w -> π * w^2 * gm, 1, 0.012, 2π * 5e3, r)
    @test Go ≈ Gs atol = 1e-10
    # a symmetric pulse's map built from the middle out (each mirror pair of segments sharing its
    # exponential) against the plain product of its segments in order, an even and an odd number
    # (a Gaussian at 5 kHz); the stock pulses' samples exactly symmetric, so they take it; a pulse
    # that is not symmetric takes the plain product
    for K in (64, 65)
        p = gaussianpulse(500, 0.012; raster = 0.012 / K)
        @test EQUIP._symmetricpulse(p) && p.flip == reverse(p.flip)
        amp = k -> ω1e * p.flip[k] / sqrt(sum(abs2, p.flip) / K)
        Gm = EQUIP._playedpulse(Val(:piecewise), 0.0, amp, w -> π * w^2 * gm, K, 0.012 / K, 2π * 5e3, r, true)
        Gp = EQUIP._playedpulse(Val(:piecewise), 0.0, amp, w -> π * w^2 * gm, K, 0.012 / K, 2π * 5e3, r, false)
        @test Gm ≈ Gp rtol = 1e-13
    end
    @test EQUIP._symmetricpulse(sincpulse(1, 1e-3; tbw = 4, hann = true))
    @test !EQUIP._symmetricpulse(RFPulse([1.0, 2.0, 3.0], zeros(3), 1e-3))
    # a segment's exponential on the pair (4×4 block, vector) against StaticArrays' exp of the 5×5
    # [A b; 0 0], at a norm in each Padé degree (3, 5, 7, 9, 13) and with squarings (45: three),
    # a generator's shape (the precession dominant); and a derivative through it
    H0 = EQUIP._blochmcconnell(1500.0, 0.0, 2π * 5e3, 50.0, r)
    toH(G) = vcat(hcat(G.E, G.c), SMatrix{1,5}(0.0, 0, 0, 0, 1))
    for n in (0.005, 0.1, 0.6, 1.5, 3.0, 45.0)
        H = H0 * (n / maximum(sum(abs.(H0); dims = Val(1))))
        @test toH(EQUIP._expaffine(H[SOneTo(4), SOneTo(4)], H[SOneTo(4), 5])) ≈ exp(H) rtol = 1e-14
    end
    dexp(e) = ForwardDiff.derivative(x -> e(EQUIP._blochmcconnell(1500.0, 0.0, 2π * 5e3, x, r) * 25e-6), 50.0)
    @test dexp(H -> toH(EQUIP._expaffine(H[SOneTo(4), SOneTo(4)], H[SOneTo(4), 5]))) ≈ dexp(exp) rtol = 1e-12
    # a generator that is not finite (an MT pulse exactly on resonance) gives NaN, not an error, in
    # the generator's own type: a Float32 stays a Float32, a dual a dual
    Hinf = EQUIP._blochmcconnell(1500.0, 0.0, 0.0, Inf, r)             # W = π·ω1²·g(0), infinite
    Ainf, binf = Hinf[SOneTo(4), SOneTo(4)], Hinf[SOneTo(4), 5]
    for T in (Float64, Float32)
        Ginf = @inferred EQUIP._expaffine(T.(Ainf), T.(binf))
        @test Ginf isa EQUIP._Affine{4,T} && all(isnan, Ginf.E) && all(isnan, Ginf.c)
    end
    Gdual = EQUIP._expaffine(ForwardDiff.Dual.(Ainf, 1.0), binf)
    @test eltype(Gdual.c) <: ForwardDiff.Dual && all(isnan, ForwardDiff.value.(Gdual.c))
    # the model by either method against RK4 (test/setup.jl: its own integrator, the excitation
    # held segment by segment at the rate QMTMAMT uses), a block excitation (200 µs) and a block MT
    # pulse, near resonance, B1 and B0 away from nominal, the MT pulse off in image 4 (2.2e-10 and
    # 1.7e-11 apart measured)
    acq = (offset = [1e3, 2e3, 5e3, 0.0], B1e = [6.0, 6.0, 6.0, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
    ex = blockpulse(1, 200e-6)
    mx = QMTMAMT(; acq..., excitation = ex)                                 # the segments
    mo = QMTMAMT(; acq..., excitation = ex, rf = :continuous, tol = 1e-12)   # the ODE
    W = mx.graham(θ.T2m, -θ.B0)                                            # the model's rate (its table)
    @test signal(mx, θ) ≈ mamt_rk4(mx, θ; excitation = ex, Wexc = W) rtol = 1e-8
    @test signal(mo, θ) ≈ signal(mx, θ) rtol = 1e-9
    # a B0 on the excitation's spectral grid (200 µs: h = 312.5 Hz) and outside Graham's table, so
    # the rate is the sum, with the singularity on a grid point (rf.jl, `_grahamrate`): the signal
    # as the mean of B0 ± 1e-9 Hz (8e-14 measured; NaN before)
    @test 781.25 in mx.graham.sp.f
    atB0(B0) = signal(mx, merge(θ, (B0 = B0,)))
    @test atB0(781.25) ≈ (atB0(781.25 - 1e-9) + atB0(781.25 + 1e-9)) / 2 rtol = 1e-12
    # the default sinc: the segments merge its 5-µs samples to 20 µs (their mean), the ODE
    # interpolates between the samples (1.75e-6 apart measured at 10°, 7.6e-6 at 30°; unmerged,
    # 9.9e-8; the ODE's own error at its default tolerance, 1e-10, about 2e-9)
    @test signal(QMTMAMT(; acq...), θ) ≈ signal(QMTMAMT(; acq..., rf = :continuous, tol = 1e-12), θ) rtol = 1e-5
    # the limit of a short excitation, no macromolecular pool: the Ernst equation, the difference
    # the free pool's relaxation during the pulse, so proportional to its duration (about
    # −R2f·Te/2 to first order: −2.05e-5 measured for 2 µs, against −2.5e-5)
    θ0 = merge(θ, (PSR = 0.0,))
    E1, α = exp(-1.2 * 0.030), deg2rad(0.95 * 10)
    ernst = sin(α) * (1 - E1) / (1 - cos(α) * E1)
    d(Te) = signal(QMTMAMT(; acq..., excitation = blockpulse(1, Te)), θ0)[4] / ernst - 1
    d2, d1 = d(2e-6), d(1e-6)
    @test d2 / d1 ≈ 2 rtol = 1e-3
    @test -2.5e-5 < d2 < -1.5e-5
    # the default excitation (a 1-ms Hann-windowed sinc) against the instant one (the free pool's
    # alone): lower, most where there is no MT pulse, the excitation's own saturation of the
    # macromolecular pool (1.2 to 2.4% measured)
    rr = signal(QMTMAMT(; acq...), θ) ./ signal(QMTMAMT(; acq..., excitation = nothing), θ) .- 1
    @test all(-0.03 .< rr .< -0.01) && rr[4] == minimum(rr)
    # the excitation instantaneous (`instant = true`): the free pool rotated, the macromolecular
    # pool saturated by the excitation's integrated rate. No macromolecular pool: the free pool's
    # instant excitation exactly. A block shortening at its flip angle: the played excitation
    # converges to it, to first order in its duration (relaxation and exchange during it; −1.1e-4
    # and −5.7e-5 measured at 10 and 5 µs). The default sinc: what is left is the free pool's
    # relaxation during the pulse, nearly the same in every image (−1.19 to −1.22% measured), which
    # M0f takes; against the free pool's instant excitation, −1.25 to −2.40%
    # (to rounding: Sm multiplies a macromolecular pool that is exactly zero, but the 2×2 solve's
    # common factor, 1 − P₂₂, which Sm enters, cancels only to the last bit)
    @test signal(QMTMAMT(; acq..., instant = true), θ0) ≈ signal(QMTMAMT(; acq..., excitation = nothing), θ0) rtol = 1e-14
    dshort(Te) = signal(QMTMAMT(; acq..., excitation = blockpulse(1, Te)), θ) ./ signal(QMTMAMT(; acq..., excitation = blockpulse(1, Te), instant = true), θ) .- 1
    d10, d5 = dshort(10e-6), dshort(5e-6)
    @test d10 ./ d5 ≈ fill(2, 4) rtol = 1e-2
    @test all(abs.(d10) .< 2e-4)
    yp = signal(QMTMAMT(; acq...), θ)
    ri, rn = yp ./ signal(QMTMAMT(; acq..., instant = true), θ) .- 1, yp ./ signal(QMTMAMT(; acq..., excitation = nothing), θ) .- 1
    @test maximum(ri) - minimum(ri) < 1e-3 && maximum(rn) - minimum(rn) > 5e-3
    # images at two flip angles: each its own excitation (images at one share it)
    mv = QMTMAMT(; acq..., FA = [10, 10, 15, 15], excitation = ex)
    @test signal(mv, θ)[3:4] == signal(QMTMAMT(; acq..., FA = 15, excitation = ex), θ)[3:4]
    # the fit's derivatives against central differences, steps of 1e-4 of each value: through the
    # segments' exponentials and Graham's rate (B1 and B0 free: B0 in both), through the ODE
    # solver (dual numbers in its state), and through the instantaneous excitation's saturation
    for (m, names, tol) in ((mx, (:PSR, :kmf, :T2f, :T2m, :M0f, :B1, :B0), 1e-6), (mo, (:PSR, :kmf, :T2f, :T2m, :M0f), 1e-5),
                            (QMTMAMT(; acq..., instant = true), (:PSR, :kmf, :T2f, :T2m, :M0f, :B1, :B0), 1e-6))
        J = :B1 in names ? jacobian(m, θ; B1 = Free(), B0 = Free()) : jacobian(m, θ)
        for (k, name) in enumerate(names)
            h = 1e-4 * θ[name]
            up, dn = signal(m, merge(θ, NamedTuple{(name,)}((θ[name] + h,)))), signal(m, merge(θ, NamedTuple{(name,)}((θ[name] - h,))))
            @test J[:, k] ≈ (up .- dn) ./ 2h rtol = tol
        end
    end
    # the error paths: an rf that is not one (the message names it); rf shown by name; TR holds the
    # excitation too, the keyword constructor's check and the protocol search's rule
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    @test occursin("got :ode", msg(() -> QMTMAMT(; acq..., rf = :ode)))
    @test occursin("rf = :continuous", sprint(show, MIME"text/plain"(), mo)) && EQUIP._jsonvalue(mo.rf) == "continuous"
    @test occursin("Te + tm + ts", msg(() -> QMTMAMT(; acq..., excitation = blockpulse(10, 16.2e-3))))
    @test EQUIP._acquisitionviolation(QMTMAMT(acq.offset, acq.B1e, fill(0.012, 4), fill(0.002, 4), fill(0.0135, 4), fill(10.0, 4),
                                              mx.mtpulse, mx.lineshape, ex, mx.graham, Val(:piecewise), 1e-10)) ≈ 4 * 0.0007
end

@testset "mamtsegments: the MT pulse's coarsest safe segments; an MT pulse on resonance" begin
    # the choice checked independently: the signals of tissues it never saw (drawn at random,
    # B0 within the ±200 Hz assumed) within `tol` of the fine pulse's, with far fewer segments
    acq = (offset = [2e3, 8e3, 0.0], mtflip = [500, 500, 0], ts = 0.002, TR = 0.030, FA = 10)
    fine = QMTMAMT(; acq..., mtpulse = gaussianpulse(500, 12e-3; raster = 10e-6))   # 1200 segments
    m = mamtsegments(fine)
    @test length(m.mtpulse.flip) < length(fine.mtpulse.flip) / 5
    rng = Xoshiro(5)
    u(a, b) = a + (b - a) * rand(rng)
    e = maximum(1:40) do _
        θ = merge(nominal(fine), (PSR = u(0.05, 0.25), kmf = u(10, 40), T2f = u(0.02, 0.08), T2m = 1e-6 * u(8, 16), M0f = 1.0,
                                  R1obs = u(0.6, 1.4), B1 = u(0.8, 1.2), B0 = u(-200, 200)))
        norm(signal(m, θ) .- signal(fine, θ))
    end
    @test e <= 1e-4
    # and within tol of the continuous solution (the Bloch–McConnell equations integrated through
    # the pulse as given, not played segment by segment), the reference's own error a thousandth
    # of tol
    mc = QMTMAMT(; acq..., mtpulse = fine.mtpulse, rf = :continuous)
    ec = maximum(1:5) do _
        θ = merge(nominal(fine), (PSR = u(0.05, 0.25), kmf = u(10, 40), T2f = u(0.02, 0.08), T2m = 1e-6 * u(8, 16), M0f = 1.0,
                                  R1obs = u(0.6, 1.4), B1 = u(0.8, 1.2), B0 = u(-200, 200)))
        norm(signal(m, θ) .- signal(mc, θ))
    end
    @test ec <= 1e-4
    # the averaging keeps the pulse's area (each image's flip angle) and its symmetry; the given
    # count returns the pulse itself
    p = fine.mtpulse
    q = EQUIP._resegmented(p, 37)
    @test sum(q.flip .* cosd.(q.phase)) ≈ sum(p.flip .* cosd.(p.phase)) rtol = 1e-12
    @test EQUIP._symmetricpulse(q) && sum(q.duration) ≈ sum(p.duration)
    @test EQUIP._resegmented(p, length(p.flip)) === p
    @test_throws "rf = :piecewise" mamtsegments(QMTMAMT(; acq..., mtpulse = p, rf = :continuous))
    # Regression: an MT pulse exactly on resonance (a voxel's B0 at its offset) made the
    # super-Lorentzian, and so the macromolecular pool's rate, infinite, and the exponential's
    # scaling threw, stopping the whole dataset's fit; now that voxel fails alone
    mb = QMTMAMT(; offset = [150.0, 2e3, 0.0], B1e = [5.0, 5.0, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
    θb = merge(nominal(mb), (R1obs = 1.0, B1 = 1.0))
    b0 = [0.0, 150.0, 20.0]
    Y = reduce(vcat, [signal(mb, merge(θb, (B0 = i == 2 ? 0.0 : b0[i],)))' for i in 1:3])
    r = fit(mb, Y; R1obs = fill(1.0, 3), B1 = fill(1.0, 3), B0 = b0)
    @test !isconverged(r)[2] && isconverged(r)[1] && isconverged(r)[3]
    @test r.params.PSR[[1, 3]] ≈ [θb.PSR, θb.PSR] rtol = 1e-6
end

@testset "QMTSledPike: the free pool's rotation, the rectangular pulse, against QMTMAMT" begin
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 0.95, B0 = 30.0)
    # the rectangular pulse's duration, the FWHM of ω1²: the truncated Gaussian's, σ = T/7.434, is
    # 2σ·√(ln 2) (2.3e-6 apart at 5-µs samples, measured; 5.6e-5 at the default 25 µs); a block's,
    # its duration
    gp = gaussianpulse(500, 12e-3)
    @test EQUIP._fwhmfraction(gaussianpulse(500, 12e-3; raster = 5e-6)) ≈ 2sqrt(log(2)) / 7.434 rtol = 1e-5
    @test EQUIP._fwhmfraction(blockpulse(90, 1e-3)) == 1
    # one pool (PSR = 0) and T2f → ∞: Sf is the free pool's rotation alone, inversionefficiency's (its
    # own code: Rodrigues' rotation a segment), at the pulse's centre, the steady state written by
    # hand: z = cos α·z decays over t1 (to the centre), times Sf, decays over t2 (to the
    # excitation); 1.6e-9 measured (T2f 1e6 s, not infinite)
    acq = (offset = [2e3, 5e3, 0.0], mtpulse = gp, mtflip = [500, 800, 0], ts = 0.002, TR = 0.030, FA = 10)
    y = signal(QMTSledPike(; acq..., excitation = nothing), merge(θ, (PSR = 0.0, T2f = 1e6)))
    for j in 1:3
        Sf = j == 3 ? 1.0 : inversionefficiency(RFPulse(gp.flip .* (acq.mtflip[j] / sum(gp.flip)), gp.phase, gp.duration); B1 = 0.95, Δ = 30.0 - acq.offset[j])
        α, E1, E2 = deg2rad(0.95 * 10), exp(-1.2 * (0.030 - 0.012 - 0.002 + 0.006)), exp(-1.2 * (0.006 + 0.002))
        @test y[j] ≈ sin(α) * (E2 * Sf * (1 - E1) + 1 - E2) / (1 - E2 * Sf * E1 * cos(α)) rtol = 1e-8
    end
    # against QMTMAMT (the free pool through the pulse exactly), the excitation instantaneous in
    # both: close far from resonance, apart near it, as Portnoy & Stanisz found (block, measured:
    # −0.75%, −0.24%, −0.03% at 1, 2, 5 kHz, under 6e-5 beyond; the Gaussian −0.40% at 1 kHz, under
    # 0.05% from 2 kHz)
    acqb = (offset = [1e3, 2e3, 5e3, 10e3, 20e3, 0.0], B1e = [6, 6, 6, 6, 6, 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
    r = signal(QMTSledPike(; acqb...), θ) ./ signal(QMTMAMT(; acqb..., instant = true), θ) .- 1
    @test -0.01 < r[1] < -0.005 && all(abs.(r[3:5]) .< 5e-4) && abs(r[6]) < 1e-12
    # Sf's tables (a shaped MT pulse: per image, in log T2f, B1 and B0): against Sf from the pulse's
    # samples (the same model, its tables marked unusable), within the tables' check (2e-5 measured
    # at 1 kHz, 6e-8 from 5 kHz); an image changed after the model was made (as the protocol search
    # does, without the keyword constructor) takes Sf from the samples, exactly; a block pulse has none
    θs = merge(θ, (T2f = 0.05, B1 = 0.9, B0 = 120.0))
    acqt = merge(acq, (offset = [1e3, 5e3, 0.0],))
    mt = QMTSledPike(; acqt...)
    @test mt.sf[1].ok && mt.sf[2].ok && !mt.sf[3].ok
    @test signal(mt, θs) ≈ signal(QMTSledPike(; acqt..., tables = false), θs) rtol = 1e-4   # tables = false: from the samples
    @test !any(t -> t.ok, QMTSledPike(; acqt..., tables = false).sf.t)
    moved = QMTSledPike([1.5e3, 5e3, 0.0], mt.B1e, mt.tm, mt.ts, mt.TR, mt.FA, mt.mtpulse, mt.lineshape, mt.excitation, mt.graham, mt.τfrac, mt.sf)
    @test signal(moved, θs)[1] == signal(QMTSledPike(; acqt..., offset = [1.5e3, 5e3, 0.0], tables = false), θs)[1]
    # a Float32 fit's model finds the tables built in Float64, though its acquisition is converted
    # (tm 0.012 to Float32(0.012), B1e from `mtflip` likewise): with the tables' series replaced by
    # Sf = 0, its signals are the Float64 model's, not those of Sf from the samples
    zerotables = [EQUIP._SfTable(t.offset, t.B1e, t.tm, t.ok, zero(t.c)) for t in mt.sf.t]
    zeroed = QMTSledPike(mt.offset, mt.B1e, mt.tm, mt.ts, mt.TR, mt.FA, mt.mtpulse, mt.lineshape,
                         mt.excitation, mt.graham, mt.τfrac, EQUIP._SfTables(zerotables))
    m32, θs32 = EQUIP._with_precision(zeroed, Float32), map(Float32, θs)
    @test signal(m32, θs32) ≈ signal(zeroed, θs) rtol = 1e-5
    @test !QMTSledPike(; acqb...).sf[1].ok
    # a table that fails its check (a block's Sf oscillates with B1 and B0 past any degree; as 16
    # samples, it is tabulated) is said when the model is made, naming the image
    @test_logs (:warn, r"image\(s\) 1 did not pass") QMTSledPike(offset = [2e3, 0.0], mtpulse = RFPulse(fill(30.0, 16), zeros(16), 4e-3),
                                                                 mtflip = [500, 0], ts = 0.002, TR = 0.030, FA = 10)
    # the fit's derivatives against central differences (steps of 1e-4 of each value), B1 and B0
    # freed too (through Sf's tables, the rectangular pulse and the excitation's saturation)
    ms = QMTSledPike(; acq...)
    J = jacobian(ms, θ; B1 = Free(), B0 = Free())
    for (k, name) in enumerate((:PSR, :kmf, :T2f, :T2m, :M0f, :B1, :B0))
        h = 1e-4 * θ[name]
        up, dn = signal(ms, merge(θ, NamedTuple{(name,)}((θ[name] + h,)))), signal(ms, merge(θ, NamedTuple{(name,)}((θ[name] - h,))))
        @test J[:, k] ≈ (up .- dn) ./ 2h rtol = 1e-6
    end
end

@testset "QMTCW and QMTRamani: Henkelman's closed form, the Bloch steady state, the CWPE" begin
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.0, B1 = 0.95, B0 = 30.0)
    off, b1 = [0.5e3, 1e3, 2e3, 4e3, 8e3, 16e3, 0.0], [fill(2.0, 6); 0.0]
    mc = QMTCW(offset = off, B1cw = b1)
    # The model is Henkelman et al. 1993's closed form; against the two-pool steady state as the
    # linear system it solves, (W − A)·Mss = R1·M0, solved by LinearAlgebra (kfm = kmf·PSR; the
    # irradiation scaled by B1, the offsets moved by B0)
    function steadystate(o, b)
        b == 0 && return 1.0
        ω1² = (2π * 42.577478518 * 0.95 * b)^2
        Δ = o - 30.0
        Wf, Wm = π * ω1² * lorentzian(0.04, Δ), π * ω1² * superlorentzian(12e-6, Δ)
        A = [-(1.2 + 20.0 * 0.15) 20.0; 20.0 * 0.15 -(1.0 + 20.0)]
        return ((Diagonal([Wf, Wm]) - A) \ [1.2, 1.0 * 0.15])[1]
    end
    @test signal(mc, θ) ≈ steadystate.(off, b1) rtol = 1e-12
    # MTR predicted, against the image without irradiation (Mzf/M0f = 1): 1 − Mzf, from the same
    # independent steady state
    @test mtr(signal(mc, θ); reference = 7)[1:6] ≈ 1 .- steadystate.(off[1:6], b1[1:6]) rtol = 1e-12
    # the free pool alone (PSR = 0): the Bloch equations' steady state under CW irradiation,
    # Mz/M0 = (1 + (ΔωT2)²)/(1 + (ΔωT2)² + ω1²·T1·T2)
    ω1², Δω = (2π * 42.577478518 * 0.95 * 2.0)^2, 2π * (1e3 - 30.0)
    @test signal(mc, merge(θ, (PSR = 0.0,)))[2] ≈ (1 + (Δω * 0.04)^2) / (1 + (Δω * 0.04)^2 + ω1² * 0.04 / 1.2) rtol = 1e-12
    # Ramani's: Henkelman's steady state at the continuous-wave power equivalent, ω1² = (tm/TR)·ω1e²
    # (the MT pulse's power over TR), its acquisition QMTYarnykh's; ts and FA not used
    mr = QMTRamani(; SPGR_ACQ...)
    s = sqrt(SPGR_ACQ.tm / SPGR_ACQ.TR)
    @test signal(mr, θ) ≈ signal(QMTCW(offset = SPGR_ACQ.offset, B1cw = s .* SPGR_ACQ.B1e), θ) rtol = 1e-14
    @test signal(QMTRamani(; SPGR_ACQ..., FA = 30, ts = 0.004), θ) == signal(mr, θ)
    # the family's parameters: Henkelman's, which the pulsed models take
    @test parameters(QMTYarnykh) == parameters(QMTRamani) == parameters(QMTCW)
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    @test occursin("QMTRamani: TR", msg(() -> QMTRamani(; SPGR_ACQ..., TR = 0.010)))
    # an MT pulse's shape with no net flip angle (a 1-1̄ binomial; in floating point its sum is
    # 1e-14°, not 0, which had passed and given a B1e 10¹⁶ too large) is refused, the message
    # naming the model it was given to
    @test occursin("QMTRamani: the MT pulse", msg(() -> QMTRamani(offset = [1e3, 0], ts = 0.002, TR = 0.030,
        FA = 10, mtpulse = RFPulse([90, 90], [0, 180], 1e-3), mtflip = [600, 0])))
    # QMTCW (`@kwdef`): its lengths checked where every signal, fit and crlb starts (`nobs`)
    @test occursin("B1cw has 2", msg(() -> nobs(QMTCW(offset = [1e3, 2e3, 0.0], B1cw = [1.0, 2.0]))))
    @test QMTCW(offset = [1e3, 2e3, 0.0], B1cw = 2).B1cw == [2, 2, 2]
    # the pulsed models keep their acquisition as given, integers here (TR too: QMTMAMT's
    # excitation time in TR's floating-point type), with the signals of the same numbers in
    # Float64; a fit converts it to its precision
    acqi = (offset = [1000, 2000, 0], B1e = [4, 8, 0], tm = 0.012, ts = 0, TR = 1, FA = 10)
    acqf = map(x -> float.(x), acqi)
    for M in (QMTYarnykh, QMTRamani, QMTSledPike, QMTMAMT)
        mi = M(; acqi...)
        @test mi.offset isa Vector{Int} && mi.TR isa Vector{Int}
        @test signal(mi, nominal(mi)) == signal(M(; acqf...), nominal(mi))
        @test init(mi; precision = Float32).model.FA isa Vector{Float32}
    end
end

@testset "mtr: MTR from an MT image and its reference" begin
    # MTR = (S_ref − S)/S_ref, the definition written the other way round
    @test mtr(700.0, 1000.0) ≈ (1000.0 - 700.0) / 1000.0
    @test mtr(1000.0, 1000.0) == 0 && mtr(0.0, 1000.0) == 1
    @test mtr(1100.0, 1000.0) ≈ -0.1                  # noise can make S > S_ref: kept, not clamped
    # no answer, NaN: the reference 0 (outside the field of view), negative or NaN, or S not finite
    @test all(isnan, (mtr(500.0, 0.0), mtr(500.0, -3.0), mtr(500.0, NaN), mtr(Inf, 1000.0), mtr(NaN, 1.0)))
    # a scanner's integers give floating point; Float32 stays Float32
    @test mtr(UInt16(700), UInt16(1000)) isa Float64 && mtr(UInt16(700), UInt16(1000)) ≈ 0.3
    @test mtr(0.7f0, 1.0f0) isa Float32 && eltype(mtr(Float32[0.7, 0.5], Float32[1, 1])) == Float32
    # a stack of MT images against one reference: one map per image, each the two-image MTR
    ref = [1000.0 800.0; 0.0 900.0]                    # one voxel outside the field of view
    stack = cat([700.0 600.0; 5.0 450.0], [900.0 760.0; 5.0 855.0]; dims = 3)
    M = mtr(stack, ref)
    @test size(M) == (2, 2, 2)
    @test isequal(M[:, :, 2], mtr(stack[:, :, 2], ref)) && M[1, 2, 1] ≈ 0.25 && isnan(M[2, 1, 1])   # isequal: NaN equals NaN
    # the mask: zero or false outside, as fit's, the size of one image of the stack
    mask = [1 1; 1 0]
    Mm = mtr(stack, ref; mask)
    @test all(isnan, Mm[2, 2, :]) && Mm[1, :, :] == M[1, :, :]
    @test_throws DimensionMismatch mtr(stack, ref; mask = trues(3, 2))
end

@testset "mtr(y; reference): every image against the reference image(s), named by index" begin
    # one voxel's images: two MT images, references at ±100 kHz (averaged when both are named) and
    # one with the MT pulse off; each image's MTR at its own index, as mtr(S, Sref) gives it from
    # the reference named (a reference's own MTR: 0)
    m = QMTYarnykh(offset = [2e3, 8e3, 100e3, -100e3, 0.0], B1e = [6, 6, 6, 6, 0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
    θ = (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.0, B1 = 1.0, B0 = 0.0)
    S = signal(m, θ)
    @test mtr(S; reference = 5) == mtr.(S, S[5]) && mtr(S; reference = 5)[5] == 0
    @test mtr(S; reference = [3, 4]) == mtr.(S, (S[3] + S[4]) / 2)
    # maps: the images along the last dimension, a map per image, the same as voxel by voxel; the
    # mask, as mtr(S, Sref)'s; Float32 data, Float32 MTR
    psr = [0.05 0.1 0.15; 0.2 0.25 0.3]
    data = zeros(2, 3, 5)
    for i in 1:2, j in 1:3
        data[i, j, :] = signal(m, merge(θ, (PSR = psr[i, j],)))
    end
    M = mtr(data; reference = 5)
    @test size(M) == size(data) && M[2, 3, :] == mtr(data[2, 3, :]; reference = 5)
    @test all(isnan, mtr(data; reference = 5, mask = [1 1 1; 1 1 0])[2, 3, :])
    @test eltype(mtr(Float32.(data); reference = 5)) == Float32
    # an index outside the images: Julia's BoundsError
    @test_throws BoundsError mtr(S; reference = 6)
end

@testset "b1correctedmtr: MTR's B1 corrections, Yarnykh's analytical and Ropele's regression" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    # Yarnykh's (Proc ISMRM 2009): his example's bound-pool rate, ω1rms/2π = 167.1 Hz at 2 kHz and
    # T2B = 11 µs, 35.85 s⁻¹ in the paper, from EQUIP's super-Lorentzian (the W of the correction)
    @test π * (2π * 167.1)^2 * superlorentzian(11e-6, 2000.0) ≈ 35.85 rtol = 1e-3
    yacq = (offset = 2e3, B1e = 2π * 167.1 / EQUIP.γH, tm = 0.019, TR = 0.043, FA = 10)
    @test b1correctedmtr(0.45, 1.0; yacq...) == 0.45           # nominal B1: unchanged
    # the lineshape a keyword, as the qMT models': one that gives W = 0 leaves A = 1/c² (Eq. 2's limit)
    AB = 1 / 1.1^2 * (1.0 * 0.043 - log(cos(1.1 * deg2rad(10)))) / (1.0 * 0.043 - log(cos(deg2rad(10))))
    @test b1correctedmtr(0.45, 1.1; yacq..., lineshape = (T2, Δ) -> 0.0) ≈ AB * 0.45 / (1 - (1 - AB) * 0.45)
    # against MTR from the pulsed-MT models on his protocol (an MT image and an MT-off reference),
    # white matter, B1 from 0.8 to 1.2: uncorrected −11% to +6%; corrected within 0.2% (measured
    # 0.1% with QMTYarnykh; QMTMAMT, whose free pool sees the MT pulse near resonance, 2.0%, and grey
    # matter 2.4%: his constants, R = 30 s⁻¹ and R1 = 1 s⁻¹, are white matter's)
    m = QMTYarnykh(offset = [2e3, 0.0], B1e = [yacq.B1e, 0.0], tm = 0.019, ts = 0.001, TR = 0.043, FA = 10)
    θ = merge(nominal(m), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1obs = 1.1, B0 = 0.0))
    cs = [0.8, 0.9, 1.0, 1.1, 1.2]
    M = [mtr(signal(m, merge(θ, (B1 = c,))); reference = 2)[1] for c in cs]
    Mc = b1correctedmtr(M, cs; yacq...)
    # Regression: the documented default, method = :yarnykh, was an error
    @test Mc == b1correctedmtr(M, cs; method = :yarnykh, yacq...)
    @test maximum(abs.(M ./ M[3] .- 1)) > 0.05
    @test maximum(abs.(Mc ./ Mc[3] .- 1)) < 0.002
    # Ropele's (Magn Reson Med 2005): the slope regressed in the mask, MTR − slope·(B1 − 1). Maps whose
    # MTR moves with B1 at a known slope, and with the tissue (independent of B1): the slope found,
    # the corrected map's own slope 0; outside the mask, corrected with the mask's slope
    rng = MersenneTwister(3)
    b1 = 0.8 .+ 0.4 .* rand(rng, 40, 50)
    tissue = 0.45 .+ 0.02 .* randn(rng, 40, 50)
    Mr = tissue .+ 0.3 .* (b1 .- 1)
    wm = trues(40, 50); wm[1:5, :] .= false
    Mrc = b1correctedmtr(Mr, b1; method = :ropele, mask = wm)
    function s(y)
        x = vec(b1[wm]) .- 1
        return sum((x .- mean(x)) .* (vec(y[wm]) .- mean(y[wm]))) / sum(abs2, x .- mean(x))
    end
    @test s(Mr) ≈ 0.3 atol = 0.01                       # the regression's own sampling error, 0.003
    @test abs(s(Mrc)) < 1e-12
    @test Mrc ≈ b1correctedmtr(Mr, b1; method = :ropele, slope = s(Mr))           # a slope given: the same
    @test isnan(b1correctedmtr(NaN, 1.1; method = :ropele, slope = 0.3)) && isnan(b1correctedmtr(0.4, -1.0; yacq...))
    # Regression: Yarnykh's correction holds for an actual flip angle c·α from 0 to 90°: at 95° the
    # log of cos c·α threw, and at 300° (cos > 0) it gave a number
    @test isnan(b1correctedmtr(0.4, 9.5; yacq...)) && isnan(b1correctedmtr(0.4, 30.0; yacq...))
    # the error paths
    @test occursin(":yarnykh", msg(() -> b1correctedmtr(M, cs; method = :helms)))
    @test occursin("give `mask`", msg(() -> b1correctedmtr(Mr, b1; method = :ropele)))
end

@testset "mtsat, b1correctedmtsat, mtsatcalibration: MT saturation from three FLASH images (Helms 2008), B1 by Helms' pipeline" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    FA = (MT = 6, PD = 6, T1 = 20); TR = (MT = 0.0237, PD = 0.0237, T1 = 0.0187)
    # The closed forms solve the small-angle FLASH equations exactly: images made from the equations,
    # S = A·α·R1·TR/(R1·TR + α²/2 + δ), give back δ, R1 and A. With a flip-angle error b and the MT
    # pulse's saturation growing as its flip angle squared (δ = b²·δ0), MTsat at the nominal angles
    # is δ0 (Helms' inherent correction), and the apparent R1 and A are R1/b² and A·b
    S(A, R1, α, tr, δ = 0.0) = A * α * R1 * tr / (R1 * tr + α^2 / 2 + δ)
    for b in (1.0, 0.85, 1.2)
        a(x) = b * deg2rad(x)
        r = mtsat(S(1000.0, 1.1, a(FA.MT), TR.MT, b^2 * 0.017), S(1000.0, 1.1, a(FA.PD), TR.PD), S(1000.0, 1.1, a(FA.T1), TR.T1); FA, TR)
        @test r.MTsat ≈ 0.017 rtol = 1e-12
        @test r.R1 * b^2 ≈ 1.1 rtol = 1e-12
        @test r.A / b ≈ 1000 rtol = 1e-12
    end
    # B1 by Helms' pipeline against the pulsed-MT models (independent of MTsat's algebra), the MPM
    # protocol (Weiskopf et al. 2013: PDw and MTw 6°, TR 23.7 ms; T1w 20°, 18.7 ms; a 4-ms Gaussian
    # MT pulse of 220° at 2 kHz), white matter, B1 from 0.8 to 1.2: MTsat at the nominal angles moves
    # 12% (+12.7% to −12.1% measured), corrected with C = 0.4 within 2% (−0.6% to +1.5%); and the C
    # EQUIP's model gives for the protocol, as Helms 2021 measured in vivo (0.402 ± 0.023 in white
    # matter; 0.383 here)
    m = QMTYarnykh(; offset = [0.0, 0.0, 2e3], mtpulse = gaussianpulse(1, 4e-3), mtflip = [0, 0, 220], ts = 0.5e-3,
                   TR = [0.0237, 0.0187, 0.0237], FA = [6, 20, 6])
    θ = merge(nominal(m), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1.0, R1obs = 1.1, B0 = 0.0))
    bs = 0.8:0.1:1.2
    raw = map(bs) do b
        y = signal(m, merge(θ, (B1 = b,)))
        mtsat(y[3], y[1], y[2]; FA, TR).MTsat
    end
    cor = b1correctedmtsat(raw, bs, 0.4)
    @test maximum(abs.(raw ./ raw[3] .- 1)) > 0.1
    @test maximum(abs.(cor ./ cor[3] .- 1)) < 0.02
    @test mtsatcalibration(m, θ) ≈ 0.40 atol = 0.03
    # images: voxel by voxel as for numbers, NaN where there is no answer (an image 0, negative or
    # not finite) and outside the mask, a stack of MT images against one pair
    mt, pd, t1 = [500.0 0.0; 480.0 470.0], [600.0 600.0; -1.0 590.0], [400.0 400.0; 390.0 Inf]
    r = mtsat(mt, pd, t1; FA, TR)
    @test r.MTsat[1, 1] == mtsat(500.0, 600.0, 400.0; FA, TR).MTsat
    @test all(isnan, (r.MTsat[1, 2], r.R1[2, 1], r.A[2, 2]))
    @test isnan(mtsat(cat(mt, mt; dims = 3), pd, t1; FA, TR, mask = [0 1; 1 1]).MTsat[1, 1, 2])
    # dual numbers pass through (propagate's derivatives), against central differences; an invalid
    # voxel's NaN is one too (one type either way, so broadcasting keeps a concrete eltype)
    g(s) = mtsat(s, 600.0, 400.0; FA, TR).MTsat
    @test ForwardDiff.derivative(g, 500.0) ≈ (g(500.0 + 1e-3) - g(500.0 - 1e-3)) / 2e-3 rtol = 1e-6
    @test mtsat(ForwardDiff.Dual(0.0, 1.0), 600.0, 400.0; FA, TR).MTsat isa ForwardDiff.Dual
    @test b1correctedmtsat(ForwardDiff.Dual(0.017, 1.0), 0.0, 0.4) isa ForwardDiff.Dual
    # B1 not positive, and B1 at the correction's singularity, 1/C, or past it from B1 = 1: NaN (C = 1:
    # everywhere). Any other C, as mtsatcalibration can give (−0.001 and 2.0 for weak MT pulses in
    # the example's search): for C > 1 the side that holds B1 = 1 is above 1/C
    @test b1correctedmtsat([0.017 0.017], [1.0 0.0], 0.4)[1] ≈ 0.017
    @test all(isnan, (b1correctedmtsat(0.017, 0.0, 0.4), b1correctedmtsat(0.017, 2.5, 0.4), b1correctedmtsat(0.017, 3.0, 0.4)))
    @test b1correctedmtsat(0.017, 1.1, 2.0) ≈ 0.017 / 1.2 && isnan(b1correctedmtsat(0.017, 0.4, 2.0))
    @test b1correctedmtsat(0.017, 1.1, -0.01) < 0.017 && isnan(b1correctedmtsat(0.017, 1.1, 1.0))
    # the error paths: an acquisition that leaves R1 and A undetermined (equal FA²/TR; with noise the
    # closed forms would give R1 = −α²/(2·TR) everywhere); the mask's size; mtsatcalibration's
    # images. A C the values do not determine: NaN
    @test occursin("FA²/TR", msg(() -> mtsat(500.0, 600.0, 400.0; FA = (MT = 6, PD = 6, T1 = 12), TR = (MT = 0.02, PD = 0.02, T1 = 0.08))))
    @test_throws DimensionMismatch mtsat(mt, pd, t1; FA, TR, mask = trues(3, 2))
    @test occursin("must be off", msg(() -> mtsatcalibration(m, θ; indices = (PD = 3, T1 = 2, MT = 1))))
    @test isnan(mtsatcalibration(m, θ; B1 = [1.0]))
    @test_throws MethodError mtsatcalibration(QMTCW(offset = [1e3, 0.0], B1cw = [2.0, 0.0]), θ)
end

@testset "signal needs every value; defaults(m) are merged in explicitly" begin
    m = QMTSIR(TI = [0.01, 0.1, 1.0], TD = 2.5)
    @test defaults(m) == (kmf = 12.5, R1m = :R1f, Sm = 0.83, Mzf_td0 = 0.0, Mzm_td0 = 0.0)
    @test defaults(T1MFA(FA = [2, 10], TR = 0.015)) == (B1 = 1.0,)
    @test defaults(T2Decay(TE = [0.01])) == (;)                        # nothing fixed
    θfree = (PSR = 0.12, R1f = 1.1, Sf = -0.95, M0f = 1.0)
    everything = merge(θfree, (kmf = 12.5, R1m = 1.1, Sm = 0.83, Mzf_td0 = 0.0, Mzm_td0 = 0.0))
    @test signal(m, merge(defaults(m), θfree)) == signal(m, everything)
    @test signal(m, merge(defaults(m), θfree, (kmf = 20.0,))) != signal(m, everything)
    # nothing is filled in silently: a missing value is an error that lists every one missing
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    @test_throws ArgumentError signal(m, θfree)                          # fixed ones missing
    @test_throws ArgumentError simulate(m, θfree; noise = :rician, snr = 100)
    @test occursin("missing: kmf, R1m, Sm, Mzf_td0, Mzm_td0", msg(() -> signal(m, θfree)))
    @test occursin("start from `nominal(m)`", msg(() -> signal(m, θfree)))
    @test occursin("nominal(m; kmf = ...)", msg(() -> signal(m, θfree)))
    @test occursin("missing: R1f, Sf, M0f", msg(() -> signal(m, merge(defaults(m), (PSR = 0.1,)))))
    @test_throws ArgumentError signal(m, merge(everything, (nope = 1.0,)))   # unknown name
    @test_throws DimensionMismatch signal(QMTSIR(TI = [0.1, 1.0], TD = [1.0, 2.0, 3.0]), everything)
    # roles are not values: passing parameters(m), or a Fixed(...), is a clear error
    @test occursin("is a role", msg(() -> signal(m, parameters(m))))
    @test occursin("is a role", msg(() -> simulate(m, parameters(m); noise = :rician, snr = 100)))
    @test occursin("write `kmf = 10.0`", msg(() -> signal(m, merge(everything, (kmf = Fixed(10.0),)))))
    # truth gives every value, the defaults included, so it simulates as it is
    t = nominal(m, :SIR_WM_II)
    @test keys(t) == keys(parameters(m)) && t.R1m == :R1f && t.Mzf_td0 == 0
    @test signal(m, t) == signal(m, merge(defaults(m), (PSR = 0.12, R1f = 1.0, Sf = -1.0, M0f = 1.0,
                                                         kmf = 10.0)))
end

@testset "mono-exponential: time vs rate form, offset versions, diffusion" begin
    te = collect(0.01:0.01:0.32)
    rng = MersenneTwister(4)
    # the time forms call the rate form (R2 = 1/T2): the same signal, exactly
    mT, mR = T2Decay(TE = te), R2Decay(TE = te)
    @test signal(mT, (S0 = 1000.0, T2 = 0.07)) == signal(mR, (S0 = 1000.0, R2 = 1 / 0.07))
    @test signal(T2DecayOffset(TE = te), (S0 = 1000.0, T2 = 0.07, C = 30.0)) ==
          signal(R2DecayOffset(TE = te), (S0 = 1000.0, R2 = 1 / 0.07, C = 30.0))
    # the same data in both forms: the same least-squares answer, R2 = 1/T2, voxel by voxel
    for _ in 1:20
        y = signal(mT, (S0 = 1000.0, T2 = 0.05 + 0.1 * rand(rng))) .+ 10 .* randn(rng, length(te))
        rT, rR = fit(mT, y), fit(mR, y)
        @test isconverged(rT) && isconverged(rR)
        @test rR.params.R2 ≈ 1 / rT.params.T2 rtol = 1e-5
        @test rR.params.S0 ≈ rT.params.S0 rtol = 1e-5
    end
    # T2 ≤ 2.5 s and R2 ≥ 1/2.5 s in every T2 model, both forms (builtin.jl; the owner, 2026-11-08
    # and 09), so the two forms agree where the data do not decay: both end on the bound, flagged
    # in both precisions. Float32's bound 0.4f0 is 6e-9 from 0.4: `onbound` missed it until its
    # tolerance followed the fit's precision (2026-11-09), the regression the Float32 case guards.
    @test parameters(T2DecayOffset).T2.upper == 2.5 && parameters(R2DecayOffset).R2.lower == 0.4
    @test parameters(T2BiexpDecay).T2short.upper == parameters(T2BiexpDecay).T2long.upper == 2.5
    @test parameters(R2BiexpDecay).R2short.lower == parameters(R2BiexpDecay).R2long.lower == 0.4
    rising = collect(range(1000.0, 1010.0; length = length(te)))
    for T in (Float64, Float32)
        rT, rR = fit(mT, T.(rising); precision = T), fit(mR, T.(rising); precision = T)
        @test rT.params.T2 == T(2.5) && onbound(rT).T2
        @test rR.params.R2 ≈ T(0.4) && onbound(rR).R2
        @test rR.params.R2 ≈ 1 / rT.params.T2
    end
    # an offset: recovered by the offset versions, biases the plain one, or can be fixed
    θ = (S0 = 1000.0, T2 = 0.08, C = 50.0)
    y = signal(T2DecayOffset(TE = te), θ)
    r = fit(T2DecayOffset(TE = te), y)
    @test r.params.T2 ≈ 0.08 rtol = 1e-6
    @test r.params.C ≈ 50 rtol = 1e-6
    @test abs(fit(mT, y).params.T2 - 0.08) > 0.01
    @test fit(T2DecayOffset(TE = te), y; C = 50.0).params.T2 ≈ 0.08 rtol = 1e-6
    @test fit(R2DecayOffset(TE = te), y).params.R2 ≈ 1 / 0.08 rtol = 1e-6
    # diffusion in clinical units (b in s/mm², ADC in mm²/s), including fast decays,
    # from the default start
    b = [0.0, 500, 1000, 1500, 2000, 2500, 3000]
    m = ADCDecay(b = b)
    @test signal(m, (S0 = 1.0, ADC = 1e-3)) ≈ exp.(-b .* 1e-3)
    @test signal(m, (S0 = 1.0, ADC = 1e-3)) ≈ signal(R2Decay(TE = b), (S0 = 1.0, R2 = 1e-3))
    for adc in (0.1e-3, 0.7e-3, 3e-3)
        r = fit(m, 800 .* exp.(-b .* adc))
        @test r.params.ADC ≈ adc rtol = 1e-6
        @test r.params.S0 ≈ 800 rtol = 1e-6
    end
    # The diffusivity cap, 4e-3 mm²/s, above free water (builtin.jl's _DMAX; the owner,
    # 2026-11-09: "cap everywhere"): a faster decay ends on it, flagged; widened, the fit recovers
    # it from the default start (5e-3, as this test did before the cap). DTI's and DKI's diagonal
    # elements have it, their off-diagonal elements no bound.
    y5 = 800 .* exp.(-b .* 5e-3)
    r = fit(m, y5)
    @test r.params.ADC == 4e-3 && onbound(r).ADC
    r = fit(m, y5; ADC = Free(upper = Inf))
    @test r.params.ADC ≈ 5e-3 rtol = 1e-6
    @test r.params.S0 ≈ 800 rtol = 1e-6
    @test parameters(ADCKurtosis).ADC.upper == 4e-3
    @test all(parameters(M)[k].upper == 4e-3 for M in (DTI, DKI), k in (:Dxx, :Dyy, :Dzz))
    # ... and from 0: a diffusivity along an axis is not negative (D positive semi-definite)
    @test all(parameters(M)[k].lower == 0 for M in (DTI, DKI), k in (:Dxx, :Dyy, :Dzz))
    @test all(parameters(M)[k].upper === nothing for M in (DTI, DKI), k in (:Dxy, :Dxz, :Dyz))
end

@testset "T1IRTD / R1IRTD: Li 2010 Eq. 1 and its limits" begin
    m = T1IRTD(TI = TI6, TD = TD6, magnitude = false)
    rng = MersenneTwister(8)
    for _ in 1:50
        M0, Sf, T1 = 1000 * rand(rng), -0.5 - 0.6 * rand(rng), 0.2 + 3 * rand(rng)
        # Li et al. 2010, Eq. 1, written as in the paper
        li = @. M0 * (Sf * (1 - exp(-TD6 / T1)) * exp(-TI6 / T1) + 1 - exp(-TI6 / T1))
        @test signal(m, (M0 = M0, Sf = Sf, T1 = T1, Mz_td0 = 0.0)) ≈ li
        @test signal(R1IRTD(TI = TI6, TD = TD6, magnitude = false), (M0 = M0, Sf = Sf, R1 = 1 / T1, Mz_td0 = 0.0)) ≈ li
    end
    θ = (M0 = 1000.0, T1 = 0.9, Mz_td0 = 0.0)
    # a perfect inversion: the textbook form with TR = TI + TD
    @test signal(m, merge(θ, (Sf = -1.0,))) ≈ @. 1000 * (1 - 2 * exp(-TI6 / 0.9) + exp(-(TI6 + TD6) / 0.9))
    # a long TD, or Mz at equilibrium at the start of TD: T1IR, with the same parameters
    ir = signal(T1IR(TI = TI6, magnitude = false), (M0 = 1000.0, Sf = -0.9, T1 = 0.9))
    @test ir ≈ @. 1000 * (1 - 1.9 * exp(-TI6 / 0.9))                   # B = 1 - Sf
    @test signal(T1IRTD(TI = TI6, TD = 100.0, magnitude = false), merge(θ, (Sf = -0.9,))) ≈ ir
    @test signal(m, merge(θ, (Sf = -0.9, Mz_td0 = 1.0))) ≈ ir
    # one TD for every TI
    @test T1IRTD(TI = TI6, TD = 1.0).TD == fill(1.0, 6)
    @test R1IRTD(TI = TI6, TD = 1.0).TD == fill(1.0, 6)
end

@testset "bi-exponential T2 and diffusion kurtosis" begin
    te = collect(0.01:0.01:0.32)
    mT, mR = T2BiexpDecay(TE = te), R2BiexpDecay(TE = te)
    θT = (S0 = 1000.0, fshort = 0.15, T2short = 0.02, T2long = 0.08)
    θR = (S0 = 1000.0, fshort = 0.15, R2short = 50.0, R2long = 12.5)
    # the two forms are the same signal (exactly, at R2 = 1/T2); the components can swap;
    # fshort = 0 is mono-exponential
    @test signal(mT, θT) ≈ signal(mR, θR)
    @test signal(mT, θT) ==
          signal(mR, (S0 = 1000.0, fshort = 0.15, R2short = 1 / 0.02, R2long = 1 / 0.08))
    @test signal(mT, θT) ≈ signal(mT, (S0 = 1000.0, fshort = 0.85, T2short = 0.08, T2long = 0.02))
    @test signal(mT, merge(θT, (fshort = 0.0,))) ≈ signal(T2Decay(TE = te), (S0 = 1000.0, T2 = 0.08))
    # relabel puts the shorter T2 (the larger rate) first, only when all three are free
    θs = EQUIP.relabel(mT, (S0 = 1000.0, fshort = 0.85, T2short = 0.08, T2long = 0.02))
    @test θs.T2short == 0.02
    @test θs.T2long == 0.08
    @test θs.fshort ≈ 0.15
    @test EQUIP.relabel(mR, (S0 = 1000.0, fshort = 0.85, R2short = 12.5, R2long = 50.0)).R2short == 50.0
    @test EQUIP.relabel(mT, (S0 = 1000.0, fshort = 0.85, T2short = 0.08)) ==
          (S0 = 1000.0, fshort = 0.85, T2short = 0.08)                       # T2long fixed
    @test EQUIP.relabel(T2Decay(TE = te), (S0 = 1.0, T2 = 0.1)) == (S0 = 1.0, T2 = 0.1)  # default
    # noisy data (SNR 100): both forms report the same, ordered components
    Y = reduce(vcat, [permutedims(signal(mT, θT) .+ 10 .* randn(MersenneTwister(i), 32)) for i in 1:100])
    rT, rR = fit(mT, Y), fit(mR, Y)
    @test all(rT.params.T2short .<= rT.params.T2long)
    @test all(rR.params.R2short .>= rR.params.R2long)
    # where both reach the same minimum (equal SSE) they agree; local minima are real in this
    # model (with these seeds, 1 voxel of 100 converged to different minima in the two forms)
    same = isconverged.(rT.status) .& isconverged.(rR.status) .& (abs.(rT.sse .- rR.sse) .<= 1e-6 .* rR.sse)
    @test count(same) >= 90
    @test rT.params.T2short[same] ≈ 1 ./ rR.params.R2short[same] rtol = 1e-4
    @test rT.params.fshort[same] ≈ rR.params.fshort[same] rtol = 1e-4
    # mono-exponential data: a degenerate but exact description (SSE ≈ 0), whichever it is
    y = signal(T2Decay(TE = te), (S0 = 1000.0, T2 = 0.08))
    for m in (mT, mR)
        r = fit(m, y)
        @test isconverged(r)
        @test r.sse < 1e-10
    end

    # kurtosis: K = 0 is ADCDecay; the equation; the signal decays while b·ADC·K < 3
    b = [0.0, 250, 500, 1000, 1500, 2000, 2500]
    mk = ADCKurtosis(b = b)
    @test signal(mk, (S0 = 1000.0, ADC = 1e-3, K = 0.0)) ≈ signal(ADCDecay(b = b), (S0 = 1000.0, ADC = 1e-3))
    @test signal(mk, (S0 = 1000.0, ADC = 1e-3, K = 1.2)) ≈
          1000 .* exp.(-b .* 1e-3 .+ (b .* 1e-3) .^ 2 .* 1.2 ./ 6)
    @test all(diff(signal(mk, (S0 = 1000.0, ADC = 0.8e-3, K = 1.0))) .< 0)    # 2500·0.8e-3·1 = 2
    @test fit(mk, signal(mk, (S0 = 1000.0, ADC = 2e-3, K = 0.3))).params.K ≈ 0.3 rtol = 1e-6
end

@testset "T1 and R1 forms: the same answer, R1 = 1/T1, voxel by voxel" begin
    rng = MersenneTwister(6)
    ti = [0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2]
    td = [0.1, 0.3, 0.6, 1.0, 2.0, 4.0]
    fa = [2.0, 5, 10, 15, 20, 30]
    pairs = ((T1IR(TI = ti), R1IR(TI = ti), (M0 = 1000.0, Sf = -0.9)),
             (T1IRTD(TI = TI6, TD = TD6), R1IRTD(TI = TI6, TD = TD6), (M0 = 1000.0, Sf = -0.95, Mz_td0 = 0.0)),
             (T1SR(TD = td), R1SR(TD = td), (M0 = 1000.0,)),
             (T1MFA(FA = fa, TR = 0.015), R1MFA(FA = fa, TR = 0.015), (M0 = 1000.0, B1 = 1.0)))
    for (mT, mR, θ) in pairs, _ in 1:10
        T1 = 0.6 + 1.2 * rand(rng)
        @test signal(mR, merge(θ, (R1 = 1 / T1,))) == signal(mT, merge(θ, (T1 = T1,)))   # calls it
        y = signal(mT, merge(θ, (T1 = T1,))) .* (1 .+ 0.01 .* randn(rng, nobs(mT)))
        rT, rR = fit(mT, y), fit(mR, y)
        @test isconverged(rT) && isconverged(rR)
        @test rR.params.R1 ≈ 1 / rT.params.T1 rtol = 1e-5
    end
    # T1 ≤ 5 s and R1 ≥ 1/5 s in every T1 model, both forms (builtin.jl; the owner, 2026-11-09:
    # "make T1 cap 5 sec"), so where the data barely recover (a T1 of 50 s) both forms end on the
    # bound, flagged, and agree.
    for (mT, mR, _) in pairs
        @test parameters(mT).T1.upper == 5.0 && parameters(mR).R1.lower == 0.2
    end
    mT, mR = T1SR(TD = td), R1SR(TD = td)
    slow = signal(mT, (M0 = 1000.0, T1 = 50.0))
    rT, rR = fit(mT, slow), fit(mR, slow)
    @test rT.params.T1 == 5.0 && onbound(rT).T1
    @test rR.params.R1 ≈ 0.2 && onbound(rR).R1
end

@testset "Compartments: iso, stick, zeppelin and the powder view, exported by EQUIP" begin
    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    # plain functions of EQUIP (no module of their own), diffusion only (no exponential unit)
    @test Set(names(EQUIP)) ⊇ Set([:iso, :stick, :zeppelin, :powder, :fiberdirection, :inner])
    @test !isdefined(EQUIP, :ball)
    @test !isdefined(EQUIP, :Blocks) && !isdefined(EQUIP, :decay) && !isdefined(EQUIP, :_decay)
    @test iso(1000.0, 1e-3) == exp(-1.0) && iso(0.0, 3e-3) == 1 && iso(4000.0, 0.0) == 1    # D = 0: a dot
    @test stick(1000f0, 2f-3, powder) isa Float32 && stick(1000f0, 2f-3, 0.5f0) isa Float32
    @test stick(0.0, 2e-3, powder) == 1 && stick(1000.0, 2e-3, 0.0) == 1 && stick(1000.0, 2e-3, 1.0) ≈ exp(-2)
    @test stick(1000.0, 2e-3, powder) ≈ 0.5981440066613041 rtol = 1e-14                # √π·erf(√2)/(2√2)
    x, w = GL01                                            # Gauss–Legendre on [0, 1]: the mean over ξ
    @test stick(2500.0, 2e-3, powder) ≈ sum(w .* [stick(2500.0, 2e-3, ξ) for ξ in x]) rtol = 1e-12
    @test zeppelin(2500.0, 2e-3, 0.5e-3, powder) ≈ sum(w .* [zeppelin(2500.0, 2e-3, 0.5e-3, ξ) for ξ in x]) rtol = 1e-12
    @test zeppelin(1000.0, 1e-3, 1e-3, powder) ≈ iso(1000.0, 1e-3)
    # D⊥ > D∥ (oblate): defined in both views, the spherical mean the mean of the directional one
    @test zeppelin(1000.0, 0.5e-3, 1e-3, powder) ≈ sum(w .* [zeppelin(1000.0, 0.5e-3, 1e-3, ξ) for ξ in x]) rtol = 1e-12
    @test zeppelin(1000f0, 0.5f-3, 1f-3, powder) isa Float32
    # no view: an error that says which to write
    @test occursin("stick(b, D, powder)", msg(() -> stick(1000.0, 2e-3)))
    @test occursin("zeppelin(b, D∥, D⊥, powder)", msg(() -> zeppelin(1000.0, 2e-3, 0.5e-3)))
    # the SMT models are written with them: each one's signal is Kaden's equation written out
    bs = [0.0, 1000, 2500, 4000]
    sph(x2) = x2 == 0 ? 1.0 : sqrt(π) * SpecialFunctions.erf(sqrt(x2)) / (2 * sqrt(x2))
    θs = (S0 = 1.0, vax = 0.6, Dax = 2.0e-3)
    Dperp = 0.4 * 2.0e-3
    @test signal(SMT(b = bs), θs) ≈ [0.6 * sph(b * 2e-3) + 0.4 * exp(-b * Dperp) * sph(b * 1.2e-3) for b in bs] rtol = 1e-10
    bt, tt = [bs; bs], [fill(0.07, 4); fill(0.12, 4)]
    θt = (; θs..., T2ax = 0.09, T2ex = 0.05)
    smtt2(b, TE, p) = p.S0 * (p.vax * exp(-TE / p.T2ax) * stick(b, p.Dax, powder) +
                              (1 - p.vax) * exp(-TE / p.T2ex) * zeppelin(b, p.Dax, (1 - p.vax) * p.Dax, powder))
    @test smtt2.(bt, tt, Ref(θt)) ≈ signal(SMTT2(b = bt, TE = tt), θt) rtol = 1e-12
    # relaxation is written as its equation: exp(-TE / T2) gives T2Decay's fit, from the same
    # start, to rounding (T2Decay multiplies by the rate 1/T2, this divides by T2)
    te = collect(0.01:0.01:0.32)
    m = T2Decay(TE = te)
    yb2 = simulate(m, (S0 = 1000.0, T2 = 0.08); σ = 5.0, noise = :gaussian, rng = MersenneTwister(21))
    rb, rm = fit(BlockT2(TE = te), yb2), fit(m, yb2; T2 = Free(start = 0.05))
    @test rb.params.T2 ≈ rm.params.T2 rtol = 1e-10
    @test rb.params.S0 ≈ rm.params.S0 rtol = 1e-10
end

@testset "Dispersed views: watson and bingham, between one direction and powder" begin
    @test Set(names(EQUIP)) ⊇ Set([:watson, :bingham, :watsontensor, :binghamtensor, :tensoraverage])
    # the view averages the signal over the distribution: at κ = 0 every direction equally, the
    # spherical mean (powder), whatever the cosine ξ; the stick, and the zeppelin with D⊥ < D∥
    # and D⊥ > D∥ (a negative excess: the series of exp(+|β|v²)), against powder's closed forms
    # (erf, erfi)
    w0 = watson(0.0)
    for (b, ξ) in ((1000.0, 0.3), (2500.0, 0.9), (6000.0, 0.5))
        @test stick(b, 1.7e-3, w0(ξ)) ≈ stick(b, 1.7e-3, powder) rtol = 1e-8
        @test zeppelin(b, 2e-3, 0.5e-3, w0(ξ)) ≈ zeppelin(b, 2e-3, 0.5e-3, powder) rtol = 1e-8
        @test zeppelin(b, 0.5e-3, 1e-3, w0(ξ)) ≈ zeppelin(b, 0.5e-3, 1e-3, powder) rtol = 1e-8
    end
    # ... and at κ → ∞ one direction: the gap to the cosine view halves as κ doubles (its leading
    # term is 1/κ); above b·D = 12.75, through the quadrature, it closes faster still at these κ
    # (b·D/κ not yet small: ratios 2.8 and 2.6 measured), so there only at least halving
    gap(b, κ) = abs(stick(b, 1.7e-3, watson(κ)(0.6)) - stick(b, 1.7e-3, 0.6))
    @test 1.8 < gap(2500.0, 16.0) / gap(2500.0, 32.0) < 2.2 && 1.8 < gap(2500.0, 32.0) / gap(2500.0, 64.0) < 2.2
    @test gap(9000.0, 16.0) / gap(9000.0, 32.0) > 1.8 && gap(9000.0, 32.0) / gap(9000.0, 64.0) > 1.8
    # the zeppelin's view is its signal averaged, against a quadrature over the distribution (u =
    # μ·n Gauss–Legendre, the azimuth by the trapezoid rule)
    function averaged(f, κ, ξ)
        x, wts = GL01
        num = den = 0.0
        for (u0, wu) in zip(x, wts), u in (u0, -u0), k in 0:199
            ψ = 2π * k / 200
            c = ξ * u + sqrt(1 - ξ^2) * sqrt(1 - u^2) * cos(ψ)      # the gradient's cosine with n
            W = wu * exp(κ * (u^2 - 1))
            num += W * f(c); den += W
        end
        return num / den
    end
    @test zeppelin(2500.0, 2e-3, 0.5e-3, watson(8.0)(0.4)) ≈ averaged(c -> zeppelin(2500.0, 2e-3, 0.5e-3, c), 8.0, 0.4) rtol = 1e-7
    # the stick's kₗ from the table in β (quintic Hermite between the points, h = 0.05), against
    # kₗ made exactly (their largest: 2, 2/3, 0.4), over the series' range, on the points, 1e-9
    # to either side, mid-cell, near 0 and near 12.75: kₗ within 1e-12, its first derivative in
    # β (a dual number through the interpolant) within 1e-10, its second (nested duals, as
    # crlb's) within 1e-8 (3e-14, 5e-12 and 1e-9 relative measured), and the second continuous
    # across a point; outside the table (β < 0, past 12.85, NaN), kₗ made exactly
    kx(β) = EQUIP._stickk(β)
    ki(β) = EQUIP._stickkinterp(β)
    d1(β) = ForwardDiff.derivative(ki, β)
    d2(β) = ForwardDiff.derivative(x -> ForwardDiff.derivative(ki, x), β)
    βs = [1e-8; 1e-4; 0.0123; range(0.031, 12.74; length = 97); [i * 0.05 + s for i in (1, 34, 85, 254) for s in (-1e-9, 0.0, 1e-9)];
          [(i + 0.5) * 0.05 for i in (0, 85, 254)]; 12.75]
    @test maximum(maximum(abs.(ki(β) .- kx(β)[1])) for β in βs) < 1e-12
    @test maximum(maximum(abs.(d1(β) .- kx(β)[2])) for β in βs) < 1e-10
    @test maximum(maximum(abs.(d2(β) .- kx(β)[3])) for β in βs) < 1e-8
    @test maximum(abs.(d2(4.25 - 1e-12) .- d2(4.25 + 1e-12))) < 1e-8
    wk = EQUIP._watsoncoeffs(12.0)
    @test all(EQUIP._shellcoeffs(β, wk) == EQUIP._shellcoeffsexact(β, wk) for β in (-0.3, 12.86, 20.0))
    @test all(isnan, EQUIP._shellcoeffs(NaN, wk))
    @test !hasmethod(setindex!, Tuple{typeof(EQUIP._STICK_TABLE.v),Any,Int})     # read-only
    # watsontensor: the averaged tensor keeps the trace, D∥ₑ + 2D⊥ₑ = D∥ + 2D⊥, isotropic at κ = 0
    Dp, Dq = watsontensor(2e-3, 0.5e-3, watson(6.0))
    @test Dp + 2Dq ≈ 2e-3 + 2 * 0.5e-3 && all(watsontensor(2e-3, 0.5e-3, w0) .≈ (3e-3 / 3, 3e-3 / 3))
    # bingham: at β = 0 the Watson view (μβ any perpendicular), at κ = β = 0 powder; its tensor
    # keeps the trace and at β = 0 is the Watson tensor's zeppelin
    μ, μβ = SVector(0.0, 0.6, 0.8), SVector(1.0, 0.0, 0.0)
    g = normalize(SVector(0.3, -0.5, 0.8))
    Bw = bingham(6.0, 0.0, μ, μβ)
    @test stick(2500.0, 1.7e-3, Bw(g)) ≈ stick(2500.0, 1.7e-3, watson(6.0)(g ⋅ μ)) rtol = 1e-8
    # Watson with its axis takes the gradient direction as Bingham does: the view from the cosine
    # g ⋅ μ, exactly; without an axis, an error naming `watson(κ, μ)`
    @test stick(2500.0, 1.7e-3, watson(6.0, μ)(g)) == stick(2500.0, 1.7e-3, watson(6.0)(g ⋅ μ))
    # its axis held as an SVector{3} whatever it is given as (a tuple too), as Bingham's: the form of g
    @test stick(2500.0, 1.7e-3, watson(6.0, Tuple(μ))(g)) == stick(2500.0, 1.7e-3, watson(6.0, μ)(g))
    @test occursin("watson(κ, μ)", sprint(showerror, try watson(6.0)(g) catch e; e end))
    @test zeppelin(2500.0, 2e-3, 0.5e-3, Bw(g)) ≈ zeppelin(2500.0, 2e-3, 0.5e-3, watson(6.0)(g ⋅ μ)) rtol = 1e-8
    @test stick(2500.0, 1.7e-3, bingham(0.0, 0.0, μ, μβ)(g)) ≈ stick(2500.0, 1.7e-3, powder) rtol = 1e-8
    D3 = binghamtensor(2e-3, 0.5e-3, bingham(6.0, 3.0, μ, μβ))
    @test tr(D3) ≈ 2e-3 + 2 * 0.5e-3
    Dp6, Dq6 = watsontensor(2e-3, 0.5e-3, watson(6.0))
    @test binghamtensor(2e-3, 0.5e-3, Bw) ≈ Dq6 * I + (Dp6 - Dq6) * μ * μ' rtol = 1e-8
    # tensoraverage: the averaged tensor's signal along the view's gradient, the same view as
    # zeppelin's; over W the zeppelin of watsontensor at the cosine, over B exp(−b·gᵀDg); the two
    # agree at β = 0; at b = 0, 1
    w6 = watson(6.0, μ)
    @test tensoraverage(2500.0, 2e-3, 0.5e-3, w6(g)) == zeppelin(2500.0, Dp6, Dq6, g ⋅ μ)
    B6 = bingham(6.0, 3.0, μ, μβ)
    @test tensoraverage(2500.0, 2e-3, 0.5e-3, B6(g)) ≈ exp(-2500.0 * (g' * D3 * g)) rtol = 1e-14
    @test tensoraverage(2500.0, 2e-3, 0.5e-3, Bw(g)) ≈ tensoraverage(2500.0, 2e-3, 0.5e-3, w6(g)) rtol = 1e-8
    @test tensoraverage(0.0, 2e-3, 0.5e-3, w6(g)) == 1 && tensoraverage(0.0, 2e-3, 0.5e-3, B6(g)) == 1
    # Float32 stays Float32 where the view's own numbers are
    @test stick(1000f0, 1.7f-3, watson(5f0)(0.5f0)) isa Real
end
