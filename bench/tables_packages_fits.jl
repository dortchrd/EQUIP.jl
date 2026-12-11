# =================================================================================================
# bench/tables_packages_fits.jl: EQUIP's own tables against the packages, measured in model fits
#
#     julia --project=bench bench/tables_packages_fits.jl        (about 15 minutes; it runs one
#     process per variant, on one thread, so that each compiles only its own code)
#
# The question (the owner, 2026-12-04: "Before committing to maintaining our own interpolation
# routines ... benchmark actual model fitting times, not just isolated interpolation calls"):
#   1. DataInterpolations' QuinticHermiteSpline with EQUIP's own dual-number chain rule, in place
#      of EQUIP's quintic Hermite basis;
#   2. ChebyshevApprox.jl in place of EQUIP's Chebyshev evaluation, against FastChebInterp.jl:
#      mixed real and dual inputs, nested derivatives, speed, dependencies.
#
# The variants (the tables' points, values and coefficients the same in all: a difference is how
# a table is read, nothing else):
#   equip       EQUIP as it is
#   di_dual     the quintic tables read by DataInterpolations' QuinticHermiteSpline, dual numbers
#               passed into it
#   di_chain    the same spline for plain numbers; dual numbers by EQUIP's chain rule (the value
#               and the derivatives from the spline at the plain value)
#   chebapprox  the Chebyshev tables read by ChebyshevApprox's chebyshev_evaluate, from EQUIP's
#               coefficients (the same convention: checked below)
#   fastcheb    ... by FastChebInterp's ChebPoly, from EQUIP's coefficients, each coordinate
#               clamped to [−1, 1]: FastChebInterp throws on a point outside its domain, and a
#               coordinate on a table's edge comes out at 1 + 2e-16 (EQUIP's Clenshaw sum takes it)
# EQUIP's own variant runs first and again last ("equip again"): the difference between the two is
# the run-to-run noise.
# The fits (N noisy voxels, one thread; the best of 3 timed runs after a compiling one):
#   QMTYarnykh    the super-Lorentzian's G table, T2m fitted (a dual number); test/setup.jl's
#                 pulsed-MT protocol (13 images)
#   NODDI         the Watson stick's kₗ(β) table, ODI fitted; test/setup.jl's 61-direction scheme
#   T2 Rician     R(s), read by the Rician maximum-likelihood fit's Fisher scoring
#                 (`likelihood = :rician`); T2Decay, 32 echoes, SNR 20
#   QMTSledPike   the Chebyshev tables: Sf in (T2f, B1, B0) for each MT image, Graham's rate in
#                 (T2m, B0) for the excitation; the stock 25-ms Gaussian MT pulse, the lab's 11
#                 images; B1 and B0 maps (plain numbers) with T2f and T2m fitted (dual): the mixed
#                 inputs
# and crlb's nested dual numbers: EQUIP's `hessian` (what crlb's second order uses) for each
# model, its time and its values against equip's.
#
# Measured 2026-12-04 (DataInterpolations 10.1.5, ChebyshevApprox 0.4.14, FastChebInterp 1.3; one
# thread, a cloud container). Single runs varied by 30-70% (EQUIP's own QMTSledPike 549 µs in one
# run, 315-317 in the three others), so each figure below is from at least two runs:
#   µs a voxel                 equip      di_dual       di_chain      chebapprox      fastcheb
#   QMTYarnykh (G)             49-50      49-50         46-48         —               —
#   NODDI (stick)              96         94-96         93-94         —               —
#   NODDIConvolved (stick)     161-167    268-269 1.66× 170-176 1.07× —               —
#   T2 Rician (R)              20-22      22            22 (one 31)   —               —
#   QMTSledPike (Chebyshev)    315-317    —             —             862-898 2.8×    735 2.3×
#   (NODDIConvolved by a separate script, the same method, two runs each; "—": the variant does
#   not touch that fit's tables, and measured the same as equip)
#   allocations a voxel: the same in every variant (132-539 bytes) but chebapprox, 673 KB in
#   QMTSledPike (EQUIP's 271 B): it builds each variable's polynomials as new arrays at every
#   call, so EQUIP's zero-allocation `fit!` test fails, and threads would wait on the collector.
#   crlb's Hessians (nested duals), µs: QMTSledPike equip 99-103, di_* 101, chebapprox 486
#   (4.8×), fastcheb 766 (7.6×); QMTYarnykh equip 56-57, di_dual 60, di_chain 71 (one run).
#   accuracy: DataInterpolations' spline is EQUIP's interpolant (values within 4e-16, first
#   derivatives 2e-14 over 5001 points of the stick's table, second 1e-12); fitted maps within
#   3e-4 of their SD (the solver's path), Hessians within 1.2e-12. ChebyshevApprox reads EQUIP's
#   coefficients as they are (the same convention): maps within 6e-6 SD, Hessians 2.6e-14.
#   FastChebInterp throws on a coordinate past ±1, which a table's edge reaches by rounding;
#   clamped, a dual number there loses its derivative: 42 of 500 voxels' maps moved, by up to
#   0.97 SD.
#   mixed real and dual inputs: both Chebyshev packages take the point as one array of one type,
#   so a fit's dual T2f makes the plain B1 and B0 maps dual too; ChebyshevApprox's Clenshaw path
#   takes only AbstractFloat (no dual numbers at all), its polynomial path does.
#   dependencies: DataInterpolations MIT, 20 packages more than EQUIP's (PrettyTables, Tables,
#   REPL, ...), 0.35-0.39 s to load; ChebyshevApprox MIT (LinearAlgebra, GenericLinearAlgebra; no
#   FFTW); FastChebInterp FFTW (GPL).
# So: the Chebyshev tables stay EQUIP's (both packages 2.3-2.8× slower in the fit, 4.8-7.6× in
# crlb's Hessians; ChebyshevApprox allocating, FastChebInterp GPL and failing at the edges). The
# quintic tables: DataInterpolations with dual numbers passed in costs NODDIConvolved 66% (its
# 21-valued stick through the basis), so not that; with EQUIP's chain rule it is the same
# interpolant at 5-9% on NODDIConvolved and nothing measurable elsewhere, in place of about 25
# lines of EQUIP's basis (its chain rule, table, ranges kept), for 20 more packages: the owner's
# choice (docs/design.md item 30).
# =================================================================================================
using EQUIP, StaticArrays, Printf, Random, Serialization
using ForwardDiff: Dual

const VARIANTS = ("equip", "di_dual", "di_chain", "chebapprox", "fastcheb")
const RUNS = (("equip", "equip"), ("di_dual", "di_dual"), ("di_chain", "di_chain"), ("chebapprox", "chebapprox"),
              ("fastcheb", "fastcheb"), ("equip again", "equip"))           # (label, variant)

# --- the driver: one process per run, then the comparison (results kept in a directory, so that a
# rerun does only the runs missing) -----------------------------------------------------------------
if isempty(ARGS)
    dir = get(ENV, "TABLES_BENCH_DIR", joinpath(tempdir(), "equip_tables_bench"))
    mkpath(dir)
    for (label, v) in RUNS
        out = joinpath(dir, replace(label, " " => "_") * ".jls")
        isfile(out) && continue
        println("== running ", label); flush(stdout)
        run(`$(Base.julia_cmd()) -t 1 --project=$(Base.active_project()) $(@__FILE__) $v $out`)
    end
    labels = first.(RUNS)
    res = Dict(l => deserialize(joinpath(dir, replace(l, " " => "_") * ".jls")) for l in labels)
    ref = res["equip"]
    println("\n== fit time per voxel (µs) and allocations per voxel (bytes), against equip")
    for fitname in keys(ref[:time])
        println(fitname)
        for v in labels
            t, b = res[v][:time][fitname], res[v][:bytes][fitname]
            @printf("   %-12s %7.1f µs  %.2f×  %9.0f B\n", v, 1e6 * t, t / ref[:time][fitname], b)
        end
    end
    println("\n== the fitted maps against equip's (largest relative difference) and convergence")
    for fitname in keys(ref[:params]), v in labels[2:end]
        d = maximum(n -> maximum(abs.(res[v][:params][fitname][n] .- ref[:params][fitname][n]) ./
                                 abs.(ref[:params][fitname][n])), keys(ref[:params][fitname]))
        @printf("%-12s %-11s %.1e  converged %d\n", fitname, v, d, res[v][:converged][fitname])
    end
    println("\n== crlb's nested dual numbers: hessian time (µs) and its largest relative difference from equip's")
    for fitname in keys(ref[:hessian]), v in labels
        H, H0 = res[v][:hessian][fitname], ref[:hessian][fitname]
        @printf("%-12s %-11s %.1f µs  %.1e\n", fitname, v, 1e6 * res[v][:htime][fitname],
                maximum(abs.(H .- H0)) / maximum(abs.(H0)))
    end
    exit()
end

const VARIANT, OUT = ARGS[1], ARGS[2]
VARIANT in VARIANTS || error("variant: one of $VARIANTS")

# --- the variants: EQUIP's readers redefined (the tables themselves untouched) -------------------
if VARIANT in ("di_dual", "di_chain")
    import DataInterpolations as DI
    knots(t) = collect(range(t.x0; step = t.h, length = length(t.v)))
    spline(t) = DI.QuinticHermiteSpline(collect(t.d2.v), collect(t.d1.v), collect(t.v.v), knots(t); cache_parameters = true)
    const DG, DS, DR = spline(EQUIP._SL_TABLE), spline(EQUIP._STICK_TABLE), spline(EQUIP._RTABLE)
    # each table its spline: the stick's by its type (static-vector values), G's and R's by their spacing
    @inline displine(tab::EQUIP._QuinticTable{<:SVector}) = DS
    @inline displine(tab::EQUIP._QuinticTable{Float64}) = tab.h == EQUIP._SL_TABLE.h ? DG : DR
    @inline diread(tab, x, ::Val{0}) = displine(tab)(x)
    @inline diread(tab, x, ::Val{m}) where {m} = DI.derivative(displine(tab), x, m)
    # plain numbers from the spline in both variants; dual numbers into it in di_dual alone (in
    # di_chain, EQUIP's own method for a dual number stays: its value and derivative from the
    # plain-number method, now the spline's)
    @eval EQUIP @inline _interp(tab::_QuinticTable, x::Real, ::Val{m}) where {m} = Main.diread(tab, x, Val(m))
    VARIANT == "di_dual" &&
        @eval EQUIP @inline _interp(tab::_QuinticTable, x::Dual{T}, ::Val{m}) where {T,m} = Main.diread(tab, x, Val(m))
elseif VARIANT == "chebapprox"
    import ChebyshevApprox
    @eval EQUIP begin
        _chebeval(c::AbstractMatrix, (x, y)) = Main.ChebyshevApprox.chebyshev_evaluate(c, [promote(x, y)...], size(c) .- 1)
        _chebeval(c::AbstractArray{<:Real,3}, (x, y, z)) =
            Main.ChebyshevApprox.chebyshev_evaluate(c, [promote(x, y, z)...], size(c) .- 1)
    end
elseif VARIANT == "fastcheb"
    import FastChebInterp
    @eval EQUIP begin
        _chebeval(c::AbstractMatrix, (x, y)) =
            Main.FastChebInterp.ChebPoly(c, SVector(-1.0, -1.0), SVector(1.0, 1.0))(clamp.(SVector(promote(x, y)), -1, 1))
        _chebeval(c::AbstractArray{<:Real,3}, (x, y, z)) =
            Main.FastChebInterp.ChebPoly(c, SVector(-1.0, -1.0, -1.0), SVector(1.0, 1.0, 1.0))(clamp.(SVector(promote(x, y, z)), -1, 1))
    end
end

# the readers against EQUIP's own arithmetic, at a few points (the same series and the same
# interpolant: rounding)
let c3 = randn(Xoshiro(1), 6, 5, 4), u = (0.31, -0.72, 0.55)
    ref = sum(c3[i, j, k] * cos((i - 1) * acos(u[1])) * cos((j - 1) * acos(u[2])) * cos((k - 1) * acos(u[3]))
              for i in 1:6, j in 1:5, k in 1:4)
    @printf("[%s] the 3-D Chebyshev reader against the series summed directly: %.1e\n", VARIANT, abs(EQUIP._chebeval(c3, u) - ref))
end

# --- the fits ------------------------------------------------------------------------------------
best(f) = (f(); minimum(1:3) do _
    GC.gc()
    s = @timed f()
    (s.time, s.bytes)
end)

results = Dict(:time => Dict{String,Float64}(), :bytes => Dict{String,Float64}(), :params => Dict{String,Any}(),
               :converged => Dict{String,Int}(), :hessian => Dict{String,Matrix{Float64}}(), :htime => Dict{String,Float64}())
function measure!(name, m, θ, Y, fixed; free = (;), fitkw = (;))
    N = size(Y, 1)
    f() = fit(m, Y; fixed..., free..., fitkw...)
    t, b = best(f)
    r = f()
    results[:time][name], results[:bytes][name] = t / N, b / N
    results[:params][name] = r.params
    results[:converged][name] = count(isconverged(r))
    # the Hessian of the cost at the truth, for the first voxel's data (crlb's nested duals)
    θ1 = merge(θ, map(x -> x[1], fixed))
    H() = EQUIP.hessian(m, θ1, Y[1, :]; free...)
    H()
    results[:htime][name] = minimum(@elapsed(H()) for _ in 1:20)
    results[:hessian][name] = Matrix(H())
    @printf("[%s] %-12s %.1f µs a voxel, %.0f bytes a voxel, %d of %d converged\n", VARIANT, name, 1e6 * t / N, b / N,
            results[:converged][name], N)
    flush(stdout)
end

rng = Xoshiro(2026)

# QMTYarnykh: the super-Lorentzian's table (T2m fitted)
let N = 2000
    acq = (offset = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3, 1e3, 2e3, 4e3, 8e3, 16e3, 32e3, 0.0],
           B1e = [fill(4.0, 6); fill(8.0, 6); 0.0], tm = 0.012, ts = 0.002, TR = 0.030, FA = 10)
    m = QMTYarnykh(; acq...)
    θ = merge(nominal(m), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1000.0, R1obs = 1.0))
    Y = simulate(m, θ; snr = 200, noise = :gaussian, n = N, rng)
    measure!("QMTYarnykh", m, θ, Y, (R1obs = fill(1.0, N),))
end

# NODDI: the Watson stick's table (ODI fitted)
let N = 300
    g = uniformdirections(30)
    m = WatsonNODDI(; diffusionencoding([0.0; fill(1000.0, 30); fill(2500.0, 30)], reduce(hcat, [[[0.0, 0.0, 0.0]]; collect.(g); collect.(g)]))...)
    θ = (S0 = 1000.0, vic = 0.6, viso = 0.1, ODI = 0.2, theta = 0.7, phi = 0.3, Dpar = 1.7e-3, Diso = 3.0e-3)
    Y = simulate(m, θ; snr = 50, noise = :gaussian, n = N, rng)
    measure!("NODDI", m, θ, Y, (;))
end

# T2 with Rician noise, maximum likelihood: R(s) in its Fisher scoring
let N = 2000
    m = T2Decay(TE = collect(0.01:0.01:0.32))
    θ = (S0 = 1000.0, T2 = 0.06)
    Y = simulate(m, θ; snr = 20, noise = :rician, n = N, rng)
    measure!("T2 Rician", m, θ, Y, (;); fitkw = (likelihood = :rician, σ = 50.0))
end

# QMTSledPike: the Chebyshev tables, B1 and B0 maps plain, T2f and T2m dual
let N = 500
    off = [1e3, 2e3, 4e3, 8e3, 16e3]
    acq = (offset = [off; off; 0.0], mtpulse = gaussianpulse(500, 25e-3), mtflip = [fill(500, 5); fill(1000, 5); 0],
           ts = 0.003, TR = 0.050, FA = 10)
    m = QMTSledPike(; acq...)
    θ = merge(nominal(m), (PSR = 0.15, kmf = 20.0, T2f = 0.04, T2m = 12e-6, M0f = 1000.0, R1obs = 1.0))
    b1, b0 = 0.85 .+ 0.3 .* rand(rng, N), -100 .+ 200 .* rand(rng, N)
    truth = merge(map(x -> x isa Real ? fill(x, N) : x, θ), (B1 = b1, B0 = b0))
    Y = simulate(m, truth; snr = 200, noise = :gaussian, rng)
    measure!("QMTSledPike", m, merge(θ, (B1 = b1[1], B0 = b0[1])), Y, (R1obs = fill(1.0, N), B1 = b1, B0 = b0))
end

serialize(OUT, results)
