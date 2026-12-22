# The comparison of DTI's and DKI's stage 2 against DIPY (docs/validation.md, "DTI and DKI
# against DIPY", which states the criteria): EQUIP's fits of simulate.jl's data against
# fit_dipy.py's, and against crlb.
#   julia -t auto --project=bench bench/validation/dti_dki/compare.jl OUTDIR
# Prints each criterion's summary; writes OUTDIR/criteria.csv (every case and quantity),
# OUTDIR/rician.csv (the Rician report) and OUTDIR/equip_versions.txt (with EQUIP's timings).
include(joinpath(@__DIR__, "cases.jl"))
using Printf, Statistics
using EQUIP: LM, onbound, init, fit!, jacobian

const DERIVED = (dti = (:MD, :FA, :AD, :RD), dki = (:MD, :FA, :AD, :RD, :MK, :AK, :RK, :MKT))
const DNAMES = (:Dxx, :Dyy, :Dzz, :Dxy, :Dxz, :Dyz)
const CONVERGED = (EQUIP.ConvergedX, EQUIP.ConvergedF, EQUIP.ConvergedG)
const NGAUSSIAN = 20_000              # draws from crlb's Gaussian, mapped through derived
pnames(name) = keys(parameters(model(name)))
qnames(name) = (pnames(name)..., DERIVED[name]...)

# A Float64 file of voxels × columns, column-major
readmatrix(path, ncol) = collect(reshape(reinterpret(Float64, read(path)), :, ncol))

# EQUIP's quantities from a fit: its parameters and the derived ones compared
quantities(name, r) = merge(r.params, NamedTuple{DERIVED[name]}(derived(r)))

# DIPY's quantities (fit_dipy.py's columns) and its smallest eigenvalues
function dipy(name, out, noise, method)
    q = qnames(name)
    X = readmatrix(joinpath(out, "dipy_$(name)_$(noise)_$(method).f64"), length(q) + 1)
    return NamedTuple{q}(Tuple(X[:, k] for k in eachindex(q))), X[:, end]
end

# One voxel's parameters, from maps
voxel(θ, names, v) = NamedTuple{names}(Tuple(θ[n][v] for n in names))

# The sum of squared residuals of one voxel's parameters against its data
sse(m, p, y) = sum(abs2, y .- signal(m, p))

# The truth of every compared quantity
truevalues(name, θ) = merge(θ, NamedTuple{DERIVED[name]}(derived(model(name), θ)))

# The largest difference over a case's voxels of D's elements over MD, and of V's over MD²
function largest(name, a, b, voxels, md)
    isempty(voxels) && return 0.0
    d = maximum(maximum(abs(a[q][v] - b[q][v]) for v in voxels) for q in DNAMES) / md
    name === :dti && return d
    return max(d, maximum(maximum(abs(a[q][v] - b[q][v]) for v in voxels) for q in VNAMES) / md^2)
end

# 1. EQUIP against DIPY's NLLS on the same values: each quantity's median and 99th percentile
# |difference| over EQUIP's SD, in the voxels where both are finite (the others counted); the
# voxels more than 0.1 SD apart in any quantity, by which fit has the lower SSE and whether
# EQUIP's is on a bound
function matched(name, noise, list, m, Y, rE, E, Dp)
    rows, bound, P = NamedTuple[], onbound(rE), pnames(name)
    for c in list
        far = falses(length(c.voxels))
        for q in qnames(name)
            e, d = E[q][c.voxels], Dp[q][c.voxels]
            ok = isfinite.(d) .& isfinite.(e)
            diff, sd = abs.(e[ok] .- d[ok]), std(filter(isfinite, e))
            far[ok] .|= diff .> 0.1sd
            push!(rows, (; criterion = "1 matched", model = name, noise, c.tissue, c.orientation,
                         c.snr, quantity = q, value = median(diff) / sd,
                         p99 = quantile(diff, 0.99) / sd, extra = count(!isfinite, d),
                         equipnan = count(!isfinite, e)))
        end
        vs = c.voxels[far]
        ratio = [sse(m, voxel(E, P, v), Y[v, :]) / sse(m, voxel(Dp, P, v), Y[v, :]) for v in vs]
        push!(rows, (; criterion = "1 far voxels", model = name, noise, c.tissue, c.orientation,
                     c.snr, quantity = :all, value = length(vs), p99 = count(<(1 - 1e-9), ratio),
                     extra = count(>(1 + 1e-9), ratio),
                     onbound = count(v -> any(b[v] for b in bound), vs)))
    end
    return rows
end

# EQUIP's two log passes (src/fit/loglinear.jl), solved exactly from the model's own Jacobian
# (ln S is linear in ln S0, D and V; Jlog = ∂ln S/∂θ at θref, Sref the signal there): OLS on
# ln y, D's diagonal clamped to its bounds as EQUIP clamps each pass, then WLS weighted by the
# clamped OLS's signal². Returns the WLS parameters (S0's entry unused) and whether the clamp
# moved the OLS. S0 only scales the weights, which leaves the WLS unchanged.
function logpasses(m, θref, Jlog, Sref, y)
    r = log.(y) .- log.(Sref)
    θ = collect(values(θref)) .+ Jlog \ r
    θ[1] = θref.S0
    lo, hi = parameters(m).Dxx.lower, parameters(m).Dxx.upper
    clamped = any(k -> !(lo <= θ[k] <= hi), 2:4)
    θ[2:4] .= clamp.(θ[2:4], lo, hi)
    f = signal(m, NamedTuple{keys(θref)}(Tuple(θ)))
    wls = collect(values(θref)) .+ (f .* Jlog) \ (f .* r)
    return NamedTuple{keys(θref)}(Tuple(wls)), clamped
end

# 2. EQUIP's start against DIPY's WLS, in the voxels where neither is on a bound or clipped:
# as written (every such voxel); where EQUIP's first pass was not clamped; and, where it was,
# EQUIP's start against the WLS from the clamped OLS (`logpasses`)
function starts(name, m, list, Y, r0, Dw, minλ)
    rows, bound = NamedTuple[], onbound(r0)
    for c in list
        md = truevalues(name, c.θ).MD
        Sref = signal(m, c.θ)
        Jlog = jacobian(m, c.θ) ./ Sref
        free = [v for v in c.voxels if !any(b[v] for b in bound) && minλ[v] > 1e-9]
        passes = [logpasses(m, c.θ, Jlog, Sref, Y[v, :]) for v in free]
        clamped = free[last.(passes)]
        repro = 0.0                                  # EQUIP's start against `logpasses`'s
        for (v, (p, cl)) in zip(free, passes)
            cl || continue
            d = maximum(abs(r0.params[q][v] - p[q]) for q in DNAMES) / md
            if name === :dki
                d = max(d, maximum(abs(r0.params[q][v] - p[q]) for q in VNAMES) / md^2)
            end
            repro = max(repro, d)
        end
        push!(rows, (; criterion = "2 start", model = name, noise = :gaussian, c.tissue,
                     c.orientation, c.snr, quantity = :D, value = largest(name, r0.params, Dw,
                     free, md), p99 = largest(name, r0.params, Dw, setdiff(free, clamped), md),
                     extra = length(clamped), reproduced = repro,
                     leftout = NDRAWS - length(free)))
    end
    return rows
end

# 3. The share of each case's voxels EQUIP converged in, and DIPY's results not finite
function convergence(name, noise, list, rE, Dp)
    return [(; criterion = "3 converged", model = name, noise, c.tissue, c.orientation, c.snr,
             quantity = :all, value = count(in(CONVERGED), rE.status[c.voxels]) / NDRAWS,
             p99 = count(v -> !all(isfinite(x[v]) for x in Dp), c.voxels), extra = 0)
            for c in list]
end

# 4. The Monte Carlo bias and SD of each quantity over a case's fits, against a crlb's, as
# z-scores in Monte Carlo standard errors
function zscores(name, c, E, cr, label, noise)
    t, rows = truevalues(name, c.θ), NamedTuple[]
    for q in qnames(name)
        e = filter(isfinite, E[q][c.voxels])
        n, sd = length(e), std(e)
        bias = mean(e) - t[q]
        zb = (bias - cr.bias[q]) / (sd / sqrt(n))
        zs = (sd - cr.sd[q]) / (sd / sqrt(2(n - 1)))
        push!(rows, (; criterion = label, model = name, noise, c.tissue, c.orientation, c.snr,
                     quantity = q, value = zb, p99 = zs, extra = NDRAWS - n, bias, sd,
                     crlbbias = cr.bias[q], crlbsd = cr.sd[q], truth = t[q]))
    end
    return rows
end

# 4, explained: the parameters drawn from crlb's own Gaussian (centred on the truth plus crlb's
# bias, with its covariance) and mapped through `derived`, against the fits: z-scores of the
# bias and SD in their combined Monte Carlo standard errors. Agreement means the fits'
# parameters are distributed as crlb says, and a miss of crlb's derived SD is the derived
# quantity's own nonlinearity, which crlb's first-order SD leaves out.
function throughderived(name, m, c, E, cr, rng)
    P = pnames(name)
    μ = [c.θ[q] + cr.bias[q] for q in P]
    L = cholesky(Symmetric(Matrix(cr.cov))).L
    draws = [derived(m, NamedTuple{P}(Tuple(μ .+ L * randn(rng, length(P)))))
             for _ in 1:NGAUSSIAN]
    t, rows = truevalues(name, c.θ), NamedTuple[]
    for q in DERIVED[name]
        e, g = filter(isfinite, E[q][c.voxels]), filter(isfinite, getfield.(draws, q))
        n, sd, sdg = length(e), std(e), std(g)
        zb = (mean(e) - mean(g)) / sqrt(sd^2 / n + sdg^2 / length(g))
        zs = (sd - sdg) / (sd * sqrt(1 / (2(n - 1)) + 1 / (2length(g))))
        push!(rows, (; criterion = "4 through derived", model = name, noise = :gaussian,
                     c.tissue, c.orientation, c.snr, quantity = q, value = zb, p99 = zs,
                     extra = 0, sd, crlbsd = cr.sd[q], gaussiansd = sdg))
    end
    return rows
end

# Seconds per voxel: one voxel at a time on one thread (a cache, fit!), the tissue voxels and
# CSF's apart, as fit_dipy.py times DIPY; and the tissue voxels as one dataset on every thread
function timing(m, Y, list)
    Yt = permutedims(Y)
    cache = init(m)
    fit!(cache, view(Yt, :, 1))
    serial(vs) = @elapsed for v in vs
        fit!(cache, view(Yt, :, v))
    end
    tissue = reduce(vcat, [collect(c.voxels) for c in list if c.tissue !== :csf])
    csf = reduce(vcat, [collect(c.voxels) for c in list if c.tissue === :csf])
    t, s = serial(tissue), serial(csf)
    Ytissue = Y[tissue, :]
    fit(m, Ytissue)
    threaded = @elapsed fit(m, Ytissue)
    return t / length(tissue), s / length(csf), threaded / length(tissue)
end

# Every row as one CSV line (the union of the rows' fields)
function writecsv(path, rows)
    cols = unique(reduce(vcat, [collect(keys(r)) for r in rows]))
    open(path, "w") do io
        println(io, join(cols, ","))
        for r in rows
            println(io, join([haskey(r, k) ? string(r[k]) : "" for k in cols], ","))
        end
    end
end

out = only(ARGS)
rows, rician, speed = NamedTuple[], NamedTuple[], String[]
for name in (:dti, :dki)
    m, list = model(name), cases(name)
    n = length(PROTOCOLS[name][1])
    σ = reduce(vcat, [fill(c.σ, NDRAWS) for c in list])
    for noise in (:gaussian, :rician)
        raw = readmatrix(joinpath(out, "$(name)_$(noise).f64"), n)
        Y = max.(raw, MIN_SIGNAL)                            # the values DIPY fits
        rE = fit(m, Y)
        E = quantities(name, rE)
        Dp, _ = dipy(name, out, noise, "NLLS")
        append!(rows, matched(name, noise, list, m, Y, rE, E, Dp))
        append!(rows, convergence(name, noise, list, rE, Dp))
        if noise === :gaussian
            r0 = fit(m, Y; solver = LM(maxiter = 0))
            Dw, minλ = dipy(name, out, noise, "WLS")
            append!(rows, starts(name, m, list, Y, r0, Dw, minλ))
            Eraw = quantities(name, fit(m, raw))
            rng = Xoshiro(3)
            for c in list
                cr = crlb(m, c.θ; c.σ, noise = :gaussian, secondorder = true)
                append!(rows, zscores(name, c, Eraw, cr, "4 crlb", noise))
                c.tissue === :csf || append!(rows, throughderived(name, m, c, Eraw, cr, rng))
            end
            t, s, threaded = timing(m, Y, list)
            push!(speed, @sprintf("%s: EQUIP, µs per voxel on one thread: tissue %.1f, CSF %.1f; \
                                   tissue on %d threads %.1f", name, 1e6t, 1e6s,
                                  Threads.nthreads(), 1e6threaded))
        else
            for (label, method) in (("LS", nothing), ("ML", :ml), ("mean", :mean))
                fits = method === nothing ? fit(m, raw) :
                       fit(m, raw; likelihood = :rician, σ, method)
                Eq = quantities(name, fits)
                for c in list
                    cr = method === nothing ?
                         crlb(m, c.θ; c.σ, noise = :rician, secondorder = true) :
                         crlb(m, c.θ; c.σ, noise = :rician, likelihood = :rician, method,
                              secondorder = true)
                    append!(rician, zscores(name, c, Eq, cr, label, noise))
                end
            end
        end
        println("done: $name $noise")
    end
end

writecsv(joinpath(out, "criteria.csv"), rows)
writecsv(joinpath(out, "rician.csv"), rician)
commit = try
    readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`)
catch
    "(not a git checkout)"
end
write(joinpath(out, "equip_versions.txt"),
      "EQUIP $(pkgversion(EQUIP)) at $commit\njulia $VERSION, $(Threads.nthreads()) threads\n" *
      join(speed, "\n") * "\n")

# --- The summaries: the tissue cases decide; CSF is shown apart ---------------------------------

istissue(r) = r.tissue !== :csf
isderived(r) = r.quantity in (:MD, :FA, :AD, :RD, :MK, :AK, :RK, :MKT)
pick(label, model, noise = nothing) =
    filter(r -> r.criterion == label && r.model === model &&
                (noise === nothing || r.noise === noise), rows)
groups(rs) = unique((r.tissue, r.snr) for r in rs)
ingroup(rs, g) = filter(r -> (r.tissue, r.snr) == g, rs)
absz(rs) = [abs.(getfield.(rs, :value)); abs.(getfield.(rs, :p99))]

println("\nEQUIP $(pkgversion(EQUIP)) at $commit; julia $VERSION, $(Threads.nthreads()) threads")
for model_ in (:dti, :dki), noise in (:gaussian, :rician)
    r1, far = pick("1 matched", model_, noise), pick("1 far voxels", model_, noise)
    r3 = pick("3 converged", model_, noise)
    println("\n== $model_, $noise noise. 1: EQUIP against DIPY's NLLS, |difference| / SD (the \
             worst quantity's median, the worst 99th percentile); 3: convergence")
    for g in groups(r1)
        sel, f, cv = ingroup(r1, g), ingroup(far, g), ingroup(r3, g)
        w = argmax(r -> r.value, sel)
        @printf("  %-9s SNR %3d: median %.1e (%s), p99 %.1e; voxels > 0.1 SD %d (lower SSE: \
                 EQUIP %d, DIPY %d; EQUIP on a bound %d); converged %.4f; DIPY not finite %d\n",
                g[1], g[2], w.value, w.quantity, maximum(r -> r.p99, sel), sum(r -> r.value, f),
                sum(r -> r.p99, f), sum(r -> r.extra, f), sum(r -> r.onbound, f),
                minimum(r -> r.value, cv), sum(r -> r.p99, cv))
    end
    t1, t3 = filter(istissue, r1), filter(istissue, r3)
    pass1 = all(r -> r.value < 0.1, t1)
    pass3 = all(r -> r.value >= 0.99, t3) && all(r -> r.p99 == 0, t3)
    @printf("  criterion 1: %s (largest median %.1e); criterion 3: %s (lowest %.4f)\n",
            pass1 ? "PASS" : "FAIL", maximum(r -> r.value, t1), pass3 ? "PASS" : "FAIL",
            minimum(r -> r.value, t3))
end

println("\n== 2: EQUIP's start against DIPY's WLS, the largest |difference| (D / MD, V / MD²)")
for model_ in (:dti, :dki)
    r2 = pick("2 start", model_)
    t2, c2 = filter(istissue, r2), filter(!istissue, r2)
    @printf("  %s, tissue: as written %.1e (%s); first pass clamped in %d voxels; the others \
             %.1e (%s); the clamped against the WLS from the clamped OLS %.1e; left out (on a \
             bound or clipped) %d\n", model_, maximum(r -> r.value, t2),
            all(r -> r.value <= 1e-8, t2) ? "PASS" : "FAIL", sum(r -> r.extra, t2),
            maximum(r -> r.p99, t2), all(r -> r.p99 <= 1e-8, t2) ? "PASS" : "FAIL",
            maximum(r -> r.reproduced, t2), sum(r -> r.leftout, t2))
    @printf("  %s, CSF: as written %.1e; clamped %d; left out %d\n", model_,
            maximum(r -> r.value, c2), sum(r -> r.extra, c2), sum(r -> r.leftout, c2))
end

println("\n== 4: Monte Carlo against crlb (secondorder): |z| of the bias and the SD")
for model_ in (:dti, :dki)
    r4 = filter(r -> isfinite(r.value) && isfinite(r.p99), pick("4 crlb", model_))
    for g in groups(r4)
        sel = ingroup(r4, g)
        z, zp = absz(sel), absz(filter(!isderived, sel))
        w = argmax(r -> max(abs(r.value), abs(r.p99)), sel)
        @printf("  %s %-9s SNR %3d: parameters beyond 3 %2d of %3d, beyond 4 %d; all beyond 3 \
                 %2d of %3d, beyond 4 %2d; worst %s (bias z %.1f, SD z %.1f)\n", model_, g[1],
                g[2], count(>(3), zp), length(zp), count(>(4), zp), count(>(3), z), length(z),
                count(>(4), z), w.quantity, w.value, w.p99)
    end
    for snr in SNRS, (label, sel) in (("parameters", !isderived), ("derived", isderived))
        z = absz(filter(r -> istissue(r) && r.snr == snr && sel(r), r4))
        @printf("  %s tissue, SNR %3d, %-10s: beyond 3 %3d of %4d (%.1f%%), beyond 4 %d\n",
                model_, snr, label, count(>(3), z), length(z), 100count(>(3), z) / length(z),
                count(>(4), z))
    end
    rg = pick("4 through derived", model_)
    for snr in SNRS
        z = absz(filter(r -> r.snr == snr, rg))
        @printf("  %s tissue, SNR %3d, derived from crlb's Gaussian against the fits: beyond 3 \
                 %d of %d, beyond 4 %d, largest %.1f\n", model_, snr, count(>(3), z), length(z),
                count(>(4), z), maximum(z))
    end
end

println("\n== 5: speed")
foreach(s -> println("  ", s), speed)
foreach(l -> println("  DIPY ", l), readlines(joinpath(out, "dipy_timings.csv")))
