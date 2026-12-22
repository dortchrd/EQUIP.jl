# DTI's and DKI's stage 2 against DIPY (docs/validation.md, "Stage 2: the design" and "DTI and
# DKI against DIPY"): simulate.jl's data fitted by EQUIP, against fit_dipy.py's fits of the same
# values (question 1) and against crlb's prediction (question 2), and EQUIP's convergence.
#   julia -t auto --project=bench bench/validation/dti_dki/compare.jl OUTDIR
# Prints each check's verdict; writes OUTDIR/results.csv (every case and quantity) and
# OUTDIR/equip_versions.txt (with EQUIP's timings).
include(joinpath(@__DIR__, "cases.jl"))
using Printf, Statistics
using EQUIP: onbound, init, fit!

const DERIVED = (dti = (:MD, :FA, :AD, :RD), dki = (:MD, :FA, :AD, :RD, :MK, :AK, :RK, :MKT))
const CONVERGED = (EQUIP.ConvergedX, EQUIP.ConvergedF, EQUIP.ConvergedG)
const NCRLBDRAWS = 2000               # crlb's draws for the derived quantities
const AGREE = 0.1                     # 1: the median |EQUIP − DIPY| below 0.1 of EQUIP's SD
const SDTOL, BIASTOL = 0.10, 0.2      # 2: crlb's SD within 10% of the fits', its bias 0.2 SD
const MINCONVERGED = 0.99             # 3: the share of a case's voxels converged
pnames(name) = keys(parameters(model(name)))
qnames(name) = (pnames(name)..., DERIVED[name]...)

# A Float64 file of voxels × columns, column-major
readmatrix(path, ncol) = collect(reshape(reinterpret(Float64, read(path)), :, ncol))

# EQUIP's quantities from a fit: its parameters and the derived ones compared
quantities(name, r) = merge(r.params, NamedTuple{DERIVED[name]}(derived(r)))

# DIPY's quantities (fit_dipy.py's columns)
function dipy(name, out, noise)
    q = qnames(name)
    X = readmatrix(joinpath(out, "dipy_$(name)_$(noise).f64"), length(q))
    return NamedTuple{q}(Tuple(X[:, k] for k in eachindex(q)))
end

# One voxel's parameters, from maps
voxel(θ, names, v) = NamedTuple{names}(Tuple(θ[n][v] for n in names))

# The sum of squared residuals of one voxel's parameters against its data
sse(m, p, y) = sum(abs2, y .- signal(m, p))

# The truth of every compared quantity
truevalues(name, θ) = merge(θ, NamedTuple{DERIVED[name]}(derived(model(name), θ)))

# 1. EQUIP against DIPY on the same values: each quantity's median |difference| over EQUIP's SD,
# in the voxels where both are finite (the others counted). The voxels more than 0.1 SD apart in
# any quantity, by which fit has the lower SSE (the better answer to the same problem) and
# whether EQUIP's is on a bound
function agreement(name, noise, list, m, Y, rE, E, Dp)
    rows, bound, P = NamedTuple[], onbound(rE), pnames(name)
    for c in list
        far = falses(length(c.voxels))
        for q in qnames(name)
            e, d = E[q][c.voxels], Dp[q][c.voxels]
            ok = isfinite.(d) .& isfinite.(e)
            diff, sd = abs.(e[ok] .- d[ok]), std(filter(isfinite, e))
            far[ok] .|= diff .> AGREE * sd
            push!(rows, (; check = "1 agreement", model = name, noise, c.tissue, c.snr,
                         quantity = q, value = median(diff) / sd, notfinite = count(!, ok)))
        end
        vs = c.voxels[far]
        ratio = [sse(m, voxel(E, P, v), Y[v, :]) / sse(m, voxel(Dp, P, v), Y[v, :]) for v in vs]
        push!(rows, (; check = "1 far voxels", model = name, noise, c.tissue, c.snr,
                     quantity = :all, value = length(vs), equiplower = count(<(1 - 1e-9), ratio),
                     dipylower = count(>(1 + 1e-9), ratio),
                     onbound = count(v -> any(b[v] for b in bound), vs)))
    end
    return rows
end

# 2. EQUIP's fits against crlb's prediction, each quantity of a case: crlb's SD over the fits'
# less 1, and crlb's bias less the fits' over their SD. 2000 fits know their SD to 1.6% and their
# bias to 0.02 SD, so the tolerances stand clear of chance; a bias error of 0.2 SD moves the RMSE
# by 2%.
function prediction(name, noise, fitted, c, E, cr)
    t, rows = truevalues(name, c.θ), NamedTuple[]
    for q in qnames(name)
        e = filter(isfinite, E[q][c.voxels])
        sd, bias = std(e), mean(e) - t[q]
        push!(rows, (; check = "2 prediction", model = name, noise, fitted, c.tissue, c.snr,
                     quantity = q, sdratio = cr.sd[q] / sd - 1, biasdiff = (cr.bias[q] - bias) / sd,
                     notfinite = NDRAWS - length(e), sd, bias, crlbsd = cr.sd[q],
                     crlbbias = cr.bias[q], truth = t[q]))
    end
    return rows
end

# Outside question 2's tolerances, or not finite
off(r) = !(abs(r.sdratio) <= SDTOL && abs(r.biasdiff) <= BIASTOL)

# 3. The share of each case's voxels EQUIP converged in, and DIPY's results not finite
function convergence(name, noise, list, rE, Dp)
    return [(; check = "3 convergence", model = name, noise, c.tissue, c.snr, quantity = :all,
             value = count(in(CONVERGED), rE.status[c.voxels]) / NDRAWS,
             dipynotfinite = count(v -> !all(isfinite(x[v]) for x in Dp), c.voxels))
            for c in list]
end

# Seconds per voxel: one voxel at a time on one thread (a cache, fit!), as fit_dipy.py times
# DIPY; and the whole dataset on every thread
function timing(m, Y)
    Yt = permutedims(Y)
    cache = init(m)
    fit!(cache, view(Yt, :, 1))
    serial = @elapsed for v in axes(Yt, 2)
        fit!(cache, view(Yt, :, v))
    end
    fit(m, Y)
    threaded = @elapsed fit(m, Y)
    return serial / size(Y, 1), threaded / size(Y, 1)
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
rows, speed = NamedTuple[], String[]
for name in (:dti, :dki)
    m, list = model(name), cases(name)
    n = length(PROTOCOLS[name][1])
    σ = reduce(vcat, [fill(c.σ, NDRAWS) for c in list])
    for noise in (:gaussian, :rician)
        raw = readmatrix(joinpath(out, "$(name)_$(noise).f64"), n)
        Y = max.(raw, MIN_SIGNAL)                            # the values DIPY fits
        rE = fit(m, Y)
        Dp = dipy(name, out, noise)
        append!(rows, agreement(name, noise, list, m, Y, rE, quantities(name, rE), Dp))
        append!(rows, convergence(name, noise, list, rE, Dp))
        if noise === :gaussian              # least squares on the raw values: crlb's own noise
            E = quantities(name, fit(m, raw))
            for c in list
                cr = crlb(m, c.θ; c.σ, noise, secondorder = true, draws = NCRLBDRAWS)
                append!(rows, prediction(name, noise, "least squares", c, E, cr))
            end
            serial, threaded = timing(m, Y)
            push!(speed, @sprintf("%s: EQUIP %.1f µs a voxel on one thread, %.1f on %d threads",
                                  name, 1e6serial, 1e6threaded, Threads.nthreads()))
        else                                # the Rician likelihood, as for magnitude data
            E = quantities(name, fit(m, raw; likelihood = :rician, σ))
            for c in list
                cr = crlb(m, c.θ; c.σ, noise, likelihood = :rician, secondorder = true,
                          draws = NCRLBDRAWS)
                append!(rows, prediction(name, noise, "Rician ML", c, E, cr))
            end
        end
        println("done: $name $noise")
    end
end

writecsv(joinpath(out, "results.csv"), rows)
commit = try
    readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`)
catch
    "(not a git checkout)"
end
write(joinpath(out, "equip_versions.txt"),
      "EQUIP $(pkgversion(EQUIP)) at $commit\njulia $VERSION, $(Threads.nthreads()) threads\n" *
      join(speed, "\n") * "\n")

# --- The verdicts --------------------------------------------------------------------------------

pick(check, model, noise) =
    filter(r -> r.check == check && r.model === model && r.noise === noise, rows)
verdict(ok) = ok ? "PASS" : "FAIL"

println("\nEQUIP $(pkgversion(EQUIP)) at $commit; julia $VERSION, $(Threads.nthreads()) threads")
for model_ in (:dti, :dki), noise in (:gaussian, :rician)
    r1, far = pick("1 agreement", model_, noise), pick("1 far voxels", model_, noise)
    r2, r3 = pick("2 prediction", model_, noise), pick("3 convergence", model_, noise)
    println("\n== $model_, $noise noise")
    w = argmax(r -> r.value, r1)
    @printf("  1. against DIPY's NLLS: %s, the largest median %.1e SD (%s, %s, SNR %d); voxels \
             more than 0.1 SD apart %d (lower SSE: EQUIP %d, DIPY %d; EQUIP's on a bound %d); \
             not finite %d\n", verdict(all(r -> r.value < AGREE, r1)), w.value, w.quantity,
            w.tissue, w.snr, sum(r -> r.value, far), sum(r -> r.equiplower, far),
            sum(r -> r.dipylower, far), sum(r -> r.onbound, far), sum(r -> r.notfinite, r1))
    for snr in SNRS
        sel = filter(r -> r.snr == snr, r2)
        ws, wb = argmax(r -> abs(r.sdratio), sel), argmax(r -> abs(r.biasdiff), sel)
        @printf("  2. crlb against the %s fits, SNR %d: %s, %d of %d off; the worst SD %+.1f%% \
                 (%s, %s), the worst bias %+.3f SD (%s, %s)\n", first(sel).fitted, snr,
                verdict(!any(off, sel)), count(off, sel), length(sel), 100ws.sdratio,
                ws.quantity, ws.tissue, wb.biasdiff, wb.quantity, wb.tissue)
    end
    lowest = minimum(r -> r.value, r3)
    @printf("  3. convergence: %s, the lowest %.4f; DIPY not finite %d\n",
            verdict(lowest >= MINCONVERGED), lowest, sum(r -> r.dipynotfinite, r3))
end

println("\n== speed")
foreach(s -> println("  ", s), speed)
for line in readlines(joinpath(out, "dipy_timings.csv"))[2:end]
    name, noise, nvox, seconds = split(line, ",")[1:4]
    noise == "gaussian" || continue
    @printf("  %s: DIPY's NLLS %.1f µs a voxel on one thread\n", name,
            1e6 * parse(Float64, seconds) / parse(Int, nvox))
end
