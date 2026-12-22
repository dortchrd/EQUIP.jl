# SIR qMT's stage 2 against qMRLab (docs/validation.md, "Stage 2: the design" and "SIR qMT
# against qMRLab"): simulate.jl's data fitted by EQUIP's two SIR models, against fit_qmrlab.m's
# fits of the same values (question 1) and against crlb's prediction (question 2), and EQUIP's
# convergence.
#   julia -t auto --project=bench bench/validation/sir/compare.jl OUTDIR
# Prints each check's verdict; writes OUTDIR/results.csv (every case and quantity) and
# OUTDIR/equip_versions.txt (with EQUIP's timings).
include(joinpath(@__DIR__, "cases.jl"))
using Printf, Statistics
using EQUIP: onbound, init, fit!

const MODELS = (QMTSIR, QMTSIREqualR1)
const CONVERGED = (EQUIP.ConvergedX, EQUIP.ConvergedF, EQUIP.ConvergedG)
const NCRLBDRAWS = 2000               # crlb's draws for the derived quantity (MPF)
const AGREE = 0.1                     # 1: the median |EQUIP − qMRLab| below 0.1 of EQUIP's SD
const SDTOL, BIASTOL = 0.10, 0.2      # 2: crlb's SD within 10% of the fits', its bias 0.2 SD
const MINCONVERGED = 0.99             # 3: the share of a case's voxels converged
const QCOLUMNS = (:PSR, :R1f, :Sf, :M0f, :kmf, :resnorm)      # fit_qmrlab.m's

# A Float64 file of voxels × columns, column-major
readmatrix(path, ncol) = collect(reshape(reinterpret(Float64, read(path)), :, ncol))

# EQUIP's quantities from a fit: its free parameters and MPF
quantities(r) = merge(r.params, derived(r))

# qMRLab's quantities (fit_qmrlab.m's columns): the parameters EQUIP fitted, and MPF from PSR
function qmrlab(name, out, noise, free)
    X = readmatrix(joinpath(out, "qmrlab_$(name)_$(noise).f64"), length(QCOLUMNS))
    q = NamedTuple{QCOLUMNS}(Tuple(X[:, k] for k in eachindex(QCOLUMNS)))
    return merge(NamedTuple{free}(map(n -> q[n], free)), (MPF = q.PSR ./ (1 .+ q.PSR),))
end

# One voxel's fitted parameters, from maps
voxel(θ, names, v) = NamedTuple{names}(Tuple(θ[n][v] for n in names))

# The sum of squared residuals of one voxel's fitted parameters (the others the truth's, fixed)
sse(m, θ, p, y) = sum(abs2, y .- signal(m, merge(θ, p)))

# The truth of every compared quantity
truevalues(m, θ) = merge(θ, derived(m, θ))

# 1. EQUIP against qMRLab on the same values: each quantity's median |difference| over EQUIP's
# SD, in the voxels where both are finite (the others counted). The voxels more than 0.1 SD apart
# in any quantity, by which fit has the lower SSE (the better answer to the same problem) and
# whether EQUIP's is on a bound
function agreement(name, M, noise, list, Y, rE, E, Q)
    rows, bound, P, m = NamedTuple[], onbound(rE), keys(rE.params), model(name, M)
    for c in list
        θ, far = truth(name, c.tissue, M), falses(length(c.voxels))
        for q in keys(E)
            e, d = E[q][c.voxels], Q[q][c.voxels]
            ok = isfinite.(d) .& isfinite.(e)
            diff, sd = abs.(e[ok] .- d[ok]), std(filter(isfinite, e))
            far[ok] .|= diff .> AGREE * sd
            push!(rows, (; check = "1 agreement", fit = name, model = nameof(M), noise,
                         c.tissue, c.snr, quantity = q, value = median(diff) / sd,
                         notfinite = count(!, ok)))
        end
        vs = c.voxels[far]
        ratio = [sse(m, θ, voxel(E, P, v), Y[v, :]) / sse(m, θ, voxel(Q, P, v), Y[v, :])
                 for v in vs]
        push!(rows, (; check = "1 far voxels", fit = name, model = nameof(M), noise, c.tissue,
                     c.snr, quantity = :all, value = length(vs),
                     equiplower = count(<(1 - 1e-9), ratio),
                     qmrlablower = count(>(1 + 1e-9), ratio),
                     onbound = count(v -> any(b[v] for b in bound), vs)))
    end
    return rows
end

# 2. EQUIP's fits against crlb's prediction, each quantity of a case: crlb's SD over the fits'
# less 1, and crlb's bias less the fits' over their SD. 2000 fits know their SD to 1.6% and their
# bias to 0.02 SD, so the tolerances stand clear of chance; a bias error of 0.2 SD moves the RMSE
# by 2%.
function prediction(name, M, noise, fitted, c, E, cr)
    t, rows = truevalues(model(name, M), truth(name, c.tissue, M)), NamedTuple[]
    for q in keys(E)
        e = filter(isfinite, E[q][c.voxels])
        sd, bias = std(e), mean(e) - t[q]
        push!(rows, (; check = "2 prediction", fit = name, model = nameof(M), noise, fitted,
                     c.tissue, c.snr, quantity = q, sdratio = cr.sd[q] / sd - 1,
                     biasdiff = (cr.bias[q] - bias) / sd, notfinite = NDRAWS - length(e), sd,
                     bias, crlbsd = cr.sd[q], crlbbias = cr.bias[q], truth = t[q]))
    end
    return rows
end

# Outside question 2's tolerances, or not finite
off(r) = !(abs(r.sdratio) <= SDTOL && abs(r.biasdiff) <= BIASTOL)

# 3. The share of each case's voxels EQUIP converged in, and qMRLab's results not finite
function convergence(name, M, noise, list, rE, Q)
    return [(; check = "3 convergence", fit = name, model = nameof(M), noise, c.tissue, c.snr,
             quantity = :all, value = count(in(CONVERGED), rE.status[c.voxels]) / NDRAWS,
             qmrlabnotfinite = count(v -> !all(isfinite(x[v]) for x in Q), c.voxels))
            for c in list]
end

# Seconds per voxel: one voxel at a time on one thread (a cache, fit!), as fit_qmrlab.m times
# qMRLab; and the whole dataset on every thread
function timing(m, Y, ch)
    Yt = permutedims(Y)
    cache = init(m; ch...)
    fit!(cache, view(Yt, :, 1))
    serial = @elapsed for v in axes(Yt, 2)
        fit!(cache, view(Yt, :, v))
    end
    fit(m, Y; ch...)
    threaded = @elapsed fit(m, Y; ch...)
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
for name in keys(FITS), noise in (:gaussian, :rician)
    list, ch = cases(name), changes(name)
    Y = readmatrix(joinpath(out, "$(name)_$(noise).f64"), length(FITS[name].protocol.TI))
    σ = reduce(vcat, [fill(c.σ, NDRAWS) for c in list])
    for M in MODELS
        m = model(name, M)
        rE = fit(m, Y; ch...)                              # least squares, as qMRLab's
        E = quantities(rE)
        Q = qmrlab(name, out, noise, keys(rE.params))
        append!(rows, agreement(name, M, noise, list, Y, rE, E, Q))
        append!(rows, convergence(name, M, noise, list, rE, Q))
        if noise === :gaussian              # least squares: crlb's own noise
            for c in list
                cr = crlb(m, truth(name, c.tissue, M); c.σ, noise, secondorder = true,
                          draws = NCRLBDRAWS, ch...)
                append!(rows, prediction(name, M, noise, "least squares", c, E, cr))
            end
            serial, threaded = timing(m, Y, ch)
            push!(speed, @sprintf("%s, %s: EQUIP %.2f µs a voxel on one thread, %.2f on %d \
                                   threads", name, nameof(M), 1e6serial, 1e6threaded,
                                  Threads.nthreads()))
        else                                # the Rician likelihood, as for magnitude data
            R = quantities(fit(m, Y; likelihood = :rician, σ, ch...))
            for c in list
                cr = crlb(m, truth(name, c.tissue, M); c.σ, noise, likelihood = :rician,
                          secondorder = true, draws = NCRLBDRAWS, ch...)
                append!(rows, prediction(name, M, noise, "Rician ML", c, R, cr))
            end
        end
    end
    println("done: $name $noise")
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

pick(check, name, M, noise) =
    filter(r -> r.check == check && r.fit === name && r.model === nameof(M) && r.noise === noise,
           rows)
verdict(ok) = ok ? "PASS" : "FAIL"

println("\nEQUIP $(pkgversion(EQUIP)) at $commit; julia $VERSION, $(Threads.nthreads()) threads")
for name in keys(FITS), M in MODELS, noise in (:gaussian, :rician)
    r1, far = pick("1 agreement", name, M, noise), pick("1 far voxels", name, M, noise)
    r2, r3 = pick("2 prediction", name, M, noise), pick("3 convergence", name, M, noise)
    println("\n== $name, $(nameof(M)), $noise noise")
    w = argmax(r -> r.value, r1)
    @printf("  1. against qMRLab: %s, the largest median %.1e SD (%s, %s, SNR %d); voxels more \
             than 0.1 SD apart %d (lower SSE: EQUIP %d, qMRLab %d; EQUIP's on a bound %d); not \
             finite %d\n", verdict(all(r -> r.value < AGREE, r1)), w.value, w.quantity,
            w.tissue, w.snr, sum(r -> r.value, far), sum(r -> r.equiplower, far),
            sum(r -> r.qmrlablower, far), sum(r -> r.onbound, far), sum(r -> r.notfinite, r1))
    for snr in SNRS
        sel = filter(r -> r.snr == snr, r2)
        ws, wb = argmax(r -> abs(r.sdratio), sel), argmax(r -> abs(r.biasdiff), sel)
        @printf("  2. crlb against the %s fits, SNR %d: %s, %d of %d off; the worst SD %+.1f%% \
                 (%s, %s), the worst bias %+.3f SD (%s, %s)\n", first(sel).fitted, snr,
                verdict(!any(off, sel)), count(off, sel), length(sel), 100ws.sdratio,
                ws.quantity, ws.tissue, wb.biasdiff, wb.quantity, wb.tissue)
    end
    lowest = minimum(r -> r.value, r3)
    @printf("  3. convergence: %s, the lowest %.4f; qMRLab not finite %d\n",
            verdict(lowest >= MINCONVERGED), lowest, sum(r -> r.qmrlabnotfinite, r3))
end

println("\n== speed")
foreach(s -> println("  ", s), speed)
println("  ", replace(readchomp(joinpath(out, "qmrlab_versions.txt")), "\n" => "; "))
for line in readlines(joinpath(out, "qmrlab_timings.csv"))[2:end]
    name, noise, nvox, seconds = split(line, ",")
    noise == "gaussian" || continue
    @printf("  %s: qMRLab %.0f µs a voxel on one thread\n", name,
            1e6 * parse(Float64, seconds) / parse(Int, nvox))
end
