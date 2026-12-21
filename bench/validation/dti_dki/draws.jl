# crlb's derived quantities by draws (`draws = 2000`) against EQUIP's own fits of the Gaussian data
# (criteria.csv's "4 crlb" rows: 2000 noisy voxels a case), every tissue but CSF, its three
# orientations, SNR 20, 50 and 100: each derived quantity's bias and SD, z counting both standard
# errors (the fits' and the draws'), with and without `secondorder` (docs/decisions.md,
# 2026-12-20). Measured 2026-12-21, the draws by Cholesky: with it, every bias and SD within 4
# (the largest SD error 6.9%, DKI at SNR 20); without it, DKI at SNR 20 has 13 of 72 biases beyond
# 4. (By eigenvectors, before: with it, one beyond, MKT in white matter at SNR 20, 9.8% off;
# without it, 6 of 72.)
#
#   julia -t auto --project=bench bench/validation/dti_dki/draws.jl OUTDIR
#
# OUTDIR: the folder compare.jl wrote criteria.csv to (about three minutes, most of it compiling).
include(joinpath(@__DIR__, "cases.jl"))
using Printf

# The fits' bias and SD of each case and derived quantity, from criteria.csv
function fitted(path)
    rows = readlines(path)
    hdr = split(rows[1], ',')
    ib, is = (findfirst(==(h), hdr) for h in ("bias", "sd"))
    out = Dict{Any,NTuple{2,Float64}}()
    for r in rows[2:end]
        f = split(r, ',')
        f[1] == "4 crlb" || continue
        key = (Symbol(f[2]), Symbol(f[4]), parse(Int, f[5]), parse(Int, f[6]), Symbol(f[7]))
        out[key] = (parse(Float64, f[ib]), parse(Float64, f[is]))
    end
    return out
end

const FITS = fitted(joinpath(ARGS[1], "criteria.csv"))
const N = 2000                                   # draws

# z of the draws' SD and bias against the fits' (n fits, N draws), and the SD's relative error
function zs(fit, r, q)
    bmc, sdmc = fit
    z_sd = (sdmc - r.sd[q]) / (sdmc * sqrt(1 / (2(NDRAWS - 1)) + 1 / (2(N - 1))))
    z_bias = (bmc - r.bias[q]) / sqrt(sdmc^2 / NDRAWS + r.sd[q]^2 / N)
    return z_sd, z_bias, abs(r.sd[q] / sdmc - 1)
end

for secondorder in (false, true), name in (:dti, :dki)
    m = model(name)
    qs = name == :dti ? (:MD, :FA, :AD, :RD) : (:MD, :FA, :AD, :RD, :MK, :AK, :RK, :MKT)
    for snr in SNRS
        sd4 = bias4 = count = 0
        worst, where = 0.0, ""
        for c in cases(name)
            (c.tissue == :csf || c.snr != snr) && continue
            r = crlb(m, c.θ; σ = c.σ, draws = N, secondorder)
            for q in qs
                z_sd, z_bias, e = zs(FITS[(name, c.tissue, c.orientation, c.snr, q)], r, q)
                sd4 += abs(z_sd) > 4
                bias4 += abs(z_bias) > 4
                count += 1
                e > worst && ((worst, where) = (e, "$(c.tissue) $(c.orientation) $q"))
            end
        end
        @printf("%-5s %s SNR %3d: SD %2d, bias %2d of %d beyond 4; largest SD error %4.1f%% (%s)\n",
                secondorder ? "2nd" : "first", name, snr, sd4, bias4, count, 100worst, where)
    end
end
