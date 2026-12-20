# The data of DTI's and DKI's stage 2 against DIPY (docs/validation.md, "DTI and DKI against
# DIPY"): every case of cases.jl, with Gaussian noise and with Rician noise, written for both
# tools to read.
#   julia --project=bench bench/validation/dti_dki/simulate.jl OUTDIR
# Writes, for each model (dti, dki): NAME.bval and NAME.bvec (FSL's); NAME_gaussian.f64 and
# NAME_rician.f64, Float64, voxels × images, column-major (the voxels of one image together); and
# NAME_cases.csv, each case's voxels (from 1; CSF's last, so that both tools time it apart).
include(joinpath(@__DIR__, "cases.jl"))
using DelimitedFiles

out = only(ARGS)
mkpath(out)
for name in (:dti, :dki)
    m = model(name)
    b, bvec = PROTOCOLS[name]
    writedlm(joinpath(out, "$name.bval"), b', ' ')
    writedlm(joinpath(out, "$name.bvec"), bvec, ' ')

    list = cases(name)
    writedlm(joinpath(out, "$(name)_cases.csv"),
             [("tissue", "orientation", "snr", "first", "last");
              [(c.tissue, c.orientation, c.snr, first(c.voxels), last(c.voxels)) for c in list]],
             ',')
    nvox, n = last(list).voxels[end], length(b)
    gaussian, rician = zeros(nvox, n), zeros(nvox, n)
    rng = Xoshiro(name === :dti ? 1 : 2)
    for c in list
        S = signal(m, c.θ)
        for v in c.voxels, j in 1:n
            real, imaginary = S[j] + c.σ * randn(rng), c.σ * randn(rng)
            gaussian[v, j] = real                          # real-valued data
            rician[v, j] = hypot(real, imaginary)          # the magnitude of complex data
        end
    end
    write(joinpath(out, "$(name)_gaussian.f64"), gaussian)
    write(joinpath(out, "$(name)_rician.f64"), rician)
    println("$name: $nvox voxels × $n images; values below $MIN_SIGNAL (DIPY raises them): ",
            count(<(MIN_SIGNAL), gaussian), " Gaussian, ", count(<(MIN_SIGNAL), rician), " Rician")
end
