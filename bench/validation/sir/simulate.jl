# The data of SIR qMT's stage 2 against qMRLab (docs/validation.md, "SIR qMT against qMRLab"):
# every case of cases.jl, with Gaussian noise and with Rician noise, written for both tools to
# read (a few seconds, after EQUIP's first load).
#   julia --project=bench bench/validation/sir/simulate.jl OUTDIR
# Writes, for each fit (sir4, sir16): NAME_protocol.csv (TI and TD, s); NAME_settings.csv (the
# settings fit_qmrlab.m matches: kmf estimated or not, kmf where fixed, kmf's lower bound when
# estimated, Sm, Sf's lower bound);
# NAME_gaussian.f64 and NAME_rician.f64, Float64, voxels × images, column-major (the voxels of
# one image together); and NAME_cases.csv, each case's voxels (from 1).
include(joinpath(@__DIR__, "cases.jl"))
using DelimitedFiles, Random

out = only(ARGS)
mkpath(out)
for name in keys(FITS)
    m = model(name)
    (; TI, TD) = FITS[name].protocol
    writedlm(joinpath(out, "$(name)_protocol.csv"), [("TI", "TD"); collect(zip(TI, TD))], ',')
    θ = truth(name, first(TISSUES))
    writedlm(joinpath(out, "$(name)_settings.csv"),
             [("kmf_free", "kmf", "kmf_lower", "Sm", "Sf_lower");
              (Int(haskey(changes(name), :kmf)), KMF, parameters(m).kmf.lower, θ.Sm,
               parameters(m).Sf.lower)], ',')

    list = cases(name)
    writedlm(joinpath(out, "$(name)_cases.csv"),
             [("tissue", "snr", "first", "last");
              [(c.tissue, c.snr, first(c.voxels), last(c.voxels)) for c in list]],
             ',')
    nvox, n = last(list).voxels[end], length(TI)
    gaussian, rician = zeros(nvox, n), zeros(nvox, n)
    rng = Xoshiro(name === :sir4 ? 1 : 2)
    for c in list
        S = signal(m, truth(name, c.tissue))                 # magnitude: |M0f·Mzf(TI)|
        for v in c.voxels, j in 1:n
            real, imaginary = S[j] + c.σ * randn(rng), c.σ * randn(rng)
            gaussian[v, j] = real                          # real-valued data
            rician[v, j] = hypot(real, imaginary)          # the magnitude of complex data
        end
    end
    write(joinpath(out, "$(name)_gaussian.f64"), gaussian)
    write(joinpath(out, "$(name)_rician.f64"), rician)
    println("$name: $nvox voxels × $n images")
end
