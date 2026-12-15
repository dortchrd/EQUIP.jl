# =================================================================================================
# The models the command line offers, and building one from the flags: its acquisition from
# `--TI ...` (one flag per field), a named protocol (`--protocol SIR_5POINT`), and the values
# found beside the data (BIDS sidecars, .bval). Priority: the flags, then a named protocol, then
# the files. `--help` after a model lists its fields and parameters, generated from the model.
# =================================================================================================

# The built-in models, by name (a user's own model is used from Julia).
const MODELS = (; T1IR, R1IR, T1IRTD, R1IRTD, T1SR, R1SR, T1MFA, R1MFA, T2Decay, R2Decay,
                  T2DecayOffset, R2DecayOffset, T2BiexpDecay, R2BiexpDecay, ADCDecay, ADCKurtosis,
                  DTI, DKI, StickZeppelin, StickZeppelinBall, BallStick, WatsonNODDI, BinghamNODDI,
                  IVIM, QMTSIR, QMTSIREqualR1)
# The directional models: their acquisition is each image's b and gradient direction g, read from
# an FSL .bval and .bvec beside the data (as dcm2niix writes them), or from the files the flags
# --bval and --bvec name (eddy's rotated .bvec, say); --b gives the b-values as numbers too.
_directional(M) = (:b, :g) ⊆ fieldnames(M)
# The fields the command line gives as flags: every field but a pulse (an RFPulse, which numbers
# on a command line do not describe: QMTSIR's `pulse`, which is set from Julia)
_flagfields(M) = Tuple(k for k in fieldnames(M) if k !== :pulse)
# The options that take a function, and the functions the command line offers for each, by name
# (`--extraneurite zeppelin`)
const _FUNCTIONS = (; extraneurite = (; tensoraverage, zeppelin))
# The directional models' file flags.
const _ENCODING = ("bval", "bvec", "scaleb")
# Named protocols (acquisitions), by name, and the models each is for.
const _SIR = (QMTSIR, QMTSIREqualR1)
const PROTOCOLS = (; SIR_5POINT = (_SIR, SIR_5POINT), SIR_4POINT = (_SIR, SIR_4POINT),
                     SIR_16POINT = (_SIR, SIR_16POINT))

# The model type a name gives; an error listing the models for any other.
function modeltype(name::AbstractString)
    haskey(MODELS, Symbol(name)) && return MODELS[Symbol(name)]
    throw(ArgumentError("unknown model `$name`; the models: $(join(keys(MODELS), ", "))"))
end

# A model's parameters' names.
paramnames(M) = keys(parameters(M))

"""
    modelarg(a, pos, cmd, synopsis, io) -> the model's name, or nothing

The command's model: `--model NAME`, or the first positional word (taken from `pos`). Without
one, `--help` prints the command's own help (what it takes, the models, how to see one model's
flags) and gives `nothing`, so that `equip fit --help` works as `equip fit QMTSIR --help` does;
otherwise a mistake naming the models.
"""
function modelarg(a::Args, pos, cmd, synopsis, io::IO)
    has(a, "model") && return value(a, "model")
    isempty(pos) || return popfirst!(pos)
    models = join(keys(MODELS), ", ")
    if has(a, "help")
        println(io, "equip $cmd $synopsis\n\nThe models: $models\n\nA model's flags (its " *
                    "acquisition and parameters) and the options: equip $cmd MODEL --help")
        return nothing
    end
    throw(ArgumentError("give the model: `equip $cmd $(split(synopsis, ':')[1])` " *
                        "(the models: $models)"))
end

"""
    buildmodel(M, a::Args, found; warn) -> model

The model of type `M` with its acquisition from, in order of priority: the flags named after
its fields (`--TI 0.01,0.05`; a Bool field, `--magnitude false`; for a directional model,
`--bval` and `--bvec`, the files of its b-values and gradient directions), a named protocol
(`--protocol SIR_5POINT`), and the values found beside the data (`found`, from `readdata`).
A field the flags give that the files also give differently is reported to `warn`.
"""
function buildmodel(M, a::Args, found; warn::IO = stderr)
    fields = _flagfields(M)
    vals = Dict{Symbol,Any}(k => v for (k, v) in pairs(found) if k in fields)   # 3. the files

    if has(a, "protocol")                                     # 2. a named protocol
        merge!(vals, _protocol(M, value(a, "protocol")))
    end

    for k in fields                                           # 1. the flags
        has(a, String(k)) || continue
        k === :g && _directional(M) && throw(ArgumentError("`--g`: give the gradient directions " *
            "as a file, `--bvec FILE` (FSL's .bvec: three rows, x, y and z)"))
        v = _flagvalue(M, k, value(a, String(k)))
        _warndiffers(warn, found, k, v, "--$k")
        vals[k] = v
    end
    _directional(M) && _encodingflags!(vals, a, found, warn)  # 1. --bval and --bvec, files

    return _construct(M, vals)
end

# A named protocol's acquisition, checked to be for model M.
function _protocol(M, name)
    p = Symbol(name)
    haskey(PROTOCOLS, p) || throw(ArgumentError("unknown protocol `$p`; the protocols: " *
                                                "$(join(keys(PROTOCOLS), ", "))"))
    PM, acq = PROTOCOLS[p]
    M in PM || throw(ArgumentError("protocol `$p` is for $(join(nameof.(PM), " or ")), " *
                                   "not $(nameof(M))"))
    return Dict(pairs(acq))
end

# A directional model's --bval and --bvec: the files' b-values and directions, checked together
# (and the directions beside the data checked against --bval's b-values).
function _encodingflags!(vals, a::Args, found, warn)
    if has(a, "bval") && has(a, "b")
        throw(ArgumentError("give the b-values once: --b or --bval"))
    end
    if has(a, "bval")
        vals[:b] = readvalues(value(a, "bval"))
        _warndiffers(warn, found, :b, vals[:b], "--bval")
    end

    if has(a, "bvec")
        G = readbvec(value(a, "bvec"))
        haskey(vals, :b) || throw(ArgumentError("--bvec $(value(a, "bvec")): give the " *
            "b-values too, --bval FILE or --b (no .bval beside the data)"))
        acq = _checkedencoding(vals[:b], G, value(a, "bvec"); scaleb = _scaleb(a))
        vals[:b], vals[:g] = acq.b, acq.g
        _warndiffers(warn, found, :g, vals[:g], "--bvec")
    elseif has(a, "bval") && haskey(vals, :g)               # the directions beside the data
        _checkedencoding(vals[:b], vals[:g], value(a, "bval"))
    end
    return vals
end

# The model from its fields' values; a missing field named, with where to give it.
function _construct(M, vals)
    try
        return M(; vals...)
    catch e
        e isa UndefKeywordError || rethrow()

        k = e.var
        _directional(M) && throw(ArgumentError("$(nameof(M)) needs `$k`: put the FSL .bval and " *
            ".bvec files beside the data, with the data's name (dwi.nii.gz: dwi.bval, dwi.bvec; " *
            "dcm2niix writes them), or name them, --bval FILE --bvec FILE (eddy's rotated " *
            ".bvec, say); they were not found beside the data"))
        hint = M === QMTSIR ? ", or a named protocol (`--protocol SIR_5POINT`)" : ""
        throw(ArgumentError("$(nameof(M)) needs `$k`: give --$k (values in seconds: a comma " *
            "list, start:step:stop, or @file)$hint; the data's sidecar files did not have it"))
    end
end

# A value the flags give that the files beside the data give differently: said, and the flag used
function _warndiffers(warn, found, k, v, flag)
    haskey(found, k) || return
    f = found[k]
    same = length(f) == length(v) && all(i -> isapprox(f[i], v[i]; rtol = 1e-6), eachindex(f, v))
    same || println(warn, "equip: warning: $flag differs from the value in the data's sidecar " *
                          "files ($(_short(f))); using $flag")
end

# The files' value as the warning shows it: the values, or how many there are.
_short(f) = length(f) <= 6 ? string(f) : string(length(f), " values")

# b and the directions checked together (one direction per b-value, unit vectors), naming the file
function _checkedencoding(b, G, file; scaleb = false)
    try
        return diffusionencoding(b, G; scaleb)
    catch e
        e isa Union{ArgumentError,DimensionMismatch} || rethrow()
        throw(ArgumentError("$file: $(e.msg)"))
    end
end

# A field's value from its flag: a function's name (an option that takes one), true or false (a
# Bool), or numbers (one, or a vector)
function _flagvalue(M, k, s)
    haskey(_FUNCTIONS, k) && return _function(s, k)
    fieldtype(M, k) === Bool && return _bool(s, k)
    return _scalar(numbers(s, k))
end

# The function the flag names, from those offered.
function _function(s, k)
    offered = _FUNCTIONS[k]
    haskey(offered, Symbol(s)) && return offered[Symbol(s)]
    throw(ArgumentError("`--$k`: $(join(keys(offered), " or ")), got `$s`"))
end

# --scaleb yes: b-values set by the vectors' lengths (`diffusionencoding`'s `scaleb`)
_scaleb(a) = has(a, "scaleb") && _bool(value(a, "scaleb"), :scaleb)

# A flag's true or false (yes and no, 1 and 0 too).
function _bool(s, k)
    lowercase(s) in ("true", "yes", "1") && return true
    lowercase(s) in ("false", "no", "0") && return false
    throw(ArgumentError("`--$k`: true or false, got `$s`"))
end

# The flags a subcommand accepts for model M: its fields, its parameters, the options.
function _check_flags(a::Args, M, options, cmd)
    fields = String[String(k) for k in _flagfields(M)]
    params = String[String(k) for k in paramnames(M)]
    known = Set([fields; params; options])
    _directional(M) && union!(known, _ENCODING)
    for (name, _) in a.flags
        name in known && continue
        throw(ArgumentError("`--$name` is not a flag of `equip $cmd $(nameof(M))`. Its " *
            "acquisition: $(_flaglist(fields)); its parameters: $(_flaglist(params)); " *
            "options: $(_flaglist(options)). `equip $cmd $(nameof(M)) --help` explains them"))
    end
end

# Names as flags, for a message: --TI, --TD, ...
_flaglist(names) = join("--" .* names, ", ")

"""
    modelhelp(io, M, cmd)

What `equip <cmd> <model> --help` prints: the model's acquisition fields and parameters (from
the model itself: its fields, `parameters(M)`), and how to set them.
"""
function modelhelp(io::IO, M, cmd)
    println(io, "equip $cmd $(nameof(M)): flags named after the model's fields and parameters")
    println(io, "\nAcquisition (times in seconds, angles in degrees, b in s/mm²; a comma list, " *
                "start:step:stop, or @file):")
    if _directional(M)
        println(io, "  (read from the .bval and .bvec beside the data, FSL's, when they are " *
                    "there; the flags override them)")
    end
    for k in _flagfields(M)
        if k === :g && _directional(M)                       # the directions: a file
            println(io, "  --", rpad("bval", 14), "FILE, the b-values (FSL's .bval; or --b, " *
                        "numbers)")
            println(io, "  --", rpad("bvec", 14), "FILE, the gradient directions (FSL's .bvec: " *
                        "eddy's rotated one, say)")
            println(io, "  --", rpad("scaleb", 14), "yes: b-values set by the vectors' lengths " *
                        "(b·|g|², g made unit; for protocols that encode b so)")
            continue
        end
        println(io, "  --", rpad(k, 14), _flagkind(M, k))
    end

    ps = [p for (p, (PM, _)) in pairs(PROTOCOLS) if M in PM]
    if !isempty(ps)
        println(io, "  --", rpad("protocol", 14), join(ps, " | "), " (named acquisitions)")
    end

    println(io, "\nParameters (the model's defaults; change any):")
    for (n, r) in pairs(parameters(M))
        println(io, "  --", rpad(n, 14), _describe(r))
    end

    names = String.(paramnames(M))
    p, q = names[end], names[1]
    println(io, "\nTo change one, e.g.:")
    println(io, "  --", rpad("$p 1.0", 22), "fix at a number")
    println(io, "  --", rpad("$p free", 22), "estimate it (free,start=1.0,lower=0,upper=2: with a ",
            "start or bounds)")
    length(names) > 1 && println(io, "  --", rpad("$p $q", 22), "tie it to another parameter")
    println(io, "  --", rpad("$p $(lowercase(p))map.nii.gz", 22), "fix it to a map (equip fit)")
end

# What a field's flag takes, for the help.
function _flagkind(M, k)
    haskey(_FUNCTIONS, k) && return join(keys(_FUNCTIONS[k]), " or ") * " (the first by default)"
    return fieldtype(M, k) === Bool ? "true or false" : "numbers"
end

# A parameter's role as the help shows it: free with its start and bounds, fixed, or tied.
_describe(r::Free) = "free, start $(_startdescription(r.start)), bounds $(_boundstext(r))"
function _describe(r::Fixed)
    what = r.value isa Symbol ? "fixed: tied to $(r.value)" : "fixed at $(r.value)"
    r.lower === nothing && r.upper === nothing && return what
    return what * "; bounds $(_boundstext(r)) when freed"
end

# A free parameter's start, as the help says it.
_startdescription(s::Function) = "from the acquisition"
_startdescription(s::BestOf) = "the best of $(length(s.values)) values"
function _startdescription(s)
    s === :scale && return "scaled to the data"
    s === :data && return "from the data"
    s === :loglinear && return "the log-linear fit to the data"
    return string(s)
end

# A role's bounds, -Inf and Inf where it has none.
_boundstext(r) = "[$(something(r.lower, -Inf)), $(something(r.upper, Inf))]"
