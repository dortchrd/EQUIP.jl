# =================================================================================================
# equip design MODEL [flags]: a protocol optimized for a set of scenarios (Eq. 5 of Dortch et al.,
# MRM 2018, by default), starting from one given
#
#   equip design QMTSIR --protocol SIR_4POINT --tissue SIR_WM_I,SIR_WM_II,SIR_GM,SIR_lesion \
#       --snr 200 --kmf 12.5 --acquisition TI=0.01..10,TD=0.01..10 --readout 0.3 --out sir4.cnf
#   equip fit --config sir4.cnf sir.nii.gz                 # fit data acquired with it
#
# The scenarios as for `equip crlb` (tissues, --truth, --vary for a box of true values, the fit's
# flags); the acquisition to optimize with its bounds (`NAME=lower..upper`, `..` so a bound is
# not read as a range), `--shared TD` for one value for every point; the scan time by
# `--readout` (SIR-FSE: Σ(TI + TD + readout)) or `--scantime`, a Julia expression of the model's
# fields (`"sum(TI .+ TD .+ 0.3)"`, run as given); `--constraint` likewise, its values ≥ 0.
# Parameter weights (Eq. 5's Wⱼ) are `--weights PSR=1,R1f=0`; numbers (`--weights 1,2,4`) are the
# fit's weights per observation, as elsewhere.
#
# crlb's protocol is checked by simulated fits, and polished by them where crlb is wrong (EQUIP's
# `design`); `--crlbonly yes` skips the check, `--noise rician` makes it on magnitude images.
# =================================================================================================

# The flags `equip design` takes besides the model's fields and parameters.
const _DESIGN_OPTIONS = ["model", "protocol", "tissue", "truth", "vary", "weights", "snr", "sigma",
                         "averages", "acquisition", "shared", "readout", "scantime", "constraint",
                         "budget", "aggregate", "cov", "noise", "crlbonly", "starts",
                         "generations", "seed", "out", "save", "help"]

# `equip design`: the protocol optimized for the scenarios, printed and written.
function cmd_design(words; io::IO = stdout, err::IO = stderr)
    a = parseargs(words)
    pos = copy(a.positional)
    model = modelarg(a, pos, "design",
                     "MODEL [flags]: a protocol optimized for a set of scenarios", io)
    model === nothing && return 0                # `equip design --help`: printed
    isempty(pos) || throw(ArgumentError("`equip design` takes no files (`$(pos[1])`)"))
    M = modeltype(model)
    has(a, "help") && return _designhelp(io, M)
    _check_flags(a, M, _DESIGN_OPTIONS, "design")

    # The scenarios and the noise, as for `equip crlb`
    m = buildmodel(M, a, Dict{Symbol,Vector{Float64}}(); warn = err)
    params = paramnames(M)
    roles, fitweights = _fitflags(a, M)
    pweights = _parameterweights(a) ? _assignments(value(a, "weights"), "weights", params) : (;)
    truths, several, truthaxes = _truths(m, a)
    vary = several ? merge(truthaxes, _vary(a, params)) : _vary(a, params)
    set = scenarios(M, several ? truths : [truths]; vary, weights = fitweights, roles...)
    lvl = _noiselevel(a)
    if haskey(lvl, :snr) && lvl.snr isa AbstractVector
        throw(ArgumentError("`equip design` takes one noise level (--snr 200)"))
    end

    # What to optimize, within what, and how the scenarios' values combine
    has(a, "acquisition") || throw(ArgumentError("give what to optimize, with its bounds: " *
        "--acquisition $(join(("$k=lower..upper" for k in _optimizable(M)), ","))"))
    acquisition = _bounds(value(a, "acquisition"), M)
    shared = has(a, "shared") ? Tuple(Symbol.(split(value(a, "shared"), ','))) : ()
    scantime = _scantime(a, M)
    constraint = value(a, "constraint", nothing)
    constraints = constraint === nothing ? nothing : _expression(M, constraint, "constraint")
    budget = has(a, "budget") ? _number(value(a, "budget"), "budget") : nothing
    aggregate = _aggregate(value(a, "aggregate", "max"))
    cov = Symbol(value(a, "cov", "sandwich"))
    noise = Symbol(value(a, "noise", "gaussian"))
    crlbonly = _bool(value(a, "crlbonly", "no"), :crlbonly)
    has(a, "save") && _savecommand(a, "design", M, m, ["model" => model])

    d = ProtocolDesign(m, set; lvl..., acquisition, scantime, constraints, shared,
                       weights = pweights, budget, aggregate, cov, noise)
    starts = _whole(value(a, "starts", "8"), "starts")
    generations = _whole(value(a, "generations", "1000"), "generations")
    rng = has(a, "seed") ? Xoshiro(_whole(value(a, "seed"), "seed")) : Xoshiro()
    res = design(d; crlbonly, starts, generations, rng)
    values = _givenandrounded(d, res, m)
    _printdesign(io, res, m, acquisition, values)
    has(a, "out") && _writeprotocol(io, value(a, "out"), model, M, res, values)
    return 0
end

# `equip design MODEL --help`: the model's flags, then the design's options.
function _designhelp(io, M)
    modelhelp(io, M, "design")
    println(io, """

    The protocol to compare with: the acquisition flags or --protocol (it sets the number of
    points; the search starts from random values, not from it).
    The scenarios: --tissue NAME,NAME,..., --truth NAME=value,..., --vary NAME=values, and the
    fit's flags. The noise: --snr or --sigma, --averages.
    To optimize: --acquisition NAME=lower..upper,..., --shared NAME.
    The scan time: --readout SECONDS (Σ(TI + TD + readout)) or --scantime EXPR (the model's
    fields by name: "sum(TI .+ TD .+ 0.3)"); --constraint EXPR (values ≥ 0).
    Eq. 5: --weights PSR=1,R1f=0 (per parameter), --budget SECONDS, --aggregate max or mean,
    --cov sandwich or biased. The search: --starts N, --generations N, --seed N.
    Simulated fits then check the protocol found (--noise gaussian or rician), by the same
    aggregate, and polish it where crlb is wrong; --crlbonly yes: crlb's protocol, unchecked.
    --out FILE: the optimized protocol as a config file (equip fit --config FILE data.nii.gz).""")
    return 0
end

# The fields one can optimize: the numbers (not a Bool, nor an option's function).
_optimizable(M) = [k for k in _flagfields(M) if fieldtype(M, k) !== Bool && !haskey(_FUNCTIONS, k)]

# `--aggregate`: how the scenarios' values combine, the worst (max, the default) or the mean.
function _aggregate(s)
    s in ("max", "maximum") && return maximum
    s == "mean" && return v -> sum(v) / length(v)
    throw(ArgumentError("`--aggregate`: max or mean, got `$s`"))
end

# The given protocol's value and the rounded result's, to compare: by crlb, or where the result
# was polished by fits (crlb is wrong there) both by simulated fits of the same noise.
function _givenandrounded(d, res, m)
    polished = res.fits !== nothing && res.fits.polished
    polished || return (given = d(m), rounded = res.rounded_value, how = "")
    score(p) = montecarlo(d, p; n = 1000, rng = Xoshiro(1)).value
    return (given = score(m), rounded = score(res.rounded), how = " by fits")
end

# The search's result, then the given protocol's value and how the rounded one compares.
function _printdesign(io, res, m, acquisition, values)
    show(io, MIME"text/plain"(), res)
    given = join(("$k = $(getfield(m, k))" for k in keys(acquisition)), ", ")
    println(io, "\n  given:    ", given, ": value", values.how, " ",
            round(values.given; sigdigits = 6))
    println(io, "  ", _comparison(values.rounded, values.given), values.how)
end

# The rounded protocol's value against the given protocol's, in words: below (better) or above
# (worse, as after a search too short to converge), by a percentage; a whole one from 100% up,
# which a short search can reach many times over (as a BigInt: a poor protocol's can pass
# typemax(Int)). A value that is not finite (a constraint broken, a parameter the data cannot
# determine) has nothing to compare with, nor has a percentage of 0; a ratio past the largest
# Float64 is said in words.
function _comparison(rounded, start)
    isfinite(start) || return "the given protocol has no finite value to compare with"
    isfinite(rounded) || return "the rounded protocol has no finite value to compare with"
    rounded == start && return "the rounded protocol's value equals the given protocol's"
    iszero(start) && return "the given protocol's value is 0, with no percentage to compare by"

    word = rounded < start ? "below" : "above"
    change = 100 * abs(1 - rounded / start)
    isfinite(change) ||
        return "the rounded protocol's value is $word the given protocol's, by a ratio too " *
               "large to compute"

    percent = change >= 100 ? string(round(BigInt, change)) : string(round(change; digits = 2))
    return "the rounded protocol's value is $percent% $word the given protocol's"
end

# `--out FILE`: the rounded protocol as a config file, to fit data acquired with it.
function _writeprotocol(io, path, model, M, res, values)
    acq = [String(k) => _valuestring(getfield(res.rounded, k)) for k in _flagfields(M)]
    short(x) = string(round(x; sigdigits = 6))
    header = "equip design: $model optimized, Eq. 5 value$(values.how) " *
             "$(short(values.rounded)) (start $(short(values.given)))\n" *
             "fit data acquired with it: equip fit --config $path DATA.nii.gz"
    saveconfig(path, [["model" => model]; acq], header)
    println(io, "\nwrote ", path)
end

# `NAME=lower..upper,...`: the acquisition fields to optimize, with their bounds.
function _bounds(s, M)
    out = Pair{Symbol,Tuple{Float64,Float64}}[]
    for item in split(s, ','; keepempty = false)
        k, eq, v = _split_eq(strip(item))
        r = split(v, "..")
        (eq && length(r) == 2) || throw(ArgumentError("`--acquisition`: give NAME=lower..upper, " *
                                                     "e.g. TI=0.01..10; got `$item`"))
        Symbol(k) in _flagfields(M) || throw(ArgumentError("`--acquisition`: `$k` is not a " *
            "field of $(nameof(M)) ($(join(_flagfields(M), ", ")))"))
        push!(out, Symbol(k) => (_number(r[1], "acquisition"), _number(r[2], "acquisition")))
    end
    return (; out...)
end

# The scan time: --readout (SIR-FSE: Σ(TI + TD + readout)) or a Julia expression of the fields.
function _scantime(a, M)
    has(a, "scantime") && return _expression(M, value(a, "scantime"), "scantime")
    if has(a, "readout")
        (:TI in _flagfields(M) && :TD in _flagfields(M)) || throw(ArgumentError("`--readout` is " *
            "for a protocol of TI and TD (Σ(TI + TD + readout)); give --scantime EXPR for " *
            "$(nameof(M))"))
        r = _number(value(a, "readout"), "readout")
        return m -> sum(m.TI .+ m.TD .+ r)
    end
    throw(ArgumentError("give the scan time: --readout SECONDS (Σ(TI + TD + readout), SIR-FSE) " *
        "or --scantime EXPR, a Julia expression of $(nameof(M))'s fields " *
        "($(join(_flagfields(M), ", "))), e.g. \"sum(TI .+ TD .+ 0.3)\""))
end

# A Julia expression of the model's fields, as a function of the protocol (run as given: the
# user's own command). Made at run time, so called through `invokelatest`.
function _expression(M, s, what)
    ex = Meta.parse(s; raise = false)
    if ex isa Expr && ex.head in (:error, :incomplete)
        throw(ArgumentError("`--$what`: `$s` is not a Julia expression"))
    end
    lets = [:($k = getfield(m, $(QuoteNode(k)))) for k in _flagfields(M)]
    f = Core.eval(@__MODULE__, :(m -> let $(lets...); $ex; end))
    return m -> Base.invokelatest(f, m)
end
