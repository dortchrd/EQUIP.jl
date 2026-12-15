# =================================================================================================
# The command line's words: flags (`--TI 0.01,0.05`), config files made of flags (FSL's
# `--config=` style: one argument per line, `#` comments), and the values flags hold (numbers,
# lists, ranges, text files, parameters' roles).
#
# Every flag but the boolean ones takes exactly one value, the next word, so a negative number
# (`--Sf -0.95`) is a value, never mistaken for a flag. `--name=value` works too.
# =================================================================================================

# The flags without a value: given means true.
const _BOOLEAN = ("help", "stderror")

"""
    Args

A parsed command line: the positional words, and the flags in order (`name => value`; a flag
given twice keeps both, and the last wins). Words from `--config` files come first, so flags
typed on the command line override them.
"""
struct Args
    positional::Vector{String}
    flags::Vector{Pair{String,String}}
end

# Whether a flag was given; its last value; its last value, or `default` when it was not given.
has(a::Args, name) = any(f -> first(f) == name, a.flags)
value(a::Args, name) = last(a.flags[findlast(f -> first(f) == name, a.flags)])
value(a::Args, name, default) = has(a, name) ? value(a, name) : default

# Each flag once, in the order first given, with its last value (what --save writes).
function lastflags(a::Args)
    names = unique(first.(a.flags))
    return [n => value(a, n) for n in names]
end

# The command's words as Args: each flag with its value (the next word, or after `=`), the
# positional words, and the config files' words first; MAT loaded if a word names a MATLAB file.
function parseargs(words::AbstractVector{<:AbstractString})
    words = _withconfigs(String.(words))
    _loadmat(words)

    positional, flags = String[], Pair{String,String}[]
    i = 1
    while i <= length(words)
        w = words[i]
        if startswith(w, "--") && length(w) > 2
            name, eq, val = _split_eq(w[3:end])
            name == "config" && throw(ArgumentError("a config file cannot read another " *
                                                    "(`--config` in one)"))
            if eq
                push!(flags, name => val)
                i += 1
            elseif name in _BOOLEAN
                push!(flags, name => "true")
                i += 1
            else
                i < length(words) || throw(ArgumentError("`--$name` needs a value"))
                push!(flags, name => words[i+1])
                i += 2
            end
        elseif w == "-h"
            push!(flags, "help" => "true")
            i += 1
        else
            push!(positional, w)
            i += 1
        end
    end
    return Args(positional, flags)
end

# The words with each `--config FILE` replaced by the file's words, which come first, so that
# flags typed on the command line override them.
function _withconfigs(words)
    front, rest = String[], String[]
    i = 1
    while i <= length(words)
        w = words[i]
        if w == "--config"
            i < length(words) || throw(ArgumentError("`--config` needs a file"))
            append!(front, configwords(words[i+1]))
            i += 2
        elseif startswith(w, "--config=")
            append!(front, configwords(w[10:end]))
            i += 1
        else
            push!(rest, w)
            i += 1
        end
    end
    return [front; rest]
end

# `name=value` split at its first `=`: (name, true, value); (s, false, "") without one.
function _split_eq(s)
    k = findfirst('=', s)
    k === nothing && return (s, false, "")
    return (s[1:k-1], true, s[k+1:end])
end

"""
    configwords(path) -> Vector{String}

The words of a config file: what one would type on the command line, one flag per line or
several, `#` starting a comment, double quotes around a value with spaces.
"""
function configwords(path::AbstractString)
    isfile(path) || throw(ArgumentError("config file $path: no such file"))
    words = String[]
    for line in eachline(path)
        s = strip(replace(line, r"(^|\s)#.*$" => ""))
        isempty(s) && continue
        for m in eachmatch(r"\"([^\"]*)\"|(\S+)", s)
            push!(words, something(m.captures[1], m.captures[2]))
        end
    end
    return words
end

"""
    saveconfig(path, flags, header)

Write `flags` (`name => value` pairs) as a config file, one per line, after a `#` header: what
`--config path` reads back.
"""
function saveconfig(path::AbstractString, flags, header::AbstractString)
    open(path, "w") do io
        for line in split(header, '\n')
            println(io, "# ", line)
        end
        for (name, val) in flags
            quoted = occursin(r"\s", val) || isempty(val)
            println(io, "--", name, " ", quoted ? "\"" * val * "\"" : val)
        end
    end
    return path
end

# The command as a config file (`--save`): `lead` (the model, the data), the acquisition as the
# model holds it, then the other flags as given; a header saying when, with which EQUIP, and how
# to run it again.
function _savecommand(a::Args, cmd, M, m, lead)
    acq = [String(k) => _valuestring(getfield(m, k)) for k in _flagfields(M)]
    skipped = ("model", "data", "save", "help", "protocol", String.(_flagfields(M))...)
    rest = [f for f in lastflags(a) if !(first(f) in skipped)]
    path = value(a, "save")
    saveconfig(path, [lead; acq; rest], "equip $cmd, saved $(Dates.today()) with EQUIP " *
               "$(pkgversion(EQUIP))\nrun again: equip $cmd --config $path")
    return path
end

# A field's value as a flag holds it: numbers as a comma list (shortest exact form), a Bool, an
# option's function by its name.
_valuestring(v::AbstractVector) = join(repr.(Float64.(v)), ',')
_valuestring(v::Real) = repr(v isa Bool ? v : Float64(v))
_valuestring(f::Function) = String(nameof(f))

"""
    numbers(s, what) -> Vector{Float64}

The numbers a flag gives: a comma list (`0.01,0.05,0.056`), ranges as `start:step:stop`
(`0.01:0.01:0.32`, mixed with lists too), or `@file`, a text file of numbers
([`readvalues`](@ref): one per line, or separated by spaces, an FSL `.bval` as it is), or a
MATLAB file's variable (`@protocol.mat:TE`). `what` names the flag in errors.
"""
function numbers(s::AbstractString, what)
    startswith(s, "@") && return readvalues(s[2:end])
    vals = Float64[]
    for piece in split(s, ','; keepempty = false)
        if occursin(':', piece)
            parts = split(piece, ':')
            length(parts) == 3 || throw(ArgumentError("`--$what`: a range is start:step:stop " *
                                                      "(e.g. 0.01:0.01:0.32), got `$piece`"))
            a, step, b = (_number(p, what) for p in parts)
            r = a:step:b
            isempty(r) && throw(ArgumentError("`--$what`: the range `$piece` is empty"))
            append!(vals, collect(r))
        else
            push!(vals, _number(piece, what))
        end
    end

    isempty(vals) && throw(ArgumentError("`--$what`: no numbers in `$s`"))
    return vals
end

# One number from a flag; an error naming the flag for anything else.
function _number(s, what)
    x = tryparse(Float64, strip(s))
    x === nothing && throw(ArgumentError("`--$what`: `$(strip(s))` is not a number"))
    return x
end

# A whole number from a flag (a count, a seed), written as one (`20`, not `20.0` or `2e1`: a
# number read as a float first could be rounded, as a seed past 2^53 would be); an error naming
# the flag for anything else.
function _whole(s, what)
    x = tryparse(Int, strip(s))
    x === nothing || return x
    _number(s, what)                                   # not a number at all: says so
    throw(ArgumentError("`--$what`: a whole number, got `$(strip(s))`"))
end

# One number as a number, several as a vector: a flag's value as a model's field or a keyword
# takes it.
_scalar(x) = length(x) == 1 ? x[1] : x

"""
    role(name, s, params, info) -> a parameter's setting for `fit`

A parameter's flag, by `fit`'s rules: a number fixes it (`--kmf 12.5`); `free` estimates it,
with a start or bounds if given (`--R1f free,start=0.8,lower=0`); another parameter's name ties
it (`--R1m R1f`); a NIfTI file or a MATLAB array is a map of fixed values (`--Sm sm.nii.gz`,
`--B1 maps.mat:B1`, checked against the data: `info` from `readdata`; `nothing` where there are
no data, so no maps).
"""
function role(name, s::AbstractString, params, info)
    t = strip(s)
    if t == "free" || startswith(t, "free,")
        kw = Pair{Symbol,Float64}[]
        for item in split(t, ',')[2:end]
            k, eq, v = _split_eq(strip(item))
            valid = eq && k in ("start", "lower", "upper")
            valid || throw(ArgumentError("`--$name $s`: after `free`, give start=, lower= or " *
                                         "upper=, e.g. `free,start=0.8,lower=0`"))
            push!(kw, Symbol(k) => _number(v, name))
        end
        return Free(; kw...)
    end

    x = tryparse(Float64, t)
    x === nothing || return x
    Symbol(t) in params && return Symbol(t)

    if _ismapfile(t)
        info === nothing && throw(ArgumentError("`--$name $s`: a map needs data (maps are for " *
                                                "`equip fit`); give a number"))
        return readmap(t, info)
    end
    throw(ArgumentError("`--$name $s`: give a number (fixed), `free` (estimated; " *
        "`free,start=0.8,lower=0`), another parameter's name (a tie: `--R1m R1f`), or a map " *
        "(.nii, .nii.gz, or file.mat:NAME)"))
end

# The parameters' flags as `fit`'s keywords (`kmf = 12.5`, `R1f = Free(...)`), in the order
# given; maps checked against the data's `info` (`nothing`: no data, so no maps).
function _roleflags(a::Args, M, info)
    params = paramnames(M)
    given = [Symbol(n) => role(n, v, params, info)
             for (n, v) in lastflags(a) if Symbol(n) in params]
    return (; given...)
end

# Whether a word names a map: a NIfTI file, or a MATLAB file's array.
_ismapfile(s) = MRImages._isnifti(s) || MRImages._ismat(s)
