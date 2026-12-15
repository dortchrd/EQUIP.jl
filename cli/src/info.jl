# =================================================================================================
# equip info FILE... [--find PATTERN]: what is known about data files
#
#   equip info sub-01_T2w.nii.gz               the header, readable; the sidecar's entries; the
#                                              files beside it (.bval, .bvec); what EQUIP reads
#   equip info sub-01_T2w.nii.gz --find echo   only the sidecar's entries whose names contain
#                                              "echo" (any case; nested entries too)
#   equip info data.mat                        a MATLAB file's variables: their sizes and types
#
# A NIfTI file's header is read alone (fast for any size of image). DICOM is converted first,
# with dcm2niix, whose sidecar holds what the DICOM headers say, in BIDS names and units: the
# data dictionary this command shows and searches.
# =================================================================================================

# What `equip info --help` prints.
const _INFO_HELP = """
equip info FILE... [--find PATTERN]

What is known about data files: a NIfTI file's header (readable), its JSON sidecar's entries,
the files beside it (.bval, .bvec), and the values EQUIP reads from them for the models' fields;
a MATLAB file's variables (data.mat, or data.mat:NAME). --find PATTERN shows only the entries
whose names contain PATTERN (any case). DICOM: convert it first with dcm2niix
(dcm2niix -b y -z y -o out/ dicomdir/), which writes the sidecar.
"""

# `equip info`: each file's header, sidecar and what EQUIP reads from it.
function cmd_info(words; io::IO = stdout, err::IO = stderr)
    a = parseargs(words)
    if has(a, "help")
        print(io, _INFO_HELP)
        return 0
    end
    for (n, _) in a.flags
        n in ("find", "help") || throw(ArgumentError("`--$n` is not a flag of `equip info`; " *
                                                     "its flags: --find PATTERN, --help"))
    end
    isempty(a.positional) && throw(ArgumentError("give a file: `equip info sub-01_T2w.nii.gz` " *
                                                 "(NIfTI), or `equip info data.mat`"))

    pattern = has(a, "find") ? value(a, "find") : nothing
    for (k, f) in enumerate(a.positional)
        k > 1 && println(io)
        if MRImages._ismat(f)
            _matinfo(io, f, pattern)
        else
            _niftiinfo(io, f, pattern)
        end
    end
    return 0
end

# A NIfTI file: its header, its sidecar's entries, the files beside it, and what EQUIP reads
# from them; with --find, only the sidecar's matching entries.
function _niftiinfo(io, path, pattern)
    MRImages._isnifti(path) || throw(ArgumentError("$path: equip info reads NIfTI files (.nii, " *
        ".nii.gz) and MATLAB files (.mat); DICOM: convert it with dcm2niix first"))
    isfile(path) || throw(ArgumentError("$path: no such file"))
    sidecar = MRImages.sidecarpath(path)
    meta = MRImages.readsidecar(path)
    println(io, path)
    pattern === nothing || return _findinfo(io, meta, sidecar, pattern)

    h = MRImages._readheader(path)
    _rows(io, headerinfo(h))
    println(io)
    if isfile(sidecar)
        println(io, "sidecar ", basename(sidecar), " (", length(meta), " entries)")
        _rows(io, sort!(collect(meta); by = first))
    else
        println(io, "no sidecar (", basename(sidecar), "): EQUIP takes the acquisition from flags")
    end
    stem = filestem(path)
    for ext in (".bval", ".bvec")
        isfile(stem * ext) && println(io, "beside it: ", basename(stem * ext))
    end
    _readsinfo(io, path, meta, h, stem)
end

# --find: the sidecar's entries whose names match, nothing else.
function _findinfo(io, meta, sidecar, pattern)
    if !isfile(sidecar)
        println(io, "  no sidecar (", basename(sidecar), ")")
        return
    end
    found = findmeta(meta, pattern)
    if isempty(found)
        println(io, "  no entry of ", basename(sidecar), " matches `", pattern, "`")
    else
        _rows(io, found)
    end
    return
end

# What readdata finds for the models' fields, one value per volume, and where each comes from.
function _readsinfo(io, path, meta, h, stem)
    n = h.dim[1] >= 4 ? Int(h.dim[5]) : 1
    found = try
        EQUIP._found([path], [meta], [n])
    catch e
        e isa ArgumentError || rethrow()
        println(io, "\nEQUIP cannot use these values: ", e.msg)
        return
    end
    isempty(found) && return

    println(io, "\nEQUIP reads, for the models' fields (", n, n == 1 ? " volume)" : " volumes)")
    source = Dict{Symbol,String}(f => String(k) for (k, f) in pairs(EQUIP._BIDS))
    source[:b] = basename(stem * ".bval")
    source[:g] = basename(stem * ".bvec")
    rows = [String(f) * " (from " * source[f] * ")" => v
            for (f, v) in sort!(collect(found); by = first)]
    _rows(io, rows)
end

# A MATLAB file's variables (or one), with their sizes and types. MAT is loaded already: the
# command's words named a .mat file (mat.jl).
function _matinfo(io, path, pattern)
    file, name = MRImages._matpath(path)
    if name === nothing
        vars = MRImages.readmat(file)
    else
        vars = Dict{String,Any}(name => MRImages.readmat(file, name))
    end

    println(io, path)
    names = sort!(collect(keys(vars)))
    pattern === nothing || filter!(n -> occursin(lowercase(pattern), lowercase(n)), names)
    if isempty(names)
        println(io, "  no variable matches `", pattern, "`")
        return
    end
    _rows(io, [n => _matsummary(vars[n]) for n in names])
end

# A MATLAB variable as listed: its size and type, and its values when there are a few numbers.
function _matsummary(x::AbstractArray)
    kind = "$(join(size(x), "×")) $(eltype(x))"
    few = length(x) <= 6 && ndims(x) <= 2 && eltype(x) <: Real
    few || return kind
    return kind * ": " * join(_cell.(vec(x)), ", ")
end

# Anything else (a struct, a string, a number) as `equip info` shows a sidecar's value.
_matsummary(x) = _value(x)

# Name–value rows, the names aligned; long values shortened.
function _rows(io, rows)
    w = min(30, maximum(r -> length(first(r)), rows; init = 0))
    for (k, v) in rows
        println(io, "  ", rpad(k, w), "  ", v isa AbstractString ? _clip(v) : _value(v))
    end
end

# A value as a row shows it: a short vector whole, a long one by its first five, an object by
# its number of entries; clipped.
_value(v) = _clip(_valuetext(v))
_valuetext(v) = _cell(v)
_valuetext(v::AbstractDict) = "{…}  ($(length(v)) entries: --find to list them)"
function _valuetext(v::AbstractVector)
    length(v) <= 6 && return "[" * join(_cell.(v), ", ") * "]"
    return "[" * join(_cell.(v[1:5]), ", ") * ", …]  ($(length(v)) values)"
end

# One value as text: a string as it is, a float with all its digits, anything else by `string`.
_cell(x) = string(x)
_cell(x::AbstractString) = x
_cell(x::AbstractFloat) = repr(x)

# A text cut to 100 characters.
_clip(s) = length(s) > 100 ? first(s, 99) * "…" : s
