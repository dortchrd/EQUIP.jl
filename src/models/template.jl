# =================================================================================================
# newmodel: a model file to edit, written for you
#
#   newmodel(:StretchedDecay; acquisition = [:TE], parameters = [:S0, :T2, :beta])
#                                    a blank model: the struct, parameters and signal! with TODOs
#   newmodel(StretchedDecay)         a model made with @mrimodel, written out as plain code (the
#                                    code the macro generates, readable), to edit and extend
#
# The file is the hand-written form of "Writing a model" (docs/guide.md): a header block, a
# docstring, the struct, `parameters`, the signal of one observation as a function of its own,
# `signal!` looping over the observations, the optional hooks, and a first check, commented out.
# It is for models that will grow: hooks (`datastart`, `relabel`, `derived`, `fromderived`), work
# moved out of the loop, a built-in model's conventions (src/models/). A model made with
# @mrimodel keeps its definition (`_mrimodel_source`, macro.jl), so it can be written out when it
# outgrows the one-line form.
#
# In this file: `newmodel`'s two methods; `_imports`, the names the file brings in; the pieces
# as code (`_roletext`, `_mmroletext`, `_bodytext`, `_code`, `_docstring`); the models a body
# calls, written out (`_calledmodels`); the file itself (`_writemodel`, with `_fieldlines` and
# `_docblock`).
# =================================================================================================

"""
    newmodel(name; acquisition, parameters, options = (;), file = "name.jl", force = false)
    newmodel(M; file, force = false)

Write a model's file, to edit: a header block, a docstring, the struct, [`parameters`](@ref),
the signal of one observation as a function of its own, [`signal!`](@ref) looping over the
observations, the optional hooks ([`datastart`](@ref), [`relabel`](@ref), [`derived`](@ref),
[`fromderived`](@ref)) and a first check, commented out. Returns the file's path; an existing
file is kept unless `force = true`.

- **A blank model**: its `name`, the `acquisition`'s names (`[:TE]`, `[:TI, :TD]`), the
  `parameters` (names, `[:S0, :T2]`, or roles, `(S0 = Free(start = :scale, lower = 0),
  T2 = Free(start = 0.05))`), and `options` with their defaults (`(magnitude = true,)`). The
  signal is a TODO (it returns 0 until written).
- **A model made with [`@mrimodel`](@ref)** (`M`, its type): the code the macro generates,
  written out as plain Julia, the body as the signal of one observation, so the model can grow
  past the one-line form. Loaded with `include`, it gives the same fits. The names it uses that
  `using EQUIP` does not give are imported by name (`using EQUIP: _TMIN`, `using Statistics:
  mean`), so a built-in made with the macro (`newmodel(T1IR)`) can start a model of your own;
  its hooks (T2BiexpDecay's `relabel`) are not part of the definition and are not written.

```julia
using EQUIP: newmodel   # public, not exported

newmodel(:StretchedDecay; acquisition = [:TE], parameters = [:S0, :T2, :beta])
newmodel(T1IRTD; file = "my_t1irtd.jl")   # a built-in model's code, to edit into your own
```
"""
function newmodel(name::Union{Symbol,AbstractString}; acquisition, parameters,
                  options::NamedTuple = (;), file::AbstractString = "$(name).jl",
                  force::Bool = false)
    n = Symbol(name)
    Base.isidentifier(n) || throw(ArgumentError("newmodel: `$name` is not a Julia name"))
    acq = Symbol.(collect(acquisition))
    isempty(acq) && throw(ArgumentError("newmodel: give the acquisition's names, " *
                                        "`acquisition = [:TE]`"))

    # The options and the roles as code: a name alone becomes a free parameter, to fill in
    opts = Pair{Symbol,String}[k => repr(v) for (k, v) in pairs(options)]
    optvals = Dict{Symbol,Any}(k => v for (k, v) in pairs(options))
    blank = "Free(),                    # TODO: start, bounds"
    roles = if parameters isa NamedTuple
        Pair{Symbol,String}[k => _roletext(r) for (k, r) in pairs(parameters)]
    else
        Pair{Symbol,String}[Symbol(k) => blank for k in parameters]
    end
    isempty(roles) && throw(ArgumentError("newmodel: give the parameters, " *
                                          "`parameters = [:S0, :T2]`"))
    names = [acq; first.(opts); first.(roles)]
    dup = [x for x in unique(names) if count(==(x), names) > 1]
    isempty(dup) || throw(ArgumentError("newmodel: `$(dup[1])` is used twice"))

    pnames = first.(roles)
    body = "return zero($(pnames[1]))           # TODO: the signal of one observation"
    return _writemodel(file, force, n, acq, opts, optvals, roles, body)
end

# A model made with @mrimodel, from the model or its type: its definition, parsed as the macro
# parses it, written out
newmodel(m::MRIModel; kwargs...) = newmodel(typeof(m); kwargs...)
function newmodel(M::Type{<:MRIModel}; file::AbstractString = "$(nameof(M)).jl",
                  force::Bool = false)
    src = _mrimodel_source(M)
    src === nothing && throw(ArgumentError("newmodel: $(nameof(M)) was not made with @mrimodel, " *
        "so its code is already written (`@which signal!(zeros(1), m, p)` finds it); for a new " *
        "model, `newmodel(:Name; acquisition, parameters)`"))

    name, acq, opts, pars, body = _mmparse(Base.remove_linenums!(deepcopy(src)))
    fields = [acq; first.(opts)]
    pnames = first.(pars)
    hoisted, hnames, body = _mmhoist(body, acq, [fields; pnames])   # `@hoist` lines, if any
    body, called, calledbodies = _calledmodels(body, M)    # calls to other models, written out

    roles = Pair{Symbol,String}[n => _mmroletext(n, d, fields, pnames) for (n, d) in pars]
    optcode = Pair{Symbol,String}[o => string(d) for (o, d) in opts]
    optvals = Dict{Symbol,Any}(o => d for (o, d) in opts if d isa Union{Bool,Number,String})
    imports = _imports(Expr(:block, src, calledbodies...))
    return _writemodel(file, force, name, acq, optcode, optvals, roles, _bodytext(body);
                       doc = _docstring(M), frommacro = true, imports,
                       hoisted = _bodytext(Expr(:block, hoisted...)), hnames, called)
end

# The other models a body calls (`R2Decay(TE; S0, R2 = 1 / T2)`), so the file stands alone: each
# written as a function of one observation, `_r2decay(TE, S0, R2)`, from its own @mrimodel
# definition (and the models it calls in turn), and the body calling those in their place.
# Returns the body, the functions as text, and their bodies (for the names the file imports).
function _calledmodels(body, M)
    queue = Any[]
    body = _localcalls(_mmcallmodels(body, parentmodule(M), nameof(M)), parentmodule(M), queue)
    texts, bodies = String[], Any[]
    done = Dict{String,Any}()                    # each written function's name, and its model
    while !isempty(queue)
        C = popfirst!(queue)
        f = _obsfunction(nameof(C))
        if haskey(done, f)
            done[f] === C && continue
            throw(ArgumentError("newmodel: $(done[f]) and $C would both be written as `$f` " *
                                "(their names differ only in case, or in their module); " *
                                "rename one"))
        end
        done[f] = C

        _, acq, opts, pars, cbody = _mmparse(Base.remove_linenums!(deepcopy(_mrimodel_source(C))))
        fields, pnames = [acq; first.(opts)], first.(pars)
        hoisted, _, cbody = _mmhoist(cbody, acq, [fields; pnames])
        cbody = _localcalls(_mmcallmodels(cbody, parentmodule(C), nameof(C)), parentmodule(C),
                            queue)
        stmts = cbody isa Expr && cbody.head === :block ? cbody.args : Any[cbody]
        push!(bodies, Expr(:block, hoisted..., stmts...))
        push!(texts, """
            # $(nameof(C))'s signal of one observation, which the model calls (written from its
            # @mrimodel definition; its `@hoist` lines, if any, run at each call)
            @inline function $(_obsfunction(nameof(C)))($(join([fields; pnames], ", ")))
                $(_bodytext(Expr(:block, hoisted..., stmts...)))
            end
            """)
    end
    return body, join(texts, "\n"), bodies
end

# The calls the macro makes of another model's signal, `_modelsignal(R2Decay, ...)`, as calls to
# the file's functions, `_r2decay(...)`; each model called added to `queue`
function _localcalls(ex::Expr, mod, queue)
    ex.head === :quote && return ex
    args = Any[_localcalls(a, mod, queue) for a in ex.args]
    ismodelcall = ex.head === :call && args[1] == GlobalRef(EQUIP, :_modelsignal)
    ismodelcall || return Expr(ex.head, args...)
    C = _mmresolve(args[2], mod)
    push!(queue, C)
    return Expr(:call, Symbol(_obsfunction(nameof(C))), args[3:end]...)
end

# A name, a number: as it is
_localcalls(ex, mod, queue) = ex

# The name of the written function of one observation: `_t2decay` for T2Decay
_obsfunction(name) = "_" * lowercase(String(name))

# The names a definition uses that `using EQUIP` does not give, as the built-in models' bounds
# and starts do (`_TMIN`, `_t1grid`, Statistics' `mean`): the written file imports each from
# the module it belongs to (`using EQUIP: _TMIN, _t1grid`, `using Statistics: mean`), and says
# that EQUIP's internal names (`_TMIN`) may change, as its exported and public names do not.
function _imports(ex)
    found = Symbol[]
    function walk(x)
        if x isa Symbol
            push!(found, x)
        elseif x isa Expr
            foreach(walk, x.args)
        end
    end
    walk(ex)

    lines = Dict{Module,Vector{Symbol}}()
    for s in sort!(unique!(found))
        needsimport = isdefined(EQUIP, s) && !isdefined(Base, s) && !Base.isexported(EQUIP, s)
        needsimport || continue
        v = getfield(EQUIP, s)
        push!(get!(lines, v isa Union{Function,Type} ? parentmodule(v) : EQUIP, Symbol[]), s)
    end

    imports = sort!(["using $mod: " * join(names, ", ") for (mod, names) in lines])
    internal = any(s -> startswith(string(s), "_"), get(lines, EQUIP, Symbol[]))
    internal && push!(imports, "# (the names starting with `_` are EQUIP's internals: they may " *
                               "change without notice)")
    return imports
end

# A role as Julia code (for a blank model given roles): what `show` prints (`Free(start = :scale,
# lower = 0.0)`, `Fixed(12.5)`, `Fixed(:R1f)`), a function written as a TODO to fill in.
function _roletext(r)
    t = repr(r)
    occursin("<function>", t) || return t * ","
    t = replace(t, "start = <function>" => "start = m -> TODO",
                   "Fixed(<function>)" => "Fixed(p -> TODO)")
    return t * ",                    # TODO: the function"
end

# An @mrimodel default as the role it makes, written as Julia code (as `_mmrole` makes it, in
# macro.jl, but with plain names: `m -> mean(m.TE)`, `Fixed(:R1f)`, `Fixed(p -> 0.8 * p.R1f)`).
function _mmroletext(n, d, fields, pnames)
    others = filter(!=(n), pnames)
    d === nothing && return "Free(),                    # TODO: a start (or give one in the fit)"

    if _mmcalls(d, :Free)
        kws = Any[]
        for a in d.args[2:end]
            a isa Expr && a.head === :parameters ? append!(kws, a.args) : push!(kws, a)
        end

        # Each keyword as written; a start computed from the acquisition becomes `m -> ...`
        function item(k)
            key, v = k.args
            if key === :start && _mmuses(v, fields)
                return "start = m -> " * string(_mmsubst(v, fields, :m))
            end
            return "$key = $(string(v))"
        end
        return "Free(" * join(item.(kws), ", ") * "),"
    end

    _mmcalls(d, :Fixed) && return string(d) * ","
    d isa Symbol && d in others && return "Fixed(:$d),                # tie: $n equals $d"
    _mmuses(d, others) && return "Fixed(p -> " * string(_mmsubst(d, others, :p)) * "),"
    return "Fixed(" * string(d) * "),"
end

# The body as code, one statement a line, indented once (for the function of one observation).
# Julia prints `c ? a : b` as an if-block and `a, b = x, y` with parentheses; written back here
# as they are usually typed, at the top of a statement, of an assignment's right side or of a
# `return` (deeper inside an expression, Julia's own printing).
function _bodytext(body)
    stmts = body isa Expr && body.head === :block ? body.args : Any[body]
    return join((replace(_code(s), "\n" => "\n    ") for s in stmts), "\n    ")
end

# Whether an `if` is a ternary, `c ? a : b` (no blocks in its branches)
_isternary(x) = x isa Expr && x.head === :if && length(x.args) == 3 &&
                !any(a -> a isa Expr && a.head === :block, x.args[2:3])

# One statement as code: a ternary, a `return` and an assignment's sides as usually typed;
# anything else as Julia prints it
function _code(x)
    _isternary(x) && return "$(_code(x.args[1])) ? $(_code(x.args[2])) : $(_code(x.args[3]))"
    x isa Expr && x.head === :return && length(x.args) == 1 && return "return " * _code(x.args[1])
    if x isa Expr && x.head === :(=) && length(x.args) == 2
        lhs, rhs = x.args
        tup(e) = e isa Expr && e.head === :tuple ? join(_code.(e.args), ", ") : _code(e)
        return tup(lhs) * " = " * tup(rhs)
    end
    return string(x)
end

# The model's docstring, if it has one (an @mrimodel definition's), as text.
function _docstring(M)
    mod = parentmodule(M)
    md = get(Base.Docs.meta(mod), Base.Docs.Binding(mod, nameof(M)), nothing)
    md === nothing && return nothing
    texts = String[]
    for d in values(md.docs), t in d.text
        t isa AbstractString && push!(texts, strip(t))
    end
    return isempty(texts) ? nothing : join(texts, "\n\n")
end

# The model's file, written from its pieces as code (the options, roles and body); a model made
# with @mrimodel gives its docstring (`doc`), the names it imports, its `@hoist` lines and the
# functions of the models it calls (`called`) too
function _writemodel(file, force, name, acq, opts, optvals, roles, body; doc = nothing,
                     frommacro = false, imports = String[], hoisted = "", hnames = Symbol[],
                     called = "")
    isfile(file) && !force && throw(ArgumentError("newmodel: $file exists; give another " *
                                                  "`file`, or `force = true` to replace it"))
    dir = dirname(file)
    isempty(dir) || mkpath(dir)

    fn = _obsfunction(name)                               # the signal of one observation
    pnames = first.(roles)
    directional = (:b, :g) ⊆ acq                          # acquisition b and g
    filled = length(acq) > 1                              # a field may be given as one number

    # The struct: a type parameter per acquisition field (g's `DiffusionDirections` for a
    # directional model, any vector otherwise), its fields and its constructor
    tvars = ["A$i" for i in eachindex(acq)]
    bound(a, t) = directional && a === :g ? "$t<:DiffusionDirections" : "$t<:AbstractVector"
    curly = join((bound(a, t) for (a, t) in zip(acq, tvars)), ", ")
    fieldlines = _fieldlines(name, acq, tvars, opts, optvals, directional, filled)

    # The signature, the roles one a line, and the arguments of the function of one observation
    # and of its call
    sig = "$name(; " * join([string.(acq); ["$o = $c" for (o, c) in opts]], ", ") * ")"
    w = maximum(length ∘ string, pnames)
    rolelines = ["    " * rpad(string(n), w) * " = " * r for (n, r) in roles]
    args = join([string.(acq); string.(first.(opts)); string.(pnames); string.(hnames)], ", ")
    callargs = join([["$a[j]" for a in acq]; string.(first.(opts)); string.(pnames);
                     string.(hnames)], ", ")

    # signal!'s lines: the acquisition and the parameters by name; the `@hoist` lines, once for
    # all observations
    unpackm = join([string.(acq); string.(first.(opts))], ", ")
    unpackp = join(pnames, ", ")
    hoistlines = isempty(hnames) ? "" :
                 "\n    # Once for all observations: the definition's `@hoist` lines\n    " *
                 hoisted * "\n"
    docblock = _docblock(doc, name, sig, acq, opts, pnames, filled)
    calledlines = isempty(called) ? "" : "\n" * called     # the functions of the models called

    # The file
    origin = frommacro ? "from its @mrimodel definition" : "as a blank model"
    importlines = join(imports .* "\n")                 # the names it uses beyond `using EQUIP`
    # the names the file uses that are public in EQUIP, not exported
    own = directional ? "MRIModel, DiffusionDirections, checkencoding" : "MRIModel"
    text = """
    # $("="^97)
    # $name
    #
    # TODO: what the model is, its signal equation in the paper's notation, and the reference
    # (author, journal, year, table).
    # Written by EQUIP's `newmodel`, $origin: edit it.
    # $("="^97)

    using EQUIP
    using EQUIP: $own$(" "^max(1, 27 - length(own)))# public, not exported: by name
    import EQUIP: parameters, signal!       # the model adds methods to these functions
    $(importlines)# (and the packages its starts or signal use, e.g. `using Statistics: mean`)

    \"\"\"
    $docblock
    \"\"\"
    @kwdef struct $name{$curly} <: MRIModel
    $(join(fieldlines, "\n"))
    end

    parameters(::Type{<:$name}) = (
    $(join(rolelines, "\n"))
    )
    $(calledlines)
    # The signal of one observation. Work that is the same for every observation and is not plain
    # arithmetic (a direction from its angles: sin, cos; exp) belongs at the top of `signal!`,
    # done once for all observations: the compiler does not move a function call out of the loop.
    @inline function $fn($args)
        $body
    end

    function signal!(out, m::$name, p)
        # The acquisition and the parameters, by name (never by position)
        (; $unpackm) = m
        (; $unpackp) = p
    $(hoistlines)
        # The loop: `eachindex` checks once that the lengths match, so `@inbounds` is safe
        @inbounds for j in eachindex(out, $(join(acq, ", ")))
            out[j] = $fn($callargs)
        end
        return out
    end

    # Optional hooks (see their docstrings):
    # EQUIP.datastart(m::$name, y, p) = (name = value,)    starting values from the voxel's data
    # EQUIP.relabel(m::$name, θ) = θ                       if parameters can swap labels
    # EQUIP.derived(m::$name, p) = (name = value,)       quantities computed from the parameters
    # EQUIP.fromderived(::Type{<:$name}, q) = (...)       the parameters from them, for nominal

    # A first check: the signal at the model's starting and fixed values, fitted back.
    # m = $name($(join(("$a = ..." for a in acq), ", ")))
    # y = signal(m, nominal(m))
    # fit(m, y)
    """
    write(file, text)
    return String(file)
end

# The struct's fields: the acquisition, a vector each (a type parameter each, so any vector
# works); the options with their defaults (typed when the default is a literal); and the
# constructor, the only one, as @mrimodel writes it: with two or more acquisition fields, one
# given as a single number is repeated once per observation; a directional model's g checked
# when the model is made (`checkencoding`), as the built-in ones are. A model with one
# acquisition field and no directions keeps Julia's own constructor.
function _fieldlines(name, acq, tvars, opts, optvals, directional, filled)
    # The acquisition, each field with its units to fill in
    function note(a)
        directional && a === :b && return "# b-values (s/mm²)"
        directional && a === :g && return "# gradient direction of each image (a unit SVector{3})"
        return "# TODO: units; one value per observation"
    end
    fieldline(a, t) = "    $a::$t" * " "^max(1, 33 - length("$a::$t")) * note(a)
    lines = [fieldline(a, t) for (a, t) in zip(acq, tvars)]

    # The options
    for (o, code) in opts
        v = get(optvals, o, nothing)
        line = v isa Union{Bool,Number,String} ? "    $o::$(typeof(v)) = $code" : "    $o = $code"
        push!(lines, line * " "^max(1, 37 - length(line)) * "# an option")
    end

    # The constructor
    if filled || directional
        allargs = join([string.(acq); string.(first.(opts))], ", ")
        acqargs = join(string.(acq), ", ")
        clines = ["    function $name($allargs)"]
        filled && push!(clines,
            "        # a field given as one number: the same for every observation",
            "        nobservations = length(first(x for x in ($acqargs) if x isa AbstractVector))",
            "        ($acqargs) = map(x -> x isa Real ? fill(x, nobservations) : x, ($acqargs))")
        directional && push!(clines,
            "        g = checkencoding(b, g)    # a direction per b-value (`DiffusionDirections`)")
        types = join(("typeof($a)" for a in acq), ", ")
        push!(clines, "        return new{$types}($allargs)", "    end")
        push!(lines, join(clines, "\n"))
    end
    return lines
end

# The docstring: the definition's as it is, its signature first (added when it has none); for a
# model without one, its signature, a TODO and its fields
function _docblock(doc, name, sig, acq, opts, pnames, filled)
    if doc === nothing
        acqnote = join(("`$a` (TODO: units)" for a in acq), ", ") *
                  ",\n  one value per observation" *
                  (filled ? " (a field given as one number: the same for every observation)" : "")
        optnote = isempty(opts) ? "" :
                  "\n- options: " * join(("`$o` (default $c)" for (o, c) in opts), ", ")
        return "    $sig\n\nTODO: what the model is: the signal equation, its units, the " *
               "reference.\n\n- acquisition: $acqnote$optnote\n- parameters: " *
               join(("`$n`" for n in pnames), ", ")
    elseif startswith(doc, "$name(")                   # its own signature, indented
        return "    " * doc
    end
    return "    $sig\n\n$doc"
end
