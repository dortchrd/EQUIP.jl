# =================================================================================================
# @mrimodel: a model from an ordinary Julia function of one observation
#
#   @mrimodel MyT2(TE; S0 = Free(start = :scale, lower = 0), T2 = Free(start = 0.05), C = 0.0) =
#       S0 * exp(-TE / T2) + C
#
# What users write, and what each piece of the function becomes, is in the docstrings below
# (`?@mrimodel`, `?@hoist`) and docs/guide.md, "Writing a model". The macro reads the definition,
# checks it, and writes the code a hand-written model has (`@macroexpand` shows it):
#
#   the struct              a type parameter per field (an option whose default is true or false:
#                           a Bool); for a directional model (acquisition b and g), g bound to
#                           `DiffusionDirections`. Its inner constructor repeats an acquisition
#                           field given as one number once per observation, and checks b and g
#   a keyword constructor   the acquisition by name, the options with their defaults
#   parameters              the default roles, for the type
#   _obsignal               the body: the signal of one observation. A call in it to another
#                           model made with @mrimodel, `R2Decay(TE; S0, R2 = 1 / T2)`, is that
#                           model's signal of the observation (`_modelsignal`)
#   _hoisted                the `@hoist` values, computed once for all observations (a model
#                           with `@hoist` lines only)
#   _modelsignal            the signal of one observation, its `@hoist` values computed: what
#                           another model's body calls
#   signal!                 the acquisition's lengths checked once, then the loop, `@inbounds`:
#                           as fast as a hand-written loop, no allocation
#   _with_precision         the acquisition converted to the fit's precision
#   _mrimodel_source        the definition, kept for `newmodel` (template.jl), which writes it
#                           out as plain code
#
# A docstring before `@mrimodel` documents the type. Hooks (`datastart`, `relabel`, `derived`,
# `fromderived`) are ordinary methods added afterwards. docs/architecture.md, "The model
# interface", places the macro among the models.
#
# In this file: the two macros; `_mrimodel`, which writes the code above; reading the definition
# (`_mmparse`, `_mmhoist`, the calls to other models, `_mmrole`); the expression helpers; the
# functions the generated code calls.
# =================================================================================================

# -------------------------------------------------------------------------------------------------
# The macros
# -------------------------------------------------------------------------------------------------

"""
    @mrimodel Name(acquisition...; parameters...) = signal of one observation
    @mrimodel function Name(acquisition..., options...; parameters...) ... end

A model from an ordinary function of one observation: the function's name becomes the model
type, its positional arguments the acquisition, its keywords the parameters (their defaults the
default roles), its body the signal of one observation.

```julia
@mrimodel StretchedT2(TE; S0 = Free(start = :scale, lower = 0),
                          T2 = Free(start = 0.05, lower = 1e-6),
                          beta = Free(start = 0.9, lower = 0.1, upper = 1)) =
    S0 * exp(-(TE / T2)^beta)

m = StretchedT2(TE = 0.01:0.01:0.32)
res = fit(m, data; mask)                    # as any model: crlb, montecarlo, design too
```

- **Acquisition**: the positional arguments, given by name when the model is made
  (`StretchedT2(TE = ...)`), each one value per observation or one number for every
  observation, which the model stores repeated once per observation (so a design can vary it:
  `T1MFA(FA = [...], TR = 0.015)`). In the body, the observation's value.
- **Options**: positional arguments with a default (`magnitude = true`): optional when the model
  is made; in the body, the value as it is.
- **Parameters**: the keywords, in order (the order of the outputs). Their defaults are the
  default roles, which a fit changes as for any model (`fit(m, data; C = Free())`):
  - no default: free, with no start of its own (give one in the call:
    `fit(m, data; T2 = Free(start = 0.05))`);
  - `Free(start = ..., lower = ..., upper = ...)`: free. The start may use the acquisition, as
    Julia's keyword defaults may use earlier arguments: `T2 = Free(start = mean(TE))`, where
    `TE` is the whole vector;
  - a number, or `Fixed(...)`: fixed;
  - another parameter's name: tied to it (`R1m = R1f`), or a formula of others
    (`R1m = 0.8 * R1f`).
- **Diffusion directions**: a model whose acquisition is `b` and `g` (b-values and gradient
  directions, as [`diffusionencoding`](@ref) gives them) is directional: in the body, `g` is the
  observation's direction, an `SVector{3}` (`ξ = inner(g, n)`). The macro writes the struct as
  the built-in directional models are written, `g` of type [`DiffusionDirections`](@ref) and
  checked by [`checkencoding`](@ref) when the model is made (a direction per b-value, unit
  vectors where b > 50 s/mm²).
- **The body** is the signal of one observation: plain Julia, any number of lines, the last
  value (or `return`) the signal. As for any model: no allocation, and generic in the number
  type (the fit passes dual numbers to get derivatives).
- **Values the same for every observation**: [`@hoist`](@ref) lines at the start of the body,
  from the parameters and options alone, are computed once for all observations, not once per
  observation (a fiber's direction from its angles, whose sines and cosines would otherwise be
  computed again for every observation):

```julia
using EQUIP: fiberdirection, inner, iso, stick      # public, not exported

@mrimodel function OneFiber(b, g; S0 = Free(start = :scale, lower = 0),
                            f = Free(start = 0.5, lower = 0, upper = 1),
                            D = Free(start = 1e-3, lower = 0),
                            theta = Free(start = 1.0), phi = Free(start = 0.0))
    @hoist n = fiberdirection(theta, phi)       # once for all observations
    ξ = inner(g, n)                             # this observation's
    return S0 * ((1 - f) * iso(b, D) + f * stick(b, D, ξ))
end
```

- **Another model's signal**: a call in the body to a model made with `@mrimodel` (defined
  before this one) is that model's signal of the observation: its acquisition and options
  before the `;`, in its order, and each of its parameters after it, by name. The built-in time
  forms call their rate forms this way, so each equation is written once (the called model's
  `@hoist` lines run at each call):

```julia
@mrimodel MyT2(TE; S0 = Free(start = :scale, lower = 0),
                   T2 = Free(start = 0.05, lower = 1e-6)) =
    R2Decay(TE; S0, R2 = 1 / T2)                # R2Decay's signal at R2 = 1/T2
```

A docstring before `@mrimodel` documents the model. Hooks are ordinary methods on the type,
added afterwards: `EQUIP.datastart(m::StretchedT2, y, p) = ...`. `@macroexpand` shows the code
written. A signal that shares work across observations in other ways (QMTSIR's amplitudes, from
exchange rates computed once) is written by hand: see "Writing a model" in docs/guide.md.
"""
macro mrimodel(ex)
    return esc(_mrimodel(ex, __module__))
end

"""
    @hoist name = expression
    @hoist begin
        name1 = expression
        name2 = expression
    end

Inside an [`@mrimodel`](@ref) body, at its start: values computed once for all observations, not
once per observation. Their expressions may use the parameters, the options and earlier `@hoist`
names, not the acquisition (`b`, `g`, `TE`, ...), which changes from one observation to the next;
the lines after them use the names as any other.

```julia
using EQUIP: fiberdirection, inner, stick, zeppelin   # public, not exported

@mrimodel function MyStickZeppelin(b, g; S0, vax, Dax, theta, phi)
    @hoist begin
        n = fiberdirection(theta, phi)          # the fiber's direction
        Dperp = (1 - vax) * Dax                 # the tortuosity limit
    end
    ξ = inner(g, n)                             # this observation's
    return S0 * (vax * stick(b, Dax, ξ) + (1 - vax) * zeppelin(b, Dax, Dperp, ξ))
end
```

For the work that is the same for every observation and is not plain arithmetic (a function's
call: `sin`, `cos`, `exp`, a distribution), which the compiler does not move out of the loop over
the observations by itself. `@mrimodel` checks the lines when the model is defined.
"""
macro hoist(ex)
    throw(ArgumentError("@hoist: only at the start of an @mrimodel body, where it marks values " *
                        "computed once for all observations"))
end

# -------------------------------------------------------------------------------------------------
# Writing the code
# -------------------------------------------------------------------------------------------------

# The code for one `@mrimodel` definition, the pieces in the header's order; `mod`, the module
# where it is written, holds the models its body may call
function _mrimodel(ex, mod)
    name, acq, opts, pars, body = _mmparse(ex)
    fields = [acq; first.(opts)]
    pnames = first.(pars)
    hoisted, hnames, body = _mmhoist(body, acq, [fields; pnames])   # `@hoist` lines, if any
    body = _mmcallmodels(body, mod, name)       # calls to other models: their signals
    E = EQUIP                                   # EQUIP's functions, whatever the caller imported

    # The struct, with its inner constructor
    structdef = _mmstruct(name, acq, opts, fields)

    # The keyword constructor: the acquisition required, the options with their defaults
    kwargs = Expr(:parameters, acq..., (Expr(:kw, o, d) for (o, d) in opts)...)
    kwcons = :($name($kwargs) = $name($(fields...)))

    # The default roles, for the type
    roles = Expr(:tuple, (Expr(:(=), n, _mmrole(n, d, fields, pnames)) for (n, d) in pars)...)
    paramsdef = :($E.parameters(::Type{<:$name}) = $roles)

    # The body: a function of one observation (the model's type first, for dispatch), taking
    # the `@hoist` values too; and those, computed from the options and the parameters
    obsdef = :(@inline function $E._obsignal(::Type{<:$name}, $(fields...), $(pnames...),
                                             $(hnames...))
                   $body
               end)
    hoistdef = isempty(hnames) ? nothing :
               :(@inline function $E._hoisted(::Type{<:$name}, $(first.(opts)...), $(pnames...))
                     $(hoisted...)
                     return ($(hnames...),)
                 end)

    # The signal of one observation with its `@hoist` values computed: what another model's
    # body calls, `Name(TE; S0, T2 = ...)` (`_mmcallmodels`)
    hoistcall = isempty(hnames) ? nothing :
                :(($(hnames...),) = $E._hoisted($name, $(first.(opts)...), $(pnames...)))
    modeldef = :(@inline function $E._modelsignal(::Type{<:$name}, $(fields...), $(pnames...))
                     $hoistcall
                     return $E._obsignal($name, $(fields...), $(pnames...), $(hnames...))
                 end)

    # signal!, the loop over the observations
    sigdef = _mmsignal(name, acq, fields, pnames, hnames)

    # The fit's precision: the acquisition converted (vectors, and single numbers too), the
    # options kept as they are
    m, T = gensym(:m), gensym(:T)
    nacq = length(acq)
    conv = [i <= nacq ? :($E._acq_precision(getfield($m, $(QuoteNode(f))), $T)) :
                        :(getfield($m, $(QuoteNode(f)))) for (i, f) in enumerate(fields)]
    precdef = :($E._with_precision($m::$name, ::Type{$T}) where {$T} = $name($(conv...)))

    # The definition itself, kept: `newmodel(Name)` writes it out as plain code (template.jl)
    srcdef = :($E._mrimodel_source(::Type{<:$name}) = $(QuoteNode(ex)))

    return quote
        Base.@__doc__ $structdef
        $kwcons
        $paramsdef
        $obsdef
        $hoistdef
        $modeldef
        $sigdef
        $precdef
        $srcdef
        $name
    end
end

# The struct: its fields, their types, and its constructor
function _mmstruct(name, acq, opts, fields)
    E = EQUIP                                   # EQUIP's types, whatever the caller imported

    # The fields' types: an option whose default is true or false is a Bool (as the built-in
    # models' `magnitude`, which the command line reads as true or false); every other field a
    # type parameter of its own
    flags = [o for (o, d) in opts if d isa Bool]
    tfields = setdiff(fields, flags)
    tparams = [Symbol("T", i) for i in eachindex(tfields)]
    ftype = Dict{Symbol,Any}(zip(tfields, tparams))
    for f in flags
        ftype[f] = GlobalRef(Core, :Bool)
    end

    # A directional model (acquisition b and g): g bound to `DiffusionDirections` (SVector{3}s)
    directional = (:b, :g) ⊆ acq
    bounds = [directional && f === :g ? Expr(:<:, t, GlobalRef(E, :DiffusionDirections)) : t
              for (f, t) in zip(tfields, tparams)]

    # The constructor (inner, so the only one): an acquisition field given as one number is
    # repeated once per observation (`_fillacq`, interface.jl), as the hand-written models'
    # constructors do, so a design can vary it; a directional model's b and g checked (as the
    # built-in ones are)
    lines = Any[:(($(acq...),) = $E._fillacq(($(acq...),)))]
    directional && push!(lines, :(g = $E.checkencoding(b, g)))
    inner = :(function $name($(fields...))
                  $(lines...)
                  return new{$((:(typeof($f)) for f in tfields)...)}($(fields...))
              end)

    head = Expr(:<:, Expr(:curly, name, bounds...), GlobalRef(E, :MRIModel))
    return Expr(:struct, false, head,
                Expr(:block, (Expr(:(::), f, ftype[f]) for f in fields)..., inner))
end

# signal!: the acquisition's lengths checked against `out` once, then the loop, each call of
# `_obsignal` given this observation's values, the options, the parameters and the `@hoist` values
function _mmsignal(name, acq, fields, pnames, hnames)
    E = EQUIP                                   # EQUIP's functions, whatever the caller imported
    out, m, p, j = gensym(:out), gensym(:m), gensym(:p), gensym(:j)
    fvars = [gensym(f) for f in fields]
    pvars = [gensym(n) for n in pnames]
    hvars = [gensym(n) for n in hnames]
    nacq = length(acq)

    # The arguments of `_obsignal`: the acquisition's at this observation, the options as they are
    args = [i <= nacq ? :($E._obs($v, $j)) : v for (i, v) in enumerate(fvars)]
    hoist = isempty(hnames) ? nothing :
            :(($(hvars...),) = $E._hoisted($name, $(fvars[nacq+1:end]...), $(pvars...)))

    return quote
        function $E.signal!($out, $m::$name, $p)
            $((:($v = getfield($m, $(QuoteNode(f)))) for (v, f) in zip(fvars, fields))...)
            $((:($E._checkobs($out, $v, $(QuoteNode(f)), $(QuoteNode(name))))
               for (v, f) in zip(fvars[1:nacq], acq))...)
            $((:($v = $p.$n) for (v, n) in zip(pvars, pnames))...)
            $hoist
            @inbounds for $j in eachindex($out)
                $out[$j] = $E._obsignal($name, $(args...), $(pvars...), $(hvars...))
            end
            return $out
        end
    end
end

# -------------------------------------------------------------------------------------------------
# Reading the definition: its pieces, its `@hoist` lines, the parameters' roles
# -------------------------------------------------------------------------------------------------

# Errors while the macro expands, naming the macro and saying what to write instead.
_mmerror(msg) = throw(ArgumentError("@mrimodel: " * msg))

# The pieces of the function: name, acquisition, options (name => default), parameters
# (name => default, or nothing), body.
function _mmparse(ex)
    isdefinition = ex isa Expr && ex.head in (:(=), :function) && length(ex.args) == 2
    isdefinition || _mmerror("write a function definition: `@mrimodel Name(TE; S0, T2) = " *
                             "S0 * exp(-TE / T2)`, or `@mrimodel function Name(...) ... end`")
    call, body = ex.args
    call isa Expr && call.head === :where &&
        _mmerror("no `where` clause: the model's types come from the values given")
    iscall = call isa Expr && call.head === :call
    iscall || _mmerror("write a function definition: `@mrimodel Name(TE; S0, T2) = ...`")
    name = call.args[1]
    name isa Symbol || _mmerror("the model's name must be a plain name (`MyT2`), got `$name`")

    # The positional arguments (the keywords split off first): the acquisition, then the options
    rest = call.args[2:end]
    haskeywords = !isempty(rest) && rest[1] isa Expr && rest[1].head === :parameters
    kws = haskeywords ? popfirst!(rest).args : Any[]
    acq, opts, pars = Symbol[], Pair{Symbol,Any}[], Pair{Symbol,Any}[]
    for a in rest
        if a isa Symbol
            isempty(opts) || _mmerror("`$a`: the acquisition comes before the options (the " *
                                      "positional arguments with a default)")
            push!(acq, a)
        elseif a isa Expr && a.head === :kw && a.args[1] isa Symbol
            push!(opts, a.args[1] => a.args[2])
        else
            _mmerror("`$a`: the positional arguments are the acquisition's names (`TE`), or " *
                     "options with a default (`magnitude = true`); no types (they come from the " *
                     "values)")
        end
    end

    # The keywords: the parameters
    for k in kws
        if k isa Symbol
            push!(pars, k => nothing)
        elseif k isa Expr && k.head === :kw && k.args[1] isa Symbol
            push!(pars, k.args[1] => k.args[2])
        else
            _mmerror("`$k`: the keywords are the parameters, by name, with a default role or " *
                     "none (`S0`, `T2 = Free(start = 0.05)`, `kmf = 12.5`); no types")
        end
    end

    isempty(acq) && _mmerror("$name has no acquisition: give it as the first positional " *
                             "argument, `$name(TE; ...)`")
    isempty(pars) && _mmerror("$name has no parameters: give them as keywords, after a " *
                              "semicolon, `$name(TE; S0, T2)`")
    names = [acq; first.(opts); first.(pars)]
    dup = [n for n in unique(names) if count(==(n), names) > 1]
    isempty(dup) || _mmerror("`$(dup[1])` is used twice: the acquisition, options and " *
                             "parameters need different names")
    return name, acq, opts, pars, body
end

# The body's `@hoist` lines, checked: the assignments (with their line numbers), the names they
# make, and the rest of the body. Without `@hoist`, the body as it is.
function _mmhoist(body, acq, names)
    stmts = body isa Expr && body.head === :block ? body.args : Any[body]
    k = findfirst(s -> !(s isa LineNumberNode) && !_ishoist(s), stmts)
    k === nothing && _mmerror("the body has only `@hoist` lines: the signal of one observation " *
                              "comes after them")
    lead, rest = stmts[1:k-1], stmts[k:end]
    any(_hashoist, rest) && _mmerror("`@hoist` comes first in the body, before the lines " *
                                     "computed for each observation")
    any(_ishoist, lead) || return Any[], Symbol[], body

    # Each `@hoist` line, or each line of a `@hoist begin ... end` block, kept with its line
    # number, and its names checked
    hoisted, made = Any[], Symbol[]
    for s in lead
        if s isa LineNumberNode
            push!(hoisted, s)
            continue
        end
        args = filter(a -> !(a isa LineNumberNode), s.args[2:end])
        length(args) == 1 || _mmerror("write `@hoist name = expression`, or `@hoist begin ... end`")
        lines = args[1] isa Expr && args[1].head === :block ? args[1].args : Any[args[1]]
        for l in lines
            push!(hoisted, l)
            l isa LineNumberNode || append!(made, _mmhoistline(l, acq, names))
        end
    end
    return hoisted, unique(made), Expr(:block, rest...)
end

# One `@hoist` line's names, checked: an assignment to new names (`n = ...`, `a, b = ...`), from
# the parameters, the options and earlier `@hoist` names, not the acquisition.
function _mmhoistline(l, acq, names)
    isassignment = l isa Expr && l.head === :(=) && length(l.args) == 2
    isassignment || _mmerror("`@hoist $l`: write assignments, `name = expression` (or a " *
                             "`begin ... end` block of them)")
    lhs, rhs = l.args
    istuple = lhs isa Expr && lhs.head === :tuple && all(a -> a isa Symbol, lhs.args)
    if lhs isa Symbol
        new = Symbol[lhs]
    elseif istuple
        new = Symbol.(lhs.args)
    else
        _mmerror("`@hoist $l`: assign to a name (`n = ...`) or names (`a, b = ...`)")
    end

    for f in acq
        _mmuses(rhs, [f]) && _mmerror("`@hoist $l` uses `$f`, which changes from one " *
                                      "observation to the next: a `@hoist` line may use the " *
                                      "parameters, the options and earlier `@hoist` names")
    end
    for n in new
        n in names && _mmerror("`@hoist $l`: `$n` is already the model's (the acquisition, " *
                               "an option or a parameter): give the value a name of its own")
    end
    return new
end

# A body's calls to other models made with @mrimodel, `R2Decay(TE; S0, R2 = 1 / T2)`: each
# becomes that model's signal of this observation (`_modelsignal`), its arguments put in that
# model's order. A call to anything else is left as it is.
function _mmcallmodels(ex::Expr, mod, name)
    ex.head === :quote && return ex
    ex = Expr(ex.head, (_mmcallmodels(a, mod, name) for a in ex.args)...)
    ex.head === :call || return ex
    M = _mmresolve(ex.args[1], mod)
    isself = ex.args[1] === name || M isa Type && nameof(M) === name   # defined yet or not
    isself && _mmerror("`$ex`: a model cannot call itself")
    M isa Type && M <: MRIModel || return ex
    return _mmmodelcall(ex, M)
end

# A name, a number, a line number: as it is
_mmcallmodels(ex, mod, name) = ex

# The value a call's function names in the module, written `R2Decay` or qualified,
# `EQUIP.R2Decay`; nothing when it is not defined there (yet)
_mmresolve(f::Symbol, mod::Module) = isdefined(mod, f) ? getfield(mod, f) : nothing

# A qualified name: its module first
function _mmresolve(f::Expr, mod::Module)
    isqualified = f.head === :. && length(f.args) == 2 && f.args[2] isa QuoteNode
    isqualified || return nothing
    m = _mmresolve(f.args[1], mod)
    m isa Module && isdefined(m, f.args[2].value) || return nothing
    return getfield(m, f.args[2].value)
end

# Anything else names no model
_mmresolve(f, mod) = nothing

# A call to the model M as its signal of one observation, checked: M's acquisition and options
# before the `;`, in its order; each of its parameters after it, by name, put in its order
function _mmmodelcall(ex, M)
    called = nameof(M)
    src = _mrimodel_source(M)
    src === nothing && _mmerror("`$ex`: $called was not made with @mrimodel, so a body cannot " *
                                "call its signal")
    _, acq, opts, pars, _ = _mmparse(src)
    fields, pnames = [acq; first.(opts)], first.(pars)

    # The arguments: positional, then the keywords (after `;`, or written `name = value`)
    pos, kws = Any[], Pair{Symbol,Any}[]
    for a in ex.args[2:end]
        if a isa Expr && a.head === :parameters
            append!(kws, _mmkeyword.(a.args, Ref(ex)))
        elseif a isa Expr && a.head === :kw
            push!(kws, _mmkeyword(a, ex))
        else
            push!(pos, a)
        end
    end

    length(pos) == length(fields) || _mmerror("`$ex`: give $called's acquisition and options " *
        "before the `;`, in its order: $(join(fields, ", "))")
    given = first.(kws)
    matched = sort(given) == sort(pnames)
    matched || _mmerror("`$ex`: give each of $called's parameters once, by name, after the " *
                        "`;`: $(join(pnames, ", "))")
    values = [last(kws[findfirst(==(n), given)]) for n in pnames]
    return Expr(:call, GlobalRef(EQUIP, :_modelsignal), ex.args[1], pos..., values...)
end

# One keyword of a call to a model: `S0` (the caller's S0) or `R2 = 1 / T2`
function _mmkeyword(k, ex)
    k isa Symbol && return k => k
    k isa Expr && k.head === :kw && k.args[1] isa Symbol && return k.args[1] => k.args[2]
    _mmerror("`$ex`: write the parameters after the `;` as `S0` or `R2 = ...`")
end

# A parameter's default as its role.
function _mmrole(n, d, fields, pnames)
    Free_, Fixed_ = GlobalRef(EQUIP, :Free), GlobalRef(EQUIP, :Fixed)
    d === nothing && return :($Free_())                     # free, its start given in the call
    others = filter(!=(n), pnames)

    if _mmcalls(d, :Free)
        # Its keywords, whether written `Free(start = ...)` or `Free(; start = ...)`.
        kws = Any[]
        for a in d.args[2:end]
            a isa Expr && a.head === :parameters ? append!(kws, a.args) : push!(kws, a)
        end

        out = Any[]
        for k in kws
            iskw = k isa Expr && k.head === :kw
            iskw || _mmerror("`$n = $d`: Free takes keywords (start, lower, upper)")
            key, v = k.args
            _mmuses(v, others) && _mmerror("`$n = $d`: a start or bound cannot depend on " *
                                           "another parameter (only on the acquisition)")
            if key === :start && _mmuses(v, fields)
                # A start that uses the acquisition: a function of the model, called once per fit
                # with the model, its fields bound to their names (as Free documents).
                m = gensym(:m)
                binds = [Expr(:(=), f, :(getfield($m, $(QuoteNode(f)))))
                         for f in fields if _mmuses(v, [f])]
                v = Expr(:->, m, Expr(:let, Expr(:block, binds...), v))
            elseif _mmuses(v, fields)
                _mmerror("`$n = $d`: only the start may use the acquisition; bounds are numbers")
            end
            push!(out, Expr(:kw, key, v))
        end
        return Expr(:call, Free_, out...)
    end

    _mmuses(d, fields) && _mmerror("`$n = $d`: a fixed value cannot depend on the acquisition " *
        "(a start can: `$n = Free(start = ...)`)")
    _mmcalls(d, :Fixed) && return d
    d isa Symbol && d in others && return :($Fixed_($(QuoteNode(d))))      # a tie by name
    d === n && _mmerror("`$n = $n`: a parameter cannot be tied to itself")
    if _mmuses(d, others)                                                  # a tie by formula
        p = gensym(:p)
        return :($Fixed_($p -> $(_mmsubst(d, others, p))))
    end
    return :($Fixed_($d))                                                  # a value
end

# -------------------------------------------------------------------------------------------------
# Expression helpers
# -------------------------------------------------------------------------------------------------

# Whether an expression uses any of `names` as a variable: not as a keyword's name
# (`Free(start = ...)`), a field's name (`x.TE`) or a quoted symbol.
_mmuses(ex::Symbol, names) = ex in names

# An expression: whether any of its parts does, those three skipped
function _mmuses(ex::Expr, names)
    ex.head === :kw && return _mmuses(ex.args[2], names)
    ex.head === :. && return _mmuses(ex.args[1], names)
    ex.head === :quote && return false
    return any(a -> _mmuses(a, names), ex.args)
end

# A number, a string or a line number: uses none
_mmuses(ex, names) = false

# The expression with each of `names` replaced by `p.name` (a tie's formula), the same three
# skipped as in `_mmuses`.
_mmsubst(ex::Symbol, names, p) = ex in names ? Expr(:., p, QuoteNode(ex)) : ex

# An expression: each of its parts replaced
function _mmsubst(ex::Expr, names, p)
    ex.head === :kw && return Expr(:kw, ex.args[1], _mmsubst(ex.args[2], names, p))
    ex.head === :. && return Expr(:., _mmsubst(ex.args[1], names, p), ex.args[2:end]...)
    ex.head === :quote && return ex
    return Expr(ex.head, map(a -> _mmsubst(a, names, p), ex.args)...)
end

# A number, a string or a line number: as it is
_mmsubst(ex, names, p) = ex

# Whether `x` names `f`, written `f` or qualified, `EQUIP.f`
function _isnamed(x, f)
    qualified = x isa Expr && x.head === :. && x.args[end] == QuoteNode(f)
    return x === f || qualified
end

# Whether an expression is a call to `f`, written `f(...)` or `EQUIP.f(...)`
_mmcalls(ex, f) = ex isa Expr && ex.head === :call && _isnamed(ex.args[1], f)

# Whether an expression is a `@hoist` line, written `@hoist`, `EQUIP.@hoist`, or as a reference
# to EQUIP's macro (a GlobalRef)
function _ishoist(ex)
    ismacro = ex isa Expr && ex.head === :macrocall
    ismacro || return false
    m = ex.args[1]
    return _isnamed(m, Symbol("@hoist")) || m == GlobalRef(EQUIP, Symbol("@hoist"))
end

# Whether an expression is a `@hoist` line or holds one, at any depth
_hashoist(ex) = _ishoist(ex) || (ex isa Expr && any(_hashoist, ex.args))

# -------------------------------------------------------------------------------------------------
# The functions the generated code calls
# -------------------------------------------------------------------------------------------------

# `_obsignal` and `_modelsignal` get a method per model, `_hoisted` one per model with `@hoist`
# lines
function _obsignal end
function _hoisted end
function _modelsignal end

# The definition each model made with @mrimodel keeps, for `newmodel` (nothing for the others)
_mrimodel_source(::Type) = nothing

# One observation's value: a vector's element, or the one number for every observation
Base.@propagate_inbounds _obs(x::AbstractVector, j) = x[j]
_obs(x, j) = x

# A vector's length checked against `out` once, before the loop (which makes `@inbounds` safe)
function _checkobs(out, x::AbstractVector, name, model)
    axes(x, 1) == axes(out, 1) || throw(DimensionMismatch("$model: `$name` has $(length(x)) " *
        "values for $(length(out)) observations"))
    return nothing
end

# One number for every observation: nothing to check
_checkobs(out, x, name, model) = nothing

# The acquisition in the fit's precision: a single number converted too (a flag kept as it is)
_acq_precision(x::Real, ::Type{T}) where {T} = x isa Bool ? x : T(x)
_acq_precision(x, ::Type{T}) where {T} = _to_precision(x, T)
