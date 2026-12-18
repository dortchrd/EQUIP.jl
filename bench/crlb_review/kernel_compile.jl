# =================================================================================================
# crlb's kernel at 2 to 22 free parameters, for one model in a fresh process: the first call's time
# (its compile), then the kernel's and the design objective's time a call, their allocations, the
# kernel's inferred types and the pieces it calls rather than inlines; its values to a file, to
# compare two versions of the code bit for bit. ARGS: the model (T2Decay, T1IR, QMTSIR, SMT, DTI,
# DKI10, DKI13 or DKI22: DKI with 12, 9 or none of V's elements fixed) and the file.
#
#   julia --project=test bench/crlb_review/kernel_compile.jl DKI22 dki22.jls   (about a minute)
#
# Measured 2026-12-18, Julia 1.13.3 unless marked: the first call in s, design's first in brackets.
# "Before" is ad5d574 (`@_inlineifsmall`: the pieces called as functions above 8 parameters);
# "adopted" is the kernel without it and `_infcov` from u uᵀ (docs/decisions.md, 2026-12-18); the
# other three were tried in scratch from ad5d574.
#   P               before           macro removed  @inline removed  @noinline on 9  adopted
#   2 to 7          1.6–3.3          the same       the same         the same        the same
#   10 (DKI)        4.5–5.5          5.5            4.8              4.8             4.7–4.8
#   13 (DKI)        6.6–6.9 (3.0)    7.6 (5.4)      7.0 (3.7)        7.0 (3.8)       6.4 (3.9)
#   22 (DKI)        22.9–23.5 (15)   34–37 (30–33)  29 (24)          25 (17)         23.2 (19.6)
#   22, Julia 1.11  20.4–20.7 (11)   42 (39)        25 (16)          22 (14)         31 (27)
# A call after that (the least of 600 batches): the adopted kernel and design objective as fast as
# before at every P, within 5%. With the pieces' @inline marks removed, Julia calls every P×P
# piece even at P = 2: the small models' kernel 5–19% slower; with @noinline on the nine costly
# pieces, 4–21%; both change the results at rounding (1e-15 relative). Every version allocates
# nothing on 1.13 (on 1.11 this script's own `@allocated` reports bytes for every version alike).
# =================================================================================================

t_using = @elapsed using EQUIP
using EQUIP: _crlb!, _crlb_truth, CRLBCache
using StaticArrays, Serialization, InteractiveUtils
key, outfile = ARGS[1], ARGS[2]

dwi() = let g = uniformdirections(30)
    diffusionencoding([0.0; fill(1000.0, 30); fill(2500.0, 30)],
                      reduce(hcat, [[[0.0, 0.0, 0.0]]; collect.(g); collect.(g)]))
end
const DTI_T = (S0 = 1000.0, Dxx = 1.2e-3, Dyy = 0.6e-3, Dzz = 0.5e-3, Dxy = 0.3e-3, Dxz = -0.2e-3,
               Dyz = 0.1e-3)
const VN = (:V1111, :V2222, :V3333, :V1112, :V1113, :V1222, :V2223, :V1333, :V2333, :V1122,
            :V1133, :V2233, :V1123, :V1223, :V1233)
const DKI_T = merge(DTI_T, NamedTuple{VN}((0.65e-6, 0.55e-6, 0.6e-6, 0.05e-6, -0.04e-6, 0.03e-6,
    0.04e-6, -0.03e-6, 0.05e-6, 0.2e-6, 0.18e-6, 0.19e-6, 0.02e-6, -0.03e-6, 0.04e-6)))

# (model, truth, the fit right, the fit with one assumption wrong or nothing, design's
# acquisition)
function setup(key)
    if key == "T2Decay"
        m = T2Decay(TE = collect(0.01:0.01:0.32)); θ = (S0 = 1000.0, T2 = 0.08)
        return m, Scenario(m, θ), Scenario(m, θ; S0 = 1100.0), (TE = (0.005, 0.5),)
    elseif key == "T1IR"
        m = T1IR(TI = [0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2]); θ = (M0 = 1000.0, Sf = -0.9, T1 = 0.9)
        return m, Scenario(m, θ), Scenario(m, θ; Sf = -0.95), (TI = (0.01, 5.0),)
    elseif key == "QMTSIR"
        m = QMTSIR(TI = [0.010, 0.050, 0.056, 0.277, 0.843],
                   TD = [3.270, 4.489, 1.652, 2.922, 0.010])
        θ = (PSR = 0.12, R1f = 1.0, Sf = -0.95, M0f = 1000.0, kmf = 12.5, R1m = 1.0, Sm = 0.83,
             Mzf_td0 = 0.0, Mzm_td0 = 0.0)
        return m, Scenario(m, θ), Scenario(m, θ; kmf = 15.0), (TI = (0.01, 10.0), TD = (0.01, 10.0))
    elseif key == "SMT"
        m = SMT(b = [0.0, 500, 1000, 2000, 3000, 4500]); θ = (S0 = 1000.0, vax = 0.45, Dax = 1.8e-3)
        return m, Scenario(m, θ), Scenario(m, θ; Dax = 2.0e-3), (b = (0.0, 5000.0),)
    elseif key == "DTI"
        m = DTI(; dwi()...)
        return m, Scenario(m, DTI_T), Scenario(m, DTI_T; S0 = 1100.0), (b = (0.0, 3000.0),)
    else                                              # "DKI10", "DKI13", "DKI22"
        P = parse(Int, key[4:end]); fixed = VN[P-6:end]
        m = DKI(; dwi()...)
        right = Scenario(m, DKI_T; NamedTuple{fixed}(map(n -> DKI_T[n], fixed))...)
        wrong = P == 22 ? nothing :
                Scenario(m, DKI_T; NamedTuple{fixed}(map(n -> 1.1 * DKI_T[n], fixed))...)
        return m, right, wrong, (b = (0.0, 3000.0),)
    end
end

function runk(c, m, t, σ2, n)
    s = 0.0
    for _ in 1:n
        s += _crlb!(c, m, t, σ2).cov[1, 1]
    end
    return s
end
function rund(d, x, n)
    s = 0.0
    for _ in 1:n
        s += d(x)
    end
    return s
end
# min and median µs a call, over 600 batches of about 0.4 ms
function warm(f, args...)
    f(args..., 1)
    t1 = @elapsed f(args..., 20)
    nb = max(1, round(Int, 4e-4 / (t1 / 20)))
    ts = sort!([(@elapsed f(args..., nb)) / nb for _ in 1:600])
    return (round(ts[1] * 1e6, sigdigits = 4), round(ts[300] * 1e6, sigdigits = 4))
end
allocs(f, args...) = (f(args..., 1); @allocated f(args..., 10))

# The kernel's locals whose types are not concrete, and the pieces it calls (not inlined)
const PIECES = Set(["noisefree!", "hessian!", "_startrows!", "meat", "information", "crossgram",
    "sandwich", "biasgradient", "biasedcrlb", "attruth!", "atfit!", "_cholesky", "_determined",
    "_gram", "_infcov", "levmar", "signal!", "_cholinverse", "_fwd_solve"])
function inspect(c, tk)
    tt = Tuple{typeof(c), typeof(c.mT), typeof(tk), Float64, typeof(c.mT), typeof(tk)}
    rt = Base.return_types(_crlb!, tt)
    ci = first(code_typed(_crlb!, tt; optimize = false))[1]
    bad = String[]
    for (n, T) in zip(ci.slotnames, ci.slottypes)
        W = Core.Compiler.widenconst(T)
        # (Union{}: a variable never assigned)
        W === Union{} || isconcretetype(W) || push!(bad, string(n, "::", W))
    end
    ir = first(code_typed(_crlb!, tt))[1]
    called = String[]
    for st in ir.code
        st isa Expr && st.head === :invoke || continue
        mi = st.args[1]
        mi isa Core.CodeInstance && (mi = mi.def)
        nm = string(mi.def.name)
        nm in PIECES && push!(called, nm)
    end
    return (concrete = length(rt) == 1 && isconcretetype(rt[1]), nonconcrete = bad,
            calls = join(sort(unique(called)), ","), nstmts = length(ir.code))
end
rec(k) = (collect(k.fit), collect(k.bias), Matrix(k.cov), k.status, collect(k.pinned), k.exact,
          Matrix(k.∇b))

m, right, wrong, acq = setup(key)
σ2 = 1.0
res = Dict{String,Any}("t_using" => t_using)
vals = Dict{String,Any}()

t = @elapsed (cs = CRLBCache(m, right; cov = :sandwich)); res["t_cache"] = t
tk = _crlb_truth(cs.model, right.truth)
res["P"] = length(cs.lower)
res["t_first"] = @elapsed (k = _crlb!(cs, cs.mT, tk, σ2)); vals["right sandwich"] = rec(k)
cb = CRLBCache(m, right; cov = :biased)
res["t_first_biased"] = @elapsed (k = _crlb!(cb, cb.mT, tk, σ2)); vals["right biased"] = rec(k)
if wrong !== nothing
    cw = CRLBCache(m, wrong; cov = :biased); tw = _crlb_truth(cw.model, wrong.truth)
    res["Pw"] = length(cw.lower)
    res["t_first_wrong"] = @elapsed (k = _crlb!(cw, cw.mT, tw, σ2)); vals["wrong biased"] = rec(k)
    cws = CRLBCache(m, wrong; cov = :sandwich)
    vals["wrong sandwich"] = rec(_crlb!(cws, cws.mT, tw, σ2))
end
GC.gc()
res["warm_sandwich"] = warm(runk, cs, cs.mT, tk, σ2)
res["warm_biased"] = warm(runk, cb, cb.mT, tk, σ2)
res["alloc"] = allocs(runk, cs, cs.mT, tk, σ2) + allocs(runk, cb, cb.mT, tk, σ2)
if wrong !== nothing
    res["warm_wrong"] = warm(runk, cw, cw.mT, tw, σ2)
    res["alloc"] += allocs(runk, cw, cw.mT, tw, σ2)
end
res["inspect"] = inspect(cb, tk)

# The design objective (Eq. 5, the biased bound) over the acquisition, at the protocol and nearby
d = ProtocolDesign(m, [right]; snr = 50, acquisition = acq, scantime = p -> 1.0, cov = :biased)
x0 = EQUIP._start(d)
res["t_design_first"] = @elapsed (v0 = d(x0))
x1 = clamp.(x0 .* 0.97, d.lower, d.upper)
vals["design"] = (v0, d(x1))
GC.gc()
res["warm_design"] = warm(rund, d, x0)
res["alloc_design"] = allocs(rund, d, x0)

serialize(outfile, vals)
println(key, " ", repr(res))
