# Across the six problems (suite.csv): for each method, the gap of its best of 50 to the best any
# method found, per problem; on how many problems it reached that best (within 1e-4); its runs'
# hit rate; and the chance that k runs find it (1 − (1 − p)^k), for design's default 8 starts.
using Printf, Statistics
# names hold commas: the quoted fields matched; a negative value (Eq. 5 cannot be one: a nearly
# singular information matrix's inverse, the parameters undetermined) counts as a failed run
rows = [match(r"^\"([^\"]*)\",\"([^\"]*)\",(\d+),([^,]+),([^,]+)$", l) for l in readlines(joinpath(@__DIR__, get(ENV, "CSV", "suite.csv")))[2:end]]
data = Dict{Tuple{String,String},Vector{Float64}}()
for r in rows
    v = parse(Float64, r[4]); v < 0 && (v = Inf)
    push!(get!(data, (String(r[1]), String(r[2])), Float64[]), v)
end
problems = unique(String(r[1]) for r in rows); methods = unique(String(r[2]) for r in rows)
best = Dict(p => minimum(minimum(filter(isfinite, data[(p, m)]); init = Inf) for m in methods if haskey(data, (p, m))) for p in problems)
short(p) = first(split(p, " ("))
@printf("%-46s", "gap of the best of 50 to the best found (%)")
for p in problems; @printf(" %13s", first(short(p), 13)); end
@printf("  %7s %9s\n", "reached", "hit rate")
for m in methods
    @printf("%-46s", first(m, 46))
    nreach, rates = 0, Float64[]
    for p in problems
        v = filter(!isnan, get(data, (p, m), Float64[]))
        isempty(v) && (@printf(" %13s", "failed"); push!(rates, 0.0); continue)
        g = 100 * (minimum(v) / best[p] - 1)
        hit = count(x -> x <= best[p] * (1 + 1e-4), v) / length(v)
        g <= 0.01 && (nreach += 1); push!(rates, hit)
        @printf(" %13s", g <= 0.01 ? @sprintf("0 (%d%%)", round(Int, 100hit)) : @sprintf("%.2f", g))
    end
    @printf("  %4d/%d %8.0f%%\n", nreach, length(problems), 100 * mean(rates))
end
