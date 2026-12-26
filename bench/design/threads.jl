# =================================================================================================
# `design` on more threads: the time, and the same answer
#
#     for t in 1 4 12 32; do julia -t $t --project=bench bench/design/threads.jl; done
#     julia --project=bench bench/design/threads.jl summary        (the table, from the runs' files)
#
# (OUT= sets the folder of the results files, threads_<t>.jls; bench/design by default.)
#
# The question (the owner, 2026-12-02: "run each on 1 4 12 and 32 threads and benchmark"): each
# start of `design` is a task of its own (Threads.@spawn), with its own copy of the design and its
# own random stream, so the threads change the time, never the answer. Here, with each thread
# count:
#   1. the twelve design problems with the default 8 starts (rng = Xoshiro(1)): the wall time of
#      `design` and its result;
#   2. the 4-point SIR (Dortch 2018 Table 2) with 32 starts, more starts than threads.
# Each problem's first call compiles (a short warm-up search first, not timed). The summary
# prints the times by thread count, the speed-up against one thread, and whether every result is
# identical to one thread's (values and protocols).
#
# Threads beyond the machine's cores share them: no faster (Julia's threads are the OS's).
#
# Measured 2026-12-02, a cloud container with 4 cores (so 12 and 32 threads share 4; recorded in
# docs/design.md). Wall time of `design` (s), the default 8 starts:
#                                1 thread   4 threads   12 threads   32 threads
#     SIR 8-point                  112.2       37.6        29.6         30.0
#     SIR 4-point (Table 2)          7.1        1.9         1.8          1.9
#     pulsed MT                      6.7        2.4         1.9          1.9
#     all twelve                   137.6       45.9        36.7         37.2
#     speed-up against 1 thread     1.00       3.00        3.75         3.70
#     4-point SIR, 32 starts        29.1        8.1         7.5          7.5
#     results identical to 1's       yes        yes         yes          yes
# The 12- and 32-thread columns are 12 and 32 threads sharing 4 cores: they say nothing about a
# 12- or 32-core machine (run this file there).
# Measured 2026-12-02 on the owner's computer, an Apple-silicon Mac with 8 cores, 4 performance
# and 4 efficiency (sysctl hw.perflevel0/1.physicalcpu: 4 and 4), one thread each (`julia -t 1, 4,
# 8, 12`: 12 threads share the 8 cores):
#                                1 thread   4 threads   8 threads   12 threads
#     SIR 8-point                   89.3       27.9        20.8         20.6
#     SIR 4-point (Table 2)          5.8        1.6         1.1          1.1
#     pulsed MT                      3.1        0.9         0.7          0.7
#     all twelve                   106.6       32.7        24.3         24.2
#     speed-up against 1 thread     1.00       3.26        4.39         4.41
#     4-point SIR, 32 starts        23.0        6.4         4.6          4.6
#     results identical to 1's       yes        yes         yes          yes
# 8 threads use every core; 12 add none (the same times, with 8 starts and with 32). 4.4 times on
# 8 cores of which 4 are efficiency cores, and with a start per thread the time is the slowest
# start's, about twice the mean on the 8-point SIR (89.3 s / 8 = 11.2 s, the run 20.8 s).
# And on the owner's Mac Studio, M2 Max: 12 cores, 8 performance and 4 efficiency:
#                                1 thread   4 threads   8 threads   12 threads
#     SIR 8-point                   96.7       31.5        17.2         17.2
#     SIR 4-point (Table 2)          6.3        1.8         0.94         0.94
#     pulsed MT                      3.4        1.0         0.60         0.62
#     all twelve                   115.5       37.0        20.3         20.3
#     speed-up against 1 thread     1.00       3.12        5.70         5.68
#     4-point SIR, 32 starts        25.2        7.0         3.9          3.3
#     results identical to 1's       yes        yes         yes          yes
# With 8 performance cores, 8 starts on 8 threads 5.7 times (the first computer 4.4): the slowest
# start sets the time (the 8-point SIR's mean start 12.1 s, the run 17.2 s). 12 threads no faster
# with 8 starts; with 32, 3.9 → 3.3 s, the efficiency cores taking a share. Measured here: every result identical at every
# thread count (values, protocols, rounded values); on 4 cores, 4 threads give 3.0 times and more
# threads than cores 3.75 (8 starts on 4 threads run in two waves, cores idle while the second
# waits for the first's slowest start).
# =================================================================================================
using EQUIP, Random, Printf, Serialization
const DIR = get(ENV, "OUT", @__DIR__)

if get(ARGS, 1, "") == "summary"
    runs = sort([deserialize(joinpath(DIR, f)) for f in readdir(DIR) if startswith(f, "threads_") && endswith(f, ".jls")], by = r -> r.threads)
    ref = runs[1]
    @printf("%-40s", "wall time of design (s), by threads:"); foreach(r -> @printf("%10d", r.threads), runs); println()
    for (k, row) in enumerate(ref.rows)
        @printf("  %-38s", first(row.name, 37)); foreach(r -> @printf("%10.2f", r.rows[k].time), runs); println()
    end
    @printf("  %-38s", "all twelve"); foreach(r -> @printf("%10.1f", sum(x.time for x in r.rows)), runs); println()
    @printf("  %-38s", "speed-up against 1 thread"); foreach(r -> @printf("%10.2f", sum(x.time for x in ref.rows) / sum(x.time for x in r.rows)), runs); println()
    @printf("  %-38s", "4-point SIR, 32 starts"); foreach(r -> @printf("%10.2f", r.many.time), runs); println()
    same(r) = all(r.rows[k].value == ref.rows[k].value && r.rows[k].x == ref.rows[k].x &&
                  r.rows[k].rounded_value == ref.rows[k].rounded_value for k in eachindex(ref.rows)) &&
              r.many.value == ref.many.value && r.many.x == ref.many.x
    @printf("  %-38s", "results identical to 1 thread's"); foreach(r -> @printf("%10s", same(r) ? "yes" : "NO"), runs); println()
    @printf("  (machine: %d cores seen by the runs)\n", ref.cores)
    exit()
end

include(joinpath(@__DIR__, "problems.jl")); include(joinpath(@__DIR__, "heldout.jl"))
const ALL = [PROBLEMS; HELDOUT]
row(name, r, t) = (name = name, time = t, value = r.value, rounded_value = r.rounded_value, x = r.x)
rows = []
for (name, d) in ALL
    design(d; crlbonly = true, starts = 1, generations = 3, rng = Xoshiro(0))  # compile
    t = @elapsed r = design(d; crlbonly = true, rng = Xoshiro(1))
    push!(rows, row(name, r, t))
    @printf("%2d threads  %-36s %7.2f s  value %.8g\n", Threads.nthreads(), first(name, 35), t, r.value)
end
name, d = ALL[1]
t = @elapsed r = design(d; crlbonly = true, starts = 32, rng = Xoshiro(1))
many = row(name, r, t)
@printf("%2d threads  %-36s %7.2f s  value %.8g\n", Threads.nthreads(), "4-point SIR, 32 starts", t, r.value)
mkpath(DIR)                                       # (a folder named in OUT that does not exist yet)
serialize(joinpath(DIR, "threads_$(Threads.nthreads()).jls"),
          (threads = Threads.nthreads(), cores = Sys.CPU_THREADS, rows = rows, many = many))
