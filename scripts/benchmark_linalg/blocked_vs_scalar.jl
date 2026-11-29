# From the repository root, run
# julia --project=. scripts/benchmark_linalg/blocked_vs_scalar.jl [trials]
using AbstractAlgebra, Groebner, Primes, Printf

const SYSTEMS = [
    ("chandra-11", k -> Groebner.Examples.chandran(11, k=k)),
    ("cyclic-8",  k -> Groebner.Examples.cyclicn(8, k=k)),
    ("katsura-10", k -> Groebner.Examples.katsuran(10, k=k)),
]

# Benchmark-only switch. Keep the prime, coefficient types and arithmetic identical.
const USE_BLOCKING = Ref(true)
Groebner._fast_arith(a::Groebner.AbstractArithmeticZp{UInt64, UInt32}) =
    USE_BLOCKING[] && invoke(Groebner._fast_arith, Tuple{Any}, a)

function measure(f, trials)
    result = f()  # Warm up, including the trace buffers for apply.
    best = Inf
    for _ in 1:trials
        GC.gc()
        best = min(best, @elapsed f())
    end
    result, 1000 * best
end

function checked_apply(trace, input)
    ok, bases = groebner_apply!(trace, input; tasks=8)
    ok || error("groebner_apply! could not replay the trace")
    bases
end

function benchmark_system(name, batch, trials)
    system = first(batch)
    USE_BLOCKING[] = false
    reference = map(s -> groebner(s; linalg=:deterministic, tasks=8), batch)

    for backend in ("scalar", "blocked")
        USE_BLOCKING[] = backend == "blocked"
        (trace, learned), learn_ms = measure(() -> groebner_learn(system; tasks=8), trials)
        arithmetic = only(values(trace.recorded_traces)).params.arithmetic
        @assert Groebner._fast_arith(arithmetic) == USE_BLOCKING[]
        @assert learned == first(reference)

        randomized, random_ms = measure(
            () -> groebner(system; linalg=:randomized, tasks=1, seed=42), trials
        )
        @assert randomized == first(reference)

        singles, apply_ms = measure(() -> map(s -> checked_apply(trace, s), batch), trials)
        @assert singles == reference
        @printf("%-12s %-12s %12.2f %12.2f %12.2f\n",
                name, backend, learn_ms, apply_ms / length(batch), random_ms)

        if backend == "blocked"
            bases, batch_ms = measure(() -> checked_apply(trace, batch), trials)
            @assert Tuple(bases) == reference
            @printf("%-12s %-12s %12s %12.2f %12s\n",
                    name, "composite-$(length(batch))", "n/a", batch_ms / length(batch), "n/a")
        end
    end
end

trials = isempty(ARGS) ? 3 : parse(Int, only(ARGS))
trials >= 1 || error("trials must be positive")
fields = ntuple(i -> GF(prevprime(2^31 - 1, i)), 8)
println("Best of $trials warmed runs, ms per basis. Learn and randomized use the first prime.")
println("Apply uses the same eight primes in every row. Only apply accepts a composite batch.")
@printf("%-12s %-12s %12s %12s %12s\n", "system", "backend", "learn", "apply", "randomized")
for (name, build) in SYSTEMS
    benchmark_system(name, map(build, fields), trials)
end
