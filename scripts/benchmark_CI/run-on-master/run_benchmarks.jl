using Pkg
Pkg.activate(@__DIR__)
base_rev = get(ENV, "BENCHMARK_BASE_REV", "master")
Pkg.add(url="https://github.com/sumiya11/Groebner.jl", rev=base_rev)
Pkg.instantiate()
Pkg.status()

id = ARGS[1]

include("../common.jl")
include("../run_benchmarks.jl")

dump_results((@__DIR__) * "/results_$id", "master")
