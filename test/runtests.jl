# Each test_*.jl runs in a worker process, in its own module with only `includes.jl`.
# An argument selects all the names that start with it: `runtests.jl test_case57 --jobs=2`.
# `--list` shows the names.

using PowerSimulationsDynamics
using ParallelTestRunner

const TEST_DIR = @__DIR__

const DISABLED_TEST_FILES = [
    "test_case49_csvgn1.jl", # This test is currently disabled due to convergence issues with the PowerFlow static case.
]

# Files that take long, and the number of parts that run at the same time
const PARTS = Dict(
    "test_equations" => 8,
    "test_network_sensitivity" => 4,
    "test_sensitivity" => 4,
)

testsuite = Dict{String, Expr}()
for file in readdir(TEST_DIR)
    startswith(file, "test_") && endswith(file, ".jl") && file ∉ DISABLED_TEST_FILES ||
        continue
    name = splitext(file)[1]
    parts = get(PARTS, name, 1)
    for part in 1:parts
        # No file name has a slash, so a file cannot replace a part.
        testsuite[parts == 1 ? name : "$name/$part"] =
            :(run_test_file($(joinpath(TEST_DIR, file)), $part, $parts))
    end
end

args = parse_args(ARGS)
unknown = filter(args.positionals) do arg
    return !any(startswith(lstrip(arg, '!')), keys(testsuite))
end
isempty(unknown) || error(
    "No test starts with $(join(unknown, ", ")). The tests are:\n" *
    join(sort!(collect(keys(testsuite))), "\n"),
)

runtests(
    PowerSimulationsDynamics,
    args;
    testsuite,
    init_code = :(include($(joinpath(TEST_DIR, "includes.jl")))),
    # The threads of Accelerate can block a worker on macOS. The gradients of several simulations
    # need threads of Julia.
    env = [
        "RUNNING_PSID_TESTS" => "true",
        "VECLIB_MAXIMUM_THREADS" => "1",
        "JULIA_NUM_THREADS" => "2",
    ],
)
