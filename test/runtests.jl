# Each test_*.jl runs in a worker process of ParallelTestRunner, in its own module. The files
# share only `includes.jl`.
#
#   julia --project=test test/runtests.jl                 # all files, one job for each core
#   julia --project=test test/runtests.jl test_case57     # files whose name starts like this
#   julia --project=test test/runtests.jl --jobs=2        # number of jobs
#   julia --project=test test/runtests.jl --list          # names of the files

using PowerSimulationsDynamics
using ParallelTestRunner

const TEST_DIR = @__DIR__

const DISABLED_TEST_FILES = [
    "test_case49_csvgn1.jl", # This test is currently disabled due to convergence issues with the PowerFlow static case.
]

# Files that take long, and the number of parts that run at the same time
const PARTS = Dict("test_equations" => 4)

testsuite = Dict{String, Expr}()
for file in readdir(TEST_DIR)
    startswith(file, "test_") && endswith(file, ".jl") && file ∉ DISABLED_TEST_FILES ||
        continue
    name = splitext(file)[1]
    parts = get(PARTS, name, 1)
    for part in 1:parts
        testsuite[parts == 1 ? name : "$(name)_$part"] =
            :(run_test_file($(joinpath(TEST_DIR, file)), $part, $parts))
    end
end

runtests(
    PowerSimulationsDynamics,
    ARGS;
    testsuite,
    init_code = :(include($(joinpath(TEST_DIR, "includes.jl")))),
    # The threads of Accelerate can block a worker on macOS.
    env = ["RUNNING_PSID_TESTS" => "true", "VECLIB_MAXIMUM_THREADS" => "1"],
)
