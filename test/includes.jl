# ParallelTestRunner evaluates this file in the module of each test file

using PowerSimulationsDynamics
using PowerSystems
using PowerSystems: @u_str
using Test
using NLsolve
using SciMLBase
using Sundials
using OrdinaryDiffEq
using OrdinaryDiffEqRosenbrock
using DelayDiffEq
using DelimitedFiles
using DataFrames
using InfrastructureSystems
import PowerFlowFileParser
using PowerSystemCaseBuilder
using PowerFlows
using PowerNetworkMatrices
import LinearAlgebra
using Logging
import Aqua

const IS = InfrastructureSystems
const PSY = PowerSystems
const PSID = PowerSimulationsDynamics
const PNM = PowerNetworkMatrices
const PSB = PowerSystemCaseBuilder

const TEST_FILES_DIR = @__DIR__

# The voltages jump at a change of the network. At low tolerances, a Rosenbrock solver passes the
# jump only if it accepts its shortest steps.
const JUMP_OPTIONS = (dtmin = 1e-8, force_dtmin = true)

include("utils/get_results.jl")
include("utils/mock_structs.jl")
include("utils/data_utils.jl")
include("data_tests/dynamic_test_data.jl")
include("results/results_initial_conditions.jl")
include("results/results_eigenvalues.jl")

"""
Run a test file in a new folder, and check that it logs no error. With several `parts`, run all
the code of the file, but only every `parts`-th of its testsets, from the testset `part` on.
"""
function run_test_file(file, part, parts)
    number = 0
    function select_testsets(ex)
        Meta.isexpr(ex, :macrocall) && ex.args[1] == Symbol("@testset") || return ex
        number += 1
        return mod1(number, parts) == part ? ex : nothing
    end
    tracker = IS.LogEventTracker((Logging.Info, Logging.Warn, Logging.Error))
    # The second logger makes Julia build each message, so an error in one is found.
    loggers = [ConsoleLogger(stderr, Logging.Error), SimpleLogger(devnull, Logging.Info)]
    with_logger(IS.MultiLogger(loggers, tracker)) do
        cd(() -> include(select_testsets, file), mktempdir())
    end
    @test isempty(IS.get_log_events(tracker, Logging.Error))
end
