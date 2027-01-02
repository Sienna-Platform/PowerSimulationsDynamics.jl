"""
Test the example simulations that the package runs when it precompiles. The tests call them, because
an error in the precompilation is only a warning.
"""

const SUNDIALS_EXTENSION =
    Base.get_extension(PSID, :PowerSimulationsDynamicsSundialsExt)

@testset "The precompile workload of $name leaves no trace" for (name, run_workload) in (
    "the package" => PSID._run_workload,
    "the Sundials extension" => SUNDIALS_EXTENSION._run_workload,
)
    folder, console = mktempdir(), tempname()
    generator, logger = PSID.Random.default_rng(), global_logger()
    state = copy(generator)
    open(console, "w") do io
        withenv("TMPDIR" => folder, "TEMP" => folder, "TMP" => folder) do
            cd(folder) do
                redirect_stdio(run_workload; stdout = io, stderr = io)
            end
        end
    end
    @test isempty(read(console, String))
    @test isempty(readdir(folder))
    @test rand(copy(generator)) == rand(state)
    @test global_logger() === logger
end

@testset "An error in the precompile workload is a warning" begin
    @test_logs (:warn, r"could not store compiled code") PSID._try_workload(
        () -> error("no example"),
    )
end

@testset "Ctrl-C stops the precompile workload" begin
    @test_throws InterruptException PSID._try_workload(() -> throw(InterruptException()))
end
