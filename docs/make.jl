get!(ENV, "GKSwstype", "100")  # GR draws without a window

using Documenter, PowerSystems, DocStringExtensions, PowerSimulationsDynamics
using DocumenterInterLinks

include(joinpath(@__DIR__, "make_tutorials.jl"))
make_tutorials()

links = InterLinks(
    "PowerSystems" => "https://sienna-platform.github.io/PowerSystems.jl/stable/",
    "PowerSystemCaseBuilder" => "https://sienna-platform.github.io/PowerSystemCaseBuilder.jl/stable/",
)

makedocs(;
    modules = [PowerSimulationsDynamics],
    format = Documenter.HTML(;
        # The pages of the docstrings grow with the package.
        size_threshold_ignore = ["reference/api/public.md", "reference/api/internal.md"],
        prettyurls = haskey(ENV, "GITHUB_ACTIONS"),
        mathengine = Documenter.MathJax(),
    ),
    sitename = "PowerSimulationsDynamics.jl",
    plugins = [links],
    pages = Any[
        "Welcome Page" => "index.md",
        "Tutorials" => Any[
            "Quick Start" => "tutorials/generated_quick_start_guide.md",
            "Create Dynamic Data" => "tutorials/generated_tutorial_dynamic_data.md",
            "OMIB" => "tutorials/generated_tutorial_omib.md",
            "Dynamic Lines Simulation" => "tutorials/generated_tutorial_dynamic_lines.md",
            "Inverter Modeling" => "tutorials/generated_tutorial_inverter_modeling.md",
            "Current Limiters" => "tutorials/generated_tutorial_current_limiters.md",
            "240 WECC solver comparison" => "tutorials/generated_tutorial_240bus.md",
            "Small-Signal Stability with Load Growth" => "tutorials/generated_tutorial_load_growth.md",
            "Stabilizer Tuning" => "tutorials/generated_tutorial_pss_tuning.md",
            "Parameter Tuning" => "tutorials/generated_tutorial_parameter_tuning.md",
            "Network Sensitivities" => "tutorials/generated_tutorial_network_sensitivity.md",
            "Active Load Model" => "tutorials/generated_tutorial_activeload.md",
        ],
        "How-to Guides" => Any[
            "Run a Simulation" => "how_to/run_a_simulation.md",
            "Set the Initial Conditions" => "how_to/initial_conditions.md",
            "Apply Perturbations" => "how_to/perturbations.md",
            "Start a Perturbation from a Condition" => "how_to/state_events.md",
            "Read the Results" => "how_to/read_results.md",
            "Find the Critical Clearing Time" => "how_to/clearing_time.md",
            "Run a Small-Signal Analysis" => "how_to/small_signal_analysis.md",
            "Find the Transfer Margin for Stability" => "how_to/stability_margin.md",
            "Build a Linear Model" => "how_to/linear_model.md",
            "Compute Sensitivities to Parameters" => "how_to/parameter_sensitivity.md",
            "Add a New Model" => "how_to/adding_a_model.md",
            "Update from 0.16" => "how_to/changes.md",
        ],
        "Explanation" => Any[
            "Models" => "explanation/models.md",
            "Initialization" => "explanation/initialization.md",
            "Reference Frames" => "explanation/reference_frames.md",
            "Solvers and Limiters" => "explanation/solvers.md",
            "Events during a Simulation" => "explanation/events.md",
            "Islands" => "explanation/islands.md",
            "Small Signal Analysis" => "explanation/small_signal.md",
            "Parameter Sensitivities" => "explanation/sensitivity.md",
            "Frequency Results" => "explanation/frequency.md",
            "Time Delays" => "explanation/time_delays.md",
            "Industrial Renewable Models" => "explanation/generic.md",
        ],
        "Reference" => Any[
            "Generator Component Library" => Any[
                "Machine" => "reference/component_models/machines.md",
                "Shaft" => "reference/component_models/shafts.md",
                "AVR" => "reference/component_models/avr.md",
                "PSS" => "reference/component_models/pss.md",
                "Turbine and Governor" => "reference/component_models/turbine_gov.md",
            ],
            "Inverter Component Library" => Any[
                "Converter" => "reference/component_models/converter.md",
                "DC Sources" => "reference/component_models/dc_source.md",
                "Filter" => "reference/component_models/filters.md",
                "Frequency Estimators" => "reference/component_models/freq_esti.md",
                "Inner Control" => "reference/component_models/inner_control.md",
                "Outer Control" => "reference/component_models/outer_control.md",
                "Grid-Forming Inverters" => "reference/component_models/grid_forming.md",
            ],
            "Network Models" => "reference/component_models/network.md",
            "Load Models" => "reference/component_models/loads.md",
            "Perturbations" => "reference/perturbations.md",
            "Signals and Units" => "reference/signals.md",
            "Public API" => "reference/api/public.md",
            "Internal API" => "reference/api/internal.md",
            "Developer Guidelines" => "reference/developers/developer.md",
        ],
    ],
)

deploydocs(;
    repo = "github.com/Sienna-Platform/PowerSimulationsDynamics.jl.git",
    target = "build",
    branch = "gh-pages",
    devbranch = "main",
    devurl = "dev",
    push_preview = true,
    versions = ["stable" => "v^", "v#.#"],
)
