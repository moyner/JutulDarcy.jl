# Run with a local opm-tests checkout:
# julia --project test/validate_opm_facility.jl /path/to/opm-tests
# Every deck is checked against its own constraints at every report.
# Append --compare for informational OPM rate differences.
# Append --nested-vfp to run the nested MODEL02 cases.
# Append --extended to allow shorter timesteps and more nonlinear iterations.
# Append --check-pvt to retain and check fluid properties at each saved report.
# Append --actionx to exercise conditional facility schedules.
# Append --all-groups to run every GRUPCNTL deck in the checkout.
# Append --gconprod-steps to replay the four GCONPROD decks at OPM summary times.
# To select other cases, append paths relative to the checkout without ".DATA".
using GeoEnergyIO, JutulDarcy
using Jutul: JutulCase
using Statistics

const FACILITY_ACTION_CASES = ["actionx/ACTIONX_$key" for key in (
    "FRACTIONAL_SECOND", "GCONPROD", "GCONINJE", "GCONSUMP", "GEFAC", "GRUPTREE",
    "UDQ", "WCONHIST", "WCONINJH", "WCONINJE", "WCONPROD", "WEFAC", "WELTARG",
    "WGRUPCON", "WPIMULT")]
push!(FACILITY_ACTION_CASES, "udq_actionx/UDQ_ACTIONX")
const FACILITY_REFERENCE_CASES = [
    "gecon/GECON-01",
    "gecon/GECON-02",
    "gconinje/GCONINJE-01",
    "gconinje/GCONINJE-02",
    "gconinje/GCONINJE-03",
    "gconinje/GCONINJE-04",
    "gconinje/GCONINJE-05",
    "gconprod/T1L",
    "gconprod/T1W",
    "gconprod/T2G",
    "gconprod/T2O",
    "grupcntl/GRUPCNTL-15",
    "resv_ctrl/GCONINJE_RESV_GAS-01",
    "resv_ctrl/GCONINJE_RESV_GAS-02",
    "resv_ctrl/WCONINJE_GAS-01",
    "resv_ctrl/WCONINJE_GAS-02",
    "vfp/VFPINJ_WCONINJE-01",
    "vfp/VFPINJ_WCONINJH-01",
    "vfp/VFPPROD_IGLR-01",
    "vfp/WVFPDP-01",
    "vfp/WVFPDP-02"
]
const NESTED_VFP_REFERENCE_CASES = ["grupcntl/GRUPCNTL-$id" for id in (13, 15:26..., 29, 31:36...)]
const FACILITY_SUMMARY_RATES = (
    ("OPR", :orat, :PRODUCTION),
    ("WPR", :wrat, :PRODUCTION),
    ("GPR", :grat, :PRODUCTION),
    ("WIR", :wrat, :WATER),
    ("OIR", :orat, :OIL),
    ("GIR", :grat, :GAS),
    ("VPR", :resv, :PRODUCTION),
    ("VIR", :resv, :INJECTION)
)

function compare_facility_summary(case, states, reference)
    day = 86400.0
    model = case.model[:Facility]
    groups = model.domain.group_symbols
    times = cumsum(case.dt)[1:length(states)]
    ref_time = reference["TIME"].seconds
    matched = [(i, j) for (i, t) in enumerate(times)
        for j in (findlast(ref -> abs(ref - t) <= 1.0, ref_time),) if !isnothing(j)]
    isempty(matched) && error("No simulation report times match the reference summary.")
    println("Matched $(length(matched))/$(length(case.dt)) report times")
    for (category, series) in (("FIELD", Dict("FIELD" => reference["VALUES"]["FIELD"])),
            ("GROUP", reference["VALUES"]["GROUP"]), ("WELLS", reference["VALUES"]["WELLS"]))
        prefix = first(category)
        for (name, output) in sort!(collect(series); by = first)
            for (suffix, quantity, stream) in FACILITY_SUMMARY_RATES
                key = string(prefix, suffix)
                haskey(output, key) || continue
                if category == "WELLS"
                    indices = findall(==(Symbol(name)), model.domain.well_symbols)
                    rate_key = quantity == :resv ? :WellReservoirVolumeRate : :SurfacePhaseRates
                else
                    streams = stream == :INJECTION ? (:WATER, :OIL, :GAS) : (stream,)
                    indices = findall(in(Symbol(name, "_", s) for s in streams), groups)
                    rate_key = quantity == :resv ? :GroupReservoirRates : :GroupSurfacePhaseRates
                end
                isempty(indices) && continue
                unit = if quantity == :resv
                    :liquid_rate_reservoir
                else
                    startswith(suffix, "G") ? :gas_rate_surface : :liquid_rate_surface
                end
                direction = stream == :PRODUCTION ? -1 : 1
                ref = [convert_between_unit_systems(output[key][j], unit;
                    from = reference["UNIT_SYSTEM"])*day for (_, j) in matched]
                simulated = map(matched) do (i, _)
                    rates = states[i][:Facility][rate_key]
                    rate = if rate_key == :WellReservoirVolumeRate
                        rates[only(indices)]
                    elseif quantity == :resv
                        sum(rates[1, index] for index in indices)
                    else
                        JutulDarcy.facility_phase_rate(model, rates, only(indices), quantity)
                    end
                    return max(0.0, direction*day*rate)
                end
                peak = maximum(abs, ref)
                discrepancy = abs.(ref .- simulated)
                println("$name $key: peak reference = $(round(peak; sigdigits = 6)) m³/day, " *
                    "mean error = $(round(mean(discrepancy); sigdigits = 4)) m³/day, " *
                    "max error = $(round(maximum(discrepancy); sigdigits = 4)) m³/day")
            end
        end
    end
end

function reference_step_case(case, reference)
    # Reproduce the sampling grid independently of the reference rates.
    # Preserve every deck boundary so control changes stay at their deck times.
    ends = cumsum(case.dt)
    times = reference["TIME"].seconds
    dt = diff(vcat(0.0, times))
    all(>(0), dt) || error("Expected strictly increasing reference times.")
    all(t -> any(s -> abs(s - t) <= 1, times), ends) ||
        error("Reference summary omits a schedule boundary.")
    steps = [searchsortedfirst(ends, t - 1) for t in times]
    return JutulCase(case.model, dt, case.forces[steps]; state0 = case.state0,
        parameters = case.parameters, input_data = case.input_data, start_date = case.start_date)
end

const FACILITY_PVT_OUTPUTS = (:ShrinkageFactors, :PhaseViscosities, :PhaseMassDensities)

# A well can satisfy its control with invalid extrapolated properties, even
# for phases currently absent from the well. Inspect all retained phases.
function check_facility_pvt(case, states)
    valid = true
    for key in FACILITY_PVT_OUTPUTS
        lowest = Inf
        for (name, model) in pairs(case.model.models)
            haskey(model.secondary_variables, key) || continue
            for (report, state) in enumerate(states)
                data = state[name][key]
                bad = findfirst(v -> !(isfinite(v) && v > 0), data)
                if !isnothing(bad)
                    println("Report $report $name $key at $bad has invalid value $(data[bad]).")
                    valid = false
                end
                lowest = min(lowest, minimum(data))
            end
        end
        lowest == Inf || println("Minimum $key over saved reports in SI units is $lowest.")
    end
    return valid
end

function validate_facility_decks(root, paths; compare = false, reference_steps = false, extended = false,
        check_pvt = false)
    failures = String[]
    for relative in paths
        file = joinpath(root, relative*".DATA")
        name = basename(relative)
        println()
        println(name)
        try
            ref = joinpath(dirname(file), "opm-simulation-reference", "flow", name*".SMSPEC")
            case = setup_case_from_data_file(file; advanced_facility = true,
                group_shutdown_interval = reference_steps ? :ministep : :report)
            if check_pvt
                for model in values(case.model.models), key in FACILITY_PVT_OUTPUTS
                    haskey(model.secondary_variables, key) && union!(model.output_variables, (key,))
                end
            end
            options = (;)
            if extended
                options = (min_timestep = 0.0, max_nonlinear_iterations = 30,
                    well_iterations = 50, well_outer_iterations_limit = 2)
                println("Extended solver settings ", options)
            end
            if reference_steps
                case = reference_step_case(case, read_summary(ref; format = :structured))
                options = (; options..., timesteps = :none, initial_dt = first(case.dt), max_timestep = maximum(case.dt))
            end
            run = simulate_reservoir(case; info_level = -1, error_on_incomplete = true, options...)
            states = run.result.states
            step_count = length(case.dt)
            length(states) == step_count || error("Completed only $(length(states)) of $step_count report steps.")
            println("Completed $step_count/$step_count report steps.")
            mini = [m for report in run.result.reports for m in report[:ministeps]]
            println("Solver steps $(length(mini)), rejected $(count(m -> !m[:success], mini)).")
            if reference_steps && length(mini) != step_count
                for (i, report) in enumerate(run.result.reports)
                    steps = report[:ministeps]
                    length(steps) == 1 && continue
                    println("Reference interval $i subdivided. Trial days and Newton iterations: ",
                        [(m[:dt]/86400, length(m[:steps]), m[:success]) for m in steps])
                end
            end
            cfg = last(states)[:Facility][:WellGroupConfiguration]
            if !isnothing(cfg.action_state)
                events = cfg.action_state.events
                println("Applied $(length(events)) ACTIONX events.")
                for e in events
                    println("  $(e.name) at day $(round(e.time/86400; digits = 8)), selected wells $(e.wells)")
                end
            end
            audit = validate_facility_constraints(case, run)
            valid_pvt = !check_pvt || check_facility_pvt(case, states)
            audit.valid && valid_pvt || push!(failures, relative)
            if compare && isfile(ref)
                try
                    compare_facility_summary(case, states, read_summary(ref; format = :structured))
                catch err
                    err isa InterruptException && rethrow()
                    @warn "Reference comparison unavailable for $name" exception = err
                end
            end
        catch err
            err isa InterruptException && rethrow()
            push!(failures, relative)
            showerror(stdout, err)
            println()
        end
        flush(stdout)
    end
    isempty(failures) || error("Facility validation failed for $(join(failures, ", ")).")
    return nothing
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    isempty(ARGS) && error("Pass the root of a local opm-tests checkout.")
    compare = "--compare" in ARGS
    extended = "--extended" in ARGS
    check_pvt = "--check-pvt" in ARGS
    selected = filter(s -> s ∉ ("--compare", "--extended", "--check-pvt"), ARGS[2:end])
    nested = "--nested-vfp" in selected
    if "--gconprod-steps" in selected
        cases = filter(startswith("gconprod/"), FACILITY_REFERENCE_CASES)
        validate_facility_decks(first(ARGS), cases; compare, extended, check_pvt, reference_steps = true)
    elseif "--actionx" in selected
        validate_facility_decks(first(ARGS), FACILITY_ACTION_CASES; compare, extended, check_pvt)
    elseif "--all-groups" in selected
        directory = joinpath(first(ARGS), "grupcntl")
        cases = [joinpath("grupcntl", first(splitext(f))) for f in readdir(directory)
            if startswith(f, "GRUPCNTL-") && endswith(f, ".DATA")]
        isempty(cases) && error("No GRUPCNTL decks found in $directory.")
        validate_facility_decks(first(ARGS), cases; compare, extended, check_pvt)
    else
        paths = filter(!=("--nested-vfp"), selected)
        cases = nested ? NESTED_VFP_REFERENCE_CASES : FACILITY_REFERENCE_CASES
        validate_facility_decks(first(ARGS), isempty(paths) ? cases : paths; compare, extended, check_pvt)
    end
end
