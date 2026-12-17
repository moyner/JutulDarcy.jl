# Run with a local opm-tests checkout:
# julia --project test/validate_opm_facility.jl /path/to/opm-tests
# Append --nested-vfp to run the nested MODEL02 cases with a VFP residual check.
# Append --all-groups to run every GRUPCNTL deck in the checkout.
# Append --gconprod-steps to replay the four GCONPROD decks at OPM summary times.
# To select other cases, append paths relative to the checkout without ".DATA".
using GeoEnergyIO, JutulDarcy
using Jutul: JutulCase
using Statistics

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

function compare_facility_summary(case, states, reference; check_producers = false)
    day = 86400.0
    model = case.model[:Facility]
    groups = model.domain.group_symbols
    times = cumsum(case.dt)[1:length(states)]
    ref_time = reference["TIME"].seconds
    matched = [(i, j) for (i, t) in enumerate(times)
        for j in (findlast(ref -> abs(ref - t) <= 1.0, ref_time),) if !isnothing(j)]
    isempty(matched) && error("No simulation report times match the reference summary.")
    if check_producers
        length(matched) == length(states) || error("Missing GCONPROD reference reports.")
    end
    producers = 0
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
                if check_producers && key == "WOPR" && peak > 0
                    producers += 1
                    # All producers in these four decks flow oil when open.
                    # Check each report to catch both premature and missed closures.
                    for (k, (step, _)) in enumerate(matched)
                        cfg = states[step][:Facility][:WellGroupConfiguration]
                        shut = cfg.operating_controls[Symbol(name)] isa DisabledControl
                        shut == iszero(ref[k]) && shut == (simulated[k] < 1e-4) ||
                            error("Unexpected production status for $name on report $step.")
                    end
                elseif check_producers && key in ("FOPR", "FGPR")
                    maximum(discrepancy) <= 0.05*peak ||
                        error("$key error exceeds 5% of peak reference production.")
                end
                println("$name $key: peak reference = $(round(peak; sigdigits = 6)) m³/day, " *
                    "mean error = $(round(mean(discrepancy); sigdigits = 4)) m³/day, " *
                    "max error = $(round(maximum(discrepancy); sigdigits = 4)) m³/day")
            end
        end
    end
    if check_producers
        producers == 5 || error("Expected five GCONPROD producer series, found $producers.")
        println("Verified production status for $producers wells on all reports.")
    end
end

function verify_economic_shutdowns(case, states, reference)
    # Compare the gas producers lost in GECON-02 in order. Report the
    # decision times separately since the simulated water breakthrough
    # can move a ratio violation across a report boundary.
    time = reference["TIME"].seconds
    expected = Pair{Symbol, Float64}[]
    for (name, series) in reference["VALUES"]["WELLS"]
        rates = series["WGPR"]
        first(rates) > 0 || continue
        i = findfirst(iszero, rates)
        isnothing(i) || push!(expected, Symbol(name) => time[i-1])
    end
    actual = [w => event.time for (w, event) in last(states)[:Facility][:WellGroupConfiguration].group_shutdowns]
    sort!(expected; by = last)
    sort!(actual; by = last)
    !isempty(expected) && first.(actual) == first.(expected) ||
        error("Unexpected GECON shutdowns $actual, expected $expected.")
    for ((well, t), (_, reference_t)) in zip(actual, expected)
        println("$well shutdown on day $(t/86400), OPM last flowing day $(reference_t/86400).")
        for (s, day) in zip(states, cumsum(case.dt))
            cfg = s[:Facility][:WellGroupConfiguration]
            (cfg.operating_controls[well] isa DisabledControl) == (day > t + 1) ||
                error("Unexpected operating status for $well on day $(day/86400).")
        end
    end
end

function verify_vfp_reports(case, states)
    tolerance = 0.05*1e5
    model = case.model[:Facility]
    max_residual = 0.0
    max_limit_excess = 0.0
    checked = 0
    for (step, state) in enumerate(states)
        f = state[:Facility]
        config = f[:WellGroupConfiguration]
        schedule = config.schedule
        for (i, well) in enumerate(model.domain.well_symbols)
            vfp = schedule.vfp[i]
            isnothing(vfp) && continue
            cond = JutulDarcy.FacilityVariablesForWell(model, f, well)
            # At shut-in the flowing pressure relation does not describe a
            # hydraulic operating point.
            abs(cond.total_mass_rate) > 0.05 || continue
            density = JutulDarcy.vfp_mixture_density(cond,
                f[:WellReservoirVolumeRate][i], model.system.multiphase)
            thp = f[:TubingHeadPressure][i]
            bhp = JutulDarcy.vfp_bhp(vfp, thp, cond.surface_aqueous_rate,
                cond.surface_liquid_rate, cond.surface_vapor_rate, density)
            residual = abs(bhp - cond.bottom_hole_pressure)
            residual <= tolerance ||
                error("VFP pressure balance for $well on report $step differs by $(residual/1e5) bar.")
            max_residual = max(max_residual, residual)
            if isfinite(vfp.thp_limit)
                direction = cond.total_mass_rate < 0 ? -1 : 1
                excess = direction*(thp - vfp.thp_limit)
                excess <= tolerance ||
                    error("THP limit for $well on report $step is exceeded by $(excess/1e5) bar.")
                max_limit_excess = max(max_limit_excess, excess)
            end
            checked += 1
        end
    end
    checked > 0 || error("No flowing wells with VFP tables were checked.")
    println("Checked $checked flowing well reports. Maximum VFP residual $(max_residual/1e5) bar, " *
        "THP limit excess $(max_limit_excess/1e5) bar.")
    return nothing
end

function verify_final_gas_sales(case, states)
    # Reconstruct the final sales balance directly from the deck, separately
    # from the solver's allocation equations and schedule translation.
    sales = Dict{String, Any}()
    consumption = Dict{String, Any}()
    for step in case.input_data["SCHEDULE"]["STEPS"]
        for rec in get(step, "GCONSALE", ())
            sales[rec[1]] = rec
        end
        for rec in get(step, "GCONSUMP", ())
            consumption[rec[1]] = rec[2:3]
        end
    end
    model = case.model[:Facility]
    rates = last(states)[:Facility][:GroupSurfacePhaseRates]
    function gas(group, stream)
        index = findfirst(==(Symbol(group, "_", stream)), model.domain.group_symbols)
        return JutulDarcy.facility_phase_rate(model, rates, index, :grat)
    end
    for (group, (_, target, upper, lower, action)) in sales
        target < 0 && continue
        produced = -gas(group, :PRODUCTION)
        injected = gas(group, :GAS)
        fuel, imports = get(consumption, group, (0.0, 0.0))
        fuel < 0 && (fuel = -fuel*produced)
        available = produced + imports - fuel
        net = available - injected
        tol = max(1.0/86400, 1e-3*target)
        println("$group final gas sales $(round(net*86400; digits = 2)) sm³/day, target $(target*86400).")
        action == "RATE" && net > upper + tol && error("Gas sales exceed the RATE cap.")
        net + tol >= min(target, available) || error("Excess gas reinjection under sales control.")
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

function validate_facility_decks(root, paths; verify_vfp = false, reference_steps = false)
    failures = String[]
    for relative in paths
        file = joinpath(root, relative*".DATA")
        name = basename(relative)
        println()
        println(name)
        try
            ref = joinpath(dirname(file), "opm-simulation-reference", "flow", name*".SMSPEC")
            reference = isfile(ref) ? read_summary(ref; format = :structured) : nothing
            check_producers = name in ("T1L", "T1W", "T2G", "T2O")
            check_producers && isnothing(reference) && error("Missing GCONPROD reference summary.")
            case = setup_case_from_data_file(file; advanced_facility = true,
                group_shutdown_interval = reference_steps ? :ministep : :report)
            options = (;)
            if reference_steps
                case = reference_step_case(case, reference)
                options = (timesteps = :none, initial_dt = first(case.dt), max_timestep = maximum(case.dt))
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
            verify_final_gas_sales(case, states)
            verify_vfp && verify_vfp_reports(case, states)
            if !isnothing(reference)
                name == "GECON-02" && verify_economic_shutdowns(case, states, reference)
                compare_facility_summary(case, states, reference; check_producers)
            else
                println("This checkout has no reference summary.")
            end
        catch err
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
    selected = ARGS[2:end]
    nested = "--nested-vfp" in selected
    if "--gconprod-steps" in selected
        cases = filter(startswith("gconprod/"), FACILITY_REFERENCE_CASES)
        validate_facility_decks(first(ARGS), cases; reference_steps = true)
    elseif "--all-groups" in selected
        directory = joinpath(first(ARGS), "grupcntl")
        cases = [joinpath("grupcntl", first(splitext(f))) for f in readdir(directory)
            if startswith(f, "GRUPCNTL-") && endswith(f, ".DATA")]
        isempty(cases) && error("No GRUPCNTL decks found in $directory.")
        validate_facility_decks(first(ARGS), cases)
    else
        paths = filter(!=("--nested-vfp"), selected)
        cases = nested ? NESTED_VFP_REFERENCE_CASES : FACILITY_REFERENCE_CASES
        validate_facility_decks(first(ARGS), isempty(paths) ? cases : paths; verify_vfp = nested)
    end
end
