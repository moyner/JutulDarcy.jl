# Run with a local opm-tests checkout:
# julia --project test/validate_opm_facility.jl /path/to/opm-tests
# Append --nested-vfp to run the nested MODEL02 cases with a VFP residual check.
# To select other cases, append paths relative to the checkout without ".DATA".
using GeoEnergyIO, JutulDarcy
using Statistics

const FACILITY_REFERENCE_CASES = [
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
const NESTED_VFP_REFERENCE_CASES = ["grupcntl/GRUPCNTL-$id" for id in ("13", "15", "16", "17", "18", "29", "31", "32")]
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

function validate_facility_decks(root, paths; verify_vfp = false)
    failures = String[]
    for relative in paths
        file = joinpath(root, relative*".DATA")
        name = basename(relative)
        println()
        println(name)
        try
            case = setup_case_from_data_file(file; advanced_facility = true)
            run = simulate_reservoir(case; info_level = -1, error_on_incomplete = true)
            states = run.result.states
            step_count = length(case.dt)
            length(states) == step_count || error("Completed only $(length(states)) of $step_count report steps.")
            println("Completed $step_count/$step_count report steps.")
            verify_vfp && verify_vfp_reports(case, states)
            ref = joinpath(dirname(file), "opm-simulation-reference", "flow", name*".SMSPEC")
            if isfile(ref)
                compare_facility_summary(case, states, read_summary(ref; format = :structured))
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
    paths = filter(!=("--nested-vfp"), selected)
    cases = nested ? NESTED_VFP_REFERENCE_CASES : FACILITY_REFERENCE_CASES
    validate_facility_decks(first(ARGS), isempty(paths) ? cases : paths; verify_vfp = nested)
end
