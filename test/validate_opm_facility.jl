# Run with a local opm-tests checkout:
# julia --project test/validate_opm_facility.jl /path/to/opm-tests
# To select other cases, append paths relative to the checkout without ".DATA".
using GeoEnergyIO, JutulDarcy
using Statistics

const FACILITY_REFERENCE_CASES = [
    "gconinje/GCONINJE-04",
    "gconinje/GCONINJE-05",
    "resv_ctrl/GCONINJE_RESV_GAS-01",
    "vfp/VFPINJ_WCONINJE-01",
    "vfp/VFPPROD_IGLR-01"
]
const FACILITY_SUMMARY_RATES = (
    ("OPR", :orat, :PRODUCTION),
    ("WPR", :wrat, :PRODUCTION),
    ("GPR", :grat, :PRODUCTION),
    ("WIR", :wrat, :WATER),
    ("OIR", :orat, :OIL),
    ("GIR", :grat, :GAS)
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
                    index = findfirst(==(Symbol(name)), model.domain.well_symbols)
                    rate_key = :SurfacePhaseRates
                else
                    index = findfirst(==(Symbol(name, "_", stream)), groups)
                    rate_key = :GroupSurfacePhaseRates
                end
                isnothing(index) && continue
                unit = startswith(suffix, "G") ? :gas_rate_surface : :liquid_rate_surface
                direction = stream == :PRODUCTION ? -1 : 1
                ref = [convert_between_unit_systems(output[key][j], unit;
                    from = reference["UNIT_SYSTEM"])*day for (_, j) in matched]
                simulated = [max(0.0, direction*day*JutulDarcy.facility_phase_rate(model,
                    states[i][:Facility][rate_key], index, quantity)) for (i, _) in matched]
                peak = maximum(abs, ref)
                discrepancy = abs.(ref .- simulated)
                println("$name $key: peak reference = $(round(peak; sigdigits = 6)) m³/day, " *
                    "mean error = $(round(mean(discrepancy); sigdigits = 4)) m³/day, " *
                    "max error = $(round(maximum(discrepancy); sigdigits = 4)) m³/day")
            end
        end
    end
end

function validate_facility_decks(root, paths)
    failures = String[]
    for relative in paths
        file = joinpath(root, relative*".DATA")
        name = basename(relative)
        println()
        println(name)
        try
            case = setup_case_from_data_file(file; advanced_facility = true)
            run = simulate_reservoir(case; info_level = -1, error_on_incomplete = true)
            ref = joinpath(dirname(file), "opm-simulation-reference", "flow", name*".SMSPEC")
            if isfile(ref)
                compare_facility_summary(case, run.result.states, read_summary(ref; format = :structured))
            else
                println("Completed $(length(run.result.states)) steps. This checkout has no reference summary.")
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
    validate_facility_decks(first(ARGS), length(ARGS) > 1 ? ARGS[2:end] : FACILITY_REFERENCE_CASES)
end
