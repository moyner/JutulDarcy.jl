using Jutul, JutulDarcy, Test

include("fixtures/nested_facility_decks.jl")

# Evaluate the constituent pressure terms separately to check the solver's
# multidimensional interpolation and THP solution in deck units.
function nested_sample(term, axis, x; bound = false)
    bound && (x = clamp(x, first(axis), last(axis)))
    interval = clamp(something(findlast(p -> p <= x, axis), 1), 1, length(axis) - 1)
    a, b = axis[interval], axis[interval + 1]
    return term(a) + (x - a)*(term(b) - term(a))/(b - a)
end

function nested_verify_vfp(case, state, scenario, step)
    facility = state[:Facility]
    producer_tables = nested_production_tables()
    water_table, gas_table = nested_injection_tables()
    for (i, well) in enumerate(case.model[:Facility].domain.well_symbols)
        name = String(well)
        n = parse(Int, name[2:end])
        mass = facility[:TotalSurfaceMassRate][i]
        abs(mass) > 0.05 || continue
        qw, qo, qg = abs.(facility[:SurfacePhaseRates][:, i]).*86400
        p = facility[:TubingHeadPressure][i]/1e5
        bhp = facility[:BottomHolePressure][i]/1e5
        if startswith(name, "P")
            table = producer_tables[isodd(n) ? 1 : 2]
            water_cut(w) = table.water_type == "WCT" ? w : w/(1 + w)
            ratio = qw/(table.water_type == "WCT" ? qw + qo : max(qo, eps()))
            gas_ratio = qg/(table.gas_type == "GLR" ? qw + qo : max(qo, eps()))
            lift = 55 + 20*mod(n, 4)
            flow = table.flow_type == "LIQ" ? qw + qo : qo
            water = nested_sample(water_cut, table.water, ratio; bound = true)
            loading = nested_sample(production_loading, table.flow, flow)
            friction = nested_sample(production_friction, table.flow, flow)*(1 + 0.55*water)
            head = table.head + production_water_head(water) +
                nested_sample(production_gas_head, table.gas, gas_ratio; bound = true) +
                nested_sample(production_lift_head, NESTED_GAS_LIFT, lift; bound = true)
            loss = nested_sample(production_surface_pressure, NESTED_PROD_THP, p) + head + loading + friction - p
            if scenario == :lift && n == 1
                offset = (0, 18, 220, -4)[step]
                scale = (1.0, 1.05, 1.0, 0.92)[step]
                limit = (57, 68, 68, 47)[step]
                loss = offset + scale*loss
            else
                limit = n == 1 ? 57 : 26 + 3*mod(n, 5)
            end
            @test p >= limit - 0.025
            @test bhp >= 125 - 0.025
            @test mass < 0
        else
            table = startswith(name, "W") ? water_table : gas_table
            flow = table.stream == "WAT" ? qw : qg
            loss = table.head - nested_sample(q -> injection_friction(table, q), table.flow, flow)
            limit = (table.stream == "WAT" ? (146, 137, 153) : (318, 338, 328))[n]
            bhp_limit = (table.stream == "WAT" ? (400, 395, 400) : (425, 430, 420))[n]
            @test p <= limit + 0.025
            @test bhp <= bhp_limit + 0.025
            @test mass > 0
        end
        density = abs(mass/facility[:WellReservoirVolumeRate][i])
        datum = (2390 - table.depth)*Jutul.gravity_constant*density/1e5
        @test bhp ≈ p + loss + datum atol = 0.025
    end
end

function nested_verify_group_balances(case, state, scenario, step;
        parents = Dict(NESTED_GROUP_PARENTS), efficiency = Dict(NESTED_EFFICIENCIES),
        routing = Dict{Symbol, Symbol}(), uptime = Dict{Symbol, Float64}())
    model = case.model[:Facility]
    f = state[:Facility]
    if scenario == :allocation && step >= 2
        routing[:P6] = :SPAD3
        parents[:NPAD2] = :SMAN1
        efficiency[:NPAD2] = 0.78
    end
    group_index = Dict(name => i for (i, name) in enumerate(model.domain.group_symbols))
    well_index = Dict(name => i for (i, name) in enumerate(model.domain.well_symbols))
    for (group_key, well_key, atol) in ((:GroupSurfaceComponentRates, :SurfaceComponentRates, 5e-4),
            (:GroupSurfacePhaseRates, :SurfacePhaseRates, 0.03/86400),
            (:GroupReservoirRates, :WellReservoirVolumeRate, 0.03/86400))
        expected = zeros(size(f[group_key]))
        rates = f[well_key]
        rates = ndims(rates) == 1 ? reshape(rates, 1, :) : rates
        for well in nested_facility_wells()
            group = get(routing, well.name, well.group)
            stream = well.stream == :OIL ? :PRODUCTION : well.stream == :WAT ? :WATER : :GAS
            factor = get(uptime, well.name, 1.0)
            while true
                g = group_index[Symbol(group, "_", stream)]
                expected[:, g] .+= factor.*rates[:, well_index[well.name]]
                haskey(parents, group) || break
                factor *= get(efficiency, group, 1.0)
                group = parents[group]
            end
        end
        @test maximum(abs, f[group_key] - expected) < atol
    end
end

function nested_group_rate(case, state, group; phase = nothing)
    i = findfirst(==(group), case.model[:Facility].domain.group_symbols)
    f = state[:Facility]
    return 86400*(isnothing(phase) ? f[:GroupReservoirRates][1, i] : f[:GroupSurfacePhaseRates][phase, i])
end

@testset "Nested group limits, guide shares and rerouting" begin
    case = nested_facility_case(:allocation)
    states = simulate_facility(case; info_level = -1)
    @test validate_facility_constraints(case, states).valid
    @test length(states) == 3
    for (step, state) in enumerate(states)
        nested_verify_group_balances(case, state, :allocation, step)
        nested_verify_vfp(case, state, :allocation, step)
        @test state[:Reservoir][:Pressure] == case.state0[:Reservoir][:Pressure]
        @test nested_group_rate(case, state, :RETURN_WATER; phase = 1) ≈ 4400 atol = 0.025
        @test nested_group_rate(case, state, :RETURN_GAS; phase = 3) ≈ 710000 atol = 0.05
    end
    oil(g, i) = -nested_group_rate(case, states[i], g; phase = 2)
    for (i, field, pad, manifold) in ((1, 8400, 920, 1400), (2, 7600, 1050, 1700))
        @test oil(:FIELD_PRODUCTION, i) ≈ field atol = 0.05
        @test oil(:NPAD1_PRODUCTION, i) ≈ pad atol = 0.05
        @test oil(:SMAN2_PRODUCTION, i) ≈ manifold atol = 0.05
    end
    @test oil(:NORTH_PRODUCTION, 1) ≈ 3700 atol = 0.05
    @test oil(:NORTH_PRODUCTION, 2) < 2500
    @test oil(:NORTH_PRODUCTION, 3) ≈ 1100 atol = 0.05
    @test oil(:SOUTH_PRODUCTION, 3) ≈ 3300 atol = 0.05
end

@testset "Gas sales and curtailment in $(coupled ? "coupled" : "fixed") mode" for coupled in (false, true)
    case = nested_facility_case(:sales)
    # Net sales are a difference of larger throughputs. Resolve the gas
    # streams more tightly than the absolute sales and injection checks.
    states = if coupled
        simulate_reservoir(case; info_level = -1, error_on_incomplete = true,
            nonlinear_tolerance = 1e-6).result.states
    else
        simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-6,
            well_acceptance_factor = 1.0)
    end
    @test length(states) == 3
    @test validate_facility_constraints(case, states).valid
    if !coupled
        # Earlier reports use different fuel/import records. Detect an
        # intermediate sales shortfall even with a correct final report.
        damaged = deepcopy(states)
        gas = findfirst(==(:G1), case.model[:Facility].domain.well_symbols)
        damaged[2][:Facility][:SurfacePhaseRates][3, gas] += 10000/86400
        violations = validate_facility_constraints(case, damaged; io = nothing).deviations
        @test any(d -> d.step == 2 && d.constraint == :sales_minimum, violations)
        # A shortage of available gas cannot relax the scheduled minimum.
        damaged[2][:Facility][:SurfacePhaseRates][3, :] .= 0.0
        violations = validate_facility_constraints(case, damaged; io = nothing).deviations
        sale = only(filter(d -> d.step == 2 && d.constraint == :sales_minimum, violations))
        @test sale.actual == 0
        @test sale.limit*86400 ≈ 50000
    end
    for (step, state) in enumerate(states)
        @test !state[:Facility][:WellGroupConfiguration].freeze_group_scale
        nested_verify_group_balances(case, state, :sales, step)
        nested_verify_vfp(case, state, :sales, step)
        produced = -nested_group_rate(case, state, :FIELD_PRODUCTION; phase = 3)
        injected = nested_group_rate(case, state, :FIELD_GAS; phase = 3)
        oil = -nested_group_rate(case, state, :FIELD_PRODUCTION; phase = 2)
        fuel = step == 1 ? 50000 - 20000 : 0.1produced
        sales = produced - injected - fuel
        if step < 3
            @test oil ≈ 7800 atol = 0.1
            @test sales ≈ 150000 atol = 10
        else
            @test injected ≈ 40000 atol = 1
            @test sales ≈ 200000 atol = 10
            @test oil < 7800
        end
    end
end

@testset "Nested lift and THP changes, shut-in and reopening" begin
    case = nested_facility_case(:lift)
    states = simulate_facility(case; info_level = -1)
    @test validate_facility_constraints(case, states).valid
    damaged = deepcopy(states)
    p = findfirst(==(:P1), case.model[:Facility].domain.well_symbols)
    damaged[2][:Facility][:TubingHeadPressure][p] -= 1e5
    deviations = validate_facility_constraints(case, damaged; io = nothing).deviations
    @test any(d -> d.step == 2 && d.constraint == :vfp, deviations)
    @test any(d -> d.step == 2 && d.constraint == :thp, deviations)
    @test length(states) == 4
    for (step, state) in enumerate(states)
        nested_verify_group_balances(case, state, :lift, step)
        nested_verify_vfp(case, state, :lift, step)
    end
    i = findfirst(==(:P1), case.model[:Facility].domain.well_symbols)
    oil = [-86400*s[:Facility][:SurfacePhaseRates][2, i] for s in states]
    thp = [s[:Facility][:TubingHeadPressure][i]/1e5 for s in states]
    @test thp[[1, 2, 4]] ≈ [57, 68, 47] atol = 0.025
    @test oil[1] > oil[2] > 0
    @test oil[3] ≈ 0 atol = 0.03
    @test thp[3] ≈ 0 atol = 1e-3
    @test oil[4] > oil[1]
end

@testset "Nested reinjection and voidage replacement in $(coupled ? "coupled" : "fixed") mode" for coupled in (false, true)
    case = nested_facility_case(:reinjection)
    states = if coupled
        simulate_reservoir(case; info_level = -1, error_on_incomplete = true,
            nonlinear_tolerance = 1e-4).result.states
    else
        simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-4,
            well_acceptance_factor = 1.0)
    end
    @test length(states) == 4
    # At report three the gas stream alone exceeds the total RESV
    # constraint. The solver converges with the make-up water shut.
    audit = validate_facility_constraints(case, states)
    @test !audit.valid
    violation = only(audit.deviations)
    @test violation.name == :RETURN_WATER
    @test violation.constraint == :resv
    @test violation.step == 3
    @test violation.limit*86400 ≈ 450
    @test violation.actual*86400 ≈ nested_group_rate(case, states[3], :RETURN_GAS) atol = 0.03
    if !coupled
        damaged = deepcopy(states)
        names = case.model[:Facility].domain.well_symbols
        damaged[1][:Facility][:WellReservoirVolumeRate][findfirst(==(:W1), names)] += 500/86400
        damaged[2][:Facility][:SurfacePhaseRates][3, findfirst(==(:G1), names)] += 1e5/86400
        violations = validate_facility_constraints(case, damaged; io = nothing).deviations
        @test any(d -> d.step == 1 && d.constraint == :vrep, violations)
        @test any(d -> d.step == 2 && d.constraint == :grat_from_SOUTH_PRODUCTION, violations)
    end
    for (step, state) in enumerate(states)
        nested_verify_group_balances(case, state, :reinjection, step)
        nested_verify_vfp(case, state, :reinjection, step)
        @test nested_group_rate(case, state, :FIELD_PRODUCTION; phase = 2) ≈ -7800 atol = 0.10
        source = step == 1 ? :NORTH_PRODUCTION : :SOUTH_PRODUCTION
        fraction = step == 1 ? 0.72 : 0.80
        produced_gas = -nested_group_rate(case, state, source; phase = 3)
        @test nested_group_rate(case, state, :RETURN_GAS; phase = 3) ≈ fraction*produced_gas rtol = 2e-4
        water = nested_group_rate(case, state, :RETURN_WATER)
        gas = nested_group_rate(case, state, :RETURN_GAS)
        if step == 3
            @test gas > 450
            @test water ≈ 0 atol = 0.03
        else
            voidage = -nested_group_rate(case, state, :FIELD_PRODUCTION)
            @test water + gas ≈ (0.52, 0.55, 0.0, 0.60)[step]*voidage rtol = 5e-4
        end
    end
    if coupled
        @test maximum(abs, states[end][:Reservoir][:Pressure] - case.state0[:Reservoir][:Pressure]) > 1e3
    else
        @test all(s -> s[:Reservoir][:Pressure] == case.state0[:Reservoir][:Pressure], states)
    end
end
