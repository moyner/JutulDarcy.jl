# Each circulation train receives gas from the next production district
# and balances local reservoir withdrawal with a separate make-up stream.
# The expected incidence, efficiencies and targets below are independent
# of the solver's compiled schedule.
function circulating_trains()
    return nested_facility_case("""
    GRUPTREE
    NMAN2 CENTRAL /
    SMAN2 CENTRAL /
    CENTRAL FIELD /
    ABOOST IMAN /
    BBOOST IMAN /
    CBOOST IMAN /
    AMIX ABOOST /
    BMIX BBOOST /
    CMIX CBOOST /
    /
    WELSPECS
    W1 AMIX 4 2 2390 WAT /
    G1 AMIX 7 2 2390 GAS /
    W2 BMIX 5 2 2390 WAT /
    G2 BMIX 8 2 2390 GAS /
    W3 CMIX 6 2 2390 WAT /
    G3 CMIX 9 2 2390 GAS /
    /
    WEFAC
    W2 0.88 /
    P5 0.92 /
    /
    GEFAC
    AMIX 0.95 YES /
    BMIX 0.93 YES /
    CMIX 0.91 YES /
    /
    GCONPROD
    NORTH ORAT 1600 /
    CENTRAL ORAT 1900 /
    SOUTH ORAT 1800 /
    /
    GCONINJE
    ABOOST GAS REIN 2* 0.30 4* CENTRAL /
    BBOOST GAS REIN 2* 0.35 4* SOUTH /
    CBOOST GAS REIN 2* 0.40 4* NORTH /
    ABOOST WATER VREP 3* 0.60 4* NORTH /
    BBOOST WATER VREP 3* 0.55 4* CENTRAL /
    CBOOST WATER VREP 3* 0.50 4* SOUTH /
    /
    TSTEP
    0.25 /
    GRUPTREE
    NPAD2 SMAN1 /
    SPAD2 NMAN1 /
    /
    GCONINJE
    ABOOST GAS REIN 2* 0.30 4* SOUTH /
    BBOOST GAS REIN 2* 0.35 4* NORTH /
    CBOOST GAS REIN 2* 0.40 4* CENTRAL /
    /
    TSTEP
    0.25 /
    WELSPECS
    G1 BMIX 7 2 2390 GAS /
    G2 CMIX 8 2 2390 GAS /
    G3 AMIX 9 2 2390 GAS /
    /
    TSTEP
    0.25 /
    """)
end

@testset "Three cross-fed recycling trains, coupled = $coupled" for coupled in (false, true)
    case = circulating_trains()
    states = if coupled
        simulate_reservoir(case; info_level = -1, error_on_incomplete = true,
            nonlinear_tolerance = 1e-5).result.states
    else
        simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-5, well_acceptance_factor = 1.0)
    end
    @test length(states) == 3
    @test validate_facility_constraints(case, states).valid
    areas = (:NORTH, :CENTRAL, :SOUTH)
    trains = (:ABOOST, :BBOOST, :CBOOST)
    mixers = (:AMIX, :BMIX, :CMIX)
    parents = Dict(NESTED_GROUP_PARENTS..., :NMAN2 => :CENTRAL, :SMAN2 => :CENTRAL, :CENTRAL => :FIELD)
    efficiency = Dict(NESTED_EFFICIENCIES..., :AMIX => 0.95, :BMIX => 0.93, :CMIX => 0.91)
    uptime = Dict(:W2 => 0.88, :P5 => 0.92)
    routing = Dict{Symbol, Symbol}()
    for i in 1:3
        parents[trains[i]] = :IMAN
        parents[mixers[i]] = trains[i]
        routing[Symbol("W", i)] = mixers[i]
    end
    for (step, state) in enumerate(states)
        if step >= 2
            parents[:NPAD2], parents[:SPAD2] = :SMAN1, :NMAN1
        end
        for i in 1:3
            routing[Symbol("G", i)] = mixers[mod1(i + (step == 3), 3)]
        end
        nested_verify_group_balances(case, state, :recycle, step; parents, efficiency, routing, uptime)
        nested_verify_vfp(case, state, :recycle, step)
        for i in 1:3
            local_prod = Symbol(areas[i], "_PRODUCTION")
            source = Symbol(areas[mod1(i + (step == 1 ? 1 : -1), 3)], "_PRODUCTION")
            gas = Symbol(trains[i], "_GAS")
            water = Symbol(trains[i], "_WATER")
            rate(g, ph = nothing) = nested_group_rate(case, state, g; phase = ph)
            @test -rate(local_prod, 2) ≈ (1600, 1900, 1800)[i] atol = 0.05
            @test rate(gas, 3) ≈ (0.30, 0.35, 0.40)[i]*(-rate(source, 3)) rtol = 1e-4
            @test rate(water) > 0
            @test rate(gas) + rate(water) ≈ (0.60, 0.55, 0.50)[i]*(-rate(local_prod)) rtol = 2e-4
        end
    end
end

# Route a spare manifold, connect a formerly independent control tree,
# and add a new cross-stream dependency in the same transition.
function bypass_network(conditional)
    switch = """
    GRUPTREE
    FUEL GULF /
    NPAD3 SMAN2 /
    SPAD3 GULF /
    /
    WELSPECS
    P6 FUEL 6 1 2390 OIL /
    /
    GEFAC
    FUEL 0.84 YES /
    /
    GCONPROD
    NORTH FLD 5* YES 1 OIL /
    SOUTH FLD 5* YES 2 OIL /
    /
    GCONINJE
    RETURN GAS REIN 2* $(conditional ? "FU_FRAC" : "0.45") 4* GULF /
    /
    """
    transition = if conditional
        """
        UDQ
        ASSIGN FU_FRAC 0.45 /
        /
        ACTIONX
        BYPASS /
        GOPR 'GULF' > 2000 AND /
        TIME >= 0.25 /
        /
        $switch
        ENDACTIO
        TSTEP
        2*0.25 /
        """
    else
        """
        TSTEP
        0.25 /
        $switch
        TSTEP
        0.25 /
        """
    end
    return nested_facility_case("""
    GRUPTREE
    NPLAT GULF /
    GULF NORTH /
    /
    GCONPROD
    NORTH ORAT 2400 4* NO /
    FIELD ORAT 5400 /
    /
    GCONINJE
    RETURN GAS RATE 175000 /
    RETURN WATER RATE 3800 /
    /
    $transition
    GCONPROD
    FIELD ORAT 4800 /
    /
    GECON
    FUEL 10000 /
    /
    TSTEP
    2*0.25 /
    GECON
    FUEL /
    /
    WELOPEN
    P6 OPEN /
    /
    TSTEP
    0.25 /
    """)
end

@testset "Conditional bypass versus an explicitly scheduled change" begin
    case = bypass_network(true)
    reference = bypass_network(false)
    simulate(c) = simulate_facility(c; info_level = -1, nonlinear_tolerance = 1e-5, well_acceptance_factor = 1.0)
    explicit = simulate(reference)
    states = simulate(case)
    @test length(states) == length(explicit) == 5
    for (c, reports) in ((case, states), (reference, explicit))
        audit = validate_facility_constraints(c, reports)
        @test audit.valid
        @test [(a.step, a.well) for a in audit.actions] == [(3, :P6)]
    end
    parents = Dict(NESTED_GROUP_PARENTS..., :NPLAT => :GULF, :GULF => :NORTH)
    efficiency = Dict(NESTED_EFFICIENCIES...)
    routing = Dict{Symbol, Symbol}()
    for (step, state) in enumerate(states)
        f = state[:Facility]
        events = f[:WellGroupConfiguration].action_state.events
        @test length(events) == (step > 1)
        if step >= 2
            parents[:FUEL], parents[:NPAD3], parents[:SPAD3] = :GULF, :SMAN2, :GULF
            efficiency[:FUEL] = 0.84
            routing[:P6] = :FUEL
        end
        nested_verify_group_balances(case, state, :bypass, step; parents, efficiency, routing)
        nested_verify_vfp(case, state, :bypass, step)
        for key in (:GroupSurfacePhaseRates, :GroupSurfaceComponentRates, :GroupReservoirRates,
                :SurfacePhaseRates, :BottomHolePressure, :TubingHeadPressure)
            @test f[key] ≈ explicit[step][:Facility][key] rtol = 1e-5
        end
        rate(g, ph) = nested_group_rate(case, state, g; phase = ph)
        field = step <= 2 ? 5400 : 4800
        @test -rate(:FIELD_PRODUCTION, 2) ≈ field atol = 0.05
        north = -rate(:NORTH_PRODUCTION, 2)
        if step == 1
            @test north ≈ 2400 atol = 0.05
        elseif step == 2
            # The 1:2 guide ratio applies before individual THP limits.
            # Check the entire deviation from the unconstrained split
            # against the unfilled allowance of pressure-limited wells.
            domain = case.model[:Facility].domain
            m = f[:GroupRateMultiplier][findfirst(==(:FIELD_PRODUCTION), domain.group_symbols)]
            guides = f[:WellGroupConfiguration].well_allocation_guides
            shortfall = 0.0
            for n in (5, 7, 8, 9, 10)
                i = findfirst(==(Symbol("P", n)), domain.well_symbols)
                thp = f[:TubingHeadPressure][i]/1e5
                if isapprox(thp, 26 + 3*mod(n, 5); atol = 0.025)
                    unfilled = guides[i]*m/(1 - m) + f[:SurfacePhaseRates][2, i]
                    shortfall += (n == 5 ? 1.0 : 0.94)*86400*unfilled
                end
            end
            @test shortfall > 0
            @test north ≈ (field + shortfall)/3 atol = 0.05
        else
            @test north ≈ field/3 atol = 0.05
        end
        gas = step == 1 ? 175000 : -0.45rate(:GULF_PRODUCTION, 3)
        @test rate(:RETURN_GAS, 3) ≈ gas rtol = 1e-4
        @test (-rate(:FUEL_PRODUCTION, 2) > 1) == (step in (2, 3, 5))
    end
end

# Replacing a transfer edge by a series of stations with the same combined
# uptime must preserve every well's operating point. Vary the station count
# independently on the two production paths and on the return path.
function staged_transfer_network(stages; facility_streams = :reachable)
    edges, efficiencies = String[], String[]
    for (path, root, n, uptime) in zip(("N", "S", "R"), ("NORTH", "SOUTH", "RETURN"),
            stages, (0.91, 0.86, 0.94))
        child = root
        for j in 1:n
            parent = j == n ? "FIELD" : "$path$j"
            push!(edges, "$child $parent /")
            push!(efficiencies, "$child $(uptime^(1/n)) YES /")
            child = parent
        end
    end
    return nested_facility_case("""
    GRUPTREE
    $(join(reverse(edges), "\n"))
    /
    GEFAC
    $(join(efficiencies, "\n"))
    /
    GCONPROD
    FIELD ORAT 4400 /
    NORTH FLD 5* YES 2 OIL /
    SOUTH FLD 5* YES 3 OIL /
    /
    GCONINJE
    FIELD WATER RATE 3000 /
    FIELD GAS REIN 2* 0.50 4* FIELD /
    /
    TSTEP
    0.25 /
    GRUPTREE
    SPAD1 NMAN2 /
    /
    GCONPROD
    NORTH FLD 5* YES 3 OIL /
    SOUTH FLD 5* YES 2 OIL /
    /
    TSTEP
    0.25 /
    """; facility_streams)
end

@testset "Equivalent transfer networks with different depths" begin
    direct = staged_transfer_network((1, 1, 1))
    staged = staged_transfer_network((17, 13, 23))
    simulate(c) = simulate_facility(c; info_level = -1, nonlinear_tolerance = 1e-5, well_acceptance_factor = 1.0)
    full = staged_transfer_network((17, 13, 23); facility_streams = :all)
    baseline, states, reference = simulate(direct), simulate(staged), simulate(full)
    names = staged.model[:Facility].domain.group_symbols
    all_names = full.model[:Facility].domain.group_symbols
    kept = indexin(names, all_names)
    omitted = setdiff(eachindex(all_names), kept)
    @test length(names) < length(all_names) ÷ 2
    @test validate_facility_constraints(full, reference).valid
    @test validate_facility_constraints(direct, baseline).valid
    @test validate_facility_constraints(staged, states).valid
    @test length(states) == length(baseline) == 2
    for (step, state) in enumerate(states)
        nested_verify_vfp(staged, state, :transfer, step)
        ref = reference[step][:Facility]
        for key in (:GroupSurfacePhaseRates, :GroupSurfaceComponentRates, :GroupReservoirRates)
            @test state[:Facility][key] ≈ ref[key][:, kept] rtol = 1e-7
            @test maximum(abs, ref[key][:, omitted]) < 1e-10
        end
        @test state[:Facility][:GroupRateMultiplier] ≈ ref[:GroupRateMultiplier][kept] rtol = 1e-7
        for key in (:SurfacePhaseRates, :SurfaceComponentRates, :WellReservoirVolumeRate,
                :BottomHolePressure, :TubingHeadPressure)
            @test state[:Facility][key] ≈ ref[key] rtol = 1e-7
            @test state[:Facility][key] ≈ baseline[step][:Facility][key] rtol = 1e-5
        end
        rate(g, ph) = nested_group_rate(staged, state, g; phase = ph)
        @test -rate(:FIELD_PRODUCTION, 2) ≈ 4400 atol = 0.05
        @test rate(:FIELD_WATER, 1) ≈ 3000 atol = 0.05
        @test rate(:FIELD_GAS, 3) ≈ -0.5rate(:FIELD_PRODUCTION, 3) rtol = 1e-4
        @test 0.91rate(:NORTH_PRODUCTION, 2) + 0.86rate(:SOUTH_PRODUCTION, 2) ≈ -4400 atol = 0.05
        @test 0.94rate(:RETURN_WATER, 1) ≈ 3000 atol = 0.05
    end
end
