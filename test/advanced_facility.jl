using Jutul, JutulDarcy, Test

@testset "VFP interpolation and inversion" begin
    JD = JutulDarcy
    scale = 1.0e5
    table = (rate_type = :WAT, datum_depth = 1000.0, flow = [0.0, 2.0],
        thp = scale.*[1.0, 2.0, 3.0], values = scale.*[1.0 4.0 1.0; 2.0 5.0 2.0])
    vfp = JD.WellVFP(table, 0.0, 1000.0, 0.0, 1.0, Inf)
    low = JD.vfp_thp(vfp, 3scale, 1.0, 0.0, 0.0, 1000.0, scale)
    high = JD.vfp_thp(vfp, 3scale, 1.0, 0.0, 0.0, 1000.0, 3scale)
    bounded = JD.WellVFP(table, 0.0, 1000.0, 0.0, 1.0, 2scale)
    inverse(p, previous, direction) = JD.vfp_thp(bounded, p, 1.0, 0.0, 0.0, 1000.0, previous; direction)
    @test inverse(3scale, scale, -1) ≈ high
    @test inverse(3scale, 3scale, 1) ≈ low
    @test JD.ForwardDiff.derivative(p -> inverse(p, scale, -1), 3scale) ≈ -1/3
    @test low ≈ 1.5scale
    @test high ≈ 2.5scale
    @test JD.vfp_bhp(vfp, low, 1.0, 0.0, 0.0, 1000.0) ≈ 3scale
    @test JD.vfp_bhp(vfp, high, 1.0, 0.0, 0.0, 1000.0) ≈ 3scale
    @test JD.ForwardDiff.derivative(p -> JD.vfp_thp(vfp, p, 1.0, 0.0, 0.0, 1000.0, scale), 3scale) ≈ 1/3
    @test JD.ForwardDiff.derivative(q -> JD.vfp_thp(vfp, 3scale, q, 0.0, 0.0, 1000.0, 3scale), 1.0) ≈ scale/6
    @test isfinite(JD.vfp_thp(vfp, 10scale, 1.0, 0.0, 0.0, 1000.0, 2scale))

    one_row = merge(table, (thp = [2scale], values = reshape([3scale, 4scale], 2, 1)))
    adjusted = JD.WellVFP(one_row, 0.0, 1010.0, -scale/2, 0.8, Inf)
    pressure = JD.vfp_bhp(adjusted, 3scale, 1.0, 0.0, 0.0, 1000.0)
    @test pressure ≈ 3.7scale + 10000*Jutul.gravity_constant
    @test JD.vfp_thp(adjusted, pressure, 1.0, 0.0, 0.0, 1000.0, 2scale) ≈ 3scale

    producer_table = (rate_type = :LIQ, datum_depth = 1000.0, flow = [0.0, 2.0],
        thp = [scale, 2scale], wfr = [0.0, 1.0], gfr = [0.0, 10.0], alq = [0.0, 2.0],
        wfr_type = :WCT, gfr_type = :GOR,
        values = [scale*(f + 2t + 4w + 8g + 16a) for f in 0:1, t in 0:1, w in 0:1, g in 0:1, a in 0:1])
    prod_vfp = JD.WellVFP(producer_table, 1.0, 1000.0, 0.0, 1.0, Inf)
    @test JD.vfp_bhp(prod_vfp, 1.5scale, -0.5, -0.5, -2.5, 1000.0) ≈ 15.5scale

    folded = merge(one_row, (rate_type = :OIL, flow = [0.0, 1.0, 2.0],
        values = reshape(scale.*[6.0, 2.0, 6.0], 3, 1)))
    lift = JD.WellVFP(folded, 0.0, 1000.0, 0.0, 1.0, 2scale)
    fraction = JD.vfp_flow_fraction(lift, 2scale, 0.0, -2.0, 0.0, 1000.0, 5scale, 3scale, -1)
    @test fraction ≈ 0.7
    @test JD.vfp_shut_pressure((bhp = 200scale, flow = 1.0), 100scale, 3.0, -1) ≈ 250scale
    @test JD.vfp_shut_pressure((bhp = 320scale, flow = 1.0), 420scale, 3.0, 1) ≈ 270scale
    @test JD.vfp_shut_pressure((bhp = 250scale, flow = 0.0), 100scale, 3.0, -1) == 250scale
    @test isnothing(JD.vfp_shut_pressure((bhp = 200scale, flow = 3.0), 100scale, 3.0, -1))
    @test isnothing(JD.vfp_shut_pressure((bhp = 100scale, flow = 1.0), 200scale, 3.0, -1))

    # The control residual remains regular even when the table has no THP slope.
    flat = merge(table, (values = scale.*[1.0 1.0 1.0; 2.0 2.0 2.0],))
    flat_vfp = JD.WellVFP(flat, 0.0, 1000.0, 0.0, 1.0, 2scale)
    @test JD.vfp_thp(flat_vfp, 1.5scale, 1.0, 0.0, 0.0, 1000.0, scale; direction = -1) ≈ 2scale
    state = (WellReservoirVolumeRate = [0.001],)
    model = (system = (multiphase = ImmiscibleSystem((AqueousPhase(), LiquidPhase())),),)
    function excess(p, q, direction)
        cond = (; idx = 1, bottom_hole_pressure = p, total_mass_rate = 1.0,
            surface_aqueous_rate = q, surface_liquid_rate = 0.0, surface_vapor_rate = 0.0)
        return JD.vfp_pressure_excess(flat_vfp, 2scale, cond, state, model, direction)
    end
    @test excess(1.5scale, 1.0, -1) ≈ 0
    @test excess(scale, 1.0, -1) > 0
    @test excess(2scale, 1.0, 1) > 0
    @test JD.ForwardDiff.derivative(p -> excess(p, 1.0, -1), 1.5scale) ≈ -1/scale
    @test JD.ForwardDiff.derivative(q -> excess(1.5scale, q, -1), 1.0) ≈ 0.5
end

@testset "Group allowance at closed and unrestricted allocation" begin
    excess = JutulDarcy.group_allowance_excess
    guide = 0.003
    @test excess(0.0, guide, 0.0) == 0.0
    @test excess(0.002, guide, 0.0) > 0.0
    @test excess(0.002, guide, 1.0) < 0.0
    @test excess(1/86400, 100guide, 0.0) ≈ 1.0
    for m in (0.01, 0.2, 0.8, 0.99)
        capacity = guide*m/(1 - m)
        @test excess(capacity, guide, m) ≈ 0 atol = 1e-14
        @test excess(0.5capacity, guide, m) < 0.0
        @test excess(2capacity, guide, m) > 0.0
    end
    @test JutulDarcy.ForwardDiff.derivative(m -> excess(0.002, guide, m), 1.0) ≈ -0.002/guide
end

@testset "Group allocation with coincident constraints" begin
    residual = JutulDarcy.group_allocation_residual
    # A rate already held at its limit leaves a nonzero multiplier derivative.
    for scale in (1e-4, 0.1, 1.0)
        f(m) = residual(0.0, m - 1, m, scale)
        @test f(0.4) > 0
        @test JutulDarcy.ForwardDiff.derivative(f, 0.4) > 0
        @test residual(-1e-8/0.6, -0.6, 0.4, scale) ≈ 0 atol = 1e-15
        @test residual(0.0, 0.0, 0.0, scale) == 0
        @test residual(0.1, -1.0, 0.0, scale) == 0
    end
end

@testset "Advanced facility with a fixed reservoir" begin
    data = deck_group_test_data("""
WELSPECS
P2 PROD 6 4 1015 OIL /
/
GCONPROD
PROD ORAT 86.4 /
CHILD FLD 21.6 3* RATE /
/
GCONINJE
INJ WATER VREP 3* 0.75 4* PROD /
/
WCONPROD
P1 OPEN GRUP 5* 100 /
P2 OPEN GRUP 5* 100 /
/
WCONINJE
I1 WATER OPEN GRUP 2* 300 /
I2 WATER OPEN GRUP 2* 300 /
/
TSTEP
0.1 /
GEFAC
CHILD 0.5 /
/
GRUPTREE
CHILD FIELD /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    @test length(states) == 2
    groups = case.model[:Facility].domain.group_symbols
    prod, child, field, inj = map(g -> findfirst(==(g), groups),
        (:PROD_PRODUCTION, :CHILD_PRODUCTION, :FIELD_PRODUCTION, :INJ_WATER))
    f = states[1][:Facility]
    @test f[:GroupSurfacePhaseRates][2, prod] ≈ -86.4/86400 rtol = 0.01
    @test f[:GroupSurfacePhaseRates][2, child] ≈ -21.6/86400 rtol = 0.01
    @test f[:GroupReservoirRates][1, inj] ≈ -0.75*f[:GroupReservoirRates][1, prod] rtol = 0.01
    @test f[:GroupSurfaceComponentRates][:, field] ≈ f[:GroupSurfaceComponentRates][:, prod]
    f2 = states[2][:Facility]
    @test f2[:GroupSurfaceComponentRates][:, field] ≈
        f2[:GroupSurfaceComponentRates][:, prod] + 0.5*f2[:GroupSurfaceComponentRates][:, child] rtol = 1e-4
    @test f2[:GroupSurfacePhaseRates][2, prod] ≈ -86.4/86400 rtol = 0.01
    audit = validate_facility_constraints(case, states)
    @test audit.valid
    @test audit.states == 2
    @test audit.checks > 0
    @test_throws ArgumentError validate_facility_constraints(case, states[1:1])
    @test_throws ArgumentError validate_facility_constraints(case, states; rtol = -1)
    p1 = findfirst(==(:P1), case.model[:Facility].domain.well_symbols)
    @testset "Implicit derivatives at zero flow and across groups" begin
        JD = JutulDarcy
        model = case.model[:Facility]
        eq = model.equations[:surface_phase_rates_equation]
        function conversion(q)
            state = (; WellGroupConfiguration = f[:WellGroupConfiguration],
                TotalSurfaceMassRate = zeros(4), SurfacePhaseRates = zeros(2, 4),
                SurfaceComponentRates = repeat([zero(q), q], 1, 4))
            v = zeros(typeof(q), 2)
            Jutul.update_equation_in_entity!(v, p1, state, nothing, eq, model, 1.0)
            return v[2]/eq.scale
        end
        @test JD.ForwardDiff.derivative(conversion, 0.0) ≈ -1/800
        @test conversion(-0.8) ≈ 0.001

        # At the solution the normalized reinjection residual has a
        # nonzero production derivative. VREP uses a frozen parameter.
        function excess(limit, x)
            state = (; GroupSurfacePhaseRates = [-x 1.0; 0.0 0.0],
                GroupReservoirRates = [x 1.0], VoidageReplacementRate = [0.0, 1.0],
                WellGroupConfiguration = (freeze_group_scale = false,))
            return JD.group_limit_excess(limit, 2, state, model, 1)
        end
        rein = JD.FacilityGroupLimit(:wrat, 0.0; source = 1, source_factor = -0.5)
        vrep = JD.FacilityGroupLimit(:vrep, 0.5; source = 1)
        resv = JD.FacilityGroupLimit(:resv, 3.0; other_injection = [1])
        for (limit, sensitivity) in ((rein, -0.5), (vrep, 0.0), (resv, 1/3))
            @test iszero(excess(limit, 2.0))
            @test JD.ForwardDiff.derivative(x -> excess(limit, x), 2.0) ≈ sensitivity
        end
    end
    # An open well cannot stop without a pressure or allocation constraint.
    starved = deepcopy(states)
    sf = starved[1][:Facility]
    sf[:TotalSurfaceMassRate][p1] = 0.0
    sf[:SurfacePhaseRates][:, p1] .= 0.0
    sf[:SurfaceComponentRates][:, p1] .= 0.0
    sf[:BottomHolePressure][p1] = 200e5
    failed = validate_facility_constraints(case, starved; io = nothing)
    @test any(d -> d.name == :P1 && d.constraint == :shut_pressure_margin, failed.deviations)
    # A stale group total must not hide excess flow from a well. Independently
    # damage another stored total and check the report time and printed units.
    damaged = deepcopy(states)
    damaged[1][:Facility][:SurfacePhaseRates][2, p1] -= 20/86400
    damaged[2][:Facility][:GroupSurfaceComponentRates][1, prod] += 2
    damaged[2][:Facility][:BottomHolePressure][p1] = 50e5
    out = IOBuffer()
    failed = validate_facility_constraints(case, damaged; io = out)
    @test !failed.valid
    @test any(d -> d.name == :P1 && d.constraint == :surface_conversion_2, failed.deviations)
    @test any(d -> d.step == 1 && d.name == :CHILD_PRODUCTION && d.constraint == :orat, failed.deviations)
    @test any(d -> d.step == 2 && d.name == :PROD_PRODUCTION && d.constraint == :component_balance_1, failed.deviations)
    @test any(d -> d.name == :P1 && d.constraint == :bhp && d.time == sum(case.dt), failed.deviations)
    msg = String(take!(out))
    @test occursin("Report 1", msg) && occursin("Report 2", msg)
    @test occursin("bar", msg) && occursin("m³/day", msg)
    @test validate_facility_constraints(case, states; io = nothing).valid
    tiny = deepcopy(states)
    tiny[1][:Facility][:GroupSurfacePhaseRates][2, prod] += 0.5/86400
    @test validate_facility_constraints(case, tiny; io = nothing).valid
    strict = validate_facility_constraints(case, tiny; rate_atol = 0.01/86400, io = nothing)
    @test any(d -> d.constraint == :phase_balance_2 && d.name == :PROD_PRODUCTION, strict.deviations)
    tiny[1][:Facility][:GroupSurfacePhaseRates][2, prod] = NaN
    @test !validate_facility_constraints(case, tiny; io = nothing).valid
    @test all(s -> s[:Reservoir][:Pressure] == case.state0[:Reservoir][:Pressure], states)
    @test all(s -> s[:Reservoir][:Saturations] == case.state0[:Reservoir][:Saturations], states)
end

@testset "Discrete group exceed actions" begin
    data = deck_group_test_data("""
WELSPECS
P1 CHILD 6 1 1015 WATER /
/
GCONPROD
PROD ORAT 300 60 2* WELL /
CHILD FLD 300 60 2* WELL /
/
WCONPROD
P1 OPEN ORAT 43.2 4* 100 /
P2 OPEN ORAT 86.4 4* 100 /
/
TSTEP
3*0.1 /
GCONPROD
PROD ORAT 300 /
CHILD FLD 300 3* RATE /
/
TSTEP
0.1 /
WELOPEN
P1 OPEN /
/
TSTEP
0.1 /
""")
    make_case(interval) = setup_case_from_data_file(data; advanced_facility = true,
        group_shutdown_interval = interval)
    @test_throws ArgumentError make_case(:invalid)
    case = make_case(:report)
    model = case.model[:Facility]
    p1, p2 = map(w -> findfirst(==(w), model.domain.well_symbols), (:P1, :P2))
    states = simulate_facility(case; info_level = -1)
    configs = [s[:Facility][:WellGroupConfiguration] for s in states]
    oil(s, i) = -86400*s[:Facility][:SurfacePhaseRates][2, i]
    # Both groups exceed WRAT. P1 has the higher ratio despite producing
    # less water. The ancestor must let the child redistribute first.
    @test only(keys(configs[1].group_shutdowns)) == :P1
    event = configs[1].group_shutdowns[:P1]
    @test event.group == :CHILD_PRODUCTION
    @test event.quantity == :wrat
    @test event.rate > event.limit ≈ 60/86400
    @test event.time ≈ first(case.dt)
    audit = validate_facility_constraints(case, states)
    @test audit.valid
    @test only(audit.actions).well == :P1
    missed = deepcopy(states)
    empty!(missed[1][:Facility][:WellGroupConfiguration].group_shutdowns)
    @test !validate_facility_constraints(case, missed; io = nothing).valid
    @test oil(states[1], p1) ≈ 43.2 rtol = 1e-3
    @test all(s -> isapprox(oil(s, p2), 86.4; rtol = 1e-3), states)
    for step in 2:4
        @test configs[step].operating_controls[:P1] isa DisabledControl
        @test configs[step].requested_controls[:P1] isa ProducerControl
        @test states[step][:Facility][:WellPotential][p1] == 0
        @test abs(oil(states[step], p1)) < 1e-4
        @test configs[step].group_shutdowns[:P1] == event
    end
    @test isempty(configs[5].group_shutdowns)
    @test oil(states[5], p1) ≈ 43.2 rtol = 1e-3
    # A fresh simulation of the same case must see unmodified forces.
    for interval in (:report, :ministep)
        coupled = interval == :report ? case : make_case(interval)
        # Reject a converged trial at a decision boundary. No shutdown
        # should leak from that trial into the shorter retry.
        rejected = Ref(false)
        function cut_once(done, report, sim, dt, forces, max_iter, config)
            if done && !rejected[]
                rejected[] = true
                report[:success] = false
                return false, report
            end
            return done, report
        end
        run = simulate_reservoir(coupled; info_level = -1, error_on_incomplete = true,
            initial_dt = first(case.dt), post_ministep_hook = cut_once)
        results = run.result.states
        @test rejected[]
        audit = validate_facility_constraints(coupled, run)
        @test audit.valid
        @test only(audit.actions).verified == (interval == :report)
        steps = first(run.result.reports)[:ministeps]
        @test !steps[1][:success] && steps[2][:success]
        decision = first(results)[:Facility][:WellGroupConfiguration].group_shutdowns[:P1]
        @test decision.time ≈ (interval == :report ? first(case.dt) : steps[2][:dt])
        @test length(results) == 5
        @test (oil(first(results), p1) > 1.0) == (interval == :report)
        @test abs(oil(results[2], p1)) < 1e-4
        @test oil(last(results), p1) ≈ 43.2 rtol = 1e-3
    end

    # Independent action overrides and FLD inheritance. Only the secondary
    # liquid limit is discrete, even though the general action is WELL.
    data = deck_group_test_data("""
GCONPROD
PROD ORAT 200 /
CHILD FLD 150 100 1* 10 WELL 3* RATE /
/
WCONPROD
P1 OPEN ORAT 86.4 4* 100 /
P2 OPEN ORAT 43.2 4* 100 /
/
TSTEP
3*0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    schedule = first(case.forces)[:Facility].facility_schedule
    rule = only(schedule.shutdown_rules)
    @test rule.quantity == :lrat
    @test Set(l.quantity for l in schedule.limits[rule.group]) == Set([:orat, :wrat])
    # The remaining producer also exceeds the limit. Verify successive
    # closures with both producers sharing a well model and mask.
    merged = JutulDarcy.merge_similar_wells(case)
    states = simulate_facility(merged; info_level = -1)
    for (i, state) in enumerate(states)
        f = state[:Facility]
        cfg = f[:WellGroupConfiguration]
        @test length(cfg.group_shutdowns) == min(i, 2)
        @test count(w -> cfg.operating_controls[w] isa DisabledControl, (:P1, :P2)) == i - 1
        @test count(j -> oil(state, j) > 1, (p1, p2)) == 3 - i
    end
end

@testset "Economic limits on production groups" begin
    JD = JutulDarcy
    @test JD.production_ratio(0.0, 0.0) == 0.0
    @test JD.production_ratio(1.0, 0.0) == Inf
    model = (system = ImmiscibleSystem((AqueousPhase(), LiquidPhase(), VaporPhase())),
        domain = (well_symbols = [:P1, :P2],))
    producer = ProducerControl(BottomHolePressureTarget(1e7))
    cfg = JD.WellGroupConfiguration(operating = Dict(:P1 => producer, :P2 => producer), limits = Dict())
    rates = -[2.0 1.0; 8.0 1.0; 16.0 1.0]
    state = (WellGroupConfiguration = cfg, SurfacePhaseRates = rates,
        GroupSurfacePhaseRates = sum(rates; dims = 2))
    for (quantity, expected, worst) in ((:wct, 3/12, :P2), (:gor, 17/9, :P1), (:wgr, 3/17, :P2))
        rule = JD.GroupShutdownRule(1, quantity, 0.1, [1, 2])
        @test JD.shutdown_measurement(model, state, rule) ≈ expected
        @test JD.worst_group_producer(model, state, rule) == worst
    end

    data = deck_group_test_data("""
WELSPECS
P1 CHILD 6 1 1015 OIL 2* STOP /
/
GECON
PROD 2* 0.1 /
/
WCONPROD
P1 OPEN ORAT 86.4 4* 100 /
P2 OPEN ORAT 43.2 4* 100 /
/
TSTEP
0.1 /
GECON
PROD 150 /
/
TSTEP
2*0.1 /
GECON
PROD 2* 0.1 2* WELL /
/
WELOPEN
P1 OPEN /
/
TSTEP
2*0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    configs = [s[:Facility][:WellGroupConfiguration] for s in states]
    @test isempty(configs[1].group_shutdowns) # NONE ignores the water cut.
    @test Set(keys(configs[2].group_shutdowns)) == Set([:P1, :P2])
    for w in (:P1, :P2)
        event = configs[2].group_shutdowns[w]
        @test event.quantity == :min_orat
        @test event.stop == (w == :P1)
        @test event.rate*86400 ≈ 129.6 rtol = 1e-3
        @test configs[3].operating_controls[w] isa DisabledControl
    end
    @test configs[4].operating_controls[:P1] isa ProducerControl
    @test configs[4].group_shutdowns[:P1].quantity == :wct
    @test configs[4].group_shutdowns[:P2].quantity == :min_orat
    @test configs[5].operating_controls[:P1] isa DisabledControl
    audit = validate_facility_constraints(case, states)
    @test audit.valid
    @test length(audit.actions) == 3
end

@testset "BHP-limited well potentials and group allocation" begin
    data = deck_group_test_data("""
GCONPROD
PROD ORAT 86.4 /
/
WCONPROD
P1 OPEN GRUP 5* 150 /
P2 OPEN GRUP 5* 100 /
/
TSTEP
0.1 /
""")
    for advanced in (false, true)
        case = setup_case_from_data_file(data; advanced_facility = advanced)
        states = simulate_facility(case; info_level = -1)
        rates = only(states)[:Facility][:SurfacePhaseRates]
        names = case.model[:Facility].domain.well_symbols
        p1 = findfirst(==(:P1), names)
        p2 = findfirst(==(:P2), names)
        @test rates[2, p1] + rates[2, p2] ≈ -1e-3 rtol = 0.01
        @test rates[2, p2]/rates[2, p1] ≈ 2 rtol = 0.035
    end
end

@testset "Explicit injection subgroup guide rates" begin
    for guide in (1e-6, 1.0, 1e6)
        data = deck_group_test_data("""
WELSPECS
I2 OTHER 1 4 1015 WATER /
/
GCONINJE
FIELD WATER RATE 86.4 /
INJ WATER FLD 4* YES $guide RATE /
OTHER WATER FLD 4* YES $(3*guide) RATE /
/
WCONINJE
I1 WATER OPEN GRUP 2* 250 /
I2 WATER OPEN GRUP 2* 300 /
/
TSTEP
0.1 /
""")
        case = setup_case_from_data_file(data; advanced_facility = true)
        result = only(simulate_facility(case; info_level = -1))
        groups = case.model[:Facility].domain.group_symbols
        water_rate(group) = result[:Facility][:GroupSurfacePhaseRates][1, findfirst(==(group), groups)]
        @test water_rate(:FIELD_WATER) ≈ 86.4/86400 rtol = 0.001
        @test water_rate(:OTHER_WATER)/water_rate(:INJ_WATER) ≈ 3 rtol = 0.001
    end
end

@testset "Implicit reservoir-volume make-up injection" begin
    data = deck_group_test_data("""
GCONINJE
FIELD WATER RATE 86.4 /
FIELD OIL RESV 1* 120 /
/
WCONINJE
I1 WATER OPEN GRUP 2* 300 /
I2 OIL OPEN GRUP 2* 300 /
/
TSTEP
0.1 /
GCONINJE
FIELD WATER RATE 172.8 /
/
TSTEP
0.1 /
GCONINJE
FIELD WATER RATE 86.4 /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    groups = case.model[:Facility].domain.group_symbols
    water = findfirst(==(:FIELD_WATER), groups)
    oil = findfirst(==(:FIELD_OIL), groups)
    rates = [s[:Facility][:GroupReservoirRates] for s in states]
    for i in (1, 3)
        @test sum(rates[i][1, [water, oil]]) ≈ 120/86400 rtol = 0.001
        @test rates[i][1, oil] ≈ 33.6/86400 rtol = 0.01
    end
    @test rates[2][1, water] ≈ 172.8/86400 rtol = 0.001
    @test rates[2][1, oil] ≈ 0.0 atol = 1e-3/86400
end

@testset "Potentials for individually controlled wells" begin
    data = deck_group_test_data("""
WCONPROD
P1 OPEN BHP 5* 150 /
P2 OPEN ORAT 86.4 4* 150 /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    state = only(simulate_facility(case; info_level = -1))[:Facility]
    names = case.model[:Facility].domain.well_symbols
    p1 = findfirst(==(:P1), names)
    p2 = findfirst(==(:P2), names)
    @test state[:WellPotential][p1] ≈ -state[:TotalSurfaceMassRate][p1] rtol = 0.001
    @test state[:WellPotential][p2] ≈ -state[:SurfacePhaseRates][2, p1] rtol = 0.001
    @test state[:WellPotential][p2] > -state[:SurfacePhaseRates][2, p2] > 0
    @test all(iszero, state[:WellPotential][findall(w -> w in (:I1, :I2), names)])
end

@testset "THP control and schedule pressure-loss updates" begin
    data = deck_group_test_data("""
VFPPROD
1 1015 OIL WCT GOR THP 1* METRIC /
0 1000 /
50 120 /
0 /
0 /
0 /
1 1 1 1 70 170 /
2 1 1 1 140 240 /
WCONPROD
P1 OPEN THP 6* 120 1 /
/
TSTEP
0.01 /
WVFPDP
P1 10 1.25 /
/
TSTEP
0.01 /
""")
    @test_throws ArgumentError setup_case_from_data_file(data)
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    thp = well_output(case.model, states, :P1, case.forces, :thp)
    @test thp ≈ fill(120e5, 2) rtol = 1e-4
    rates = well_output(case.model, states, :P1, case.forces, SurfaceOilRateTarget)
    @test rates[1] < rates[2] < 0
    bhp = well_output(case.model, states, :P1, case.forces)
    @test bhp[1] < bhp[2] < 200e5
end

@testset "Guide formula uses deck units and leaves physical potential intact" begin
    JD = JutulDarcy
    formula = JD.FacilityGuideRate(phase = :OIL, coefficients = (1., 1., 1., 1., 1., 1.),
        liquid_unit = 0.158987/86400, gas_unit = 28.3168/86400)
    q = JD.facility_guide_rate(formula, 20formula.liquid_unit, 100formula.liquid_unit,
        200formula.gas_unit, 0.0)
    @test q ≈ 100formula.liquid_unit/(1 + 0.2 + 2)
    gas = JD.FacilityGuideRate(phase = :GAS, coefficients = formula.coefficients,
        allow_increase = false, damping = 0.25)
    @test JD.facility_guide_rate(gas, 20., 80., 200., 0.) ≈ 200/(1 + 0.2 + 0.4)
    old = JD.GuideRateSample(0., 10.)
    @test JD.guide_rate_sample(gas, 1., 15., old).rate == 10
    @test JD.guide_rate_sample(gas, 1., 2., old).rate == 8
    @test JD.guide_rate_sample(gas, 0., 2., old) === old
    data = deck_group_test_data("""
GCONPROD
PROD ORAT 86.4 /
/
GUIDERAT
0.2 OIL 1 2 0 0 0 0 YES 0.5 /
WCONPROD
P1 OPEN GRUP 5* 150 /
P2 OPEN GRUP 5* 150 /
/
TSTEP
0.1 /
WELTARG
P1 BHP 100 /
/
TSTEP
2*0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    names = case.model[:Facility].domain.well_symbols
    p1, p2 = map(w -> findfirst(==(w), names), (:P1, :P2))
    capacity = [s[:Facility][:WellPotential][p1] for s in states]
    guides = [s[:Facility][:WellGroupConfiguration].guide_samples[:P1].rate for s in states]
    @test capacity[2] ≈ 2capacity[1] rtol = 0.02
    @test guides[1] ≈ capacity[1]/2
    @test guides[2] == guides[1]
    @test guides[3] ≈ 0.5*(guides[1] + capacity[3]/2)
    for (i, state) in enumerate(states)
        rates = state[:Facility][:SurfacePhaseRates]
        @test rates[2, p1]/rates[2, p2] ≈ (i == 3 ? 1.5 : 1.0) rtol = 0.02
    end
end

@testset "Scheduled VFP table and lift changes preserve THP control" begin
    data = deck_group_test_data("""
VFPPROD
1 1015 OIL WCT GOR THP GRAT METRIC /
0 1000 /
120 /
0 /
0 /
0 100 /
1 1 1 1 140 240 /
1 1 1 2 130 230 /
VFPPROD
2 1015 OIL WCT GOR THP GRAT METRIC /
0 1000 /
120 /
0 /
0 /
0 100 /
1 1 1 1 150 250 /
1 1 1 2 140 240 /
WCONPROD
P1 OPEN THP 6* 120 1 0 /
/
TSTEP
0.1 /
WELTARG
P1 LIFT 100 /
/
TSTEP
0.1 /
WELTARG
P1 VFP 2 /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    rates = well_output(case.model, states, :P1, case.forces, SurfaceOilRateTarget)
    @test rates[2] < rates[1] < 0
    @test rates[1] ≈ rates[3] rtol = 1e-4
    @test well_output(case.model, states, :P1, case.forces, :thp) ≈ fill(120e5, 3) rtol = 1e-4
end

@testset "Well and ancestor uptime enter each balance once" begin
    data = deck_group_test_data("""
GCONPROD
FIELD ORAT 86.4 /
/
WCONPROD
P1 OPEN GRUP 5* 100 /
P2 OPEN GRUP 5* 100 /
/
WCONINJE
I1 WATER OPEN RATE 86.4 1* 300 /
/
TSTEP
0.1 /
GEFAC
CHILD 0.8 /
PROD 0.5 /
/
WEFAC
P1 0.5 /
I1 0.25 /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    domain = case.model[:Facility].domain
    p1, p2, inj = map(w -> findfirst(==(w), domain.well_symbols), (:P1, :P2, :I1))
    child, prod, field, water = map(g -> findfirst(==(g), domain.group_symbols),
        (:CHILD_PRODUCTION, :PROD_PRODUCTION, :FIELD_PRODUCTION, :FIELD_WATER))
    f = states[2][:Facility]
    @test f[:SurfacePhaseRates][2, [p1, p2]].*86400 ≈ [-144, -144] rtol = 1e-3
    @test f[:GroupSurfacePhaseRates][2, [child, prod, field]].*86400 ≈ [-216, -172.8, -86.4] rtol = 1e-3
    @test f[:GroupSurfaceComponentRates][2, field] ≈ -800e-3 rtol = 1e-3
    @test f[:GroupReservoirRates][1, field] ≈
        0.2*f[:WellReservoirVolumeRate][p1] + 0.4*f[:WellReservoirVolumeRate][p2] rtol = 1e-3
    @test f[:GroupSurfacePhaseRates][1, water] ≈ 0.25e-3 rtol = 1e-3
    @test f[:GroupSurfaceComponentRates][1, water] ≈ 0.25 rtol = 1e-3
    @test f[:BottomHolePressure][inj] ≈ states[1][:Facility][:BottomHolePressure][inj] rtol = 1e-4
    for (w, factor) in ((:P1, 0.2), (:P2, 0.4), (:I1, 0.25))
        @test case.forces[2][:Facility].control[w].factor ≈ factor
        @test only(case.forces[2][w].mask.values) ≈ factor
    end
end

@testset "Flat and nested allocation agree on effective rate" begin
    data = deck_group_test_data("""
GCONPROD
PROD ORAT 86.4 /
/
WEFAC
P1 0.5 /
/
WCONPROD
P1 OPEN GRUP 5* 150 /
P2 OPEN GRUP 5* 150 /
/
TSTEP
0.1 /
""")
    for advanced_facility in (false, true)
        case = setup_case_from_data_file(data; advanced_facility)
        f = only(simulate_facility(case; info_level = -1))[:Facility]
        domain = case.model[:Facility].domain
        p1, p2 = map(w -> findfirst(==(w), domain.well_symbols), (:P1, :P2))
        g = findfirst(==(:PROD_PRODUCTION), domain.group_symbols)
        @test f[:SurfacePhaseRates][2, [p1, p2]].*86400 ≈ [-57.6, -57.6] rtol = 1e-3
        @test f[:GroupSurfacePhaseRates][2, g] ≈ -0.001 rtol = 1e-3
        @test f[:GroupSurfaceComponentRates][2, g] ≈ -0.8 rtol = 1e-3
    end
end

@testset "WELTARG reservoir limits and active targets" begin
    data = deck_group_test_data("""
WCONPROD
P1 OPEN BHP 5* 150 /
/
WCONINJE
I1 WATER OPEN RESV 1* 86.4 300 /
/
TSTEP
0.1 /
WELTARG
P1 RESV 43.2 /
I1 RESV 21.6 /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    force = case.forces[2][:Facility]
    @test force.control[:P1].target isa BottomHolePressureTarget
    @test force.limits[:P1].resv_rate ≈ -0.0005
    @test force.control[:I1].target.value ≈ 0.00025
    states = simulate_facility(case; info_level = -1)
    names = case.model[:Facility].domain.well_symbols
    for (w, rate) in ((:P1, -43.2), (:I1, 21.6))
        @test states[2][:Facility][:WellReservoirVolumeRate][findfirst(==(w), names)]*86400 ≈ rate rtol = 1e-3
    end
end

@testset "Reservoir-rate production and scheduled connection skin" begin
    data = deck_group_test_data("""
WCONPROD
P1 OPEN RESV 4* 86.4 100 /
/
TSTEP
0.1 /
CSKIN
P1 4* 5 /
/
TSTEP
0.1 /
""")
    case = setup_case_from_data_file(data; advanced_facility = true)
    target = case.forces[1][:Facility].control[:P1].target
    @test target isa JutulDarcy.TotalReservoirRateTarget
    @test target.value ≈ -1e-3
    multiplier(force) = isnothing(force.mask) ? 1.0 : only(force.mask.values)
    @test 0.0 < multiplier(case.forces[2][:P1]) < multiplier(case.forces[1][:P1])
    states = simulate_facility(case; info_level = -1)
    i = findfirst(==(:P1), case.model[:Facility].domain.well_symbols)
    @test [s[:Facility][:WellReservoirVolumeRate][i] for s in states] ≈ fill(-1e-3, 2) rtol = 1e-3
    p = well_output(case.model, states, :P1, case.forces)
    @test p[2] < p[1]
end

@testset "Invalid facility topology" begin
    for edge in ("FIELD CHILD", "PROD CHILD", "PROD PROD")
        data = deck_group_test_data("""
        GRUPTREE
        $edge /
        /
        WCONPROD
        P1 OPEN ORAT 10 4* 100 /
        /
        TSTEP
        0.25 /
        """)
        @test_throws ArgumentError setup_case_from_data_file(data; advanced_facility = true)
    end
end
