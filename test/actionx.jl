using Jutul, JutulDarcy, GeoEnergyIO, Test
@testset "Conditional facility schedule" begin
    data = deck_group_test_data("""
    WCONPROD
    P1 OPEN ORAT 10 4* 100 /
    P2 OPEN ORAT 5 4* 100 /
    /
    WCONINJE
    I1 WATER OPEN RATE 15 1* 400 /
    /
    UDQ
    ASSIGN FU_CUT 0.8 /
    DEFINE WU_TARGET WOPR * FU_CUT /
    UPDATE   WU_TARGET    ON /
    /
    ACTIONX
    CUT 2 2 /
    WOPR 'P*' > 6 AND /
    ( DAY >= 2 OR YEAR < 1980 ) /
    /
    WELTARG
    '?' ORAT WU_TARGET /
    /
    ENDACTIO
    ACTIONX
    CLOSE /
    GOPR 'PROD' > 12 AND /
    TIME >= 2 /
    /
    WELOPEN
    P2 SHUT /
    /
    ENDACTIO
    TSTEP
    4*1 /
    WCONPROD
    P1 OPEN ORAT 9 4* 100 /
    /
    WELOPEN
    P2 OPEN /
    /
    TSTEP
    1 /
    """)
    @test_throws ArgumentError setup_case_from_data_file(data)
    case = setup_case_from_data_file(data; advanced_facility = true)
    for states in (simulate_facility(case; info_level = -1), simulate_reservoir(case; info_level = -1, error_on_incomplete = true).result.states)
        configs = [s[:Facility][:WellGroupConfiguration] for s in states]
        @test [length(c.action_state.events) for c in configs] == [0, 1, 2, 3, 3]
        events = last(configs).action_state.events
        @test [e.name for e in events] == ["CUT", "CLOSE", "CUT"]
        @test [e.time/86400 for e in events] ≈ [1, 2, 3]
        @test first(events).wells == [:P1]
        m = case.model[:Facility]
        i = findfirst(==(:P1), m.domain.well_symbols)
        oil(s) = -86400*JutulDarcy.advanced_well_rate(m, Jutul.JutulStorage(s[:Facility]), i, :orat)
        targets = [-c.requested_controls[:P1].target.value*86400 for c in configs]
        @test targets ≈ [10, 0.8oil(states[1]), 0.8oil(states[1]), 0.8oil(states[3]), 9]
        @test [c.operating_controls[:P2] isa DisabledControl for c in configs] == [false, false, true, true, false]
        @test validate_facility_constraints(case, states).valid
    end
end

@testset "Group targets, elapsed time and conditional connection factors" begin
    data = deck_group_test_data("""
    WCONPROD
    'P*' OPEN GRUP 5* 100 /
    /
    GCONPROD
    PROD ORAT 150 3* RATE /
    /
    ACTIONX
    LIMIT /
    FPR > 150 AND /
    FOPR > 140 /
    /
    GCONPROD
    PROD ORAT 100 3* RATE /
    /
    WEFAC
    P1 0.75 /
    /
    ENDACTIO
    ACTIONX
    BLOCK /
    WOPR 'P*' > 1000 /
    /
    WELOPEN
    '?' SHUT /
    /
    ENDACTIO
    TSTEP
    0.2 0.2 /
    GCONPROD
    PROD ORAT 125 3* RATE /
    /
    TSTEP
    0.1 /
    """)
    case = setup_case_from_data_file(data; advanced_facility = true)
    m = case.model[:Facility]
    g = findfirst(==(:PROD_PRODUCTION), m.domain.group_symbols)
    for _ in 1:2
        states = simulate_facility(case; info_level = -1)
        @test validate_facility_constraints(case, states).valid
        f = [Jutul.JutulStorage(s[:Facility]) for s in states]
        @test [-86400*JutulDarcy.advanced_group_rate(m, s, g, :orat) for s in f] ≈ [150, 100, 125] rtol = 1e-3
        cfg = [s.WellGroupConfiguration for s in f]
        @test only(last(cfg).action_state.events).name == "LIMIT"
        @test [c.requested_controls[:P1].factor for c in cfg] == [1.0, 0.75, 0.75]
        @test case.forces[1][:Facility].control[:P1].factor == 1.0
        @test cfg[2].action_state.overrides[:P1].mask.values == [0.75]
        # Replay the actual event log, even if the cached controls would
        # explain the saved rates. Also detect an illegal second firing.
        # Unchanged reports share their log. Damage only the second report.
        damaged = deepcopy.(states)
        log = damaged[2][:Facility][:WellGroupConfiguration].action_state.events
        only(first(log).commands[1]["GCONPROD"])[3] = 50/86400
        push!(log, first(log))
        errors = validate_facility_constraints(case, damaged; io = nothing).deviations
        @test any(d -> d.step == 2 && d.constraint == :run_count, errors)
        @test any(d -> d.step == 2 && d.name == :PROD_PRODUCTION && d.constraint == :orat, errors)
        @test any(d -> d.step == 3 && d.constraint == :history, errors)
    end
end

@testset "ACTIONX input validation" begin
    for block in ("DAY > 1 AND /\n/\nWELOPEN\nP1 SHUT /\n/", "DAY > 1 /\n/\nBOX\n1 1 1 1 1 1 /")
        data = deck_group_test_data("ACTIONX\nA /\n$block\nENDACTIO\nTSTEP\n1 /")
        @test_throws ArgumentError setup_case_from_data_file(data; advanced_facility = true)
    end
end

@testset "Ranked selection and group changes" begin
    data = deck_group_test_data("""
    WCONPROD
    P1 OPEN ORAT 100 4* 100 /
    P2 OPEN ORAT 50 4* 100 /
    /
    UDQ
    DEFINE WU_INV 1/(WOPR 'P*') /
    DEFINE WU_RANK SORTA(WU_INV) /
    /
    ACTIONX
    MOVE /
    FMWPR = 2 AND /
    GMWPR 'PROD' = 2 AND /
    WU_RANK 'P*' = 1 /
    /
    WELOPEN
    '?' SHUT /
    /
    GRUPTREE
    EAST PROD /
    /
    WELSPECS
    P2 EAST 6 4 1015 OIL /
    /
    ENDACTIO
    TSTEP
    3*0.1 /
    """)
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    cfg = last(states)[:Facility][:WellGroupConfiguration]
    @test only(cfg.action_state.events).wells == [:P1]
    @test cfg.operating_controls[:P1] isa DisabledControl
    m = case.model[:Facility]
    g = findfirst(==(:EAST_PRODUCTION), m.domain.group_symbols)
    @test cfg.schedule.members[g] == [findfirst(==(:P2), m.domain.well_symbols)]
    @test data["SCHEDULE"]["WELSPECS"]["P2"].group == "CHILD"
    @test validate_facility_constraints(case, states).valid
end

@testset "Fractional time and ACTIONX redefinition" begin
    data = deck_group_test_data("""
    WCONPROD
    P1 OPEN ORAT 10 4* 100 /
    /
    ACTIONX
    REDUCE 2 1 /
    TIME > 0 /
    /
    WELTARG
    P1 ORAT 8 /
    /
    ENDACTIO
    TSTEP
    0.04854598379630 1 0.0000046296296 /
    ACTIONX
    REDUCE /
    TIME > 0 /
    /
    WELTARG
    P1 ORAT 5 /
    /
    ENDACTIO
    TSTEP
    2*0.1 /
    """)
    case = setup_case_from_data_file(data; advanced_facility = true)
    states = simulate_facility(case; info_level = -1)
    cfg = last(states)[:Facility][:WellGroupConfiguration]
    events = cfg.action_state.events
    @test [e.definition for e in events] == [1, 1, 2]
    @test events[2].time - events[1].time ≈ 86400
    @test events[1].time ≈ 4194.373
    @test -cfg.requested_controls[:P1].target.value*86400 ≈ 5
    @test validate_facility_constraints(case, states).valid
end

@testset "Conditional injection stream and parent changes" begin
    data = deck_group_test_data("""
    WCONINJE
    I1 WATER OPEN RATE 15 1* 400 /
    /
    ACTIONX
    SWITCH /
    FWIR > 10 AND /
    FGIR = 0 /
    /
    GRUPTREE
    INJ PROD /
    /
    WCONINJE
    'I1' OIL OPEN RATE 12 1* 400 /
    /
    ENDACTIO
    TSTEP
    2*1 /
    WCONINJE
    I1 1* SHUT /
    /
    TSTEP
    1 /
    """)
    case = setup_case_from_data_file(data; advanced_facility = true)
    names = case.model[:Facility].domain.group_symbols
    @test :FIELD_GAS ∉ names
    @test :CHILD_OIL ∉ names
    @test :PROD_OIL in names
    states = simulate_facility(case; info_level = -1)
    @test validate_facility_constraints(case, states).valid
    rate(step, group, ph) = 86400states[step][:Facility][:GroupSurfacePhaseRates][ph, findfirst(==(group), names)]
    @test rate(1, :FIELD_WATER, 1) ≈ 15 atol = 0.01
    @test rate(1, :PROD_OIL, 2) ≈ 0 atol = 0.01
    @test rate(2, :FIELD_WATER, 1) ≈ 0 atol = 0.01
    @test rate(2, :PROD_OIL, 2) ≈ 12 atol = 0.01
    @test rate(2, :FIELD_OIL, 2) ≈ 12 atol = 0.01
    @test rate(3, :FIELD_OIL, 2) ≈ 0 atol = 0.01
end
