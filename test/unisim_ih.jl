using JutulDarcy, Test
import Downloads, SHA, ZipArchives

# UNICAMP UNISIM-I-H, OPM Flow release of 21 September 2023.
# https://www.unisim.cepetro.unicamp.br/benchmarks/en/unisim-i/unisim-i-h
const UNISIM_IH_URL = "https://www.unisim.cepetro.unicamp.br/benchmarks/files/UNISIM-I-H-OPM-Flow.zip"
const UNISIM_IH_SHA256 = "64421714d6312381950ecd0c78c44d90c4198c436a68e5fc474e5c91b4447841"
const UNISIM_IH_STEPS = ((12000, 0.60), (18000, 1.00), (9000, 0.85), (12000, 0.60))

function unisim_ih_case(source)
    return mktempdir() do dir
        path = source == "download" ? Downloads.download(UNISIM_IH_URL, joinpath(dir, "data.zip")) : source
        data = read(path)
        bytes2hex(SHA.sha256(data)) == UNISIM_IH_SHA256 || error("Unexpected UNISIM-I-H archive checksum.")
        zip = ZipArchives.ZipReader(data)
        write(joinpath(dir, "IM0.INC"), ZipArchives.zip_readentry(zip, "IM0.INC"))
        deck = ZipArchives.zip_readentry(zip, "UNISIM-I-H_OPM-FLOW.DATA", String)
        # The source ends with all wells shut and no timesteps. Retain its
        # reservoir, well locations, completions, groups and individual bounds.
        # Replace the terminal controls with a four-step synthetic forecast.
        parts = split(deck, r"(?m)^WCONPROD\s*$"; limit = 2)
        @assert length(parts) == 2
        file = joinpath(dir, "UNISIM_IH.DATA")
        open(file, "w") do io
            write(io, first(parts))
            println(io, """
            WCONPROD
            'NA*' OPEN GRUP 3* 3000 1* 35.3039 /
            'RJS19' OPEN GRUP 3* 3000 1* 35.3039 /
            'PROD*' OPEN GRUP 3* 3000 1* 35.3039 /
            /
            WCONINJE
            'INJ*' WATER OPEN GRUP 6000 1* 343.232750 /
            /
            """)
            for (liquid, replacement) in UNISIM_IH_STEPS
                println(io, """
                GCONPROD
                PLATFORM LRAT 3* $liquid /
                /
                GCONINJE
                INJ WATER VREP 3* $replacement 4* PLATFORM /
                /
                TSTEP
                1 /
                """)
            end
            println(io, "END")
        end
        setup_case_from_data_file(file; advanced_facility = true)
    end
end

function verify_unisim_ih(case, states, coupled)
    @test length(states) == length(UNISIM_IH_STEPS)
    @test validate_facility_constraints(case, states).valid
    names = case.model[:Facility].domain.well_symbols
    injectors = findall(w -> startswith(String(w), "INJ"), names)
    producers = setdiff(eachindex(names), injectors)
    @test length(producers) == 14
    @test length(injectors) == 11
    for (step, (liquid, target)) in enumerate(UNISIM_IH_STEPS)
        state = states[step]
        @test (state[:Reservoir][:Pressure] != case.state0[:Reservoir][:Pressure]) == coupled
        f = state[:Facility]
        q = f[:SurfacePhaseRates]
        qr = f[:WellReservoirVolumeRate]
        # Sum flowing rates from the wells independently of the group's
        # primary variables and the lagged voidage parameter.
        @test -86400*sum(q[1:2, producers]) ≈ liquid atol = 0.2
        ratio = -sum(qr[injectors])/sum(qr[producers])
        @test 0 < ratio <= target + 1e-4
        if coupled && step == 2
            # This control change must exercise the injection ceiling.
            @test ratio < target - 0.1
        end
        if coupled && ratio < target - 1e-4
            # Production can outstrip the injection capacity of the evolving
            # reservoir. A shortfall must be explained by binding well limits.
            for i in injectors
                @test isapprox(f[:BottomHolePressure][i]/1e5, 343.232750; atol = 0.05) ||
                    isapprox(q[1, i]*86400, 6000; atol = 1.0)
            end
        else
            @test ratio ≈ target atol = 1e-4
        end
    end
end

@testset "UNISIM-I-H liquid production and voidage replacement" begin
    source = get(ENV, "JUTULDARCY_UNISIM_IH", "")
    if isempty(source)
        @test_skip "Set JUTULDARCY_UNISIM_IH to download or the path to the original ZIP"
    else
        case = unisim_ih_case(source)
        static = simulate_facility(case; info_level = -1, nonlinear_tolerance = 1e-5,
            well_acceptance_factor = 1.0)
        verify_unisim_ih(case, static, false)
        coupled = simulate_reservoir(case; info_level = -1, nonlinear_tolerance = 1e-5,
            error_on_incomplete = true)
        verify_unisim_ih(case, coupled.result.states, true)
    end
end
