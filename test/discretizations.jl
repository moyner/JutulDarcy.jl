using Test, JutulDarcy
using Jutul
import JutulDarcy: ForwardDiff, reservoir_transmissibility

@testset "NFVM permeability multipliers and phase potentials" begin
    mesh = CartesianMesh((3, 3), (1.0, 1.0))
    domain = reservoir_domain(mesh; permeability = 1.0)
    for scheme in (:avgmpfa, :ntpfa)
        model = setup_reservoir_model(domain, SinglePhaseSystem();
            kgrad = scheme, block_backend = false)
        reservoir = reservoir_model(model)
        disc = reservoir.domain.discretizations.mass_flow.kgrad[1]
        pressure = collect(1.0:number_of_cells(mesh))
        state = (Pressure = pressure, PhasePotentials = reshape(pressure, 1, :),
            PhaseMassDensities = ones(1, length(pressure)),
            AdjustedCellDepths = zeros(length(pressure)))
        flux(s) = only(JutulDarcy.darcy_permeability_potential_differences(
            1, s, reservoir, nothing, disc, nothing))
        base_flux = flux(state)
        @test !iszero(base_flux)
        for multiplier in (0.0, 2.0)
            scaled = merge(state, (PermeabilityMultiplier = fill(multiplier, length(pressure)),))
            @test flux(scaled) ≈ multiplier*base_flux
        end
        scaled_flux(multiplier) = flux(merge(state,
            (PermeabilityMultiplier = fill(multiplier, length(pressure)),)))
        @test ForwardDiff.derivative(scaled_flux, 2.0) ≈ base_flux
        potential = similar(state.PhasePotentials)
        JutulDarcy.update_secondary_variable!(potential, JutulDarcy.PhasePotentials(), reservoir, state)
        @test potential == state.PhasePotentials
    end
end

@testset "NFVM face transmissibility modifiers" begin
    mesh = CartesianMesh((3, 3, 2), (1.0, 1.0, 1.0))
    original = reservoir_domain(mesh; permeability = 1.0)
    geometric = reservoir_transmissibility(original)
    pressure = collect(1.0:number_of_cells(mesh))
    state = (Pressure = pressure, PhasePotentials = reshape(pressure, 1, :),
        PhaseMassDensities = ones(1, length(pressure)),
        AdjustedCellDepths = zeros(length(pressure)))
    for scheme in (:avgmpfa, :ntpfa, :test_tpfa)
        for modifier in (:multiplier, :override, :net_to_gross)
            domain = deepcopy(original)
            if modifier == :multiplier
                multipliers = fill(0.5, number_of_faces(mesh))
                multipliers[1] = 0.0
                domain[:transmissibility_multiplier, Faces()] = multipliers
            elseif modifier == :override
                domain[:transmissibility_multiplier, Faces()] = zeros(number_of_faces(mesh))
                domain[:transmissibility_override, Faces()] = 2 .* geometric
            else
                domain[:net_to_gross, Cells()] = fill(0.5, number_of_cells(mesh))
            end
            model = setup_reservoir_model(domain, SinglePhaseSystem();
                kgrad = scheme, block_backend = false)
            reservoir = reservoir_model(model)
            modified = reservoir_transmissibility(domain)
            @test reservoir_transmissibility(domain; apply_modifiers = false) ≈ geometric
            for (face, disc) in enumerate(reservoir.domain.discretizations.mass_flow.kgrad)
                left, right = Jutul.cell_pair(disc)
                expected = -modified[face]*(pressure[right] - pressure[left])
                flux = only(JutulDarcy.darcy_permeability_potential_differences(
                    face, state, reservoir, nothing, disc, nothing))
                @test flux ≈ expected atol = 1.0e-12
            end
        end
    end
end

@testset "NFVM gravity correction" begin
    NFVM = Jutul.NFVM
    left = NFVM.NFVMLinearDiscretization(1, 2, -3.0, 1.0, [(3, 2.0)])
    right = NFVM.NFVMLinearDiscretization(1, 2, -1.0, 4.0, [(4, -3.0)])
    density = reshape([10.0, 8.0, 7.0, 9.0], 1, :)
    depth = -5.0
    for scheme in (:ntpfa, :nmpfa)
        disc = NFVM.NFVMNonLinearDiscretization(left, right; scheme = scheme)
        function flux(density)
            potential = 1.0e5 .- JutulDarcy.gravity_constant*depth.*density
            return JutulDarcy.nfvm_potential_difference(potential, density, depth, disc, 1)
        end
        @test flux(density) ≈ 0.0 atol = 1.0e-9
        @test ForwardDiff.gradient(flux, density) ≈ zeros(1, 4) atol = 1.0e-9
    end
end

@testset "NFVM modifiers with zero geometric TPFA transmissibility" begin
    cartesian = CartesianMesh((5, 5), (5.0, 5.0))
    mesh = UnstructuredMesh(cartesian)
    for i in eachindex(mesh.node_points)
        x, y = mesh.node_points[i]
        mesh.node_points[i] = (x + y, y)
    end
    domain = reservoir_domain(mesh; permeability = repeat([1.0, 1.0, 2.0], 1, number_of_cells(mesh)))
    left = cell_index(cartesian, (2, 2))
    right = cell_index(cartesian, (3, 2))
    face = findfirst(isequal((left, right)), mesh.faces.neighbors)
    @test !isnothing(face)
    @test abs(reservoir_transmissibility(domain)[face]) < 1.0e-12
    pressure = collect(1.0:number_of_cells(mesh))
    state = (Pressure = pressure, PhasePotentials = reshape(pressure, 1, :),
        PhaseMassDensities = ones(1, length(pressure)),
        AdjustedCellDepths = zeros(length(pressure)))
    for scheme in (:avgmpfa, :ntpfa)
        for override in (false, true)
            modified = deepcopy(domain)
            modified[:transmissibility_multiplier, Faces()] = zeros(number_of_faces(mesh))
            if override
                values = fill(NaN, number_of_faces(mesh))
                values[face] = 2.0
                modified[:transmissibility_override, Faces()] = values
            end
            model = setup_reservoir_model(modified, SinglePhaseSystem(); kgrad = scheme, block_backend = false)
            reservoir = reservoir_model(model)
            disc = reservoir.domain.discretizations.mass_flow.kgrad[face]
            flux = only(JutulDarcy.darcy_permeability_potential_differences(
                face, state, reservoir, nothing, disc, nothing))
            expected = ifelse(override, -2.0*(pressure[right] - pressure[left]), 0.0)
            @test flux ≈ expected atol = 1.0e-12
        end
    end
end

@testset "Discretizations" begin
    pth = JutulDarcy.GeoEnergyIO.test_input_file_path("SPE1", "SPE1.DATA")
    subs = 1:2
    for kgrad in [:tpfa, :tpfa_test, :avgmpfa, :ntpfa]
        for upw in [:spu, :weno]
            @testset "$kgrad-$upw" begin
                case = setup_case_from_data_file(pth,
                    kgrad = kgrad,
                    upwind = upw,
                )
                _, states = simulate_reservoir(case[subs],
                    info_level = -1,
                    failure_cuts_timestep = false
                )
                @test length(states) == length(subs)
            end
        end
    end
end

@testset "NFVM preserves independent sealed regions" begin
    cartesian = CartesianMesh((6, 6), (6.0, 6.0))
    mesh = UnstructuredMesh(cartesian)
    for i in eachindex(mesh.node_points)
        x, y = mesh.node_points[i]
        mesh.node_points[i] = (x + 0.4*y, y)
    end
    nc = number_of_cells(mesh)
    domain = reservoir_domain(mesh;
        permeability = repeat(1.0e-12 .* [2.0, 0.5, 1.0], 1, nc))
    region = [cell_ijk(cartesian, cell)[1] <= 3 for cell in 1:nc]
    multipliers = [ifelse(region[left] == region[right], 1.0, 0.0)
        for (left, right) in mesh.faces.neighbors]
    domain[:transmissibility_multiplier, Faces()] = multipliers
    pressure = ifelse.(region, 1.0e7, 2.0e7)
    for scheme in (:avgmpfa, :ntpfa)
        model = setup_reservoir_model(domain, SinglePhaseSystem();
            kgrad = scheme, block_backend = false)
        state0 = setup_reservoir_state(model; Pressure = pressure)
        result = simulate_reservoir(state0, model, [si_unit(:day)];
            info_level = -1, error_on_incomplete = true)
        @test length(result.states) == 1
        @test maximum(abs, result.states[1][:Pressure] - pressure) < 1.0e-3
    end
end

@testset "NFVM uses data-domain geometry" begin
    mesh = CartesianMesh((6, 6), (6.0, 6.0))
    domain = reservoir_domain(mesh; permeability = 1.0e-12)
    centers = domain[:cell_centroids]
    for cell in axes(centers, 2)
        centers[1, cell] += 0.2*sin(centers[1, cell])*sin(centers[2, cell])
    end
    pressure = 1.0e7 .+ 1.0e6 .* vec(centers[1, :])
    state = (Pressure = pressure, PhasePotentials = reshape(pressure, 1, :),
        PhaseMassDensities = ones(1, length(pressure)),
        AdjustedCellDepths = zeros(length(pressure)))
    faces = filter(1:number_of_faces(mesh)) do face
        left, right = domain[:neighbors][:, face]
        return 1 < cell_ijk(mesh, left)[1] < 6 && 1 < cell_ijk(mesh, right)[1] < 6
    end
    for scheme in (:avgmpfa, :ntpfa)
        reservoir = reservoir_model(setup_reservoir_model(domain, SinglePhaseSystem();
            kgrad = scheme, block_backend = false))
        discretization = reservoir.domain.discretizations.mass_flow.kgrad
        for face in faces
            expected = -1.0e-6*domain[:areas][face]*domain[:normals][1, face]
            flux = only(JutulDarcy.darcy_permeability_potential_differences(
                face, state, reservoir, nothing, discretization[face], nothing))
            @test flux ≈ expected atol = 1.0e-18
        end
    end
end
