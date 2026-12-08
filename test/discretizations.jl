using Test, JutulDarcy
using Jutul
using LinearAlgebra
import JutulDarcy: ForwardDiff, reservoir_transmissibility

@testset "NFVM permeability multipliers and phase potentials" begin
    function repeated_phase_flux(state, model, disc)
        total = 0.0
        for _ in 1:100
            total += sum(JutulDarcy.darcy_permeability_potential_differences(
                1, state, model, nothing, disc, nothing))
        end
        return total
    end
    mesh = CartesianMesh((3, 3), (1.0, 1.0))
    domain = reservoir_domain(mesh; permeability = 1.0)
    for scheme in (:avgmpfa, :wavgmpfa, :ntpfa)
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
        repeated_phase_flux(state, reservoir, disc)
        @test (@allocated repeated_phase_flux(state, reservoir, disc)) < 1024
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

@testset "Net-to-gross half-face conductivities" begin
    for dims in ((3, 3), (3, 3, 2))
        cartesian = CartesianMesh(dims)
        for mesh in (cartesian, UnstructuredMesh(cartesian))
            domain = reservoir_domain(mesh; permeability = 1.0)
            geometric = reservoir_transmissibility(domain)
            domain[:net_to_gross, Cells()] = fill(0.2, number_of_cells(mesh))
            vertical = JutulDarcy.reservoir_vertical_faces(domain)
            if length(dims) == 3
                @test any(vertical) && any(.!vertical)
            else
                @test all(vertical)
            end
            expected = geometric .* ifelse.(vertical, 0.2, 1.0)
            @test reservoir_transmissibility(domain) ≈ expected
            @test reservoir_transmissibility(domain; apply_modifiers = false) ≈ geometric
            domain[:transmissibility_multiplier, Faces()] = fill(0.25, length(geometric))
            @test reservoir_transmissibility(domain) ≈ 0.25 .* expected
            @test reservoir_transmissibility(domain; apply_modifiers = false,
                apply_net_to_gross = true) ≈ expected
        end
    end
end

@testset "NFVM net-to-gross matches equivalent bulk permeability" begin
    cartesian = CartesianMesh((6, 6, 4), (6.0, 6.0, 4.0))
    mesh = UnstructuredMesh(cartesian)
    for i in eachindex(mesh.node_points)
        x, y, z = mesh.node_points[i]
        mesh.node_points[i] = (x + 0.4*y, y, z)
    end
    nc = number_of_cells(mesh)
    geometry = tpfv_geometry(mesh)
    gradient = [1.0, 0.3, 0.7]
    affine = 10.0 .+ vec(gradient'*geometry.cell_centroids)
    interior(cell) = all(1 < i < n for (i, n) in zip(cell_ijk(cartesian, cell), (6, 6, 4)))
    faces = [f for (f, (l, r)) in enumerate(mesh.faces.neighbors) if interior(l) && interior(r)]
    for heterogeneous in (false, true), fault in (false, true)
        ntg = fill(0.1, nc)
        if heterogeneous
            ntg .= [0.1 + 0.1*mod(c, 7) for c in 1:nc]
        end
        domain = reservoir_domain(mesh; permeability = repeat([2.0, 1.0, 0.1], 1, nc))
        domain[:net_to_gross, Cells()] = ntg
        equivalent = reservoir_domain(mesh;
            permeability = permutedims(hcat(2 .* ntg, ntg, fill(0.1, nc))))
        if fault
            multipliers = [ifelse(cell_ijk(cartesian, l)[1] <= 3 < cell_ijk(cartesian, r)[1], 0.25, 1.0)
                for (l, r) in mesh.faces.neighbors]
            domain[:transmissibility_multiplier, Faces()] = multipliers
            equivalent[:transmissibility_multiplier, Faces()] = copy(multipliers)
        end
        @test reservoir_transmissibility(domain) ≈ reservoir_transmissibility(equivalent)
        for scheme in (:avgmpfa, :wavgmpfa, :ntpfa)
            a = JutulDarcy.discretized_domain_tpfv_flow(domain; kgrad = scheme).discretizations.mass_flow.kgrad
            b = JutulDarcy.discretized_domain_tpfv_flow(equivalent; kgrad = scheme).discretizations.mass_flow.kgrad
            for pressure in (affine, 20.0 .+ sin.(collect(1:nc)))
                qa = [Jutul.NFVM.evaluate_flux(pressure, disc, 1) for disc in a]
                qb = [Jutul.NFVM.evaluate_flux(pressure, disc, 1) for disc in b]
                @test qa ≈ qb atol = 1.0e-12
                if !heterogeneous && !fault && pressure === affine
                    exact = [geometry.areas[f]*dot(geometry.normals[:, f], [0.2, 0.03, 0.07]) for f in faces]
                    @test qa[faces] ≈ exact atol = 1.0e-12
                end
            end
        end
    end
end

@testset "NFVM zero net-to-gross and explicit connectors" begin
    cartesian = CartesianMesh((5, 5), (5.0, 5.0))
    mesh = UnstructuredMesh(cartesian)
    for i in eachindex(mesh.node_points)
        x, y = mesh.node_points[i]
        mesh.node_points[i] = (x + 0.4*y, y)
    end
    nc = number_of_cells(mesh)
    domain = reservoir_domain(mesh; permeability = 1.0)
    center = cell_index(cartesian, (3, 3))
    ntg = ones(nc)
    ntg[center] = 0.0
    domain[:net_to_gross, Cells()] = ntg
    pressure = fill(10.0, nc)
    pressure[center] = 20.0
    target = first(mesh.faces.cells_to_faces[center])
    for scheme in (:avgmpfa, :wavgmpfa, :ntpfa), override in (false, true)
        modified = deepcopy(domain)
        if override
            values = fill(NaN, number_of_faces(mesh))
            values[target] = 2.0
            modified[:transmissibility_override, Faces()] = values
        end
        discs = JutulDarcy.discretized_domain_tpfv_flow(modified; kgrad = scheme).discretizations.mass_flow.kgrad
        for (face, disc) in enumerate(discs)
            l, r = Jutul.cell_pair(disc)
            expected = 0.0
            if override && face == target
                expected = 2.0*(pressure[r] - pressure[l])
            end
            @test Jutul.NFVM.evaluate_flux(pressure, disc, 1) ≈ expected atol = 1.0e-12
            if l != center && r != center
                @test !(center in Jutul.discretization_stencil(disc, Cells()))
            end
        end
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
    model = reservoir_model(setup_reservoir_model(
        reservoir_domain(CartesianMesh((2, 2))), SinglePhaseSystem()))
    for scheme in (:ntpfa, :nmpfa)
        disc = NFVM.NFVMNonLinearDiscretization(left, right; scheme = scheme)
        function flux(density)
            state = (Pressure = fill(1.0e5, 4), PhaseMassDensities = density,
                AdjustedCellDepths = fill(depth, 4))
            return only(JutulDarcy.darcy_permeability_potential_differences(
                1, state, model, nothing, disc, nothing))
        end
        @test flux(density) ≈ 0.0 atol = 1.0e-9
        @test ForwardDiff.gradient(flux, density) ≈ zeros(1, 4) atol = 1.0e-9
    end
end

@testset "NFVM gravity reference invariance" begin
    NFVM = Jutul.NFVM
    left = NFVM.NFVMLinearDiscretization(1, 2, -3.0e-12, 1.0e-12, [(3, 2.0e-12)])
    right = NFVM.NFVMLinearDiscretization(1, 2, -1.0e-12, 4.0e-12, [(4, -3.0e-12)])
    pressure = [1.0e7 1.0005e7 1.0003e7 1.0007e7;
                1.01e7 1.0108e7 1.0101e7 1.0105e7]
    density = [1000.0 800.0 900.0 850.0; 100.0 80.0 90.0 85.0]
    depths = [-10.0, -8.0, -7.0, -6.0]
    system = ImmiscibleSystem((AqueousPhase(), LiquidPhase()))
    model = reservoir_model(setup_reservoir_model(
        reservoir_domain(CartesianMesh((2, 2))), system))
    for disc in (
            NFVM.merge_to_avgmpfa(left, right),
            NFVM.NFVMNonLinearDiscretization(left, right; scheme = :ntpfa),
            NFVM.NFVMNonLinearDiscretization(left, right; scheme = :nmpfa),
        )
        function flux(values, shift)
            rho = reshape(values, size(density))
            z = depths .+ shift
            state = (Pressure = vec(pressure[1, :]),
                CapillaryPressure = reshape(pressure[2, :] - pressure[1, :], 1, :),
                PhaseMassDensities = rho, AdjustedCellDepths = z)
            return collect(JutulDarcy.darcy_permeability_potential_differences(
                1, state, model, nothing, disc, nothing, 1:2))
        end
        reference = flux(vec(density), 0.0)
        jacobian = ForwardDiff.jacobian(rho -> flux(rho, 0.0), vec(density))
        @test all(isfinite, jacobian)
        for shift in (-100.0, -1000.0, -10000.0)
            @test flux(vec(density), shift) ≈ reference rtol = 1.0e-10 atol = 1.0e-17
            @test ForwardDiff.jacobian(rho -> flux(rho, shift), vec(density)) ≈ jacobian rtol = 1.0e-9 atol = 1.0e-17
        end
    end
end

@testset "NFVM two-point fallback preserves multiphase gravity" begin
    case = setup_case_from_data_file(
        GeoEnergyIO.test_input_file_path("SPE1", "SPE1.DATA"); skip_wells = true)
    model = reservoir_model(case.model)
    density = [1000.0 1000.0; 800.0 800.0; 100.0 1.0]
    depth = [-10.0, -8.0]
    pressure = [1.0e7, 1.0e7 + 100.0*JutulDarcy.gravity_constant*2]
    linear = Jutul.NFVM.NFVMLinearDiscretization(1.0e-12; left = 1, right = 2)
    tpfa = Jutul.TPFA(1, 2, 1)
    for saturation in ([0.1 0.2; 0.4 0.8; 0.5 0.0],
            [0.1 0.2; 0.9 0.8; 0.0 0.0]), has_pc in (false, true)
        state = (Pressure = pressure, PhaseMassDensities = density,
            Saturations = saturation, AdjustedCellDepths = depth,
            Transmissibilities = [1.0e-12],
            TwoPointGravityDifference = [JutulDarcy.gravity_constant*(depth[1] - depth[2])])
        if has_pc
            state = merge(state, (CapillaryPressure = [1000.0 2000.0; 200.0 500.0],))
        end
        flux(s, disc) = collect(JutulDarcy.darcy_permeability_potential_differences(
            1, s, model, nothing, disc, nothing))
        reference = flux(state, tpfa)
        density_jacobian = ForwardDiff.jacobian(vec(density)) do rho
            return flux(merge(state, (PhaseMassDensities = reshape(rho, size(density)),)), tpfa)
        end
        saturation_jacobian = ForwardDiff.jacobian(vec(saturation)) do s
            return flux(merge(state, (Saturations = reshape(s, size(saturation)),)), tpfa)
        end
        for disc in (linear,
                Jutul.NFVM.NFVMNonLinearDiscretization(linear, linear; scheme = :ntpfa),
                Jutul.NFVM.NFVMNonLinearDiscretization(linear, linear; scheme = :nmpfa))
            @test flux(state, disc) ≈ reference rtol = 1.0e-10 atol = 1.0e-18
            @test ForwardDiff.jacobian(rho -> flux(merge(state,
                (PhaseMassDensities = reshape(rho, size(density)),)), disc), vec(density)) ≈ density_jacobian
            @test ForwardDiff.jacobian(s -> flux(merge(state,
                (Saturations = reshape(s, size(saturation)),)), disc), vec(saturation)) ≈ saturation_jacobian
        end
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
    for scheme in (:avgmpfa, :wavgmpfa, :ntpfa)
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
    for kgrad in [:tpfa, :tpfa_test, :avgmpfa, :wavgmpfa, :ntpfa]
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
    for scheme in (:avgmpfa, :wavgmpfa, :ntpfa)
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
    for scheme in (:avgmpfa, :wavgmpfa, :ntpfa)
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

@testset "NFVM exact flux across a net-to-gross jump" begin
    cartesian = CartesianMesh((8, 6, 4), (8.0, 6.0, 4.0))
    mesh = UnstructuredMesh(cartesian)
    for i in eachindex(mesh.node_points)
        x, y, z = mesh.node_points[i]
        mesh.node_points[i] = (x + 0.4*y, y, z)
    end
    nc = number_of_cells(mesh)
    geometry = tpfv_geometry(mesh)
    ntg = [ifelse(cell_ijk(cartesian, c)[1] > 4, 0.7, 0.01) for c in 1:nc]
    domain = reservoir_domain(mesh; permeability = repeat([2.0, 1.0, 0.1], 1, nc))
    domain[:net_to_gross, Cells()] = ntg
    normal = normalize([1.0, -0.4, 0.0])
    tangent_gradient = 0.3 .* normalize([0.4, 1.0, 0.0]) + [0.0, 0.0, 0.2]
    normal_flux = 0.17
    effective = [Diagonal([2*m, m, 0.1]) for m in ntg]
    gradients = [tangent_gradient + normal .* (
        (normal_flux - dot(normal, K*tangent_gradient))/dot(normal, K*normal)) for K in effective]
    # Pressure is continuous and the normal flux is constant at the interface.
    pressure = [1000.0 + dot(gradients[c], geometry.cell_centroids[:, c] - [4.0, 0.0, 0.0]) for c in 1:nc]
    interior(cell) = all(1 < i < n for (i, n) in zip(cell_ijk(cartesian, cell), (8, 6, 4)))
    faces = [f for (f, (l, r)) in enumerate(mesh.faces.neighbors) if interior(l) && interior(r)]
    for scheme in (:avgmpfa, :wavgmpfa, :ntpfa)
        discs = JutulDarcy.discretized_domain_tpfv_flow(domain; kgrad = scheme).discretizations.mass_flow.kgrad
        for f in faces
            left, _ = mesh.faces.neighbors[f]
            expected = geometry.areas[f]*dot(geometry.normals[:, f], effective[left]*gradients[left])
            @test Jutul.NFVM.evaluate_flux(pressure, discs[f], 1) ≈ expected atol = 1.0e-12
        end
    end
end

@testset "Cartesian net-to-gross uses one symmetric cell tensor" begin
    cartesian = CartesianMesh((6, 6, 4), (6.0, 6.0, 4.0))
    mesh = UnstructuredMesh(cartesian)
    for i in eachindex(mesh.node_points)
        x, y, z = mesh.node_points[i]
        mesh.node_points[i] = (x, y, z + 0.05*x + 0.03*y)
    end
    nc = number_of_cells(mesh)
    geometry = tpfv_geometry(mesh)
    raw = Diagonal([1.0, 2.0, 0.001])
    m = 0.1
    effective = Diagonal([m, 2*m, 0.001])
    domain = reservoir_domain(mesh; permeability = repeat(diag(raw), 1, nc))
    original = copy(domain[:permeability])
    @test JutulDarcy.net_to_gross_permeability(domain) === domain[:permeability]
    domain[:net_to_gross, Cells()] = fill(m, nc)
    equivalent = reservoir_domain(mesh; permeability = repeat(diag(effective), 1, nc))
    @test domain[:permeability] == original
    @test reservoir_transmissibility(domain; version = :xyz) ≈ reservoir_transmissibility(equivalent; version = :xyz)
    @test JutulDarcy.net_to_gross_permeability(domain) ≈ equivalent[:permeability]
    # This affine flux must represent the same SPD tensor on every face,
    # including the tilted top/bottom faces with nonzero horizontal normals.
    gradient = [1.0, 0.3, 0.7]
    pressure = 10.0 .+ vec(gradient'*geometry.cell_centroids)
    interior(c) = all(1 < i < n for (i, n) in zip(cell_ijk(cartesian, c), (6, 6, 4)))
    faces = [f for (f, (l, r)) in enumerate(mesh.faces.neighbors) if interior(l) && interior(r)]
    @test !isempty(faces)
    for scheme in (:avgmpfa, :wavgmpfa, :ntpfa)
        discs = JutulDarcy.discretized_domain_tpfv_flow(domain; kgrad = scheme).discretizations.mass_flow.kgrad
        for f in faces
            expected = geometry.areas[f]*dot(geometry.normals[:, f], effective*gradient)
            @test Jutul.NFVM.evaluate_flux(pressure, discs[f], 1) ≈ expected atol = 1.0e-12
        end
    end
    # IJK retains the net-thickness convention used by deck transmissibilities.
    ijk_original = reservoir_transmissibility(equivalent; version = :ijk, apply_net_to_gross = false)
    equivalent[:net_to_gross, Cells()] = fill(m, nc)
    mask = JutulDarcy.reservoir_vertical_faces(equivalent)
    @test reservoir_transmissibility(equivalent; version = :ijk) ≈ ijk_original .* ifelse.(mask, m, 1.0)
end

@testset "Net-to-gross full tensors preserve symmetry, types and AD" begin
    mesh = CartesianMesh((2, 2, 2))
    nc = number_of_cells(mesh)
    for T in (Float32, Float64)
        packed = T[4.0, 0.5, 0.4, 3.0, 0.2, 2.0]
        domain = reservoir_domain(mesh; permeability = repeat(packed, 1, nc))
        domain[:permeability, Cells()] = repeat(packed, 1, nc)
        domain[:net_to_gross, Cells()] = fill(T(0.2), nc)
        result = JutulDarcy.net_to_gross_permeability(domain)
        @test eltype(result) == T
        S = Diagonal(T[sqrt(0.2), sqrt(0.2), 1.0])
        expected = S*Jutul.expand_perm(packed, Val(3))*S
        actual = Matrix(Jutul.expand_perm(result[:, 1], Val(3)))
        @test actual ≈ expected
        @test issymmetric(actual) && isposdef(actual)
    end
    domain = reservoir_domain(mesh; permeability = repeat([4.0, 0.5, 0.4, 3.0, 0.2, 2.0], 1, nc))
    function conductivity_sum(m)
        domain[:net_to_gross, Cells()] = fill(m, nc)
        return sum(JutulDarcy.net_to_gross_permeability(domain)[:, 1])
    end
    @test ForwardDiff.derivative(conductivity_sum, 0.2) ≈ 7.5 + 0.3/sqrt(0.2)
    scalar = reservoir_domain(mesh; permeability = 4.0)
    scalar[:net_to_gross, Cells()] = fill(0.2, nc)
    @test JutulDarcy.net_to_gross_permeability(scalar) ≈ repeat([0.8, 0.8, 4.0], 1, nc)
end
