using Jutul, LinearAlgebra
import JutulDarcy: ForwardDiff, reservoir_transmissibility

@testset "NFVM phase fluxes match two-point limits" begin
    case = setup_case_from_data_file(JutulDarcy.GeoEnergyIO.test_input_file_path("SPE1", "SPE1.DATA"); skip_wells = true)
    model = reservoir_model(case.model)
    linear = Jutul.NFVM.NFVMLinearDiscretization(1.0e-12; left = 1, right = 2)
    nonlinear = Jutul.NFVM.NFVMNonLinearDiscretization(linear, linear; scheme = :ntpfa)
    tpfa = TPFA(1, 2, 1)
    flux(state, disc) = collect(JutulDarcy.darcy_permeability_potential_differences(1, state, model, nothing, disc, nothing))
    for saturation in ([0.1 0.2; 0.4 0.8; 0.5 0.0], [0.1 0.2; 0.9 0.8; 0.0 0.0]), capillary in (false, true)
        state = (Pressure = [1.0e7, 1.0001e7], Saturations = saturation,
            PhaseMassDensities = [1000.0 1000.0; 800.0 800.0; 100.0 1.0],
            AdjustedCellDepths = [-10.0, -8.0], Transmissibilities = [1.0e-12],
            TwoPointGravityDifference = [-2*JutulDarcy.gravity_constant])
        if capillary
            state = merge(state, (CapillaryPressure = [1000.0 2000.0; 200.0 500.0],))
        end
        density_flux(rho, disc) = flux(merge(state, (PhaseMassDensities = reshape(rho, 3, 2),)), disc)
        saturation_flux(s, disc) = flux(merge(state, (Saturations = reshape(s, 3, 2),)), disc)
        for disc in (linear, nonlinear)
            @test flux(state, disc) ≈ flux(state, tpfa) atol = 1.0e-18
            @test ForwardDiff.jacobian(rho -> density_flux(rho, disc), vec(state.PhaseMassDensities)) ≈
                ForwardDiff.jacobian(rho -> density_flux(rho, tpfa), vec(state.PhaseMassDensities))
            @test ForwardDiff.jacobian(s -> saturation_flux(s, disc), vec(saturation)) ≈
                ForwardDiff.jacobian(s -> saturation_flux(s, tpfa), vec(saturation))
            shifted = merge(state, (AdjustedCellDepths = state.AdjustedCellDepths .- 10000.0,))
            @test flux(shifted, disc) ≈ flux(state, disc) atol = 1.0e-18
            scaled(m) = flux(merge(state, (PermeabilityMultiplier = fill(m, 2),)), disc)
            @test ForwardDiff.jacobian(m -> scaled(only(m)), [2.0])[:, 1] ≈ flux(state, disc)
        end
    end
    potential = zeros(3, 2)
    state = (Pressure = [1.0e7, 1.0001e7], PhaseMassDensities = ones(3, 2), AdjustedCellDepths = zeros(2))
    JutulDarcy.update_secondary_variable!(potential, JutulDarcy.PhasePotentials(), model, state)
    @test potential == repeat(state.Pressure', 3, 1)
end

@testset "NFVM cell tensors and supplied geometry" begin
    cart = CartesianMesh((6, 6, 4))
    mesh = UnstructuredMesh(cart)
    for i in eachindex(mesh.node_points)
        x, y, z = mesh.node_points[i]
        mesh.node_points[i] = (x, y, z + 0.05*x + 0.03*y)
    end
    nc = number_of_cells(mesh)
    domain = reservoir_domain(mesh; permeability = repeat([1.0, 2.0, 0.001], 1, nc))
    domain[:net_to_gross, Cells()] = fill(0.1, nc)
    original_permeability = copy(domain[:permeability])
    original_trans = reservoir_transmissibility(domain)
    # The reconstruction must use the data-domain locations, not recomputed mesh centers.
    cc = domain[:cell_centroids]
    cc[1, :] .+= 0.01 .* sin.(cc[2, :])
    slope = [1.0, 0.3, 0.7]
    pressure = 10.0 .+ vec(slope'*cc)
    effective = Diagonal([0.1, 0.2, 0.001])
    interior(c) = all(1 < i < n for (i, n) in zip(cell_ijk(cart, c), (6, 6, 4)))
    faces = [f for (f, (l, r)) in enumerate(mesh.faces.neighbors) if interior(l) && interior(r)]
    @test !isempty(faces)
    unchanged = reservoir_transmissibility(domain)
    for scheme in (:avgmpfa, :ntpfa)
        discs = JutulDarcy.discretized_domain_tpfv_flow(domain; kgrad = scheme).discretizations.mass_flow.kgrad
        expected = [domain[:areas][f]*dot(domain[:normals][:, f], effective*slope) for f in faces]
        @test [Jutul.NFVM.evaluate_flux(pressure, discs[f], 1) for f in faces] ≈ expected atol = 1.0e-12
        @test reservoir_transmissibility(domain) == unchanged
        @test domain[:permeability] == original_permeability
        debug = JutulDarcy.discretized_domain_tpfv_flow(domain; kgrad = :test_tpfa)
        @test [d.T_right for d in debug.discretizations.mass_flow.kgrad] == unchanged
    end
    @test original_trans != unchanged
    for T in (Float32, Float64)
        packed = T[4, 0.5, 0.4, 3, 0.2, 2]
        domain[:permeability, Cells()] = repeat(packed, 1, nc)
        domain[:net_to_gross, Cells()] = fill(T(0.2), nc)
        flow = JutulDarcy.nfvm_permeability(domain)
        S = Diagonal(T[sqrt(0.2), sqrt(0.2), 1])
        @test eltype(flow) == T
        @test Matrix(Jutul.expand_perm(flow[:, 1], Val(3))) ≈ S*Jutul.expand_perm(packed, Val(3))*S
    end
    function permeability_sum(m)
        domain[:net_to_gross, Cells()] = fill(m, nc)
        return sum(JutulDarcy.nfvm_permeability(domain)[:, 1])
    end
    @test ForwardDiff.derivative(permeability_sum, 0.2) ≈ 7.5 + 0.3/sqrt(0.2)
end

@testset "NFVM closed faces and prescribed transmissibilities" begin
    mesh = CartesianMesh((3, 3))
    domain = reservoir_domain(mesh; permeability = ones(9))
    domain[:permeability][5] = 0.0
    domain[:transmissibility_multiplier, Faces()] = zeros(number_of_faces(mesh))
    N = domain[:neighbors]
    face = findfirst(f -> 5 in N[:, f], axes(N, 2))
    prescribed = fill(NaN, size(N, 2))
    prescribed[face] = 2.0
    domain[:transmissibility_override, Faces()] = prescribed
    pressure = ones(9)
    pressure[5] = 2.0
    for scheme in (:avgmpfa, :ntpfa)
        discs = JutulDarcy.discretized_domain_tpfv_flow(domain; kgrad = scheme).discretizations.mass_flow.kgrad
        q = [Jutul.NFVM.evaluate_flux(pressure, d, 1) for d in discs]
        l, r = N[:, face]
        @test q[face] == 2*(pressure[r] - pressure[l])
        @test all(iszero, q[setdiff(eachindex(q), [face])])
    end
end
