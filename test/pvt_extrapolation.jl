using Test, JutulDarcy, ForwardDiff

@testset "Positive black-oil extrapolation ($T)" for T in (Float32, Float64)
    jd = JutulDarcy
    x = T[1, 2, 3]
    y = T[2, 4, 3]
    line(q) = jd.pvt_line(x, y, q)
    @test line(T(1.5)) === T(3)
    @test line(T(2.5)) === T(3.5)
    @test line(T(-1)) ≈ T(2/3)
    @test line(T(9)) ≈ T(1)
    @test jd.pvt_line(x, reverse(y), T(8)) ≈ T(2/6)
    @test jd.pvt_line(x, x, T(8)) == T(8)
    @test jd.pvt_line(T[1], T[4], T(100)) === T(4)
    for (edge, side, slope) in ((1, -1, 2), (3, 1, -1))
        outside = side == -1 ? prevfloat(T(edge)) : nextfloat(T(edge))
        @test ForwardDiff.derivative(line, outside) ≈ T(slope)
        @test ForwardDiff.derivative(line, T(edge)) ≈ T(slope)
    end

    # Along the bubble-point curve both inner lookups are at the
    # first pressure on their respective rows. The outer interpolation
    # would give negative oil properties if extended linearly to Rs = 80.
    oil = jd.PVTOTable([1, 3, 5], T[10, 20], T[100, 200, 150, 250], T[100, 150],
        T[0.9, 1.0, 0.6, 0.7], T[3, 4, 2, 3])
    saturated(rs) = jd.interp_pvt(oil, T(50) + 5rs, rs, oil.viscosity)
    @test saturated(T(15)) ≈ T(2.5)
    @test saturated(T(80)) ≈ T(0.5)
    @test jd.interp_pvt(oil, T(450), T(80)) ≈ T(0.15)
    @test ForwardDiff.derivative(saturated, T(80)) ≈ T(-0.1/16)
    @test ForwardDiff.derivative(saturated, nextfloat(T(20))) ≈ T(-0.1)

    # Gas tables use pressure as the outer coordinate. Include a
    # singleton row and an extrapolation on both axes.
    gas = jd.PVTGTable([1, 2, 4], T[100, 200], T[1, 0, 2], T[1, 2],
        T[10, 20, 18], T[4, 1, 2])
    @test jd.interp_pvt(gas, T(1.5), T(150), gas.viscosity) ≈ T(3)
    @test jd.interp_pvt(gas, T(-10), T(800), gas.viscosity) > 0
    @test jd.interp_pvt(gas, T(3), T(-500)) > 0
end
