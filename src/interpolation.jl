import Jutul: first_lower, interval_weight, linear_interp

@inline function bin_interval(t, x)
    ix = Jutul.first_lower(t, x)
    w = interval_weight(t, x, ix)
    return (w, ix)
end

# Viscosity and shrinkage are strictly positive. Outside the table a
# falling linear extrapolation can cross zero, particularly for a gas
# injector beyond the last saturated oil row. Continue the reciprocal
# along its tangent instead. For endpoint y and linear increment d < 0,
# y/(1 - d/y) has the same value and first derivative at the endpoint.
@inline function pvt_extrapolate(y, d)
    return value(d) < 0 ? y/(one(d) - d/y) : y + d
end

@inline function pvt_line(x, y, point)
    length(x) == 1 && return only(y) + zero(point)
    if value(point) < first(x)
        slope = (y[2] - y[1])/(x[2] - x[1])
        return pvt_extrapolate(first(y), slope*(point - first(x)))
    elseif value(point) > last(x)
        slope = (y[end] - y[end-1])/(x[end] - x[end-1])
        return pvt_extrapolate(last(y), slope*(point - last(x)))
    end
    return linear_interp(x, y, point)
end

@inline function interp_pvt(pvto, p, v, F_tab = pvto.shrinkage; cap = false)
    P, R, SP, pos = pvt_table_vectors(pvto)
    if cap
        v_max = linear_interp(SP, R, p)
        v = min(v_max, v)
    end
    w, ix = bin_interval(R, v)
    # We now know what lines (for given v) bound the point
    # Get the positions of those lines in the linear array
    ix_start = @inbounds pos[ix]
    ix_middle = @inbounds pos[ix+1]
    ix_end = @inbounds pos[ix+2]
    lower = ix_start:(ix_middle-1)
    upper = ix_middle:(ix_end-1)

    P_l = @inbounds view(P, lower)
    P_u = @inbounds view(P, upper)
    # Width of interval in saturation table
    @inbounds Δp = SP[ix+1] - SP[ix]

    p_u = p + (one(w)-w)*Δp
    p_l = p - w*Δp

    F_u = @inbounds view(F_tab, upper)
    F_l = @inbounds view(F_tab, lower)

    f_l = pvt_line(P_l, F_l, p_l)
    f_u = pvt_line(P_u, F_u, p_u)
    if value(w) < 0
        return pvt_extrapolate(f_l, w*(f_u - f_l))
    elseif value(w) > 1
        return pvt_extrapolate(f_u, (w - one(w))*(f_u - f_l))
    end
    return f_l*(one(w)-w) + w*f_u
end
