# SLAB uses the Antoine equation for saturation pressures
# it also uses the derivative of the saturation pressure curve
# for various numerical routines

struct Antoine{F <: AbstractFloat}
    A::F
    B::F
    C::F
end

function psat(T, antoine::Antoine)
    # calculates the saturation vapor pressure of water at temperature T
    # using the Antoine equation
    A = antoine.A
    B = antoine.B
    C = antoine.C
    return exp(A - B/(T + C))
end

function ∂psat_∂T(T, antoine::Antoine)
    # calculates the derivative of the saturation vapor pressure of water
    # with respect to temperature at temperature T using the Antoine equation
    B = antoine.B
    C = antoine.C
    return psat(T, antoine) * B / (T + C)^2
end

function inv_psat(p, antoine::Antoine)
    # calculates the temperature at which the saturation vapor pressure
    # is equal to p using the inverse of the Antoine equation
    A = antoine.A
    B = antoine.B
    C = antoine.C
    return B / (A - log(p)) - C
end