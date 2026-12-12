struct Source{T<:AbstractFloat}
    bse::T   # B_{se} effective source half-width
    qs::T    # q_s source mass emission rate
    tsd::T   # t_sd time at which the release ends
    wms::T   # M_s molar mass of released species
    cps::T   # C_{ps} specific heat capacity of released species
    cpsl::T  # C_{psl} specific heat capacity of released species in liquid phase
    rhosl::T # ρ_{sl} density of released species in liquid phase
    ts::T    # T_s source temperature
    tbp::T   # T_{bp} boiling point of released species
    dhe::T   # ΔH_{ev} enthalpy of vaporization of released species at the normal boiling temperature
    dhe0::T  # ΔH_{ev0} enthalpy of vaporization of released species at SLAB reference temperature
    antoine::Antoine{T} # Antoine equation parameters for the source species
end

function Source(bse, qs, tsd, wms, cps, cpsl, rhosl, ts, tbp, dhe, antoine::Antoine{T}) where T
    dhe0 = dhe + tbp*(cpsl-cps)
    return Source{T}(T(bse), T(qs), T(tsd), T(wms), T(cps), T(cpsl), T(rhosl), T(ts), T(tbp), T(dhe), T(dhe0), antoine)
end

struct Air{T<:AbstractFloat}
    wmae::T  # M_{ae} molar mass of air
    wma::T   # M_a molar mass dry air
    wmw::T   # M_w molar mass water
    cmwa::T  # m_{wa} mass fraction water in ambient air
    cpaa::T  # C_{paa} specific heat capacity of ambient air
    cpa::T   # C_{pa} specific heat capacity of dry air
    cpwv::T  # C_{pwv} specific heat capacity of water vapor
    cpwl::T  # C_{pwl} specific heat capacity of liquid water
    rhoa::T  # ρ_a density of ambient air
    rhowl::T # ρ_{wl} density of liquid water
    ta::T    # T_a ambient temperature
    tref::T  # reference temperature for the enthalpy of vaporization
    dhw::T   # ΔH_{wv} enthalpy of vaporization of water
    dhw0::T  # ΔH_{wv0} enthalpy of vaporization of water at SLAB reference temperature
    antoine::Antoine{T} # Antoine equation parameters for water
    wind::WindProfile{T} # Wind profile paramters for the location
end

function Air(cmwa::T,pa::T,ta::T,wp::WindProfile{T};wma=0.02896,wmw=0.01802,cpa=1005.87,cpwv=1846.0,cpwl=4178.0,
    rhowl=1000.0,tref=298.2,dhw=2441000.0,A=15.08,B=5514.0,C=0.0) where {T<:AbstractFloat}
    cmdaa = 1-cmwa
    cpaa = cmdaa*cpa + cmwa*cpwv
    wmae = wma*wmw/(wmw+(wma-wmw)*cmwa)
    rhoa = wmae*pa/(rr*ta)
    dhw0 = dhw + tref*(cpwl-cpwv)
    antoine = Antoine(T(A),T(B),T(C))
    return Air{T}(T(wmae),T(wma),T(wmw),T(cmwa),T(cpaa),T(cpa),T(cpwv),T(cpwl),T(rhoa),T(rhowl),T(ta),T(tref),T(dhw),T(dhw0),antoine,wp)
end

Base.@kwdef struct ModelParameters{T<:AbstractFloat}
    alfg::T = 0.25
    grav::T = 9.80665
end

struct ReleaseParameters{T}
    source::Source{T}
    ambient_air::Air{T}
    model_params::ModelParameters{T}
end

ReleaseParameters(s::Source{T},a::Air{T}) where {T} = ReleaseParameters(s,a,ModelParameters{T}())