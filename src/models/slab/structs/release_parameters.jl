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
    return Source{T}(bse, qs, tsd, wms, cps, cpsl, rhosl, ts, tbp, dhe, dhe0, antoine)
end

Base.@kwdef struct AmbientConstants{T<:AbstractFloat}
    rr::T  = 8.31431   # R_g gas constant
    pa::T  = 101325.   # P_a atmospheric pressure
    wma::T = 0.02896   # M_a molar mass dry air
    wmw::T = 0.01802   # M_w molar mass water
    cpa::T = 1005.87   # C_{pa} specific heat capacity of dry air
    cpwv::T = 1846.0   # C_{pwv} specific heat capacity of water vapour
    cpwl::T = 4178.0   # C_{pwl} specific heat capacity of liquid water
    rhowl::T = 1000.0  # ρ_{wl} density of liquid water
    tref::T = 298.2    # reference temperature for the enthalpy of vapourization
    dhw::T = 2441000.0 # ΔH_{wv} enthalpy of vapourization of water
    A::T = 15.08       # Antoine coefficient water
    B::T = 5514.0      # Antoine coefficient water
    C::T = 0.0         # Antoine coefficient water
end

struct Air{T<:AbstractFloat}
    wmae::T  # M_{ae} molar mass of air
    wma::T   # M_a molar mass dry air
    wmw::T   # M_w molar mass water
    cmwa::T  # m_{wa} mass fraction water in ambient air
    cpaa::T  # C_{paa} specific heat capacity of ambient air
    cpa::T   # C_{pa} specific heat capacity of dry air
    cpwv::T  # C_{pwv} specific heat capacity of water vapour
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

function Air(cmwa::T,ta::T,wp::WindProfile{T}) where {T<:AbstractFloat}
    consts = AmbientConstants{T}()
    cmdaa = 1-cmwa
    cpaa = cmdaa*consts.cpa + cmwa*consts.cpwv
    wmae = consts.wma*consts.wmw/(consts.wmw+(consts.wma-consts.wmw)*cmwa)
    rhoa = wmae*consts.pa/(consts.rr*ta)
    dhw0 = consts.dhw + consts.tref*(consts.cpwl-consts.cpwv)
    antoine = Antoine{T}(consts.A,consts.B,consts.C)
    return Air{T}(wmae,consts.wma,consts.wmw,cmwa,cpaa,consts.cpa,consts.cpwv,consts.cpwl,rhoa,consts.rhowl,ta,consts.tref,consts.dhw,dhw0,antoine,wp)
end

Base.@kwdef struct ModelParameters{T<:AbstractFloat}
    rr::T   = 8.31431 # gas constant
    grav::T = 9.80665 # gravitation acceleration
    alfg::T = 0.25
end

struct ReleaseParameters{T}
    source::Source{T}
    ambient_air::Air{T}
    model_params::ModelParameters{T}
end

ReleaseParameters(s::Source{T},a::Air{T}) where {T} = ReleaseParameters(s,a,ModelParameters{T}())