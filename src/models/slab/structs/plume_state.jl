# the vapour/liquid phase of the plume
# there are two: the released substance and water
abstract type VLEPhase end
struct AllVapour <: VLEPhase end
struct TwoPhase <: VLEPhase end

struct MixturePhase{R,W}
    release::R
    water::W
end

# whether the plume is lofted or grounded
abstract type GroundContact end
struct Lofted <: GroundContact end
struct Grounded <: GroundContact end

# whether the plume is denser than air or not
abstract type PlumeDensity end
struct DensePlume <: PlumeDensity end
struct LightPlume <: PlumeDensity end

struct IntegratedStep{T}
# the integrated state variables defined in section 2.4 of the SLAB User's Guide
    r::T    # R = ρUBh
    bbv::T  # plume half-width B
    bv::T   # plume half-width parameter b
    g::T    # G = RVg (I think)
    gw::T   # ¯\_(ツ)_/¯
    zc::T   # centerline height
    qint::T # ¯\_(ツ)_/¯
    sft::T  # Fₜ = ∫fₜdx
    sfu::T  # Fᵤ = ∫fᵤdx
    sfy::T  # Fy = ∫fydx
    sfz::T  # Fz = ∫fzdx
end

struct ThermodynamicState{T}
# the plume variables that are calculated by the thermo subroutine
    cm::T     # mass fraction of the released species in the plume
    cv::T     # volume fraction of the released species in the plume
    cmw::T    # mass fraction of water in the plume
    cmda::T   # mass fraction of dry air in the plume
    cmwv::T   # mass fraction of water vapor in the plume
    cmwd::T   # mass fraction of water in the plume
    cmev::T   # mass fraction of evaporated species in the plume
    cmed::T   # 
    cp::T     # specific heat capacity of the plume
    t::T      # temperature of the plume
    rho::T    # density of the plume
    transported_energy::T # 
end

struct EvalState{T}
# the plume variables that are calculated by the eval subroutine
    u::T    # downwind velocity
    uab::T  # windspeed averaged over the height of the plume
    b::T    # width parameter b
    bb::T   # half-width, B
    beta::T # parameter β
    h::T    # vertical thickness
    zc::T   # centerline elevation
    vg::T   # gravity driven velocity in the crosswind direction
    wc::T   # vertical velicty
    htp::T  # the top of the plume
    gravity_flow::Bool
end

struct PlumeState{P,G,D,I,T,E}
    phase::P
    grounded::G
    dense::D
    integrated::I
    thermo::T
    eval::E
end