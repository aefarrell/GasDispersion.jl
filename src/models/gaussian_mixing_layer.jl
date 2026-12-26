# for dispatch
struct GaussianMixingLayer <: PlumeModel end

# mixing layer vertical term -- method of images
struct SimpleMixingLayer{N<:Integer,F<:Number} <: GaussianVerticalTerm
    nterms::N
    rtol::F
    mixing_height::F
end

# Suppose after n terms Fz = Sn + Rn
# Sn = Σ₀ⁿ Tₖ,  the sum of the first n terms
# Rn = Σₙ₊₁ Tₖ, the remainder
# where Tₖ = g(Hₖ₁) + g(Hₖ₂) + g(Hₖ₃) + g(Hₖ₄)
# Tₖ₊₁ ≤ q*Tₖ where q = g(Hₙ₁ + H)/g(Hₙ₁)
# Rn ≤ Σₙ₊₁ qᵏ⁻ⁿ Tₙ = Tₙ q/(1-q)
function vertical_term(z, h, σz, ml::SimpleMixingLayer) 
    @inline g(x) = exp(-(1/2)*(x/σz)^2)
    @inline bound(x) = -exp(-2Hₘₓ*(x+Hₘₓ)/σz^2)/expm1(-2Hₘₓ*(x+Hₘₓ)/σz^2)
    Fz = g(z-h) + g(z+h)
    Hₘₓ = ml.mixing_height
    for i=1:ml.nterms
        H₁ = 2*i*Hₘₓ - z - h
        H₂ = 2*i*Hₘₓ - z + h
        H₃ = 2*i*Hₘₓ + z - h
        H₄ = 2*i*Hₘₓ + z + h
        next_term = g(H₁) + g(H₂) + g(H₃) + g(H₄)
        Fz += next_term
        if next_term*bound(H₁) < ml.rtol*Fz
            break
        end
    end
    return Fz/(√(2π)*σz)
end

# mixing layer vertical term -- periodic
struct PeriodicMixingLayer{N<:Integer,F<:Number} <: GaussianVerticalTerm
    nterms::N
    rtol::F
    mixing_height::F
end

# Suppose after n terms Fz = Sn + Rn
# Sn = Σ₀ⁿ Tₖ,  the sum of the first n terms
# Rn = Σₙ₊₁ Tₖ, the remainder
# where Tₖ = cos(nπz/Hₘₓ)*cos(nπh/Hₘₓ)*exp(-(1/2)(nπσz/Hₘₓ)^2)
# |Tₖ| ≤ exp(-(1/2)*(nπσz/Hₘₓ)^2)
# |Tₖ₊₁| / |Tₖ| ≤ exp(-(1/2)*(2k+1)*(nπσz/Hₘₓ)^2)
# |Rn| ≤ exp(-cn^2)/(1 - exp(-c(2n+1))) where c = (πσz/Hₘₓ)^2
function vertical_term(z, h, σz, ml::PeriodicMixingLayer) 
    Fz = one(z)
    Hₘₓ = ml.mixing_height
    a, b, c = (π*z/Hₘₓ), (π*h/Hₘₓ), (π*σz/Hₘₓ)^2/2
    @inline bound(k) = -exp(-c*(k+1)^2)/expm1(-c*(2k+3))
    for n=1:ml.nterms
        next_term = cos(n*a)*cos(n*b)*exp(-c*n^2)
        Fz += next_term
        if bound(n) < ml.rtol*Fz
            @show bound(n) ml.rtol*Fz Fz
            break
        end
    end
    return (2Fz - 1)/Hₘₓ
end

@doc doc"""
    plume(::Scenario, ::GaussianMixingLayer[, ::EquationSet]; kwargs...)

Returns the solution to a Gaussian plume dispersion model with a simple reflective mixing layer.

```math
c(x, y, z) = \frac{m_i}{u} \frac{1}{ \sqrt{2\pi} \sigma_y} \exp\left(-\frac{1}{2}\left(\frac{y}{\sigma_y}\right)^2\right) F_z
```

where $ F\_z $ is the vertical dispersion term, a function of the mixing height $ h\_m $, and other symbols are as defined for a Gaussian
plume model.

There are two methods for the mixing layer:
- `:simplemixinglayer` uses a simple method of images, a series of reflections off of the mixing height
- `:periodicmixinglayer` uses a Fourier series solution, this converges very slowly unless $ \sigma\_z \approx h\_m $

# Keyword Arguments
- `h_min=1.0`:  Minimum height for windspeed calculations.
- `method=:simplemixinglayer`: The method used for the mixing layer.
- `n_terms=10`: Number terms in the series calculation of $ F_z $.
- `rtol=√eps` : The relative tolerance for the series calculation of $ F_z $.
- `mixing_limit=10_000.0`: Limit for the mixing height, in meters. Mixing heights above this are treated as infinite.

# References
+ AIChE/CCPS. 1999. *Guidelines for Consequence Analysis of Chemical Releases*. New York: American Institute of Chemical Engineers
+ US EPA. 1995. *User's Guide for the Industrial Source Complex (ISC3) Dispersion Models EPA-454/B-95-003b, vol 2*. Research Triangle Park, NC: Office of Air Quality Planning and Standards
+ Seinfeld, John H. and Spyros N. Pandis. 2006. *Atmospheric Chemistry and Physics* 2nd Ed. New York: John Wiley and Sons.

"""
function plume(scenario::Scenario, ::GaussianMixingLayer, eqs=DefaultSet; 
               method=:simplemixinglayer, 
               h_min=1.0, 
               n_terms=10,
               rtol=nothing,
               mixing_limit=10_000.0)

    # parameters of the jet
    hᵣ = _release_height(scenario)
    m  = _mass_rate(scenario)
    Q  = _release_flowrate(scenario)
    ρⱼ = _release_density(scenario)

    # jet at ambient conditions
    Tₐ = _atmosphere_temperature(scenario)
    Pₐ = _atmosphere_pressure(scenario)
    hₘ = _mixing_height(scenario, eqs)
    ρₐ = _gas_density(scenario.substance,Tₐ,Pₐ)
    Qᵒ = Q*ρⱼ/ρₐ
    if hᵣ>hₘ
        error("Release height $hᵣ exceeds mixing height $hₘ. This is not supported by the Gaussian mixing layer model.")
    end

    # max concentration
    c_max = m/Qᵒ
    c_max = c_max/ρₐ

    # series tolerance
    if isnothing(rtol)
        rtol = √( eps(m) )
    end

    # mixing layer
    if hₘ > mixing_limit
        # infinite mixing height
        @warn "Mixing height $hₘ exceeds limit $mixing_limit, using infinite mixing height."
        ml = SimpleVerticalTerm()
    elseif method == :simplemixinglayer
        ml = SimpleMixingLayer(n_terms, rtol, hₘ)
    elseif method == :periodicmixinglayer
        ml = PeriodicMixingLayer(n_terms, rtol, hₘ)
    else
        error("Unknown mixing layer method: $method")
    end

    # domain
    dom = ProblemDomain(0.0, Inf, -Inf, Inf, 0.0, hₘ)

    return GaussianPlumeSolution(
    scenario,                               # scenario::Scenario
    :simplemixinglayer,                     # model::Symbol
    m,                                      # mass emission rate
    c_max,                                  # max_concentration
    ρₐ,                                     # mass concentration to vol concentration
    windspeed(scenario,max(hᵣ,h_min),eqs),  # windspeed
    hᵣ,                                     # effective_stack_height::Number
    SimpleCrossTerm(),
    ml,
    NoPlumeRise(),                          # plume rise model
    eqs,                                    # equation set 
    dom)                                    # problem domain
end

@doc doc"""
    plume(::Scenario{Substance,VerticalJet,Atmosphere}, ::GaussianMixingLayer[, ::EquationSet]; kwargs...)

Returns the solution to a Gaussian plume dispersion model with a simple reflective mixing layer.

```math
c(x, y, z) = \frac{m_i}{u} \frac{1}{ \sqrt{2\pi} \sigma_y} \exp\left(-\frac{1}{2}\left(\frac{y}{\sigma_y}\right)^2\right) F_z
```
where $ F\_z $ is the vertical dispersion term, a function of the mixing height $ h\_m $, and other symbols are as defined for a Gaussian
plume model.

There are two methods for the mixing layer:
- `:simplemixinglayer` uses a simple method of images, a series of reflections off of the mixing height
- `:periodicmixinglayer` uses a Fourier series solution, this converges very slowly unless $ \sigma\_z \approx h\_m $

# Keyword Arguments
- `downwash::Bool=false`: Include stack-downwash effects if true.
- `plumerise::Bool=true`: Include plume-rise effects using Briggs' model if true.
- `h_min=1.0`: Minimum height, in meters, for windspeed calculations.
- `method=:simplemixinglayer`: The method used for the mixing layer.
- `n_terms=10`: Number terms in the series calculation of $ F_z $.
- `rtol=√eps` : The relative tolerance for the series calculation of $ F_z $.
- `mixing_limit=10_000.0`: Limit for the mixing height, in meters. Mixing heights above this are treated as infinite.

# References
- AIChE/CCPS. 1999. *Guidelines for Consequence Analysis of Chemical Releases*. New York: American Institute of Chemical Engineers
- Briggs, Gary A. 1969. *Plume Rise* Oak Ridge: U.S. Atomic Energy Commission
- US EPA. 1995. *User's Guide for the Industrial Source Complex (ISC3) Dispersion Models EPA-454/B-95-003b, vol 2*. Research Triangle Park, NC: Office of Air Quality Planning and Standards
- Seinfeld, John H. and Spyros N. Pandis. 2006. *Atmospheric Chemistry and Physics* 2nd Ed. New York: John Wiley and Sons.

"""
function plume(scenario::Scenario{<:AbstractSubstance,<:VerticalJet,<:Atmosphere}, 
               ::GaussianMixingLayer, eqs=DefaultSet; 
               downwash::Bool=false, plumerise::Bool=true,
               method=:simplemixinglayer,
               h_min=1.0, 
               n_terms=10,
               rtol=nothing,
               mixing_limit=10_000.0)  
    # parameters of the jet
    Dⱼ = _release_diameter(scenario)
    uⱼ = _release_velocity(scenario)
    hᵣ = _release_height(scenario)
    m  = _mass_rate(scenario)
    Q  = _release_flowrate(scenario)
    ρⱼ = _release_density(scenario)

    # parameters of the environment
    u = windspeed(scenario,max(hᵣ,h_min),eqs)
    stab = _stability(scenario)
    Γ = _lapse_rate(scenario)
    hₘ = _mixing_height(scenario, eqs)
    if hᵣ>hₘ
        error("Release height $hᵣ exceeds mixing height $hₘ. This is not supported by the Gaussian mixing layer model.")
    end

    # jet at ambient conditions
    Tₐ = _atmosphere_temperature(scenario)
    Pₐ = _atmosphere_pressure(scenario)
    ρₐ = _gas_density(scenario.substance,Tₐ,Pₐ)
    Qᵒ = Q*ρⱼ/ρₐ

    # max concentration
    c_max = m/Qᵒ
    c_max = c_max/ρₐ

    # stack-tip downwash check
    if (downwash==true) && (uⱼ < 1.5*u)
        Δh_dw = 2*Dⱼ*( (uⱼ/u) - 1.5 )
    else
        Δh_dw = 0.0
    end

    hᵣ = hᵣ + Δh_dw

    # plume rise
    if plumerise == true
        Tᵣ = _release_temperature(scenario)
        plume = plume_rise(Dⱼ,uⱼ,Tᵣ,u,Tₐ,Γ,stab)
        if plume.final_rise > hₘ-hᵣ
            @warn "Plume rise $(plume.final_rise) exceeds mixing height $hₘ, plume rise is limited to the mixing height."
            plume = _new_plume_rise(plume, hₘ)
        end
    else
        plume = NoPlumeRise()
    end

    # series tolerance
    if isnothing(rtol)
        rtol = √( eps(m) )
    end

    # mixing layer
    if hₘ > mixing_limit
        # infinite mixing height
        @warn "Mixing height $hₘ exceeds limit $mixing_limit, using infinite mixing height."
        ml = SimpleVerticalTerm()
    elseif method == :simplemixinglayer
        ml = SimpleMixingLayer(n_terms, rtol, hₘ)
    elseif method == :periodicmixinglayer
        ml = PeriodicMixingLayer(n_terms, rtol, hₘ)
    else
        error("Unknown mixing layer method: $method")
    end

    # domain
    dom = ProblemDomain(0.0, Inf, -Inf, Inf, 0.0, hₘ)

    return GaussianPlumeSolution(
    scenario, #scenario::Scenario
    :simplemixinglayer, #model::Symbol
    m,     #mass emission rate
    c_max, #max concentration
    ρₐ,    #mass to vol, at ambient conditions
    u,     #windspeed
    hᵣ,    #effective_stack_height::Number
    SimpleCrossTerm(),
    ml,
    plume, #plume rise model
    eqs,   #equation set 
    dom)   #problem domain
end
