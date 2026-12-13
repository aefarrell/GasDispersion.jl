### A Pluto.jl notebook ###
# v1.0.4

using Markdown
using InteractiveUtils

# ╔═╡ 14e270f8-3ab8-499f-a7ad-60cc44ea5a2b
# ╠═╡ skip_as_script = true
#=╠═╡
using PlutoUI
  ╠═╡ =#

# ╔═╡ 3c2d24f1-3688-4da2-b59f-94735eb66842
# ╠═╡ skip_as_script = true
#=╠═╡
include("../functions.jl");
  ╠═╡ =#

# ╔═╡ 302d2f4d-5c3e-4393-9a08-775abb86c03a
# ╠═╡ skip_as_script = true
#=╠═╡
include("../structs.jl");
  ╠═╡ =#

# ╔═╡ 7f38c6d2-c4ce-11f1-9d8d-ebbb8a18134b
md"""
This is a re-implementation of the original SLAB `thermo` subroutine. The intention is for it to be more modular, align more closely with the SLAB User's Guide model description in section 2.5, and better document the details of the various numerical routines.
"""

# ╔═╡ db83aeab-e45d-4bc0-93d5-cc0086f93558
# ╠═╡ skip_as_script = true
#=╠═╡
TableOfContents()
  ╠═╡ =#

# ╔═╡ 0f3358c6-99ee-4fd7-8962-5aa211c09960
md"""
# Concentrations

The mass fractions of the different components of the cloud (dry air, water, and the released substance) as well as the mass fractions in the different phases (vapour and liquid in the form of droplets) are calculated in the `thermo` subroutine for one basic reason: the phase partition is a function of temperature and the `thermo` subroutine is where that partition is calculated.

The subroutine calculates an initial set of concentrations and uses this to complete the phase equilibrium calculations, then adjusts the final concentrations as needed.
"""

# ╔═╡ b403b73b-7515-4222-bb09-74b228546eb8
md"""
## Cross-wind averaged mass fractions

The cross-wind averaged mass concentration, ``m``, is the total mass fraction of the released substance within the cloud, averaged over the cloud cross sectional area.

This is given in the SLAB User's Guide as (equation 1a, page 28)
```math
m = \begin{cases} 
          q_s \frac{B_{s} + x}{4B_{s} R} & x \leq B_{s} \\
          \frac{q_{s}}{2R} & x \gt B_{s}
       \end{cases}
```

Where ``q_s`` is the source strength and ``B_{s}`` is the effective source radius.
"""

# ╔═╡ 5bee5899-54ef-4a31-a535-7eafe3408cd7
@inline function total_mass_fraction(downwind_distance,
					curr::IntegratedStep, 
					p::ReleaseParameters)
	Bₛ = p.source.bse
	qₛ = p.source.qs
	R  = curr.r
	x  = downwind_distance
	if x > Bₛ
		return qₛ/(2R)
	else
		return qₛ*(Bₛ + x)/(4Bₛ*R)
	end
end

# ╔═╡ 35b77246-45d1-465c-a5de-b4a7dc496256
md"""
For a transient cloud, the mass fraction is given on page 18 of the SLAB users guide

```math
m = \frac{q_s t_{sd}}{4R}
```

Where $q_s$ is the release rate, $t_{sd}$ is the duration of the release and $R = \rho B_x B_y h$
"""

# ╔═╡ 4ca2fc88-df84-40ee-b7bb-8e18fddb2cea
@inline function transient_mass_fraction(elapsed_time,
					curr::IntegratedStep,
					p::ReleaseParameters)
	qₛ = p.source.qs
	tₛ = p.source.tsd
	R  = curr.r
	t = clamp(elapsed_time, zero(tₛ), tₛ)
	return qₛ*t/(4R)
end

# ╔═╡ 793d5460-5d70-422f-857b-1d0483bc9cd4
md"""
The cross-wind averaged vapour mass fraction, ``m_{ev}``, is given in equation 40d (page 29) in the SLAB User's Guide

```math
m_{ev} = m + \left( \frac{R_0}{R} \right) \left( m_{ev0} - m_{0} \right) + \delta m_{epc}
```

where subscript 0 indicates the value for the previous accepted integration step and ``\delta m_{epc}`` is the change in vapour mass fraction due to phase change during the current step.

This calculation is done from a mass balance on the plume and, if one assumes no additional phase change in the current integration step, gives the *transported* vapour mass fraction
"""

# ╔═╡ 23306e15-17d6-4538-b218-336528c95a92
@inline function vapour_mass_fraction(total_mass_fraction,
					curr::IntegratedStep,
					last::PlumeState)
	m = total_mass_fraction
    Rₒ = last.integrated.r
    R = curr.r
    mₑᵥₒ = last.thermo.cmev
    mₒ = last.thermo.cm
    return m + (Rₒ/R)*(mₑᵥₒ - mₒ)
end

# ╔═╡ 09586e1e-28c1-452b-8c99-bbb970d82ece
md"""
## Cross-wind averaged water mass fractions

The cross-wind averaged mass fraction of water in the plume, $m_w$ is given by equation 40a (page 28) in the SLAB User's Guide

```math
m_{w} = (1-m) m_{wa}
```

Where $m$ is the total mass fraction of the released substance and $m_{wa}$ is the total mass fraction of water in ambient air.

The plume is assumed to be made of three components: the released substance, with total mass fraction $m$, entrained dry air, and entrained water that originally came from ambient air. The dry air and water has total mass fraction $1-m$ and has the same ratio of dry air/water as ambient air because that is where it came from.

"""

# ╔═╡ 3fe16300-7c9d-42e2-846b-7aee12baf839
@inline function total_water_mass_fraction(total_mass_fraction,
					p::ReleaseParameters)
	m_wa = p.ambient_air.cmwa # mass fraction water in ambient air
	m = total_mass_fraction
	return (1-m)*m_wa
end

# ╔═╡ 31676b7c-3822-4a27-abab-881da22df212
md"""
The cross-wind averaged mass fraction of water which is in the vapour phase, $m_{wv}$ is given by equation 40c (page 29) in the SLAB User's Guide

```math
m_{wv} = m_w + \frac{R_0}{R} \left(m_{wv0} - m_{w0} \right) + \delta m_{wpc}
```

where subscript 0 indicates the value for the previous accepted integration step and $\delta m_{wpc}$ is the change in water vapour mass fraction due to phase change during the current step.

This calculation is done from a mass balance on the plume and, if one assumes no additional phase change in the current integration step, gives the *transported* water mass fraction
"""

# ╔═╡ f30ea944-57ec-4d13-9c7b-18aecc6c1aca
@inline function water_vapour_mass_fraction(total_water_mass_fraction,
					curr::IntegratedStep,
					last::PlumeState; δm=0)
	m_w = total_water_mass_fraction
	R₀ = last.integrated.r
    R = curr.r
    m_wv₀ = last.thermo.cmwv # mass fraction water vapour, previous step
    m_w₀ = last.thermo.cmw # total mass fraction previous step
    return m_w + (R₀/R)*(m_wv₀ - m_w₀) + δm
end

# ╔═╡ c5635f10-04b9-4f14-bde5-f3be2d05ed03
md"""
## Cross-wind averaged dry air mass fraction

The cross-wind averaged mass fraction of dry air in the plume, $m_{da}$ is given by equation 40b (page 29) in the SLAB User's Guide

```math
m_{da} = \left( 1 -m \right) \left( 1 - m_{wa} \right)
```

The plume is assumed to be made of three components: the released substance, with total mass fraction $m$, entrained dry air, $m_{da}$, and entrained water that originally came from ambient air. The dry air and water has total mass fraction $1-m$ and has the same ratio of dry air/water as ambient air because that is where it came from.
"""

# ╔═╡ 994492cf-6d83-46f7-b712-d6547d453414
@inline function dry_air_mass_fraction(total_mass_fraction,
					p::ReleaseParameters)
	m_wa = p.ambient_air.cmwa # mass fraction water in ambient air
	m = total_mass_fraction
	return (1-m)*(1-m_wa)
end

# ╔═╡ be26c441-1d7c-4458-9e3a-63b6df78299c
md"""
## Thermodynamic vapour mass fractions

Suppose the plume is a two-phase mixture with three components: the primary component *p* and an other component *o*, both of which can be either in the vapour phase, or liquid phase, and dry air *da*

```math
f = \frac{P_{sat}}{P} = y_p = {n_{pv} \over {n_{pv} + n_{ov} + n_{da}}}
```

Where the *n*s are the moles per unit mass of the vapour phase components. Re-arranging, and solving for $m_{pv}$

```math
n_{pv} = \frac{f}{1-f} \left( n_{da} + n_{ov} \right)
```

```math
m_{pv} = M_p n_{pv} = M_p \left( n_{da} + n_{ov} \right) \frac{f}{1-f}
```

```math
m_{pv} = M_p \left( \frac{m_{da}}{M_a} + \frac{m_{ov}}{M_o} \right) \frac{f}{1-f}
```

```math
m_{pv} = \alpha \frac{f}{1-f}
```

```math
m_{pv}^{\prime} = \alpha \frac{f^\prime}{\left(1-f\right)^2}
```

This is the *thermal* vapour mass fraction, which is clamped such that $0 \le m_{pv} \le m_p$
"""

# ╔═╡ b3b1e263-65df-4177-bf54-bbb7a6f00669
@inline function mv_∂mv(phase::AllVapour,
					total_mass_fraction,
					other_vapour_mass_fraction,
					dry_air_mass_fraction,
					temperature,
					primary_molar_mass,
					other_molar_mass,
					dry_air_molar_mass,
					a::Antoine)
	return total_mass_fraction, zero(total_mass_fraction)
end

# ╔═╡ bcb589bd-4c5d-41ac-b0bf-2abd1a4fa75a
@inline function mv_∂mv(phase::TwoPhase,
					total_mass_fraction,
					other_vapour_mass_fraction,
					dry_air_mass_fraction,
					temperature,
					primary_molar_mass,
					other_molar_mass,
					dry_air_molar_mass,
					a::Antoine)

	m = total_mass_fraction
	mₒᵥ = other_vapour_mass_fraction
	m_da = dry_air_mass_fraction
	T = temperature
	Mₚ = primary_molar_mass
	Mₒ = other_molar_mass
	Mₐ  = dry_air_molar_mass

	# dilution parameter α
	α = Mₚ * ( m_da/Mₐ + mₒᵥ/Mₒ)
	
	# critical point where liquid phase doesn't exist
	# i.e. where m_ev = m
	f⁺ = m/(α + m)

	# actual vapour pressure
	f  = psat(T, a)
	if f < f⁺
		# two phase mixture
		f′ = ∂psat_∂T(T, a)
		mᵥ  = α*f/(1-f) 
		mᵥ′ = α*f′/(1-f)^2
	else
		# no stable liquid phase exists
		# linear extrapolation, this isn't intended to be physically real
		# this is for the numerical root finding routines
		T⁺ = inv_psat(f⁺, a)
		f′ = ∂psat_∂T(T⁺, a)
		mᵥ′ = α*f′/(1-f⁺)^2
		mᵥ = mᵥ′*(T - T⁺) + m
	end
	return mᵥ, mᵥ′
end

# ╔═╡ 96bd7796-4465-45cb-b7b2-102e30c9a6a4
md"""
## Volume Fractions

The volume fraction is calculated from equation 12 (page 15) of the SLAB User's Guide

```math
C = { {M_{ae} m } \over {M_s + \left( M_{ae} - M_s \right) m }}
```

Where $M_{ae}$ is the molar mass of ambient air, $M_s$ the molar mass of the released substance, and $m$ the total mass fraction of released substance.

Note: the User's Guide uses $M_a$ for the molar mass of ambient air in equation 12, the SLAB fortran code uses $M_{ae}$ which is replicated here.
"""

# ╔═╡ 9c751efa-7ea4-4d1e-8ead-6ce17f029f1e
@inline function volume_fraction(total_mass_fraction,
					p::ReleaseParameters)
	Mₐₑ = p.ambient_air.wmae # molar mass ambient air
	Mₛ  = p.source.wms  # molar mass released substance
	m   = total_mass_fraction
	return (Mₐₑ*m)/(Mₛ + (Mₐₑ - Mₛ)*m)
end

# ╔═╡ 73ad5ad5-d6e6-4f35-9a31-9d77b17aa981
md"""
# Plume Density

The plume density is the combination of the gas density (assuming an ideal gas) and the liquid density from entrained droplets of either water or the released substance. This is given in the SLAB User's Guide on page 12, equation 10

```math
\rho = { {\rho_a T_a } \over {\alpha T + \gamma T_a} }
```

Where $\alpha$ is given by

```math
\alpha = M_{ae} \left( \frac{m_{da}}{M_a} + \frac{m_{wv}}{M_w} + \frac{m_{ev}}{M_s} \right)
```

and $\gamma$ is given by

```math
\gamma = \left( \frac{\rho_a}{\rho_{wl}} \right) m_{wd} + \left( \frac{\rho_a}{\rho_{sl}} \right) m_{ed}
```

!!! note "Verifying the density equation"
	We can verify that this equation does indeed give the plume density, starting with the definition of $\alpha$, by multiplying through the molar mass and recalling that for an ideal gas $\rho = \frac{P M}{RT}$ or $\frac{M_{ae}}{M} = \frac{\rho_a R_c T_a}{P_a} \frac{P}{\rho R_c T} = \frac{\rho_a T_a}{\rho T}$

	```math
	\alpha = M_{ae} \left( \frac{m_{da}}{M_a} + \frac{m_{wv}}{M_w} + \frac{m_{ev}}{M_s} \right) = \left( \frac{\rho_a T_a}{\rho_{da} T} \right) m_{da} + \left( \frac{\rho_a T_a}{\rho_{wv} T} \right) m_{wv} + \left( \frac{\rho_a T_a}{\rho_{sv} T} \right) m_{ev}
	```

	multiplying $\alpha$ by $\frac{T}{\rho_a T_a}$ gives

	```math
	\alpha \frac{T}{\rho_a T_a} = \frac{m_{da}}{\rho_{da}} + \frac{m_{wv}}{\rho_{wv}} + \frac{m_{ev}}{\rho_{sv}}
	```

	similarly multiplying $\gamma$ by $\frac{T}{\rho_a T_a}$ gives

	```math
	\gamma \frac{T}{\rho_a T_a} = \frac{m_{wd}}{\rho_{wl}} + \frac{m_{ed}}{\rho_{sl}}
	```

	adding these together gives

	```math
	\alpha \frac{T}{\rho_a T_a} + \gamma \frac{T}{\rho_a T_a} = \frac{m_{da}}{\rho_{da}} + \frac{m_{wv}}{\rho_{wv}} + \frac{m_{ev}}{\rho_{sv}} + \frac{m_{wd}}{\rho_{wl}} + \frac{m_{ed}}{\rho_{sl}}
	```

	which is just the definition of the density with a simple linear mixing rule.
"""

# ╔═╡ c4d85963-d0b1-4331-8899-4260e188f5ca
@inline function plume_density(total_mass_fraction,
					vapour_mass_fraction,
					total_water_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					temperature,
					p::ReleaseParameters)

	m = total_mass_fraction
	m_ev = vapour_mass_fraction
	m_ed = m - m_ev
	m_w = total_water_mass_fraction
	m_wv = water_vapour_mass_fraction
	m_wd = m_w - m_wv
	m_da = dry_air_mass_fraction

	Mₛ  = p.source.wms
	Mₐ  = p.ambient_air.wma
	Mₐₑ = p.ambient_air.wmae
	M_w = p.ambient_air.wmw

	
	T  = temperature
	Tₐ = p.ambient_air.ta
	ρₐ = p.ambient_air.rhoa
	ρ_wl = p.ambient_air.rhowl
	ρₛₗ = p.source.rhosl

	α = (m_da/Mₐ + m_wv/M_w + m_ev/Mₛ)*Mₐₑ
	β = (ρₐ/ρ_wl)*m_wd + (ρₐ/ρₛₗ)*m_ed
    ρ = ρₐ*Tₐ/(α*T + β*Tₐ)
	return ρ
end

# ╔═╡ a3361184-40ab-4374-9d1d-94a5635ae620
md"""
# Total Cloud Specific Heat

The total cloud specific heat, $C_p$, follows a simple mixing rule per equation 41 (page 29) of the SLAB User's Guide

```math
C_p = m_{da} C_{pa} + m_{wv} C_{pwv} + m_{wd} C_{pwl} + m_{ev} C_{ps} + m_{ed} C_{psl}
```
"""

# ╔═╡ 2794e095-3884-479b-b4e6-d2d7252aaee4
@inline function total_specific_heat(dry_air_mass_fraction,
					water_vapour_mass_fraction,
					water_liquid_mass_fraction,
					vapour_mass_fraction,
					liquid_mass_fraction,
					p::ReleaseParameters)
	m_da = dry_air_mass_fraction
	Cp_a = p.ambient_air.cpa # dry air specific heat
	
	m_wv  = water_vapour_mass_fraction
	m_wd  = water_liquid_mass_fraction # mass fraction as droplets
	Cp_wv = p.ambient_air.cpwv # water vapour specific heat
	Cp_wl = p.ambient_air.cpwl # water liquid specific heat
	
	m_ev  = vapour_mass_fraction
	m_ed  = liquid_mass_fraction # mass fraction as droplets
	Cp_s  = p.source.cps # released substance vapour specific heat
	Cp_sl = p.source.cpsl # released substance liquid specific heat

	return m_da*Cp_a + m_wv*Cp_wv + m_wd*Cp_wl + m_ev*Cp_s + m_ed*Cp_sl
end
	

# ╔═╡ ce7cdd1b-a5c9-41b2-9170-34e17b784e41
md"""
# Transported Energy

The SLAB model integrates the original energy balance equation to yield an equation for the average cloud temperature in terms of two energy terms (equation 3c, page 21 of the SLAB User's Guide)

```math
T = \frac{E_{trn} + E_{pc}}{C_p}
```

Where $E_{trn}$ is the *transported* energy and $E_{pc}$ is the energy due to phase change. 

```math
E_{trn} = { {R_0 C_{p0} T_0 + E - E_0 + F_t} \over {R}}
```

where $C_p$ is the total specific heat of the plume, $F_t = \int_{x_0}^x f_{t} dx$ is the net ground heat flux and 0 indicates the previous accepted integration step. 

The introduced variable $E$ is defined as

```math
E = R \left( 1 - m \right) C_{pa} T_a + R m C_{ps} T_s
```

Substituting and collecting like terms

```math
E_{trn} = \left( 1 - m \right) C_{pa} T_a + m C_{ps} T_s + \frac{R_0}{R} 
\left( C_{p0} T_0 - \left( 1 - m_0 \right) C_{pa} T_a - m_0 C_{ps} T_s + F_{t} \right)
```
"""

# ╔═╡ 3e1a47c3-540b-4ef6-989b-c5b1dbd282ec
md"""
## Net Ground Heat Flux

The net ground heat flux $F_t = \int_{x_0}^x f_t dx$ is initially calculated in the RK-4 integration step, but the `thermo` subroutine applies the following adjustment
```math
F_{t} = \frac{-C_{p0} \left( T_0 - T_a \right) |F_t^{(RK)}|}{|F_t^{(RK)}| + R_0 C_{p0} \left| T_0 - T_a \right|}
```

Where the superscript RK indicates it is from the RK step. This has the effect of ensuring the sign of the flux is always pointing in the correct direction and penalizes excessively large values.

This is not documented in the SLAB User's Guide and not commented in the original fortran, but is the general approach SLAB has to integrated fluxes.
"""

# ╔═╡ 2038dc6e-d2b1-40d5-b33a-cdf89d8c79ab
@inline function net_ground_heat_flux(curr::IntegratedStep,
                    last::PlumeState,
                    p::ReleaseParameters)

    Fₜ = curr.sft

    if iszero(Fₜ)
        return Fₜ
    end
    
    R₀  = last.integrated.r
    Cₚ₀ = last.thermo.cp
    T₀  = last.thermo.t
    Tₐ  = p.ambient_air.ta
    
    Fₜ = -Cₚ₀*(T₀ - Tₐ)*abs(Fₜ)/(abs(Fₜ) + R₀*Cₚ₀*abs(T₀ - Tₐ))
end

# ╔═╡ 1f715ead-8bbe-4735-9b21-0e9e0a0666a8
@inline function transported_energy(total_mass_fraction, 
                    curr::IntegratedStep, 
                    last::PlumeState, 
                    p::ReleaseParameters)
    m = total_mass_fraction
    R = curr.r

    m₀  = last.thermo.cm
    R₀  = last.integrated.r
    Cₚ₀ = last.thermo.cp
    T₀  = last.thermo.t
    
    Cₚₐ = p.ambient_air.cpaa
    Tₐ  = p.ambient_air.ta

    Cₚₛ = p.source.cps
    Tₛ  = p.source.ts
    
    Fₜ = net_ground_heat_flux(curr,last,p)
    
    base = (1-m)*Cₚₐ*Tₐ + m*Cₚₛ*Tₛ
    excess = Cₚ₀*T₀ - (1-m₀)*Cₚₐ*Tₐ - m₀*Cₚₛ*Tₛ + Fₜ

    return base + (R₀/R)*excess
end

# ╔═╡ f664087a-4eca-48c1-849d-f43d6dac6cfa
md"""
# Phase Equilibrium

In the case where there is no phase change, $E_{pc} = 0$, the temperature can be calculated directly and the relevant vapour phase concentrations calculated from the the plume properties -- described above as the *transported* vapour mass fractions.

If there is phase change, then the energy balance must be solved to find an average cloud temperature and consistent set of vapour/liquid mass fractions for both the released substance and the water in the plume. This is more complicated and involves using Newton's method.

## Vapour and Liquid Enthalpies

SLAB uses a linear model for the enthalpy of the vapour and liquid phases (of either the released substance or of water)

```math
H_v = H_{v0} + C_{pv} T
```

```math
H_l = H_{l0} + C_{pl} T
```

At a suitable reference temperature (the boiling point for the released substance, 25C for water) the enthalpy change when the substance changes phase is

```math
\Delta H_{vap,REF} = H_v - H_l = H_{v0} - H_{l0} + \left( C_{pv} - C_{pl} \right) T_{REF}
```

Since $\Delta H_{vap,REF}$ and $T_{REF}$ are known (that is the supplied latent heat and reference temperature for the latent heat) this can be re-arranged to solve for $\Delta H_{vap,0}$

```math
\Delta H_{vap,0} = H_{v0} - H_{l0} = \Delta H_{vap,REF} + \left( C_{pl} - C_{pv} \right) T_{REF}
```

The calculation of the enthalpy of vapourization at the reference point is done in the `thermo` subroutine in the fortran implementation of SLAB. Since it is redundant to calculate this every time the `thermo` subroutine is called, this has been moved to the initialization of the SLAB parameters.
"""

# ╔═╡ a8ade6fc-3ec6-4da4-a67b-8cd6a4bcf05a
md"""
## Plume Phase

### Initial Phase State

SLAB performs an initial check for whether the water and released substance are both in the vapour phase by calculating two properties:

1. The partial pressure for a pure substance at the initial temperature, i.e. the ratio of the saturation pressure to the actual pressure. This initial temperature is the temperature calculated from the transported energy, from the previous accepted integration step.
2. The partial pressure from the current integration step, assuming $\delta m_{pc} =0$

If the material was entirely in the vapour phase in the previous accepted integration step *and* the partial pressure calculated in 1. is greater than in 2. (i.e. the thermodynamics favours an all vapour phase), then the material is assumed to be entirely a vapour.

This check is done independently for the released substance and water. If both are entirely vapour, all the phase equlibrium solve steps are skipped. If at least one of them has the potential for liquid phase present, more detailed routines are used (described below) to determine the actual phase partition.
"""

# ╔═╡ bc0b92ec-4112-4cff-badf-2ffd1909244a
@inline function vapour_partial_pressure(mass_fraction,
					molar_mass,
					vapour_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					p::ReleaseParameters)

    Mₐ  = p.ambient_air.wma  # Molar mass dry air
    M_w = p.ambient_air.wmw  # Molar mass water
    Mₛ  = p.source.wms    # Molar mass released substance

    m  = mass_fraction
    M  = molar_mass
    mₑᵥ = vapour_mass_fraction
    m_wv= water_vapour_mass_fraction
    m_da = dry_air_mass_fraction

    return m/M/(m_da/Mₐ + m_wv/M_w + mₑᵥ/Mₛ)
end

# ╔═╡ 4f00285b-9609-4a26-8af5-11abf30998ed
@inline function vapour_check_substance(total_mass_fraction,
                    vapour_mass_fraction,
                    water_vapour_mass_fraction,
                    dry_air_mass_fraction,
                    temperature,
                    p::ReleaseParameters)

    y₁ = psat(temperature, p.source.antoine)
    y₂ = vapour_partial_pressure(total_mass_fraction, p.source.wms,
                    vapour_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction, p)

    return y₁ > y₂ ? AllVapour() : TwoPhase()
end

# ╔═╡ d23524d9-5e6b-4157-9898-3760853b2b8f
@inline function vapour_check_water(water_mass_fraction,
                    vapour_mass_fraction,
                    water_vapour_mass_fraction,
                    dry_air_mass_fraction,
                    temperature,
                    p::ReleaseParameters)

    y₁ = psat(temperature, p.ambient_air.antoine)
    y₂ = vapour_partial_pressure(water_mass_fraction, p.ambient_air.wmw,
                    vapour_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction, p)

    return y₁ > y₂ ? AllVapour() : TwoPhase()
end

# ╔═╡ f207acb7-953d-425e-a71b-6c8e0111ccfb
@inline function initial_phase_state(total_mass_fraction,
                    vapour_mass_fraction,
                    total_water_mass_fraction,
                    water_vapour_mass_fraction,
                    dry_air_mass_fraction,
                    temperature,
                    last_phase::MixturePhase,
                    p::ReleaseParameters)

    m = total_mass_fraction
    m_ev = vapour_mass_fraction
    m_w = total_water_mass_fraction
    m_wv = water_vapour_mass_fraction
    m_da = dry_air_mass_fraction
    T = temperature
    
    if last_phase.release != AllVapour()
        release_phase = TwoPhase()
    else
        release_phase = vapour_check_substance(m, m_ev, m_wv, m_da, T, p)
    end

    if last_phase.water != AllVapour()
        water_phase = TwoPhase()
    else
        water_phase = vapour_check_water(m_w, m_ev, m_wv, m_da, T, p)
    end
    
    return MixturePhase(release_phase,water_phase)
end

# ╔═╡ 6123c60e-aee3-474c-9607-f7484e131e66
md"""
### Phase Consistency Checks

After solving the energy balance for a set of temperatures and vapour mass fractions, the SLAB thermo subroutine checks that these are consistent with the expected phase behaviour. For example if the temperature predicts that the released substance is entirely in the vapour phase, is this consistent with the current phase of the released substance.

If these checks find and inconsistency, the phase equilibrium solve is repeated.
"""

# ╔═╡ 3439eb5a-3a35-41b0-b5e3-cb0fc1d2bcaf
@inline function all_vapour_check(phase,
					total_mass_fraction,
					vapour_mass_fraction,
					total_water_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					temperature,
					p::ReleaseParameters)
	
    m = total_mass_fraction
    m_ev = vapour_mass_fraction
    m_w = total_water_mass_fraction
    m_wv = water_vapour_mass_fraction
    m_da = dry_air_mass_fraction
    T = temperature
	
	is_converged = true
	release_phase = phase.release
	water_phase = phase.water
	
	if (release_phase == TwoPhase() && 
		vapour_check_substance(m, m_ev, m_wv, m_da, T, p) == AllVapour())
		release_phase = AllVapour()
		if water_phase == TwoPhase()
			is_converged = false
		end
	end

	if (water_phase == TwoPhase() &&
		vapour_check_water(m_w, m_ev, m_wv, m_da, T, p) == AllVapour())
		water_phase = AllVapour()
		if release_phase == TwoPhase()
			is_converged = false
		end
	end
		
	return is_converged, MixturePhase(release_phase,water_phase)
end

# ╔═╡ 2788213e-aa7a-4d3d-b976-5f0b24e40024
@inline function two_phase_check(phase,
					total_mass_fraction,
					vapour_mass_fraction,
					total_water_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					old_temperature,
					new_temperature,
					p::ReleaseParameters)
	
    m = total_mass_fraction
    m_ev = vapour_mass_fraction
    m_w = total_water_mass_fraction
    m_wv = water_vapour_mass_fraction
    m_da = dry_air_mass_fraction
    T = new_temperature
	
	is_converged = true
	release_phase = phase.release
	water_phase = phase.water
	stale_release = old_temperature
	stale_water = old_temperature
	
	if (release_phase == AllVapour() && 
		vapour_check_substance(m, m_ev, m_wv, m_da, T, p) == TwoPhase())
		release_phase = TwoPhase()
		stale_release = new_temperature
		is_converged = false
	end

	if (water_phase == AllVapour() &&
		vapour_check_water(m_w, m_ev, m_wv, m_da, T, p) == TwoPhase())
		water_phase = TwoPhase()
		stale_water = new_temperature
		is_converged = false
	end

	stale_values = (; release=stale_release, water=stale_water, T=T)
		
	return is_converged, MixturePhase(release_phase,water_phase), stale_values
end

# ╔═╡ cc30f37c-cb46-482c-a958-e5bdb169197c
md"""
## Initial Temperature Guess

If the released substance is not fully in the vapour phase, SLAB calculates an initial guess of the temperature change due to phase change (which is used for the subsequent [Newton's method solve](#Temperature-Newton-Solve))

Suppose, after the change in temperature from transported energy, the plume is left out of equilibrium and some quantity of source vapour condenses, the temperature will change

```math
\Delta T = {{\Delta H_{vap,0}} \over C_{p}} \left( m_{ev,t} - m_{ev} \right)
```

Where $m_{ev,t}$ is the vapour mass fraction pre-condensation (the *transported* vapour mass fraction) and $m_{ev}$ is the vapour mass fraction after the plume equilibrates (the *thermal* vapour mass fraction)

```math
m_{ev} = \alpha_s \frac{f}{1-f}
```

If we take a first order Taylor series expansion of $f$, $f(T+\Delta T) \approx f(T) + f^{\prime}(T) \Delta T$

```math
m_{ev} \approx \alpha_s \frac{f(T) + f^{\prime}(T) \Delta T}{1 - f(T) - f^{\prime}(T) \Delta T}
```

Then, substituting back into the equation for $\Delta T$

```math
\Delta T = {{\Delta H_{vap,0}} \over C_{p}} \left( m_{ev,t} - \alpha_s \frac{f + f^{\prime} \Delta T}{1 - f - f^{\prime} \Delta T} \right)
```

Where $f$ and $f^{\prime}$ are calculated at $T$. This can be re-arranged to form a quadratic equation in $\Delta T$

```math
\left(\Delta T \right)^2 - \left( \frac{1-f}{f^{\prime}} + \frac{\Delta H_{vap,0}}{C_{p}} \left(m_{ev,t} + \alpha_s \right) \right) \Delta T + \frac{\Delta H_{vap,0}}{C_{p}} \left( \frac{1-f}{f^{\prime}} m_{ev,t} - \frac{f}{f^{\prime}} \alpha_s \right) = 0
```

SLAB uses a slightly different quadratic 
```math
\left(\Delta T \right)^2 - \left( \frac{1-f}{f^{\prime}} + \frac{\Delta H_{vap,0}}{C_{p}} \left(m_{ev,t} + \alpha_s \right) \right) \Delta T + \frac{\Delta H_{vap,0}}{C_{p}} \left( \frac{1-f}{f^{\prime}} m_{ev,t} - \frac{1}{f^{\prime}} \alpha_s \right) = 0
```

I'm not sure if that is a typo or a further approximation. Regardless lines 2303-2309 of the original SLAB fortran code are calculating the roots of this quadratic equation.

The initial guess of $\Delta T$ is clamped to be greater than $\Delta T = {{\Delta H_{vap,0}} \over C_{p}} \left( m_{ev,t} - m \right)$ (i.e. if the entire plume changed phase)

!!! note "A Note Regarding Partial Pressures"
	If the partial pressure is above 1, SLAB uses a linear extrapolation (instead of the normal exponential curve). This is probably for numerical stability reasons (it might otherwise give extreme initial guesses for $\Delta T$).
	
	```math
	f(T) \approx f(T_{bp}) + f^{\prime}(T_{bp}) (T - T_{bp})
	```
	
	But since $f(T_{bp}) = 1$ (by definition):
	
	```math
	f(T) \approx 1 + f^{\prime}(T_{bp}) (T - T_{bp})
	```

"""

# ╔═╡ eaa159cb-d574-476b-8efe-357c01474e41
@inline function temperature_initial_guess(initial_temperature,
					total_mass_fraction,
					vapour_mass_fraction,
					total_water_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					p::ReleaseParameters)
	# inputs, in the notation used in the SLAB User's Guide
	m = total_mass_fraction
	m_ev = vapour_mass_fraction
	m_w = total_water_mass_fraction
	m_wv = water_vapour_mass_fraction
	m_da = dry_air_mass_fraction
	T = initial_temperature

	# plume heat capacity
	Cₚ = total_specific_heat(m_da,m_wv,m_w-m_wv,m_ev,m-m_ev,p)

	# relevant parameters
	Tbp = p.source.tbp
	ΔH  = p.source.dhe0
	Mₛ  = p.source.wms
	M_w = p.ambient_air.wmw
	Mₐ  = p.ambient_air.wma

	# vapour pressure and its derivative
	f  = psat(T, p.source.antoine)
	f′ = ∂psat_∂T(T, p.source.antoine)
	if f > 1
		f′ = ∂psat_∂T(Tbp, p.source.antoine)
		f = f′*(T - Tbp) + 1
	end

	# dilution parameter (αₛ)
	αₛ = Mₛ * ( m_da/Mₐ + m_wv/M_w)
	
	# quadratic equation ΔT² - bΔT + c = 0
	# ΔT = (1/2) (b - √(b² - 4c))
	b = (1-f)/f′ + (ΔH/Cₚ)*(m_ev + αₛ)
	c = (ΔH/Cₚ)*( ((1-f)/f′)*m_ev - αₛ/f′ )
	discriminant = b^2 - 4c
	ΔT = max( discriminant > 0 ? (b - √(discriminant))/2 : 0,
			   (ΔH/Cₚ)*(m_ev - m) )
	return ΔT
end

# ╔═╡ ea6654ef-4fac-49da-9981-397239907333
md"""
## Temperature Newton Solve

The SLAB `thermo` subroutine uses Newton's method to iterate on the temperature using the [thermodynamic vapour mass fractions](#Thermodynamic-vapour-mass-fractions) to calculate the vapour mass fraction for the released substance and water at the previous temperature -- using a non-physical linear extension if the solve leaves the phase envelope -- then uses those mass fractions to calculate a new temperature from [the energy balance](#Transported-Energy), where $E_{pc}$ is given by

```math
E_{pc} = \Delta H_e \left( m_{ev,t} - m_{ev} \right) + \Delta H_w \left( m_{wv,t} - m_{wv} \right)
```

such that

```math
T = \frac{E_{trn} + E_{pc}}{C_p}
```

The gradients for the thermodynamic vapour mass fractions and heat capacity are used to construct the gradient of the temperature residual, and the classic Newton's method update rule is iterated until the difference between successive temperatures is below the absolute error (or the max iterations is achieved).

It is worth noting that the concentrations are not confined to any particular error bounds. It is possible for the concentrations to change from one iteration to the next in a way that has a large relative error but leads to a small absolute error in temperature.
"""

# ╔═╡ 0fab0d71-a212-43ea-9f7c-7c5519ce99c9
@inline function temperature_newton_solve(initial_guess,
					phase::MixturePhase,
					total_mass_fraction,
					vapour_mass_fraction,
					total_water_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					transported_energy,
					transported_vapour_mass_fraction,
					transported_water_vapour_mass_fraction,
					p::ReleaseParameters;
					max_iterations, abs_error)

	# mass fractions, these are constants
	m = total_mass_fraction
	m_evₜ = transported_vapour_mass_fraction
	m_w = total_water_mass_fraction
	m_wvₜ = transported_water_vapour_mass_fraction
	m_da = dry_air_mass_fraction

	# thermal properties of the plume, these are constants
	Eₜᵣₙ = transported_energy
	ΔHₑ = p.source.dhe0
	Cₚ_ev = p.source.cps
	Cₚ_el = p.source.cpsl
	ΔH_w= p.ambient_air.dhw0
	Cₚ_wv = p.ambient_air.cpwv
	Cₚ_wl = p.ambient_air.cpwl

	# the set of vapour mass fractions and temperature
	# this is what the Newton's method iterations change
	m_ev  = vapour_mass_fraction
	m_evₘ = clamp(m_ev, zero(m), m)
	m_wv  = water_vapour_mass_fraction
	m_wvₘ = clamp(m_wv, zero(m_w), m_w)
	Tᵢ₊₁  = Tᵢ = initial_guess

	# Newton's method iteration
	for i in 1:max_iterations
		# calculate a new set of concentrations from the old temperature
		m_ev, m_ev′ = mv_∂mv(phase.release, m, m_wvₘ, m_da, Tᵢ,
							 p.source.wms, p.ambient_air.wmw,
							 p.ambient_air.wma, p.source.antoine)
		m_evₘ = clamp(m_ev, zero(m), m)

		m_wv, m_wv′ = mv_∂mv(phase.water, m_w, m_evₘ, m_da, Tᵢ,
							 p.ambient_air.wmw, p.source.wms,
							 p.ambient_air.wma, p.ambient_air.antoine)
		m_wvₘ = clamp(m_wv, zero(m_w), m_w)

		# calculate a new total cloud heat capacity (and derivative)
		Cₚ = total_specific_heat(m_da,m_wvₘ,m_w-m_wvₘ,m_evₘ,m-m_evₘ,p)
		Cₚ′ = (Cₚ_ev - Cₚ_el)*m_ev′ + (Cₚ_wv - Cₚ_wl)*m_wv′

		# calculate a temperature from the energy balance
		T = (Eₜᵣₙ + ΔHₑ*(m_evₜ - m_ev) + ΔH_w*(m_wvₜ - m_wv))/Cₚ

		# Newton's method step
		residual  = Tᵢ - T
		residual′ = 1 + ( ΔHₑ*m_ev′ + ΔH_w*m_wv′ + T*Cₚ′ )/Cₚ
		Tᵢ₊₁ = Tᵢ - residual/residual′

		if abs(Tᵢ₊₁ - T) < abs_error
			break
		else
			Tᵢ = Tᵢ₊₁
		end
	end

	return Tᵢ₊₁, m_ev, m_wv
end

# ╔═╡ c6793b2f-3efd-4d08-9e14-7cf8150c45a7
md"""
## Fixed Point Iteration

After the temperature solve, the `thermo` subroutine performs a single pass of a fixed point iteration

```math
	\alpha_i = \frac{m_{da}}{M_a} + \frac{m_{wv,i}}{M_w} + \frac{m_{ev,i}}{M_s}
```

```math
	m_{ev,i+1} = M_s α_{i}  f(T_{i})
```

```math
	m_{wv,i+1} = M_w α_{i}  g(T_{i})
```

```math
	T_{i+1} = { {E_{trn} + E_{pc,i+1} } \over C_{p,i+1} }
```
"""

# ╔═╡ ce3df08f-3a6a-4c9d-a003-9d03c827e959
@inline function phase_equilibrium_fixed_point(initial_temperature,
					phase::MixturePhase,
					total_mass_fraction,
					vapour_mass_fraction,
					total_water_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					transported_energy,
					transported_vapour_mass_fraction,
					transported_water_vapour_mass_fraction,
					p::ReleaseParameters)

	m = total_mass_fraction
	m_ev = vapour_mass_fraction
	m_evₜ = transported_vapour_mass_fraction
	m_w = total_water_mass_fraction
	m_wv = water_vapour_mass_fraction
	m_wvₜ = transported_water_vapour_mass_fraction
	m_da = dry_air_mass_fraction

	Eₜᵣₙ = transported_energy
	ΔHₑ = p.source.dhe0
	ΔH_w= p.ambient_air.dhw0
	T = initial_temperature

    Mₐ  = p.ambient_air.wma  # Molar mass dry air
    M_w = p.ambient_air.wmw  # Molar mass water
    Mₛ  = p.source.wms       # Molar mass released substance

	release = phase.release
	water = phase.water
	
	# dilution factor α
	m_ev = clamp(m_ev, zero(m), m)
	m_wv = clamp(m_wv, zero(m_w), m_w)
	α = m_da/Mₐ + m_wv/M_w + m_ev/Mₛ

	if phase.release == AllVapour()
		m_ev = m
	else
		f = psat(T, p.source.antoine)
		m_ev = clamp(α*Mₛ*f, zero(m), m)
	end

	if phase.water == AllVapour()
		m_wv = m_w
	else
		g = psat(T, p.ambient_air.antoine)
		m_wv = clamp(α*M_w*g, zero(m_w), m_w)
	end

	Cₚ = total_specific_heat(m_da,m_wv,m_w-m_wv,m_ev,m-m_ev,p)
	T = (Eₜᵣₙ + ΔHₑ*(m_evₜ - m_ev) + ΔH_w*(m_wvₜ - m_wv))/Cₚ
	
	return T, m_ev, m_wv
end

# ╔═╡ 63c420a5-77b3-45b7-b51e-f3cd884ef268
md"""
## Complete Phase Equilibrium Solve

The complete phase equilibrium solve attempts a Newton's solve followed by a single pass of the fixed point iteration. At which point the phase consistency checks are run. If the phase of the plume has changed -- either the released substance or water changed from being a two phase mixture to an all vapour phase or vice versa -- this results in a failure of the convergence test and the solve is attempted one more time with the new expected phase state.

"""

# ╔═╡ f26ad52a-017c-439c-8535-fca37bf000e1
@inline function phase_equilibrium_solve(initial_temperature,
					phase::MixturePhase,
					total_mass_fraction,
					vapour_mass_fraction,
					total_water_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					transported_energy,
					transported_vapour_mass_fraction,
					transported_water_vapour_mass_fraction,
					p::ReleaseParameters;
					max_iterations, abs_error)
	
	# mass fractions, these are constants
	m = total_mass_fraction
	m_evₜ = transported_vapour_mass_fraction
	m_w = total_water_mass_fraction
	m_wvₜ = transported_water_vapour_mass_fraction
	m_da = dry_air_mass_fraction

	# thermal properties of the plume, these are constants
	Eₜᵣₙ = transported_energy
	ΔHₑ = p.source.dhe0
	ΔH_w= p.ambient_air.dhw0
	T₀ = initial_temperature

	# Newton's method to solve the energy balance
	m_ev = vapour_mass_fraction
	m_wv = water_vapour_mass_fraction
	Tᵢ, m_ev, m_wv = temperature_newton_solve(T₀,phase,
					m,m_ev,m_w,m_wv,m_da,Eₜᵣₙ,m_evₜ,m_wvₜ,p;
					max_iterations=max_iterations,abs_error=abs_error)

	# first check for convergence
	test_1, final_phase = all_vapour_check(phase,m,m_ev,m_w,m_wv,m_da,Tᵢ,p)
	
	# single fixed point interation
	Tᵢ₊₁, m_ev, m_wv = phase_equilibrium_fixed_point(Tᵢ,final_phase,m,m_ev,m_w,m_wv,m_da,
					Eₜᵣₙ,m_evₜ,m_wvₜ,p)

	test_2, final_phase, stale_values = two_phase_check(final_phase,m,m_ev,m_w,m_wv,m_da,Tᵢ,Tᵢ₊₁,p)
	
	is_converged = test_1 && test_2
	
	return Tᵢ₊₁, m_ev, m_wv, final_phase, is_converged, stale_values
end

# ╔═╡ d1f44862-91ae-41e6-bfbc-a1fb31718ceb
md"""
### Legacy Phase Equilibrium Restart

The fortran implementation of SLAB contains an error. It combines what I call the [Phase Consistency Checks](#Phase-Consistency-Checks) with the [Fixed Point Iteration](#Fixed-Point-Iteration) and in the process it can end up in a state where, if the Newton solve must be run again, it starts with either a substance vapour pressure or water vapour pressure using the temperature from *before* the fixed point iteration and the derivatives of the vapour pressures are calculated with mismatched temperatures. It is a numerical error.

For testing and comparison with other SLAB output this behaviour is preserved in the `legacy_restart` function.
"""

# ╔═╡ aa3c3201-f29e-4e31-b6f9-bcb459388491
@inline function _legacy_restart_mv_∂mv(phase::TwoPhase,
					total_mass_fraction,
					other_vapour_mass_fraction,
					dry_air_mass_fraction,
					stale_temperature,
					derivative_temperature,
					primary_molar_mass,
					other_molar_mass,
					dry_air_molar_mass,
					a::Antoine)

	mᵥ, mᵥ′ = mv_∂mv(phase,total_mass_fraction,other_vapour_mass_fraction,
					dry_air_mass_fraction,stale_temperature,primary_molar_mass,
					other_molar_mass,dry_air_molar_mass,a)

	α = primary_molar_mass *
		(dry_air_mass_fraction / dry_air_molar_mass +
		 other_vapour_mass_fraction / other_molar_mass)
	f⁺ = total_mass_fraction / (α + total_mass_fraction)
	if psat(stale_temperature,a) < f⁺
		mᵥ′ *= ((stale_temperature + a.C) /
				(derivative_temperature + a.C))^2
	end

	return mᵥ, mᵥ′
end

# ╔═╡ b6564910-cd4c-44d3-90c2-913a39f70fe9
@inline function _legacy_restart_mv_∂mv(phase::AllVapour,
					total_mass_fraction,
					other_vapour_mass_fraction,
					dry_air_mass_fraction,
					stale_temperature,
					_derivative_temperature,
					primary_molar_mass,
					other_molar_mass,
					dry_air_molar_mass,
					a::Antoine)
	return mv_∂mv(phase,total_mass_fraction,other_vapour_mass_fraction,
					dry_air_mass_fraction,stale_temperature,primary_molar_mass,
					other_molar_mass,dry_air_molar_mass,a)
end

# ╔═╡ 1689b079-696d-4a57-bc55-6338536cb270
@inline function legacy_restart(stale_values,
					phase::MixturePhase,
					total_mass_fraction,
					vapour_mass_fraction,
					total_water_mass_fraction,
					water_vapour_mass_fraction,
					dry_air_mass_fraction,
					transported_energy,
					transported_vapour_mass_fraction,
					transported_water_vapour_mass_fraction,
					p::ReleaseParameters;
					max_iterations, abs_error)
	
	# mass fractions, these are constants
	m = total_mass_fraction
	m_evₜ = transported_vapour_mass_fraction
	m_w = total_water_mass_fraction
	m_wvₜ = transported_water_vapour_mass_fraction
	m_da = dry_air_mass_fraction

	# thermal properties of the plume, these are constants
	Eₜᵣₙ = transported_energy
	ΔHₑ = p.source.dhe0
	Cₚ_ev = p.source.cps
	Cₚ_el = p.source.cpsl
	ΔH_w= p.ambient_air.dhw0
	Cₚ_wv = p.ambient_air.cpwv
	Cₚ_wl = p.ambient_air.cpwl
	T₀ = stale_values.T

	# the set of vapour mass fractions and temperature
	# this is what the Newton's method iterations change
	m_ev  = vapour_mass_fraction
	m_evₘ = clamp(m_ev, zero(m), m)
	m_wv  = water_vapour_mass_fraction
	m_wvₘ = clamp(m_wv, zero(m_w), m_w)

	# calculate a new set of concentrations
	# Preserve the legacy restart's separate temperatures for each mass fraction
	# and derivative; the ordinary Newton solve evaluates both at the same T.
	m_ev, m_ev′ = _legacy_restart_mv_∂mv(phase.release,m,m_wvₘ,m_da,
					stale_values.release,T₀,p.source.wms,p.ambient_air.wmw,
					p.ambient_air.wma,p.source.antoine)
	m_evₘ = clamp(m_ev, zero(m), m)

	m_wv, m_wv′ = _legacy_restart_mv_∂mv(phase.water,m_w,m_evₘ,m_da,
					stale_values.water,T₀,p.ambient_air.wmw,p.source.wms,
					p.ambient_air.wma,p.ambient_air.antoine)
	m_wvₘ = clamp(m_wv, zero(m_w), m_w)

	# calculate a new total cloud heat capacity (and derivative)
	Cₚ = total_specific_heat(m_da,m_wvₘ,m_w-m_wvₘ,m_evₘ,m-m_evₘ,p)
	Cₚ′ = (Cₚ_ev - Cₚ_el)*m_ev′ + (Cₚ_wv - Cₚ_wl)*m_wv′

	# calculate a temperature from the energy balance
	T = (Eₜᵣₙ + ΔHₑ*(m_evₜ - m_ev) + ΔH_w*(m_wvₜ - m_wv))/Cₚ

	# Newton's method step
	residual  = T₀ - T
	residual′ = 1 + ( ΔHₑ*m_ev′ + ΔH_w*m_wv′ + T*Cₚ′ )/Cₚ
	T₁ = T₀ - residual/residual′

	if abs(T₁ - T) < abs_error
		# first check for convergence
		test_1, final_phase = all_vapour_check(phase,m,m_ev,m_w,m_wv,m_da,T₁,p)
	
		# single fixed point interation
		T₂, m_ev, m_wv = phase_equilibrium_fixed_point(T₁,final_phase,m,m_ev,m_w,m_wv,m_da,
					Eₜᵣₙ,m_evₜ,m_wvₜ,p)

		test_2, final_phase, stale_values = two_phase_check(final_phase,m,m_ev,m_w,m_wv,
					m_da,T₁,T₂,p)

		return T₂, m_ev, m_wv, final_phase
	else
		# Continue Newton's method iteration
		T, m_ev, m_wv, final_phase, _, _ = phase_equilibrium_solve(
					T₁,phase,m,m_ev,m_w,m_wv,m_da,Eₜᵣₙ,m_evₜ,m_wvₜ,p;
					max_iterations=max_iterations-1,abs_error=abs_error)
		return T, m_ev, m_wv, final_phase
	end

end

# ╔═╡ 7b00b2d9-bf93-4270-b649-86a769847a70
md"""
## Phase Convergence

Calculating an initial guess and performing the phase equilibrium solve are rolled up into `phase_convergence`. In the case where the plume starts with both the released substance and water in the all vapour state, the phase equilibrium can be skipped entirely.
"""

# ╔═╡ 788e97da-9833-431e-b4c5-9d02bbc4b1d4
function phase_convergence(initial_temperature,
					phase::MixturePhase{AllVapour,AllVapour},
					total_mass_fraction,
					total_water_mass_fraction,
					dry_air_mass_fraction,
					transported_energy,
					transported_vapour_mass_fraction,
					transported_water_vapour_mass_fraction,
					p::ReleaseParameters;
					legacy, max_iterations, abs_error)

	m = total_mass_fraction
	cv = volume_fraction(m,p)
	m_w = total_water_mass_fraction
	m_da = dry_air_mass_fraction
	m_wv = transported_water_vapour_mass_fraction
	m_wd = m_w-m_wv
	m_ev = transported_vapour_mass_fraction
	m_ed = m - m_ev
	Cₚ = total_specific_heat(m_da,m_wv,m_wd,m_ev,m_ed,p)
	T = initial_temperature
	ρ = plume_density(m,m_ev,m_w,m_wv,m_da,T,p)
	Eₜᵣₙ = transported_energy
	thermo = ThermodynamicState(m,cv,m_w,m_da,m_wv,m_wd,m_ev,m_ed,Cₚ,T,ρ,Eₜᵣₙ)

	return phase, thermo
end

# ╔═╡ efe47ac7-6db4-4169-a369-2a8d8f3b8dc0
function phase_convergence(initial_temperature,
					phase::MixturePhase,
					total_mass_fraction,
					total_water_mass_fraction,
					dry_air_mass_fraction,
					transported_energy,
					transported_vapour_mass_fraction,
					transported_water_vapour_mass_fraction,
					p::ReleaseParameters;
					legacy, max_iterations, abs_error)
	
	m = total_mass_fraction
	m_evₜ = transported_vapour_mass_fraction
	m_w = total_water_mass_fraction
	m_wvₜ = transported_water_vapour_mass_fraction
	m_da = dry_air_mass_fraction

	Eₜᵣₙ = transported_energy
	
	# initial temperature guess
	T₀ = initial_temperature
	if phase.release == TwoPhase()
		# use the two phase initial guess
		ΔT = temperature_initial_guess(T₀,m,m_evₜ,m_w,m_wvₜ,m_da,p)
		T₀ = T₀ + ΔT
	end

	# first attempt at temperature solve
	m_ev = transported_vapour_mass_fraction
	m_wv = transported_water_vapour_mass_fraction
	T, m_ev, m_wv, final_phase, is_converged, stale_values = phase_equilibrium_solve(
					T₀,phase,m,m_ev,m_w,m_wv,m_da,Eₜᵣₙ,m_evₜ,m_wvₜ,p;
					max_iterations=max_iterations,abs_error=abs_error)

	if !is_converged
		if legacy
			T, m_ev, m_wv, final_phase = legacy_restart(stale_values,
						final_phase,m,m_ev,m_w,m_wv,m_da,Eₜᵣₙ,m_evₜ,m_wvₜ,p;
						max_iterations=max_iterations,abs_error=abs_error)
		else
			T, m_ev, m_wv, final_phase, _, _ = phase_equilibrium_solve(
					T,final_phase,m,m_ev,m_w,m_wv,m_da,Eₜᵣₙ,m_evₜ,m_wvₜ,p;
					max_iterations=max_iterations,abs_error=abs_error)
		end
	end

	cv = volume_fraction(m,p)
	m_ed = m - m_ev
	m_wd = m_w - m_wv
	Cₚ = total_specific_heat(m_da,m_wv,m_wd,m_ev,m_ed,p)
	ρ = plume_density(m,m_ev,m_w,m_wv,m_da,T,p)
	
	thermo = ThermodynamicState(m,cv,m_w,m_da,m_wv,m_wd,m_ev,m_ed,Cₚ,T,ρ,Eₜᵣₙ)

	return final_phase, thermo
end

# ╔═╡ 02f18a27-7032-4d09-8820-3641f31c70ce
md"""
# Final Subroutines

The original `thermo` routine used integer flags to determine what the program state which was calling the subroutine -- steady state or transient integration, type of release, etc.

Specialized functions are given here to eliminate these largely redundant checks.
"""

# ╔═╡ 1f0c08f7-2651-4832-8e8a-6af6fcb70554
function steady_state_thermo(curr::IntegratedStep, 
                    last::PlumeState, 
                    p::ReleaseParameters,
                    opt::SolverOptions)
    # retrieve solver options
    legacy_flag = opt.legacy_flag
    max_iterations = opt.thermo_max_iterations
    abs_error = opt.thermo_abs_error
    
	# calculate the mass fractions of the plume
	qₛ = p.source.qs
	R  = curr.r
	m  = qₛ/(2R)
    m_w = total_water_mass_fraction(m, p)
    m_da = dry_air_mass_fraction(m, p)

    # vapour phase concentrations from transport and dilution of the plume
    m_wvₜ = water_vapour_mass_fraction(m_w, curr, last)
    m_evₜ = vapour_mass_fraction(m, curr, last)
   
    # temperature from transported energy
    Eₜᵣₙ = transported_energy(m, curr, last, p)
    Cₚ = total_specific_heat(m_da,m_wvₜ,m_w-m_wvₜ,m_evₜ,m-m_evₜ,p)
    T = Eₜᵣₙ/Cₚ

    # check for two phase mixture
    phase = initial_phase_state(m,m_evₜ,m_w,m_wvₜ,m_da,T,last.phase,p)

    phase, thermo = phase_convergence(T,phase,m,m_w,m_da,Eₜᵣₙ,m_evₜ,m_wvₜ,p;
                    legacy=legacy_flag, max_iterations=max_iterations,
                    abs_error=abs_error)

    ρ = thermo.rho
    ρₐ = p.ambient_air.rhoa
    dense = ρ > ρₐ ? DensePlume() : LightPlume()

    return dense, phase, thermo

end

# ╔═╡ 7e92c913-b30e-4ff9-87bf-26f7b1259400
function transient_thermo(t,
					curr::IntegratedStep, 
                    last::PlumeState, 
                    p::ReleaseParameters,
                    opt::SolverOptions)
    # retrieve solver options
    legacy_flag = opt.legacy_flag
    max_iterations = opt.thermo_max_iterations
    abs_error = opt.thermo_abs_error
    
	# calculate the mass fractions of the plume
    m = transient_mass_fraction(t, curr, p)
    m_w = total_water_mass_fraction(m, p)
    m_da = dry_air_mass_fraction(m, p)

    # vapour phase concentrations from transport and dilution of the plume
    m_wvₜ = water_vapour_mass_fraction(m_w, curr, last)
    m_evₜ = vapour_mass_fraction(m, curr, last)
   
    # temperature from transported energy
    Eₜᵣₙ = transported_energy(m, curr, last, p)
    Cₚ = total_specific_heat(m_da,m_wvₜ,m_w-m_wvₜ,m_evₜ,m-m_evₜ,p)
    T = Eₜᵣₙ/Cₚ

    # check for two phase mixture
    phase = initial_phase_state(m,m_evₜ,m_w,m_wvₜ,m_da,T,last.phase,p)

    phase, thermo = phase_convergence(T,phase,m,m_w,m_da,Eₜᵣₙ,m_evₜ,m_wvₜ,p;
                    legacy=legacy_flag, max_iterations=max_iterations,
                    abs_error=abs_error)

    ρ = thermo.rho
    ρₐ = p.ambient_air.rhoa
    dense = ρ > ρₐ ? DensePlume() : LightPlume()

    return dense, phase, thermo

end

# ╔═╡ caef6528-2c27-423a-a19b-4baf3f8a8230
md"""
# Legacy Thermo Interface

These functions replicate the interface for the old thermo subroutine. Can be safely removed once the ODE solve has been refactored.
"""

# ╔═╡ 77708369-114f-492f-8c5f-c92dd60ac99f
function _slab_sub_new_ss_thermo(params::SLAB_Params,idpf,xn,timn,rmi,t0,cmev0,cm0,cmw0,cmwv0,cp0,r,r0,sft,bse; max_iterations=15, abs_error=0.001)

    bbv,bv,g,gw,zc,qint,sfu,sfy,sfz = zeros(eltype(r),9)
    bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0 = zeros(eltype(r),10)
    qs = params.spl.qs
    tsd = params.spl.tsd
    wms = params.rgp.wms
    cmwa = params.met.cmwa
    ta = params.met.ta
    pa = params.met.pa
    rhosl = params.rgp.rhosl
    cps = params.rgp.cps
    cpsl = params.rgp.cpsl
    ts = params.rgp.ts
    tbp = params.rgp.tbp
    dhe = params.rgp.dhe

    release_antoine = Antoine(params.rgp.spa, params.rgp.spb, params.rgp.spc)
    source = Source(bse, qs, tsd, wms, cps, cpsl, rhosl, ts, tbp, dhe, release_antoine)
    ambient_air = Air(cmwa,ta,params.wps)
    p = ReleaseParameters(source, ambient_air)
    curr = IntegratedStep(r,bbv,bv,g,gw,zc,qint,sft,sfu,sfy,sfz)
    last_thermo = ThermodynamicState(cm0,0.0,cmw0,1.0-cm0-cmw0,cmwv0,cmw0-cmwv0,cmev0,cm0-cmev0,cp0,t0,0.0,0.0)
    phase = MixturePhase(
        last_thermo.cm ≈ last_thermo.cmev ? AllVapour() : TwoPhase(),
        last_thermo.cmw ≈ last_thermo.cmwv ? AllVapour() : TwoPhase()
    )
    last = PlumeState(
        phase, #Phase
        nothing, #Grounded
        nothing, #Dense
        IntegratedStep(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
        last_thermo,
        nothing #Eval
    )

    opts = SolverOptions(legacy_flag=true, thermo_max_iterations=max_iterations, thermo_abs_error=abs_error)
    dense, phase, result = steady_state_thermo(curr,last,p,opts)

    return result.cm,result.cv,result.cmw,result.cmwv,result.cmev,result.t,result.rho,result.cp
end

# ╔═╡ cc878cc4-30ce-4fbe-a1b8-48fa5c02f360
function _slab_sub_new_trans_thermo(params::SLAB_Params,idpf,xn,timn,rmi,t0,cmev0,cm0,cmw0,cmwv0,cp0,
                          r,r0,sft,bse; max_iterations=15, abs_error=0.001)

    bbv,bv,g,gw,zc,qint,sfu,sfy,sfz = zeros(eltype(r),9)
    bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0 = zeros(eltype(r),10)
    qs = params.spl.qs
    tsd = params.spl.tsd
    wms = params.rgp.wms
    cmwa = params.met.cmwa
    ta = params.met.ta
    rhosl = params.rgp.rhosl
    cps = params.rgp.cps
    cpsl = params.rgp.cpsl
    ts = params.rgp.ts
    tbp = params.rgp.tbp
    dhe = params.rgp.dhe

    release_antoine = Antoine(params.rgp.spa, params.rgp.spb, params.rgp.spc)
    source = Source(bse, qs, tsd, wms, cps, cpsl, rhosl, ts, tbp, dhe, release_antoine)
    ambient_air = Air(cmwa,ta,params.wps)
    p = ReleaseParameters(source, ambient_air)
    curr = IntegratedStep(r,bbv,bv,g,gw,zc,qint,sft,sfu,sfy,sfz)
    last_thermo = ThermodynamicState(cm0,0.0,cmw0,1.0-cm0-cmw0,cmwv0,cmw0-cmwv0,cmev0,cm0-cmev0,cp0,t0,0.0,0.0)
    phase = MixturePhase(
        last_thermo.cm ≈ last_thermo.cmev ? AllVapour() : TwoPhase(),
        last_thermo.cmw ≈ last_thermo.cmwv ? AllVapour() : TwoPhase()
    )
    last = PlumeState(
        phase,
        nothing, #Grounded
        nothing, #Dense
        IntegratedStep(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
        last_thermo,
        nothing #Eval
    )

    opts = SolverOptions(legacy_flag=true, thermo_max_iterations=max_iterations, thermo_abs_error=abs_error)
    dense, phase, result = transient_thermo(timn,curr,last,p,opts)

    return result.cm,result.cv,result.cmw,result.cmwv,result.cmev,result.t,result.rho,result.cp
end

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
PlutoUI = "7f904dfe-b85e-4ff6-b463-dae2292396a8"

[compat]
PlutoUI = "~0.7.84"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.5"
manifest_format = "2.1"
project_hash = "e51d132baf14266a6b753ddff736468827128fb0"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "e71ee7b4aa06b045259a7d6101e1cb45ad140bce"
registries = "General"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.1"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "af523e59de94de05b9b367a2ca4d63233aacd222"
registries = "General"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.5"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.5.5+2"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.7.0"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FixedPointNumbers]]
deps = ["Random", "Statistics"]
git-tree-sha1 = "59af96b98217c6ef4ae0dfe065ac7c20831d1a84"
registries = "General"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.8.6"

[[deps.Hyperscript]]
deps = ["Test"]
git-tree-sha1 = "179267cfa5e712760cd43dcae385d7ea90cc25a4"
registries = "General"
uuid = "47d2ed2b-36de-50cf-bf87-49c2cf4b8b91"
version = "0.0.5"

[[deps.HypertextLiteral]]
deps = ["Tricks"]
git-tree-sha1 = "d1a86724f81bcd184a38fd284ce183ec067d71a0"
registries = "General"
uuid = "ac1192a8-f4b3-4bfe-ba22-af5b92cd3ab2"
version = "1.0.0"

[[deps.IOCapture]]
deps = ["Logging", "Random"]
git-tree-sha1 = "0ee181ec08df7d7c911901ea38baf16f755114dc"
registries = "General"
uuid = "b5f81e59-6552-4d32-b1f0-c071b021bf89"
version = "1.0.0"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.JuliaSyntaxHighlighting]]
deps = ["StyledStrings"]
uuid = "ac6e5ff7-fb65-4e79-a425-ec3bc9c03011"
version = "1.12.0"

[[deps.LibCURL]]
deps = ["LibCURL_jll", "MozillaCACerts_jll"]
uuid = "b27032c2-a3e7-50c8-80cd-2d36dbcbfd21"
version = "1.0.0"

[[deps.LibCURL_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "Zlib_jll", "Zstd_jll", "nghttp2_jll"]
uuid = "deac9b47-8bc7-5906-a0fe-35ac56dc84c0"
version = "8.23.0+0"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl", "OpenSSL_jll", "Zlib_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.104+0"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.13.0"

[[deps.Logging]]
uuid = "56ddb016-857b-54e1-b83d-db4d58db5568"
version = "1.11.0"

[[deps.MIMEs]]
git-tree-sha1 = "c64d943587f7187e751162b3b84445bbbd79f691"
registries = "General"
uuid = "6c6e2e6c-3030-632d-7369-2d6c69616d65"
version = "1.1.0"

[[deps.Markdown]]
deps = ["Base64", "JuliaSyntaxHighlighting", "StyledStrings"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2026.12.3"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.3.0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.30+1"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.10+0"

[[deps.PlutoUI]]
deps = ["AbstractPlutoDingetjes", "Base64", "ColorTypes", "Dates", "Downloads", "FixedPointNumbers", "Hyperscript", "HypertextLiteral", "IOCapture", "InteractiveUtils", "Logging", "MIMEs", "Markdown", "Random", "Reexport", "URIs", "UUIDs"]
git-tree-sha1 = "9869376035f47756b8b8e711fd0d06a06d51da6f"
registries = "General"
uuid = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
version = "0.7.84"

[[deps.Printf]]
deps = ["Unicode"]
uuid = "de0858da-6303-5e67-8744-51eddeeeb8d7"
version = "1.11.0"

[[deps.Random]]
deps = ["SHA"]
uuid = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
version = "1.11.0"

[[deps.Reexport]]
git-tree-sha1 = "45e428421666073eab6f2da5c9d310d99bb12f9b"
registries = "General"
uuid = "189a3867-3050-52da-a836-e630ba90ab69"
version = "1.2.2"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "1.0.0"

[[deps.Serialization]]
uuid = "9e88b42a-f829-5b0c-bbe9-9e923198166b"
version = "1.11.0"

[[deps.Statistics]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "e2b53ce13a53367e96601081e33d34746b571bad"
registries = "General"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.5"

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

    [deps.Statistics.weakdeps]
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.Test]]
deps = ["InteractiveUtils", "Logging", "Random", "Serialization"]
uuid = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
version = "1.11.0"

[[deps.Tricks]]
git-tree-sha1 = "311349fd1c93a31f783f977a71e8b062a57d4101"
registries = "General"
uuid = "410a4b4d-49e4-4fbc-ab6d-cb71b17b3775"
version = "0.1.13"

[[deps.URIs]]
deps = ["Serialization"]
git-tree-sha1 = "eb3b85ca904a1d1647b15acc091b113b8874b648"
registries = "General"
uuid = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"
version = "1.7.3"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.4.0+0"

[[deps.Zstd_jll]]
deps = ["CompilerSupportLibraries_jll", "Libdl"]
uuid = "3161d3a3-bdf6-5164-811a-617609db77b4"
version = "1.6.0+1"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.15.0+0"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.70.0+0"

[registries.General]
url = "https://github.com/JuliaRegistries/General.git"
uuid = "23338594-aafe-5451-b93e-139f81909106"
"""

# ╔═╡ Cell order:
# ╟─7f38c6d2-c4ce-11f1-9d8d-ebbb8a18134b
# ╟─14e270f8-3ab8-499f-a7ad-60cc44ea5a2b
# ╟─3c2d24f1-3688-4da2-b59f-94735eb66842
# ╟─302d2f4d-5c3e-4393-9a08-775abb86c03a
# ╟─db83aeab-e45d-4bc0-93d5-cc0086f93558
# ╟─0f3358c6-99ee-4fd7-8962-5aa211c09960
# ╟─b403b73b-7515-4222-bb09-74b228546eb8
# ╠═5bee5899-54ef-4a31-a535-7eafe3408cd7
# ╟─35b77246-45d1-465c-a5de-b4a7dc496256
# ╠═4ca2fc88-df84-40ee-b7bb-8e18fddb2cea
# ╟─793d5460-5d70-422f-857b-1d0483bc9cd4
# ╠═23306e15-17d6-4538-b218-336528c95a92
# ╟─09586e1e-28c1-452b-8c99-bbb970d82ece
# ╠═3fe16300-7c9d-42e2-846b-7aee12baf839
# ╟─31676b7c-3822-4a27-abab-881da22df212
# ╠═f30ea944-57ec-4d13-9c7b-18aecc6c1aca
# ╟─c5635f10-04b9-4f14-bde5-f3be2d05ed03
# ╠═994492cf-6d83-46f7-b712-d6547d453414
# ╟─be26c441-1d7c-4458-9e3a-63b6df78299c
# ╠═b3b1e263-65df-4177-bf54-bbb7a6f00669
# ╠═bcb589bd-4c5d-41ac-b0bf-2abd1a4fa75a
# ╟─96bd7796-4465-45cb-b7b2-102e30c9a6a4
# ╠═9c751efa-7ea4-4d1e-8ead-6ce17f029f1e
# ╟─73ad5ad5-d6e6-4f35-9a31-9d77b17aa981
# ╠═c4d85963-d0b1-4331-8899-4260e188f5ca
# ╟─a3361184-40ab-4374-9d1d-94a5635ae620
# ╠═2794e095-3884-479b-b4e6-d2d7252aaee4
# ╟─ce7cdd1b-a5c9-41b2-9170-34e17b784e41
# ╟─3e1a47c3-540b-4ef6-989b-c5b1dbd282ec
# ╠═2038dc6e-d2b1-40d5-b33a-cdf89d8c79ab
# ╠═1f715ead-8bbe-4735-9b21-0e9e0a0666a8
# ╟─f664087a-4eca-48c1-849d-f43d6dac6cfa
# ╟─a8ade6fc-3ec6-4da4-a67b-8cd6a4bcf05a
# ╠═bc0b92ec-4112-4cff-badf-2ffd1909244a
# ╠═4f00285b-9609-4a26-8af5-11abf30998ed
# ╠═d23524d9-5e6b-4157-9898-3760853b2b8f
# ╠═f207acb7-953d-425e-a71b-6c8e0111ccfb
# ╟─6123c60e-aee3-474c-9607-f7484e131e66
# ╠═3439eb5a-3a35-41b0-b5e3-cb0fc1d2bcaf
# ╠═2788213e-aa7a-4d3d-b976-5f0b24e40024
# ╟─cc30f37c-cb46-482c-a958-e5bdb169197c
# ╠═eaa159cb-d574-476b-8efe-357c01474e41
# ╟─ea6654ef-4fac-49da-9981-397239907333
# ╠═0fab0d71-a212-43ea-9f7c-7c5519ce99c9
# ╟─c6793b2f-3efd-4d08-9e14-7cf8150c45a7
# ╠═ce3df08f-3a6a-4c9d-a003-9d03c827e959
# ╟─63c420a5-77b3-45b7-b51e-f3cd884ef268
# ╠═f26ad52a-017c-439c-8535-fca37bf000e1
# ╟─d1f44862-91ae-41e6-bfbc-a1fb31718ceb
# ╠═aa3c3201-f29e-4e31-b6f9-bcb459388491
# ╠═b6564910-cd4c-44d3-90c2-913a39f70fe9
# ╠═1689b079-696d-4a57-bc55-6338536cb270
# ╟─7b00b2d9-bf93-4270-b649-86a769847a70
# ╠═788e97da-9833-431e-b4c5-9d02bbc4b1d4
# ╠═efe47ac7-6db4-4169-a369-2a8d8f3b8dc0
# ╟─02f18a27-7032-4d09-8820-3641f31c70ce
# ╠═1f0c08f7-2651-4832-8e8a-6af6fcb70554
# ╠═7e92c913-b30e-4ff9-87bf-26f7b1259400
# ╟─caef6528-2c27-423a-a19b-4baf3f8a8230
# ╠═77708369-114f-492f-8c5f-c92dd60ac99f
# ╠═cc878cc4-30ce-4fbe-a1b8-48fa5c02f360
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
