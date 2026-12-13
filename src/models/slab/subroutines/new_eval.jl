### A Pluto.jl notebook ###
# v1.0.4

using Markdown
using InteractiveUtils

# ╔═╡ 0e818336-77a6-4818-9766-9f6a6be24bd7
# ╠═╡ skip_as_script = true
#=╠═╡
using PlutoUI
  ╠═╡ =#

# ╔═╡ d714b6da-3aca-44ac-903b-a709e2979a25
# ╠═╡ skip_as_script = true
#=╠═╡
include("../functions.jl");
  ╠═╡ =#

# ╔═╡ 88209e5a-5ea1-4264-8ac6-67b29855e06e
# ╠═╡ skip_as_script = true
#=╠═╡
include("../structs.jl");
  ╠═╡ =#

# ╔═╡ 28d372da-f57d-11f1-9786-89ab5c13bcb1
md"""
This is a re-implementation of the original SLAB `eval` subroutine. The intention is for it to be more modular, align more closely with the SLAB User's Guide model description in section 2.4, and better document the details of the numerical solver.

The `eval` subroutine takes a provisional plume half-width, $B$, and provisional downwind momentum flux, $F_t$, from the RK-4 integration step and numerically solves the downwind momentum balance to arrive at a consistent set of plume dimensions, $B$, $h$, $b$, $\beta$, and velocity $U$.

The numerical solve involves a damped fixed point iteration which is not described in the SLAB User's Guide.
"""

# ╔═╡ b74eafe3-5e76-4c10-8c20-9e036456d12a
# ╠═╡ skip_as_script = true
#=╠═╡
TableOfContents()
  ╠═╡ =#

# ╔═╡ 2c934fc1-ed87-457d-99e5-6d6f24f19153
md"""
# Log damped fixed point update

The `eval` subroutine performs an iterative update on both $U$ and $B$ using an update rule of the form
```math
x_{i+1} = x_{i}^{1-p} \left( f(x_{i}) \right)^{p}
```

This is equivalent to the damped fixed point iteration
```math
\log x_{i+1} = \left( 1- p \right) \log x_i + p \log f\left( x_i \right)
```

Where $f(x) = x$ is the standard, non-damped, fixed point iteration. The factor $p$ is a damping factor $0 \le p \le 1$ where a non-damped fixed point is equivalent to $p=1$. The damping factor helps reduce oscillations and stability issues with a fixed point iteration.

As far as I am aware this is not explicitly stated anywhere in the SLAB documentation, so the choice of calling this a log-damped fixed point iteration is mine. It makes some sense, both $U$ and $B$ are strictly positive and using log variables ensures that. There might be other reasons for this choice of update rule, but this is one of the undocumented implementation details of SLAB.
"""

# ╔═╡ fb0c9466-d58a-487f-abf3-055c42fcd105
@inline log_damped_fixed_point(x,fx,p) = exp( (1-p)*log(x) + p*log(fx) )

# ╔═╡ c015dff2-f1c5-4572-a804-cabd3a973d59
md"""
# Downwind momentum flux

The downwind momentum flux integral $F_u = \int_{x_0}^x f_u dx$ is initially calculated in the RK-4 integration step, but the `eval` subroutine applies the following adjustment
```math
Fᵤ = { { -R_0 \left(U_0 - \bar{U}_{a0} \right) |F_{u}^{RK}|} \over {|F_u^{RK}| + R_0 \left| U_0 - \bar{U}_{a0} \right|}}
```

Where the superscript RK indicates it is from the RK step. This has the effect of ensuring the sign of the flux is always pointing in the correct direction and penalizes excessively large values, presumably for numerical stability reasons.

This is not documented in the SLAB User's Guide and not commented in the original fortran, but is the general approach SLAB has to integrated fluxes.
"""

# ╔═╡ f3457cf3-7206-44f7-86b3-77f8590a89e3
@inline function downwind_momentum_flux(current_step::IntegratedStep,
                    last::PlumeState)
    Fᵤ = current_step.sfu
    
    if iszero(Fᵤ)
        return Fᵤ
    end

    R₀  = last.integrated.r
    U₀  = last.eval.u
    Uₐ₀ = last.eval.uab

    Fᵤ = -R₀*(U₀ - Uₐ₀)*abs(Fᵤ)/(abs(Fᵤ) + R₀*abs(U₀ - Uₐ₀))
end

# ╔═╡ cb28f276-c916-4ac9-aaed-fc317e4dfb41
md"""
# Velocities
"""

# ╔═╡ 3e5f5244-60aa-4475-9deb-0d54f2b710ad
md"""
## Average wind velocity

The average wind velocity is calculated by integrating the windspeed profile over the height of the plume (equation 4c, SLAB User's Guide Page 22)
```math
\bar{U}_a = \frac{1}{h_t} \int_{0}^{h_t} U_a (z) dz
```

Where $h_t$ is the top of the plume. However, since this is only a function of the current plume integration step through the upper bound of integration $h_t$, it would be a waste of effort to recalculate the entire integral for each step. The integral can be divided into two
```math
\int_{0}^{h_t} U_a (z) dz = \int_{0}^{h_{t0}} U_a (z) dz + \int_{h_{t0}}^{h_t} U_a (z) dz = h_{t0} \bar{U}_{a0} + \int_{h_{t0}}^{h_t} U_a (z) dz
```

Where $h_{t0}$ is the height of the plume at the previous integration step. So each future integration step only needs to append the value of a smaller integral, which SLAB evaluates using a single panel of Simpson's rule.
```math
\int_{h_{t0}}^{h_t} U_a (z) dz \approx \frac{h_t - h_{t0}}{6} \left( U_a\left( h_{t0} \right)  + 4 U_a\left( \frac{h_t + h_{t0}}{2} \right) + U_a\left( h_{t} \right) \right)
```

Giving the final expression for average windspeed used in SLAB
```math
\bar{U}_a = \frac{1}{h_t} \left[ h_{t0} \bar{U}_{a0} + \frac{h_t - h_{t0}}{6} \left( U_a\left( h_{t0} \right)  + 4 U_a\left( \frac{h_t + h_{t0}}{2} \right) + U_a\left( h_{t} \right) \right) \right]
```
"""

# ╔═╡ b089e081-45b0-4fda-ac05-adb341e11e70
@inline function average_wind_velocity(plume_top,
					last::PlumeState,
					p::ReleaseParameters)
	hₜ  = plume_top
	hₜ₀ = last.eval.htp
	Uₐ₀ = last.eval.uab

	U₁ = windspeed(hₜ₀, p.ambient_air.wind)
	U½ = windspeed((hₜ₀ + hₜ)/2, p.ambient_air.wind)
	U₂ = windspeed(hₜ, p.ambient_air.wind)
	∫Uₐdz = (hₜ - hₜ₀)/6 * (U₁ + 4U½ + U₂)

	Uₐ = (hₜ₀*Uₐ₀ + ∫Uₐdz)/hₜ
	return min(Uₐ, U₂)
end

# ╔═╡ 8abace1c-7245-47a7-b19b-cbad808ef218
md"""
## Downwind momentum velocity

The SLAB User's guide does not give the velocity $U_e$ a name, but it represents the downwind velocity from solving the x-direction momentum balance in which gravity flow is neglected. For the case of a lofted plume or a plume that is not denser than air, this is the downwind velocity.

The SLAB User's Guide gives this as (equation 4b, SLAB User's Guide page 22)
```math
U_e = (1-m) \bar{U}_a + \frac{R_0}{R} \left( U_0 - (1-m_0) \bar{U}_{a0} + \frac{U^3_{g0}}{U^2_0} \right) + \frac{F_u}{R}
```

where $m$ is the total mass fraction of released substance in the plume, $\bar{U}_a$ is the average wind speed over the plume, and subscript 0 means from the previous accepted integration step.

The SLAB code does not strictly follow this equation, it does something a little different. The gravity driven momentum from the previous integration step, $U_{g0}$, is only included if the previous integration step was a grounded denser than air plume. Otherwise it is neglected. In fact the previous integration step calculation of $U_g^3$ is not preserved at all and a new value is calculated using a slightly different version of the equation for $U_g$, as given below. This all occurs outside of the `eval` subroutine and is wrapped in two values `sru0` and `srug`.

```math
U_e = (1-m) \bar{U}_a + \frac{R_0}{R} \left( U_0 - (1-m_0) \bar{U}_{a0} \right) + \frac{U^3_{g0}R_0}{U_0^2R} + \frac{F_u}{R}
```

Where
```math
\frac{U_{g0}^3R_0}{U_0^2} = \frac{\alpha_g g}{2} \left( \rho_0 - \rho_a \right) B_0 h_0^2
```

To make the code easier to compare to the model documentation, I have brought these calculations within the eval subroutine. This does lead to some redundant calculations with grounded plumes.

The way the code is written, it implicitly assumes that dense plumes that start grounded stay grounded and that once a lofted dense plume has contacted the ground (and become grounded) it does not then loft again. The only mechanism by which a grounded plume can become lofted is if the density drops below ambient air density, at which point the gravity driven flow is neglected entirely regardless of whether the plume is lofted or grounded.

"""

# ╔═╡ fbf01430-8b32-420f-87f3-9994a6657f9b
@inline previous_gravity_velocity(last, p::ReleaseParameters{T}) where {T} = zero(T)

# ╔═╡ bcbf7415-a5e0-4014-a9a0-680ea5997251
@inline function previous_gravity_velocity(last::PlumeState{P,G,D},
					p::ReleaseParameters) where {
					P, G<:Grounded, D<:DensePlume }
	αg = p.model_params.alfg
	g  = p.model_params.grav
	ρ  = last.thermo.rho
	ρₐ = p.ambient_air.rhoa
	B  = last.eval.bb
	h  = last.eval.h

	Ug³U⁻²R = (αg*g*(ρ-ρₐ)*B*h^2)/2
end

# ╔═╡ 6b218ff9-abaf-4553-a866-6bb5096f0cc4
@inline function downwind_momentum_velocity(plume_top,
					current_step::IntegratedStep,
					current_thermo::ThermodynamicState,
					last::PlumeState,
					p::ReleaseParameters)

	Uₐ = average_wind_velocity(plume_top, last, p)
	R  = current_step.r
	m  = current_thermo.cm
	Fᵤ = downwind_momentum_flux(current_step, last)

	U₀   = last.eval.u
	Uₐ₀  = last.eval.uab
	Ug₀³U₀⁻²R₀ = previous_gravity_velocity(last,p)
	R₀   = last.integrated.r
	m₀   = last.thermo.cm

	Uₑ = (1-m)*Uₐ + (R₀/R)*(U₀ - (1-m₀)*Uₐ₀) + Ug₀³U₀⁻²R₀/R + Fᵤ/R
end

# ╔═╡ 24536b55-052c-45e5-816f-2f770a6fb4b0
md"""
## Gravity driven velocity

```math
U^3_g = 0.5 \alpha_g g^\prime U h = 0.5 \alpha_g g \frac{\rho - \rho_a}{\rho} \frac{R}{B \rho} = \frac{\alpha_g g}{2} {{ \left(\rho - \rho_a\right)R} \over {B \rho^2}}
```

Where $\alpha_g = 0.25$ is a dimensionless model parameter (not defined in the SLAB User's Guide), $g = 9.086 \mathrm{m}/\mathrm{s}^2$ is the gravitational acceleration, $\rho$ the plume density and $\rho_a$ the ambient air density.
"""


# ╔═╡ 16db73e8-fa45-4d97-a5a7-ba07dacf63cc
@inline function gravity_driven_velocity(half_width,
					current_step::IntegratedStep,
					current_thermo::ThermodynamicState,
					p::ReleaseParameters)
	αg  = p.model_params.alfg
	g   = p.model_params.grav
	ρ   = current_thermo.rho
	ρₐ  = p.ambient_air.rhoa
	B   = half_width
	R   = current_step.r

	if ρ < ρₐ
		return zero(B)
	end
	
	Ug³ = αg*g*(ρ-ρₐ)*R/(2B*ρ^2)
end

# ╔═╡ a25fd689-33f9-4d68-97fa-da3955a70339
md"""
## Complete downwind velocity

The plume velocity $U$ is solved using the cubic equation given in equation 4b (SLAB User's Guide page 21)
```math
U^3 - U_e U^2 + U_g^3 = 0
```

Assuming that there is at least one positive root, the velocity cubic equation can be solved using Viète's formula. 

First, intoduce a variable substitution to transform it into a depressed cubic of the form
```math
t^3 + pt + q = 0
```

In this case
```math
t = U - \frac{U_e}{3}
```

```math
p = -\frac{U_e^2}{3}
```

```math
q = U_g^3 - \frac{2}{27}U_e^2
```

Viète's formula for the roots of a depressed cubic is
```math
t_k = 2\,\sqrt{-\frac{p}{3}}\,\cos\left[\,\frac{1}{3} \arccos\left(\frac{3q}{2p}\sqrt{\frac{-3}{p}}\,\right) - \frac{2\pi k}{3}\,\right] \qquad \text{for } k=0,1,2.
```

SLAB only uses the largest positive root, which is the root where $k=0$
```math
t = 2 \sqrt{-\frac{p}{3}} \cos\left[ \frac{1}{3} \arccos\left(\frac{3q}{2p}\sqrt{\frac{-3}{p}} \right)\right]
```

```math
t = 2 \frac{U_e}{3} \cos\left[ \frac{1}{3} \arccos\left(1 - \frac{27}{2} \frac{U_g^3}{U_e^2} \right)\right]
```

```math
U = \frac{U_e}{3} \left[ 1 + 2 \cos \left( \frac{\phi}{3} \right) \right] \\
```

```math
\phi = \arccos\left(1 - \frac{27}{2} \frac{U_g^3}{U_e^2} \right)
```

Which is equation 4e (SLAB User's Guide page 22)

The arc cosine only returns a real value when the argument is between -1 and 1, or
```math
-1 \le 1 - \frac{27}{2} \frac{U_g^3}{U_e^2} \le 1
```
```math
-2 \le - \frac{27}{2} \frac{U_g^3}{U_e^2} \le 0
```
```math
\frac{4}{27} \ge \frac{U_g^3}{U_e^2} \ge 0
```
```math
0 \le U_g^3 \le \frac{4}{27} U_e^2
```

Which is the criteria for a real positive value of plum velocity given in equation 4d (SLAB User's Guide page 22)

There are some important conditions present in the SLAB fortran code which are not desrcibed in the SLAB User's Guide:

### Lofted plumes and non-dense plumes

If the previous integration step was either lofted or the plume density $\rho \le \rho_a$ then, during the *current* integration step, gravity driven flow is neglected and the cubic equation reduces to $U=U_e$

### No gravity driven flow

If the previou sintegration step was grounded *and* denser than air and, during the current integration step, the plume density has become $\rho \le \rho_a$, the plume is no longer denser than air and the gravity driven contribution to downwind momentum is zero. When $U_g=0$, the cubic equation reduces to $U=U_e$.

### Excessively large gravity driven flow

If the gravity driven velocity is larger than the criteria for valid roots of the cubic equation, $U_g^3 \gt \frac{4}{27} U_e^2$, then SLAB sets the velocity to
```math
U = \min \left( \frac{2}{3}U_e , U_0 \right)
```

Since the velocity is only ever calculated within a fixed point iteration that is simultaneously solving for $B$, this allows the iteration to continue until a consistent set of $B$ and $U$ exist for which the cubic equation has roots (N.B. both $U_e$ and $U_g$ are indirectly functions of $B$)

"""

# ╔═╡ 2a5c35a6-2688-422e-873e-ccea80d14207
"""
Lofted plumes and grounded plumes where ρ ≤ ρₐ
"""
@inline downwind_velocity(B,hₜ,cs,ct,l,p) = downwind_momentum_velocity(hₜ,cs,ct,l,p)

# ╔═╡ 0a3868ad-b8e7-4ddf-9959-b61bde473a92
"""
Grounded denser than air plumes.
"""
@inline function downwind_velocity(half_width, 
					plume_top, 
					current_step::IntegratedStep,
					current_thermo::ThermodynamicState,
					last::PlumeState{P,G,D},
					p::ReleaseParameters) where {
					P, G<:Grounded, D<:DensePlume }

	U₀ = last.eval.u
	Uₑ = downwind_momentum_velocity(plume_top, current_step, current_thermo, last, p)
	Ug³ = gravity_driven_velocity(half_width,current_step,current_thermo,p)

	if iszero(Ug³)
		return Uₑ
	end
	
	if Ug³ > (4Uₑ^3)/27
		return min(2Uₑ/3, U₀)
	end
	
	ϕ = acos(1 - (27Ug³)/(2Uₑ^3))
	return (Uₑ/3)*(1+2cos(ϕ/3))
end

# ╔═╡ 5f7a7d2b-509e-43e1-8342-822e2ffa2bd4
md"""
# Plume half width
"""

# ╔═╡ 8f3b8b4e-812c-4dca-9a03-ee19ccac27da


# ╔═╡ a097fd75-f2a6-4911-a6f1-9d94eac18ae0
md"""
# Iterative solver
"""

# ╔═╡ 792dd403-1813-47f5-ac31-3226d3079782
md"""
# Final subroutines
"""

# ╔═╡ 9baf4a92-21c3-4219-902f-5006dc423673
function steady_state_eval(current_step::IntegratedStep,
					current_thermo::ThermodynamicState,
					last::PlumeState,
					p::ReleaseParameters)
	gravity_flow_flag = false
	if last.grounded == Grounded()
		if last.dense == DensePlume()
			gravity_flow_flag = true
		end
	else
		gravity_flow_flag = last.eval.gravity_flow
	end

	Fᵤ = downwind_momentum_flux(current_step, last)
	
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
# ╟─28d372da-f57d-11f1-9786-89ab5c13bcb1
# ╠═0e818336-77a6-4818-9766-9f6a6be24bd7
# ╠═d714b6da-3aca-44ac-903b-a709e2979a25
# ╠═88209e5a-5ea1-4264-8ac6-67b29855e06e
# ╠═b74eafe3-5e76-4c10-8c20-9e036456d12a
# ╟─2c934fc1-ed87-457d-99e5-6d6f24f19153
# ╠═fb0c9466-d58a-487f-abf3-055c42fcd105
# ╠═c015dff2-f1c5-4572-a804-cabd3a973d59
# ╠═f3457cf3-7206-44f7-86b3-77f8590a89e3
# ╟─cb28f276-c916-4ac9-aaed-fc317e4dfb41
# ╟─3e5f5244-60aa-4475-9deb-0d54f2b710ad
# ╠═b089e081-45b0-4fda-ac05-adb341e11e70
# ╟─8abace1c-7245-47a7-b19b-cbad808ef218
# ╠═fbf01430-8b32-420f-87f3-9994a6657f9b
# ╠═bcbf7415-a5e0-4014-a9a0-680ea5997251
# ╠═6b218ff9-abaf-4553-a866-6bb5096f0cc4
# ╟─24536b55-052c-45e5-816f-2f770a6fb4b0
# ╠═16db73e8-fa45-4d97-a5a7-ba07dacf63cc
# ╟─a25fd689-33f9-4d68-97fa-da3955a70339
# ╠═2a5c35a6-2688-422e-873e-ccea80d14207
# ╠═0a3868ad-b8e7-4ddf-9959-b61bde473a92
# ╠═5f7a7d2b-509e-43e1-8342-822e2ffa2bd4
# ╠═8f3b8b4e-812c-4dca-9a03-ee19ccac27da
# ╠═a097fd75-f2a6-4911-a6f1-9d94eac18ae0
# ╠═792dd403-1813-47f5-ac31-3226d3079782
# ╠═9baf4a92-21c3-4219-902f-5006dc423673
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
