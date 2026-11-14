import GasDispersion.slab: ReleaseParameters, IntegratedStep, ThermodynamicState, PlumeState
import GasDispersion.slab: Source, Air, Antoine, AllVapour, TwoPhase
import GasDispersion.slab: plume_thermodynamics
import GasDispersion.slab: total_mass_fraction, transported_vapour_mass_fraction, water_mass_fraction, transported_water_vapour_mass_fraction, dry_air_mass_fraction, volume_fraction
import GasDispersion.slab: total_specific_heat, transported_energy
import GasDispersion.slab: psat, ∂psat_∂T, vapour_partial_pressure, vapour_check_water, vapour_check_substance, vapour_phase_initial_guess
import GasDispersion.slab: mv_∂mv, phase_equilibrium_solve

include("../testutils/trace.jl")

# helper function for building the test cases from the trace log
function process_trace_log(file_path)
    results = readtrace(file_path)

    calls = []
    checkpoints = Dict()
    for result in results
        if result.label == :call
            #new function call, cache states
            push!(calls,checkpoints)
            checkpoints = Dict()
        end
        checkpoints[result.label] = result.state
    end
    push!(calls,checkpoints)
    popfirst!(calls)
    return calls
end


# helper function for reconstructing the state of the program when thermo was called
function call_params(call)
    rls_params,idpf,xn,timn,rmi,t0,cmev0,cm0,cmw0,cmwv0,cp0,r,r0,sft,bse = call[:call]
    bbv,bv,g,gw,zc,qint,sfu,sfy,sfz = zeros(eltype(r),9)
    bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0 = zeros(eltype(r),10)

    qs = rls_params.spl.qs
    wmae = rls_params.met.wmae
    wms = rls_params.rgp.wms
    cmwa = rls_params.met.cmwa
    cpaa = rls_params.met.cpaa
    ta = rls_params.met.ta
    cps = rls_params.rgp.cps
    cpsl = rls_params.rgp.cpsl
    ts = rls_params.rgp.ts
    tbp = rls_params.rgp.tbp
    dhe = rls_params.rgp.dhe

    release_antoine = Antoine(rls_params.rgp.spa, rls_params.rgp.spb, rls_params.rgp.spc)
    source = Source(bse, qs, wms, cps, cpsl, ts, tbp, dhe, release_antoine)
    ambient_air = Air(cmwa, ta)
    p = ReleaseParameters(source, ambient_air)
    curr = IntegratedStep(r,bbv,bv,g,gw,zc,qint,sft,sfu,sfy,sfz)
    last = PlumeState(
        IntegratedStep(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
        ThermodynamicState(cm0,0.0,cmw0,1.0-cm0-cmw0,cmwv0,cmw0-cmwv0,cmev0,cm0-cmev0,cp0,t0,0.0,nothing,0.0)
    )
    return p, curr, last
end


@testset "SLAB thermodynamics model tests" begin
    
    # using the INPR2 test data to examine the thermo model
    calls = process_trace_log("test_data/checkpoint_thermo.jls")

    first_newton_cases = Iterators.take(
        filter(c -> c[:call].idpf != 2 &&
                    :newton_loop in keys(c) &&
                    c[:newton_loop].irep == 1,
               calls),
        length(calls)
    )

    @testset "Newton Solve, first pass" begin
    
    for call in first_newton_cases

        p, curr, last = call_params(call)

        rslt = call[:newton_loop]
        T_start = rslt.t
        m_wv_start = rslt.cmwv_start
        m_ev_start = rslt.cmev_start
        m_evₜ = rslt.cmevt
        m_wvₜ = rslt.cmwvt
        Eₜᵣₙ  = rslt.etrn
        m_da  = rslt.cmda
        m     = rslt.cm
        m_w   = rslt.cmw

        m_evₘ = clamp(m_ev_start, zero(m), m)
        m_wvₘ = clamp(m_wv_start, zero(m_w), m_w)

        release_phase = rslt.ie == 1 ? AllVapour() : TwoPhase()
        water_phase = rslt.iw == 1 ? AllVapour() : TwoPhase()

        phases = (;release=release_phase, water=water_phase)
        
        T, m_ev, m_wv, phases = phase_equilibrium_solve(Eₜᵣₙ, m, m_evₜ, m_w, m_wvₜ, m_da, T_start, phases, p)

        @test T ≈ rslt.tstr
        @test m_ev ≈ rslt.cmevs
        @test m_wv ≈ rslt.cmwvs

    end
    
    end

    second_newton_cases = Iterators.take(
        filter(c -> c[:call].idpf != 2 &&
                    :newton_loop in keys(c) &&
                    c[:newton_loop].irep == 2,
               calls),
        length(calls)
    )

    @testset "Newton Solve, second pass" begin
    
    for call in second_newton_cases

        p, curr, last = call_params(call)

        rslt = call[:newton_loop]
        T_start = rslt.t
        m_wv_start = rslt.cmwv_start
        m_ev_start = rslt.cmev_start
        m_evₜ = rslt.cmevt
        m_wvₜ = rslt.cmwvt
        Eₜᵣₙ  = rslt.etrn
        m_da  = rslt.cmda
        m     = rslt.cm
        m_w   = rslt.cmw

        m_evₘ = clamp(m_ev_start, zero(m), m)
        m_wvₘ = clamp(m_wv_start, zero(m_w), m_w)

        release_phase = rslt.ie == 1 ? AllVapour() : TwoPhase()
        water_phase = rslt.iw == 1 ? AllVapour() : TwoPhase()

        phases = (;release=release_phase, water=water_phase)
        
        T, m_ev, m_wv, phases = phase_equilibrium_solve(Eₜᵣₙ, m, m_evₜ, m_w, m_wvₜ, m_da, T_start, phases, p)

        @test T ≈ rslt.tstr
        # @test m_ev ≈ rslt.cmevs
        # @test m_wv ≈ rslt.cmwvs

    end

    end

end