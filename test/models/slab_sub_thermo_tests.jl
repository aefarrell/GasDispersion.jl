import GasDispersion.slab: ReleaseParameters, IntegratedStep, ThermodynamicState, PlumeState
import GasDispersion.slab: Source, Air, Antoine, AllVapour, TwoPhase, MixturePhase
import GasDispersion.slab: steady_state_thermo

@testset "SLAB thermo subroutine" begin
    _, _, _, _, params, _ = GasDispersion.slab._slab_init_hjet(
        2, 1, 11, 50, 61, 0.017031, 2045.90, 239.57, 0.81, 1170000.0,
        4611.80, 603.00, 2976.01, 0.00, 239.57, 107.87, 0.93, 381.0,
        0.00, 1.00, 10.00, 2800.0, [0.0, 1.0, 0.0, 0.0], 0.003, 2.0,
        4.5, 306.2, 21.3, 0.0, 0.0221)

    calls = [
        (
            name="crosswind source region, subcooled",
            args=(0, 0.5, 0.0, 0.0, 100.0, 0.018, 0.020, 0.020, 0.018,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      4.5069007773656475e-13, 1.1910663347865845e-5,
                      128.15497816506894, 2.7746967978025783, 1029.8841812435019),
        ),
        (
            name="beyond source region with energy correction",
            args=(0, 2.0, 0.0, 0.0, 150.0, 0.020, 0.020, 0.025, 0.025,
                  1000.0, 100000.0, 90000.0, 1.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318,
                      0.0071192077156227536, 1.0765693074971553e-7,
                      0.0005393500000000001, 179.9422738464697,
                      1.9746369141032099, 1029.0137414954957),
        ),
        (
            name="at source region boundary",
            args=(0, 1.0, 0.0, 0.0, 150.0, 0.020, 0.020, 0.025, 0.025,
                  1000.0, 100000.0, 90000.0, 1.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318,
                      0.0071192077156227536, 1.0765693074971553e-7,
                      0.0005393500000000001, 179.9422738464697,
                      1.9746369141032099, 1029.0137414954957),
        ),
        (
            name="crosswind source region with energy correction",
            args=(0, 0.5, 0.0, 0.0, 150.0, 0.020, 0.020, 0.025, 0.025,
                  1000.0, 100000.0, 90000.0, 1.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      1.0770694025172868e-7, 0.0004045125, 179.94556495589126,
                      1.9747904755691168, 1028.8765530193027),
        ),
        (
            name="transient mode before release duration",
            args=(2, 0.0, 100.0, 0.0, 100.0, 0.018, 0.020, 0.020, 0.018,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0269675, 0.04482109348002965, 0.006930958694123373,
                      3.162613490461828e-9, 0.001402459826633973,
                      161.48582008938618, 2.2563825288193384, 1121.500240233015),
        ),
        (
            name="transient mode at release duration with transported mass",
            args=(2, 0.0, 381.0, 500.0, 100.0, 0.018, 0.020, 0.020, 0.018,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.107746175, 0.16974900301178628, 0.006355568190937697,
                      2.046576884482786e-6, 0.046040694164188246,
                      199.2884138407867, 1.8363581605459347, 1296.4152635700839),
        ),
        (
            name="transient mode after release duration",
            args=(2, 0.0, 500.0, 0.0, 100.0, 0.018, 0.020, 0.020, 0.018,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.10274617500000001, 0.16239541828235055,
                      0.006391183438599637, 1.753397166575325e-6,
                      0.042327320611092234, 198.19094704219222,
                      1.8491212697463468, 1288.0274186606412),
        ),
        (
            name="transient mode after duration with energy correction",
            args=(2, 0.0, 500.0, 0.0, 150.0, 0.020, 0.020, 0.025, 0.025,
                  1000.0, 100000.0, 90000.0, 1.0, 1.0),
            expected=(0.10274617500000001, 0.16239541828235055,
                      0.006391183438599637, 5.110406123059993e-6,
                      0.07752024643970863, 205.6523981800451,
                      1.677940919531511, 1197.7180617321078),
        ),
        (
            name="release initially all vapour",
            args=(0, 0.5, 0.0, 0.0, 300.0, 0.020, 0.020, 0.025, 0.020,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      0.007120168169814077, 0.0004045125, 493.63837456539505,
                      0.7116791975211325, 1012.272572019881),
        ),
        (
            name="water initially all vapour",
            args=(0, 0.5, 0.0, 0.0, 300.0, 0.018, 0.020, 0.025, 0.025,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      0.007120168169814077, 0.0004045125, 504.4075372473865,
                      0.6964847595130913, 1012.272572019881),
        ),
        (
            name="release and water initially all vapour",
            args=(0, 0.5, 0.0, 0.0, 300.0, 0.020, 0.020, 0.025, 0.025,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      0.007120168169814077, 0.0004045125, 507.5810725996186,
                      0.6921301467705685, 1012.272572019881),
        ),
    ]

    for case in calls
        @testset "Legacy SLAB Thermo - $(case.name)" begin
            result = GasDispersion.slab._slab_sub_thermo(params, case.args...)
            @test all(isfinite, result)
            @test collect(result) ≈ collect(case.expected) rtol=1e-8 atol=1e-12
        end
    end

    for case in calls
        if case.args[1] != 0
            continue # skip transient cases for now
        end

        @testset "Refactored SLAB Thermo - $(case.name)" begin
            idpf,xn,timn,rmi,t0,cmev0,cm0,cmw0,cmwv0,cp0,r,r0,sft,bse = case.args
            bbv,bv,g,gw,zc,qint,sfu,sfy,sfz = zeros(eltype(r),9)
            bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0 = zeros(eltype(r),10)
            qs = params.spl.qs
            wmae = params.met.wmae
            wms = params.rgp.wms
            cmwa = params.met.cmwa
            cpaa = params.met.cpaa
            rhoa = params.met.rhoa
            ta = params.met.ta
            pa = params.met.pa
            rhosl = params.rgp.rhosl
            cps = params.rgp.cps
            cpsl = params.rgp.cpsl
            ts = params.rgp.ts
            tbp = params.rgp.tbp
            dhe = params.rgp.dhe

            release_antoine = Antoine(params.rgp.spa, params.rgp.spb, params.rgp.spc)
            source = Source(bse, qs, wms, cps, cpsl, rhosl, ts, tbp, dhe, release_antoine)
            ambient_air = Air(cmwa,pa,ta)
            p = ReleaseParameters(source, ambient_air)
            curr = IntegratedStep(r,bbv,bv,g,gw,zc,qint,sft,sfu,sfy,sfz)
            last = PlumeState(
                IntegratedStep(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
                ThermodynamicState(cm0,0.0,cmw0,1.0-cm0-cmw0,cmwv0,cmw0-cmwv0,cmev0,cm0-cmev0,cp0,t0,0.0,nothing,0.0)
            )

            opts = GasDispersion.slab.SolverOptions()
            m,cv,m_w,m_wv,m_ev,T,ρ,Cₚ = case.expected
            result = steady_state_thermo(xn,curr,last,p,opts)
            @test result.cm ≈ m
            @test result.cv ≈ cv
            @test result.cmw ≈ m_w
            @test result.cmwv ≈ m_wv
            @test result.cmev ≈ m_ev
            @test result.t ≈ T
            @test result.rho ≈ ρ
            @test result.cp ≈ Cₚ
        end
    end

    _, _, _, _, humid_params, _ = GasDispersion.slab._slab_init_hjet(
        2, 1, 11, 50, 61, 0.017031, 2045.90, 239.57, 0.81, 1170000.0,
        4611.80, 603.00, 2976.01, 0.00, 239.57, 107.87, 0.93, 381.0,
        0.00, 1.00, 10.00, 2800.0, [0.0, 1.0, 0.0, 0.0], 0.003, 2.0,
        4.5, 306.2, 95.0, 0.0, 0.0221)

    phase_recheck_cases = [
        (
            name="release starts two phase and switches to all vapour",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 150.0, 0.018, 0.020, 0.025, 0.020,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      4.5526107096600115e-9, 0.0004045125, 163.10582917307266,
                      2.1786733985685536, 1028.8767935751991),
        ),
        (
            name="water starts two phase and switches to all vapour",
            params=humid_params,
            args=(0, 0.5, 0.0, 0.0, 320.0, 0.09, 0.10,
                  humid_params.met.cmwa + 0.005, humid_params.met.cmwa + 0.002,
                  1100.0, 40.5, 36.45, 0.0, 1.0),
            expected=(0.9987962962962963, 0.9992779088899144,
                      3.882191768616889e-5, 3.882191768616889e-5,
                      0.9987962962962963, 235.6777588475891,
                      0.8810921091392834, 2044.6807274947428),
        ),
        (
            name="phase recheck can reverse both vapour flags",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 250.0, 0.09, 0.10, 0.025, 0.020,
                  1100.0, 45.0, 40.5, 0.0, 1.0),
            expected=(0.8989166666666667, 0.937719957789991,
                      0.0007200215902322249, 0.0007200215902322249,
                      0.8989166666666667, 203.03116463873167,
                      1.0664035176142423, 1941.3752125719354),
        ),
    ]

    for case in phase_recheck_cases
        @testset "$(case.name)" begin
            result = GasDispersion.slab._slab_sub_thermo(case.params, case.args...)
            @test all(isfinite, result)
            @test collect(result) ≈ collect(case.expected) rtol=1e-8 atol=1e-12
        end
    end

    for case in phase_recheck_cases
        if case.args[1] != 0
            continue # skip transient cases for now
        end

        @testset "Refactored SLAB Thermo - $(case.name)" begin
            idpf,xn,timn,rmi,t0,cmev0,cm0,cmw0,cmwv0,cp0,r,r0,sft,bse = case.args
            bbv,bv,g,gw,zc,qint,sfu,sfy,sfz = zeros(eltype(r),9)
            bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0 = zeros(eltype(r),10)
            qs = case.params.spl.qs
            wmae = case.params.met.wmae
            wms = case.params.rgp.wms
            cmwa = case.params.met.cmwa
            cpaa = case.params.met.cpaa
            rhoa = case.params.met.rhoa
            ta = case.params.met.ta
            pa = case.params.met.pa
            rhosl = case.params.rgp.rhosl
            cps = case.params.rgp.cps
            cpsl = case.params.rgp.cpsl
            ts = case.params.rgp.ts
            tbp = case.params.rgp.tbp
            dhe = case.params.rgp.dhe

            release_antoine = Antoine(case.params.rgp.spa, case.params.rgp.spb, case.params.rgp.spc)
            source = Source(bse, qs, wms, cps, cpsl, rhosl, ts, tbp, dhe, release_antoine)
            ambient_air = Air(cmwa,pa,ta)
            p = ReleaseParameters(source, ambient_air)
            curr = IntegratedStep(r,bbv,bv,g,gw,zc,qint,sft,sfu,sfy,sfz)
            last = PlumeState(
                IntegratedStep(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
                ThermodynamicState(cm0,0.0,cmw0,1.0-cm0-cmw0,cmwv0,cmw0-cmwv0,cmev0,cm0-cmev0,cp0,t0,0.0,nothing,0.0)
            )

            opts = GasDispersion.slab.SolverOptions()
            m,cv,m_w,m_wv,m_ev,T,ρ,Cₚ = case.expected
            result = steady_state_thermo(xn,curr,last,p,opts)
            @test result.cm ≈ m
            @test result.cv ≈ cv
            @test result.cmw ≈ m_w
            @test result.cmwv ≈ m_wv
            @test result.cmev ≈ m_ev
            @test result.t ≈ T
            @test result.rho ≈ ρ
            @test result.cp ≈ Cₚ
        end
    end

    @testset "One-iteration physical-branch restart matches legacy" begin
        case = phase_recheck_cases[1]
        idpf,xn,timn,rmi,t0,cmev0,cm0,cmw0,cmwv0,cp0,r,r0,sft,bse = case.args
        bbv,bv,g,gw,zc,qint,sfu,sfy,sfz = zeros(eltype(r),9)
        bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0 = zeros(eltype(r),10)
        qs = case.params.spl.qs
        wms = case.params.rgp.wms
        release_antoine = Antoine(case.params.rgp.spa, case.params.rgp.spb, case.params.rgp.spc)
        source = Source(
            bse, qs, wms, case.params.rgp.cps, case.params.rgp.cpsl,
            case.params.rgp.rhosl, case.params.rgp.ts, case.params.rgp.tbp,
            case.params.rgp.dhe, release_antoine,
        )
        ambient_air = Air(case.params.met.cmwa, case.params.met.pa, case.params.met.ta)
        p = ReleaseParameters(source, ambient_air)
        curr = IntegratedStep(r,bbv,bv,g,gw,zc,qint,sft,sfu,sfy,sfz)
        last = PlumeState(
            IntegratedStep(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
            ThermodynamicState(cm0,0.0,cmw0,1.0-cm0-cmw0,cmwv0,cmw0-cmwv0,
                               cmev0,cm0-cmev0,cp0,t0,0.0,nothing,0.0),
        )

        m = GasDispersion.slab.total_mass_fraction(xn,curr,p)
        m_w = GasDispersion.slab.water_mass_fraction(m,p)
        m_da = GasDispersion.slab.dry_air_mass_fraction(m,p)
        m_wvₜ = GasDispersion.slab.transported_water_vapour_mass_fraction(m_w,curr,last)
        m_evₜ = GasDispersion.slab.transported_vapour_mass_fraction(m,curr,last)
        Eₜᵣₙ = GasDispersion.slab.transported_energy(m,curr,last,p)
        Cₚ = GasDispersion.slab.total_specific_heat(
            m_da,m_wvₜ,m_w-m_wvₜ,m_evₜ,m-m_evₜ,p,
        )
        T = Eₜᵣₙ / Cₚ
        phase = GasDispersion.slab.initial_phase_state(
            m,m_evₜ,m_w,m_wvₜ,m_da,T,last,p,
        )
        if phase.release == TwoPhase()
            T += GasDispersion.slab.temperature_initial_guess(
                T,m,m_evₜ,m_w,m_wvₜ,m_da,p,
            )
        end

        _, m_ev, m_wv, restart_phase, is_converged, stale_values =
            GasDispersion.slab.phase_equilibrium_solve(
                T,phase,m,m_evₜ,m_w,m_wvₜ,m_da,Eₜᵣₙ,m_evₜ,m_wvₜ,p;
                max_iterations=1, abs_error=Inf,
            )
        @test !is_converged

        physical_mismatch = false
        if restart_phase.release == TwoPhase()
            m_wvₘ = clamp(m_wv,0,m_w)
            α = p.source.wms * (m_da / p.ambient_air.wma + m_wvₘ / p.ambient_air.wmw)
            f⁺ = m / (α + m)
            @test GasDispersion.slab.psat(stale_values.release,p.source.antoine) < f⁺
            @test GasDispersion.slab.psat(stale_values.T,p.source.antoine) < f⁺
            if !isapprox(stale_values.release,stale_values.T)
                physical_mismatch = true
            end
        end
        if restart_phase.water == TwoPhase()
            m_evₘ = clamp(m_ev,0,m)
            α = p.ambient_air.wmw *
                (m_da / p.ambient_air.wma + m_evₘ / p.source.wms)
            f⁺ = m_w / (α + m_w)
            @test GasDispersion.slab.psat(stale_values.water,p.ambient_air.antoine) < f⁺
            @test GasDispersion.slab.psat(stale_values.T,p.ambient_air.antoine) < f⁺
            if !isapprox(stale_values.water,stale_values.T)
                physical_mismatch = true
            end
        end
        @test physical_mismatch

        # One Newton update is followed immediately by the phase-consistency check.
        legacy = GasDispersion.slab._slab_sub_thermo(
            case.params,case.args...; max_iterations=1, abs_error=Inf,
        )
        opts = GasDispersion.slab.SolverOptions(
            thermo_max_iterations=1, thermo_abs_error=Inf,
        )
        result = steady_state_thermo(xn,curr,last,p,opts)
        refactored = (
            result.cm,result.cv,result.cmw,result.cmwv,
            result.cmev,result.t,result.rho,result.cp,
        )
        @test collect(refactored) ≈ collect(legacy) rtol=1e-8 atol=1e-12
    end

    @testset "Unresolved restart check does not restart again" begin
        case = phase_recheck_cases[3]
        idpf,xn,timn,rmi,t0,cmev0,cm0,cmw0,cmwv0,cp0,r,r0,sft,bse = case.args
        bbv,bv,g,gw,zc,qint,sfu,sfy,sfz = zeros(eltype(r),9)
        bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0 = zeros(eltype(r),10)
        source = Source(
            bse, case.params.spl.qs, case.params.rgp.wms, case.params.rgp.cps,
            case.params.rgp.cpsl, case.params.rgp.rhosl, case.params.rgp.ts,
            case.params.rgp.tbp, case.params.rgp.dhe,
            Antoine(case.params.rgp.spa, case.params.rgp.spb, case.params.rgp.spc),
        )
        ambient_air = Air(case.params.met.cmwa, case.params.met.pa, case.params.met.ta)
        p = ReleaseParameters(source, ambient_air)
        curr = IntegratedStep(r,bbv,bv,g,gw,zc,qint,sft,sfu,sfy,sfz)
        last = PlumeState(
            IntegratedStep(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
            ThermodynamicState(cm0,0.0,cmw0,1.0-cm0-cmw0,cmwv0,cmw0-cmwv0,
                               cmev0,cm0-cmev0,cp0,t0,0.0,nothing,0.0),
        )

        legacy = GasDispersion.slab._slab_sub_thermo(
            case.params,case.args...; max_iterations=1, abs_error=Inf,
        )
        opts = GasDispersion.slab.SolverOptions(
            thermo_max_iterations=1, thermo_abs_error=Inf,
        )
        result = steady_state_thermo(xn,curr,last,p,opts)
        refactored = (
            result.cm,result.cv,result.cmw,result.cmwv,
            result.cmev,result.t,result.rho,result.cp,
        )
        @test all(isfinite, refactored)
        @test collect(refactored) ≈ collect(legacy) rtol=1e-8 atol=1e-12
    end
end