import GasDispersion.slab: ReleaseParameters, IntegratedStep, ThermodynamicState, PlumeState, SolverOptions
import GasDispersion.slab: Source, Air, Antoine, AllVapour, TwoPhase, MixturePhase, WindProfile
import GasDispersion.slab: steady_state_thermo

@testset "SLAB thermo subroutine" begin
    _, _, _, _, params, _ = GasDispersion.slab._slab_init_hjet(
        2, 1, 11, 50, 61, 0.017031, 2045.90, 239.57, 0.81, 1170000.0,
        4611.80, 603.00, 2976.01, 0.00, 239.57, 107.87, 0.93, 381.0,
        0.00, 1.00, 10.00, 2800.0, [0.0, 1.0, 0.0, 0.0], 0.003, 2.0,
        4.5, 306.2, 21.3, 0.0, 0.0221);

    _, _, _, _, humid_params, _ = GasDispersion.slab._slab_init_hjet(
        2, 1, 11, 50, 61, 0.017031, 2045.90, 239.57, 0.81, 1170000.0,
        4611.80, 603.00, 2976.01, 0.00, 239.57, 107.87, 0.93, 381.0,
        0.00, 1.00, 10.00, 2800.0, [0.0, 1.0, 0.0, 0.0], 0.003, 2.0,
        4.5, 306.2, 95.0, 0.0, 0.0221);

    calls = [
        (
            name="beyond source region, subcooled",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 100.0, 0.018, 0.020, 0.020, 0.018,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318, 0.0071192077156227536, 4.80834669026866e-13, 1.2333457019837854e-5, 128.34851127669876, 2.77088304410876, 1030.3662642979698),
        ),
        (
            name="beyond source region with energy correction",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 150.0, 0.020, 0.020, 0.025, 0.025,
                  1000.0, 100000.0, 90000.0, 1.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318, 0.0071192077156227536, 1.0765693074971553e-7, 0.0005393500000000001, 179.9422738464697, 1.9746369141032099, 1029.0137414954957),
        ),
        (
            name="release initially all vapour",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 300.0, 0.020, 0.020, 0.025, 0.020,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318, 0.0071192077156227536, 0.0071192077156227536, 0.0005393500000000001, 493.5944053070728, 0.7116761013836319, 1012.412000158626),
        ),
        (
            name="water initially all vapour",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 300.0, 0.018, 0.020, 0.025, 0.025,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318, 0.0071192077156227536, 0.0071192077156227536, 0.0005393500000000001, 504.3620848731901, 0.6964824529227464, 1012.412000158626),
        ),
        (
            name="release and water initially all vapour",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 300.0, 0.020, 0.020, 0.025, 0.025,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318, 0.0071192077156227536, 0.0071192077156227536, 0.0005393500000000001, 507.5351831700264, 0.6921280606393543, 1012.412000158626),
        ),
        # (
        #     name="phase recheck can reverse both vapour flags",
        #     params=params,
        #     args=(0, 1.5, 0.0, 0.0, 250.0, 0.09, 0.10, 0.025, 0.020,
        #           1100.0, 45.0, 40.5, 0.0, 1.0),
        #     expected=(1.1985555555555556, 1.1084572085866, -0.0014143210571530493, -100234.28625350283, -174827.58338336588, 918.0071682803904, -8.390153671499096e-7, 6.823417750375712e8),
        #     opts = GasDispersion.slab.SolverOptions(thermo_max_iterations=1, thermo_abs_error=Inf,)
        # ),
        (
            name="release starts two phase and switches to all vapour",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 150.0, 0.018, 0.020, 0.025, 0.020,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318, 0.0071192077156227536, 4.552060940116948e-9, 0.0005393500000000001, 163.10478301096026, 2.1784781129377944, 1029.0139819360522),
        ),
        # (
        #     name="water starts two phase and switches to all vapour",
        #     params=humid_params,
        #     args=(0, 2.0, 0.0, 0.0, 320.0, 0.09, 0.10,
        #           humid_params.met.cmwa + 0.005, humid_params.met.cmwa + 0.002,
        #           1100.0, 40.5, 36.45, 0.0, 1.0),
        #     expected=(1.3317283950617285, 1.1755834077635527, -0.01069892234079339, -36733.680721102035, -96166.39552090967, 862.8905705842117, -1.8384179735795657e-6, 3.324220717597112e8),
        # ),
        # (
        #     name="phase recheck can reverse both vapour flags",
        #     params=params,
        #     args=(0, 2.0, 0.0, 0.0, 250.0, 0.09, 0.10, 0.025, 0.020,
        #           1100.0, 45.0, 40.5, 0.0, 1.0),
        #     expected=(1.1985555555555556, 1.1084572085866, -0.0014143210571530493, -175402.62487151904, -453360.3116308478, 864.4884097071065, -3.8791918387840874e-7, 1.572321468104999e9),
        # ),
        (
            name="release starts two phase and switches to all vapour",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 150.0, 0.018, 0.020, 0.025, 0.020,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318, 0.0071192077156227536, 4.552060940116948e-9, 0.0005393500000000001, 163.10478301096026, 2.1784781129377944, 1029.0139819360522),
        ),
        (
            name="transient case",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 150.0, 0.018, 0.020, 0.025, 0.020,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318, 0.0071192077156227536, 4.552060940116948e-9, 0.0005393500000000001, 163.10478301096026, 2.1784781129377944, 1029.0139819360522),
        )
    ]

    for case in calls
        @testset "Refactored SLAB Thermo - $(case.name)" begin
            idpf,xn,timn,rmi,t0,cmev0,cm0,cmw0,cmwv0,cp0,r,r0,sft,bse = case.args
            bbv,bv,g,gw,zc,qint,sfu,sfy,sfz = zeros(eltype(r),9)
            bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0 = zeros(eltype(r),10)
            opts = :opts ∈ keys(case) ? case.opts : GasDispersion.slab.SolverOptions()
            params = case.params
            qs = params.spl.qs
            tsd = params.spl.tsd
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

            release_antoine = Antoine(case.params.rgp.spa, case.params.rgp.spb, case.params.rgp.spc)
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
                nothing,
                nothing,
                IntegratedStep(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
                last_thermo,
                nothing
            )

            dense, phase, result = steady_state_thermo(curr,last,p,opts)
            refactored = (
                result.cm,result.cv,result.cmw,result.cmwv,
                result.cmev,result.t,result.rho,result.cp,
            )
            @test collect(refactored) ≈ collect(case.expected)
        
            # Float32 test that the thermo routine respects numeric types
            release_antoine = Antoine{Float32}(case.params.rgp.spa, case.params.rgp.spb, case.params.rgp.spc)
            source = Source(bse, qs, tsd, wms, cps, cpsl, rhosl, ts, tbp, dhe, release_antoine)
            wind = WindProfile{Float32}(params.wps.z0,params.wps.ala0,params.wps.zl,params.wps.hmx,params.wps.zt,params.wps.cu1,params.wps.cu2,params.wps.uastr,params.wps.xk)
            ambient_air = Air(Float32(cmwa),Float32(ta),wind)
            p = ReleaseParameters(source, ambient_air)
            curr = IntegratedStep{Float32}(r,bbv,bv,g,gw,zc,qint,sft,sfu,sfy,sfz)
            last_thermo = ThermodynamicState{Float32}(cm0,0.0,cmw0,1.0-cm0-cmw0,cmwv0,cmw0-cmwv0,cmev0,cm0-cmev0,cp0,t0,0.0,0.0)
            phase = MixturePhase(
                last_thermo.cm ≈ last_thermo.cmev ? AllVapour() : TwoPhase(),
                last_thermo.cmw ≈ last_thermo.cmwv ? AllVapour() : TwoPhase()
            )
            last = PlumeState(
                phase,
                nothing,
                nothing,
                IntegratedStep{Float32}(r0,bbv0,bv0,g0,gw0,zc0,qint0,sft0,sfu0,sfy0,sfz0),
                last_thermo,
                nothing
            )
            opts = SolverOptions{Int32,Float32}(legacy_flag=opts.legacy_flag,
                       thermo_max_iterations=opts.thermo_max_iterations,
                       thermo_abs_error=opts.thermo_abs_error,
                       eval_max_iterations=opts.eval_max_iterations,
                       eval_rel_error=opts.eval_rel_error)

            dense, phase, result = steady_state_thermo(curr,last,p,opts)

            @test result isa ThermodynamicState{Float32}

        end
    end
end