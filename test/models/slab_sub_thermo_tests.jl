import GasDispersion.slab: ReleaseParameters, IntegratedStep, ThermodynamicState, PlumeState
import GasDispersion.slab: Source, Air, Antoine, AllVapour, TwoPhase, MixturePhase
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
            name="crosswind source region, subcooled",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 100.0, 0.018, 0.020, 0.020, 0.018,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      4.5069007773656475e-13, 1.1910663347865845e-5,
                      128.15497816506894, 2.7746967978025783, 1029.8841812435019),
        ),
        (
            name="beyond source region with energy correction",
            params=params,
            args=(0, 2.0, 0.0, 0.0, 150.0, 0.020, 0.020, 0.025, 0.025,
                  1000.0, 100000.0, 90000.0, 1.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318,
                      0.0071192077156227536, 1.0765693074971553e-7,
                      0.0005393500000000001, 179.9422738464697,
                      1.9746369141032099, 1029.0137414954957),
        ),
        (
            name="at source region boundary",
            params=params,
            args=(0, 1.0, 0.0, 0.0, 150.0, 0.020, 0.020, 0.025, 0.025,
                  1000.0, 100000.0, 90000.0, 1.0, 1.0),
            expected=(0.0005393500000000001, 0.0009128359711815318,
                      0.0071192077156227536, 1.0765693074971553e-7,
                      0.0005393500000000001, 179.9422738464697,
                      1.9746369141032099, 1029.0137414954957),
        ),
        (
            name="crosswind source region with energy correction",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 150.0, 0.020, 0.020, 0.025, 0.025,
                  1000.0, 100000.0, 90000.0, 1.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      1.0770694025172868e-7, 0.0004045125, 179.94556495589126,
                      1.9747904755691168, 1028.8765530193027),
        ),
        (
            name="release initially all vapour",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 300.0, 0.020, 0.020, 0.025, 0.020,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      0.007120168169814077, 0.0004045125, 493.63837456539505,
                      0.7116791975211325, 1012.272572019881),
        ),
        (
            name="water initially all vapour",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 300.0, 0.018, 0.020, 0.025, 0.025,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      0.007120168169814077, 0.0004045125, 504.4075372473865,
                      0.6964847595130913, 1012.272572019881),
        ),
        (
            name="release and water initially all vapour",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 300.0, 0.020, 0.020, 0.025, 0.025,
                  1800.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      0.007120168169814077, 0.0004045125, 507.5810725996186,
                      0.6921301467705685, 1012.272572019881),
        ),
        (
            name="phase recheck can reverse both vapour flags",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 250.0, 0.09, 0.10, 0.025, 0.020,
                  1100.0, 45.0, 40.5, 0.0, 1.0),
            expected=(0.8989166666666667, 0.937719957789991, 0.0007200215902322249,
                      0.0007200215902322249, 0.8989166666666667, 203.03116463873167, 
                      1.0664035176142423, 1941.3752125719354),
            opts = GasDispersion.slab.SolverOptions(thermo_max_iterations=1, thermo_abs_error=Inf,)
        ),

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
        (
            name="release starts two phase and switches to all vapour",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 150.0, 0.018, 0.020, 0.025, 0.020,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077,
                      4.552610448734838e-9, 0.0004045125, 163.10582917307335,
                      2.1786733985685456, 1028.8767935751998),
        ),
        (
            name="transient case",
            params=params,
            args=(0, 0.5, 0.0, 0.0, 150.0, 0.018, 0.020, 0.025, 0.020,
                  1000.0, 100000.0, 90000.0, 0.0, 1.0),
            expected=(0.0004045125, 0.0006846909435012317, 0.007120168169814077, 
                      4.5526107096600115e-9, 0.0004045125, 163.10582917307266, 
                      2.1786733985685536, 1028.8767935751991),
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
            ambient_air = Air(cmwa,pa,ta,params.wps)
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

            dense, phase, result = steady_state_thermo(xn,curr,last,p,opts)
            refactored = (
                result.cm,result.cv,result.cmw,result.cmwv,
                result.cmev,result.t,result.rho,result.cp,
            )
            @test collect(refactored) ≈ collect(case.expected)
        end
    end
end