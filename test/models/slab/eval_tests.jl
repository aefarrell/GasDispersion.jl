import GasDispersion.slab: ReleaseParameters, IntegratedStep, ThermodynamicState, EvalState
import GasDispersion.slab: Source, Air, Antoine, PlumeState
import GasDispersion.slab: DensePlume, LightPlume, Grounded, Lofted

include("eval_test_data.jl")

@testset "SLAB steady state downwind momentum balance tests" begin
    test_data = read_eval_coverage_data(
        joinpath(@__DIR__, "../../test_data/slab_eval_coverage.txt")
    )
    cases(name) = filter(case -> case.name == name, test_data)
    branches(name) = Set(case.branch for case in cases(name))

    @testset "Average windspeed checks" begin
        wind_cases = cases("average_wind_velocity")
        @test branches("average_wind_velocity") == Set(["average"])
        import GasDispersion.slab: average_wind_velocity
        for case in wind_cases
            params, current_step, current_thermo, last = eval_test_parameters(case)
            @test eval_test_branch(
                case.name, case, params, current_step, current_thermo, last
            ) == case.branch
            Uₐ = average_wind_velocity(case.plume_top, last, params)
            @test Uₐ ≈ case.expected
        end

    end

    @testset "Downwind friction flux" begin
        flux_cases = cases("downwind_momentum_flux")
        @test branches("downwind_momentum_flux") == Set(["adjusted_flux", "zero_flux"])
        import GasDispersion.slab: downwind_momentum_flux
        for case in flux_cases
            params, current_step, current_thermo, last = eval_test_parameters(case)
            @test eval_test_branch(
                case.name, case, params, current_step, current_thermo, last
            ) == case.branch
            Fᵤ = downwind_momentum_flux(current_step, last)
            @test Fᵤ ≈ case.expected
        end
    end

    @testset "Downwind momentum velocity" begin
        velocity_cases = cases("downwind_momentum_velocity")
        @test branches("downwind_momentum_velocity") == Set(["grounded_dense", "other_state"])
        import GasDispersion.slab: downwind_momentum_velocity
        for case in velocity_cases
            params, current_step, current_thermo, last = eval_test_parameters(case)
            @test eval_test_branch(
                case.name, case, params, current_step, current_thermo, last
            ) == case.branch
            Uₑ = downwind_momentum_velocity(
                case.plume_top, current_step, current_thermo, last, params
            )
            @test Uₑ ≈ case.expected
        end
    end

    @testset "Gravity driven velocity" begin
        gravity_cases = cases("gravity_driven_velocity")
        @test branches("gravity_driven_velocity") == Set(["at_or_above_ambient"])
        import GasDispersion.slab: gravity_driven_velocity
        for case in gravity_cases
            params, current_step, current_thermo, last = eval_test_parameters(case)
            @test eval_test_branch(
                case.name, case, params, current_step, current_thermo, last
            ) == case.branch
            Ug³ = gravity_driven_velocity(
                case.half_width, current_step, current_thermo, params
            )
            @test Ug³ ≈ case.expected
        end
    end

    @testset "Downwind velocity" begin
        downwind_cases = cases("downwind_velocity")
        @test branches("downwind_velocity") == Set(["cubic_solution", "momentum_only"])
        import GasDispersion.slab: downwind_velocity
        for case in downwind_cases
            params, current_step, current_thermo, last = eval_test_parameters(case)
            @test eval_test_branch(
                case.name, case, params, current_step, current_thermo, last
            ) == case.branch
            U = downwind_velocity(
                case.half_width, case.plume_top, current_step, current_thermo,
                last, params
            )
            @test U ≈ case.expected
        end
    end
end

# To refresh the portable cases from a captured eval trace:
# include(joinpath(@__DIR__, "../../testutils/trace.jl"))
# checkpoints = readtrace(joinpath(@__DIR__, "../../testutils/slab_inpr2_eval_data.jls"))
# write_eval_coverage_data(
#     joinpath(@__DIR__, "../../test_data/slab_eval_coverage.txt"), checkpoints
# )
#
# When adding tests for new eval branches, update the branch classifiers and
# expected-output mapping in eval_test_data.jl, then add the corresponding
# assertions and expected branch set above.
