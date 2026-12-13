using DelimitedFiles

# Trace selection: classify checkpoints and keep one example for each observed branch.
function first_per_branch(branch_for, checkpoints)
    examples = Dict{Symbol,Any}()
    for checkpoint in checkpoints
        branch = branch_for(checkpoint)
        get!(examples, branch, checkpoint)
    end
    examples
end

function eval_coverage_examples(checkpoints)
    windspeed_checks = filter(c -> c.label == :windspeed, checkpoints)
    friction_checks = filter(c -> c.label == :friction_flux, checkpoints)
    velocity_checks = filter(c -> c.label == :velocity_cubic, checkpoints)

    last_is_grounded_dense(call) =
        call.htp0 <= call.h0 && call.rho0 > call.p.met.rhoa

    average_wind = first_per_branch(windspeed_checks) do checkpoint
        call = checkpoint.state.call
        result = checkpoint.state.result
        u2 = GasDispersion.slab.windspeed(result.htp, call.p.wps)
        result.uab == u2 ? :wind_cap : :average
    end

    momentum_flux = first_per_branch(friction_checks) do checkpoint
        iszero(checkpoint.state.call.sfu) ? :zero_flux : :adjusted_flux
    end

    momentum_velocity = first_per_branch(velocity_checks) do checkpoint
        last_is_grounded_dense(checkpoint.state.call) ? :grounded_dense : :other_state
    end

    gravity_velocity = first_per_branch(filter(velocity_checks) do checkpoint
        last_is_grounded_dense(checkpoint.state.call)
    end) do checkpoint
        call = checkpoint.state.call
        call.rho < call.p.met.rhoa ? :below_ambient : :at_or_above_ambient
    end

    downwind_velocity = first_per_branch(velocity_checks) do checkpoint
        call = checkpoint.state.call
        result = checkpoint.state.result
        if !last_is_grounded_dense(call)
            :momentum_only
        elseif iszero(result.utg3)
            :zero_gravity
        elseif result.utg3 > (4 * result.ut0^3)/27
            :excessive_gravity
        else
            :cubic_solution
        end
    end

    # Example extension for another function:
    # new_behavior = first_per_branch(new_checks) do checkpoint
    #     condition(checkpoint) ? :new_branch : :existing_branch
    # end
    # Add `new_behavior` to the returned tuple and map it in the TSV writer.
    return (;
        average_wind,
        momentum_flux,
        momentum_velocity,
        gravity_velocity,
        downwind_velocity
    )
end

# Keep labels here in sync with eval_coverage_examples and the expected branch
# sets in eval_tests.jl. For example, a new downwind route can be added before
# the cubic fallback as `new_condition && return "new_downwind_path"`.
function eval_test_branch(name, case, params, current_step, current_thermo, last)
    if name == "average_wind_velocity"
        u2 = GasDispersion.slab.windspeed(case.plume_top, params.ambient_air.wind)
        return case.expected == u2 ? "wind_cap" : "average"
    elseif name == "downwind_momentum_flux"
        return iszero(current_step.sfu) ? "zero_flux" : "adjusted_flux"
    elseif name == "downwind_momentum_velocity"
        grounded_dense = last.grounded == Grounded() && last.dense == DensePlume()
        return grounded_dense ? "grounded_dense" : "other_state"
    elseif name == "gravity_driven_velocity"
        return current_thermo.rho < params.ambient_air.rhoa ?
            "below_ambient" : "at_or_above_ambient"
    elseif name == "downwind_velocity"
        grounded_dense = last.grounded == Grounded() && last.dense == DensePlume()
        grounded_dense || return "momentum_only"
        ug3 = GasDispersion.slab.gravity_driven_velocity(
            case.half_width, current_step, current_thermo, params
        )
        iszero(ug3) && return "zero_gravity"
        ue = GasDispersion.slab.downwind_momentum_velocity(
            case.plume_top, current_step, current_thermo, last, params
        )
        return ug3 > (4 * ue^3)/27 ? "excessive_gravity" : "cubic_solution"
    end
    throw(ArgumentError("Unknown eval test function: $name"))
end

# TSV schema: when adding an input, update this header, eval_test_row, and
# eval_test_parameters together so fixture values remain aligned.
const EVAL_TEST_COLUMNS = [
    "name", "branch", "expected", "plume_top", "half_width",
    "current_r", "current_bbv", "current_bv", "current_g", "current_gw",
    "current_zc", "current_sfu", "current_sfy", "current_sfz",
    "current_cm", "current_rho",
    "previous_r", "previous_bbv", "previous_bv", "previous_cm",
    "previous_rho", "previous_u", "previous_uab", "previous_b",
    "previous_bb", "previous_h", "previous_vg", "previous_wc",
    "previous_htp", "previous_grounded", "previous_dense",
    "ambient_rhoa", "ambient_cmwa", "ambient_ta",
    "wind_z0", "wind_ala0", "wind_zl", "wind_hmx", "wind_zt",
    "wind_cu1", "wind_cu2", "wind_uastr", "wind_xk"
]

# TSV export: this maps trace result fields to each test's expected value.
function eval_test_row(name, branch, checkpoint)
    call = checkpoint.state.call
    result = checkpoint.state.result
    wind = call.p.wps
    expected_field = getproperty((
        average_wind_velocity = :uab,
        downwind_momentum_flux = :sfue,
        downwind_momentum_velocity = :ut0,
        gravity_driven_velocity = :utg3,
        downwind_velocity = :ut2
    ), name)
    plume_top = hasproperty(result, :htp) ? result.htp : call.htp
    half_width = hasproperty(result, :bb) ? result.bb : call.bb

    # Example: add `new_eval_function = :legacy_result` to expected_field,
    # then add its invocation inputs to EVAL_TEST_COLUMNS and this row.
    return Any[
        String(name), String(branch), getproperty(result, expected_field),
        plume_top, half_width,
        call.r, call.bbv, call.bv, call.g, call.gw, call.zc,
        call.sfu, call.sfy, call.sfz, call.cm, call.rho,
        call.r0, call.bbv0, call.bv0, call.cm0, call.rho0,
        call.u0, call.uab0, call.b0, call.bb0, call.h0,
        call.vg0, call.wc0, call.htp0,
        call.htp0 <= call.h0 ? 1 : 0, call.rho0 > call.p.met.rhoa ? 1 : 0,
        call.p.met.rhoa, call.p.met.cmwa, call.p.met.ta,
        wind.z0, wind.ala0, wind.zl, wind.hmx, wind.zt,
        wind.cu1, wind.cu2, wind.uastr, wind.xk
    ]
end

"""Write one portable delimited test row for each observed eval branch."""
function write_eval_coverage_data(path, checkpoints)
    coverage = eval_coverage_examples(checkpoints)
    rows = Vector{Vector{Any}}()
    test_functions = (
        average_wind_velocity = coverage.average_wind,
        downwind_momentum_flux = coverage.momentum_flux,
        downwind_momentum_velocity = coverage.momentum_velocity,
        gravity_driven_velocity = coverage.gravity_velocity,
        downwind_velocity = coverage.downwind_velocity
    )
    # Example: add `new_eval_function = coverage.new_behavior` here after
    # returning `new_behavior` from eval_coverage_examples.
    for (name, branches) in pairs(test_functions)
        for branch in sort!(collect(keys(branches)))
            push!(rows, eval_test_row(name, branch, branches[branch]))
        end
    end
    table = Matrix{Any}(undef, length(rows) + 1, length(EVAL_TEST_COLUMNS))
    table[1, :] = EVAL_TEST_COLUMNS
    for (i, row) in enumerate(rows)
        table[i + 1, :] = row
    end
    writedlm(path, table, '\t')
    return nothing
end

function read_eval_coverage_data(path)
    data, headers = readdlm(path, '\t', Any, '\n'; header=true)
    names = Tuple(Symbol.(vec(headers)))
    return [NamedTuple{names}(Tuple(row)) for row in eachrow(data)]
end

# Test-case reconstruction: rebuild the typed arguments required by eval methods.
function eval_test_parameters(case)
    # Example: for a new scalar argument, add its TSV column and read it with
    # `f(:new_argument)` here before passing it to the tested function.
    f(name) = Float64(getproperty(case, name))
    wind = GasDispersion.slab.WindProfile(
        f(:wind_z0), f(:wind_ala0), f(:wind_zl), f(:wind_hmx),
        f(:wind_zt), f(:wind_cu1), f(:wind_cu2), f(:wind_uastr), f(:wind_xk)
    )
    computed_air = Air(f(:ambient_cmwa), f(:ambient_ta), wind)
    ambient_air = Air{Float64}(
        computed_air.wmae, computed_air.wma, computed_air.wmw,
        computed_air.cmwa, computed_air.cpaa, computed_air.cpa,
        computed_air.cpwv, computed_air.cpwl, f(:ambient_rhoa),
        computed_air.rhowl, computed_air.ta, computed_air.tref,
        computed_air.dhw, computed_air.dhw0, computed_air.antoine,
        computed_air.wind
    )
    source = Source(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
                    Antoine(0.0, 0.0, 0.0))
    params = ReleaseParameters(source, ambient_air)
    current_step = IntegratedStep(
        f(:current_r), f(:current_bbv), f(:current_bv), f(:current_g),
        f(:current_gw), f(:current_zc), 0.0, 0.0, f(:current_sfu),
        f(:current_sfy), f(:current_sfz)
    )
    current_thermo = ThermodynamicState(
        f(:current_cm), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        f(:current_rho), 0.0
    )
    previous_thermo = ThermodynamicState(
        f(:previous_cm), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        f(:previous_rho), 0.0
    )
    previous_eval = EvalState(
        f(:previous_u), f(:previous_uab), f(:previous_b), f(:previous_bb),
        0.0, f(:previous_h), 0.0, f(:previous_vg), f(:previous_wc),
        f(:previous_htp), true
    )
    previous_step = IntegratedStep(
        f(:previous_r), f(:previous_bbv), f(:previous_bv), 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    )
    grounded = f(:previous_grounded) != 0 ? Grounded() : Lofted()
    dense = f(:previous_dense) != 0 ? DensePlume() : LightPlume()
    last = PlumeState(
        nothing, grounded, dense, previous_step, previous_thermo, previous_eval
    )
    return params, current_step, current_thermo, last
end
