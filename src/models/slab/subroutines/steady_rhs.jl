"""Pure steady-state phase state and RHS for the OrdinaryDiffEq backend."""

"""
Complete phase state carried between steady integration substeps.

Besides the 11 values integrated by the ODE solver, this holds the derived
thermodynamic, geometric, and entrainment quantities needed by the next step.
The `g`, `gw`, `sft`, `sfu`, `sfy`, and `sfz` fields are per-step accumulators
and are cleared when preparing a new loop base state.
"""
struct SLAB_Steady_Phase_State{F <: AbstractFloat}
    r::F
    bbv::F
    bv::F
    g::F
    gw::F
    sft::F
    sfu::F
    sfy::F
    sfz::F
    zc::F
    qint::F
    h::F
    b::F
    bb::F
    rho::F
    t::F
    u::F
    uab::F
    beta::F
    vg0::F
    vg::F
    wc::F
    htp::F
    w::F
    v::F
    vx::F
    cm::F
    cmw::F
    cmwv::F
    cmev::F
    cp::F
    cv::F
    ft::F
    fu::F
    fv::F
    fw::F
    fug::F
    ubs2::F
end

"""Control values shared by the steady RHS and updated between substeps."""
struct SLAB_Steady_Controls{F <: AbstractFloat}
    rmi::F
    alfg::F
    sru0::F
    bbx::F
end

"""
Backend-neutral inputs for one steady integration interval.

`base` is the current full phase state; `controls` and `idpf` provide the
remaining model configuration, while `x0`/`x1` delimit this interval.
"""
struct SLAB_Steady_IntegratorInput{P,S,I <: Integer,F <: AbstractFloat,C,K}
    params::P
    base::S
    idpf::I
    x0::F
    x1::F
    controls::C
    solver_kwargs::K
end

"""
Reference values carried by the legacy steady loop.

These are distinct from the projected phase state: the legacy equations retain
selected prior-step reference values (including `vg`) while advancing the
current phase state.
"""
struct SLAB_Steady_Reference_State{F <: AbstractFloat}
    bbv::F
    bv::F
    zc::F
    r::F
    qint::F
    t::F
    cmev::F
    cm::F
    cmw::F
    cmwv::F
    cp::F
    h::F
    u::F
    uab::F
    b::F
    bb::F
    rho::F
    vg::F
    wc::F
    htp::F
    beta::F
    ubs2::F
end

"""Reference values and the previous crosswind velocity used to start a step."""
struct SLAB_Steady_StepState{R,F <: AbstractFloat}
    reference::R
    ug::F
end

"""Reusable scratch arrays for one legacy RK4 step."""
struct SLAB_Steady_Workspace{F <: AbstractFloat}
    f::Vector{F}
    sum::Vector{F}
    dy::Vector{F}
    dxxi::Vector{F}
    dxrk::Vector{F}
end

"""Inputs grouped for a backend's single steady integration step."""
struct SLAB_Steady_StepInput{I,S,W}
    input::I
    state::S
    workspace::W
end

function _slab_steady_reference_update(state::SLAB_Steady_Phase_State,
                                       controls::SLAB_Steady_Controls, rhoa)
    reference = _slab_steady_reference_state(state)

    alfg = controls.alfg
    srug = 0.0
    if !(state.htp > state.h)
        if state.rho > rhoa
            alfg = 0.25
            srug = 0.5 * alfg * grav * (state.rho - rhoa) * state.bb * state.h^2
        else
            alfg = 0.0
        end
    end
    sru0 = state.r * state.u - state.r * (1 - state.cm) * state.uab + srug
    next_controls = SLAB_Steady_Controls(controls.rmi, alfg, sru0, controls.bbx)
    return reference, next_controls
end

struct SLAB_Steady_Transient_Handoff{V,F <: AbstractFloat,I <: Integer}
    vars::V
    dt::F
    index::I
end

"""
Outputs of the steady phase before any transient continuation is run.

The shared loop returns the sampled steady vectors, optional transient handoff,
the solver's solution representation, and any native callback storage.
"""
struct SLAB_Steady_Phase_Result{V,T,O,S}
    steady_state::V
    transient::T
    ode_solution::O
    saved_values::S
end

"""
Create the first complete phase state from initialized loop values and vectors.

The reduced ODE accumulators start at zero, while the remaining fields are
initialized from the matching vector index and `SLAB_Loop_Init`.
"""
function _slab_steady_phase_state(vecs::SLAB_Vecs{F}, vars::SLAB_Loop_Init{I,F}, index::Integer=1) where {I,F}
    return SLAB_Steady_Phase_State(
        vars.r0, vars.bbv0, vars.bv0, zero(F), zero(F), zero(F), zero(F), zero(F), zero(F),
        vecs.zc[index], vecs.qint[index], vecs.h[index], vecs.b[index], vecs.bb[index],
        vecs.rho[index], vecs.t[index], vecs.u[index], vecs.uab[index], vecs.beta[index],
        vecs.vg[index], vecs.vg[index],
        vecs.wc[index], vars.htp0, vecs.w[index], vecs.v[index], vecs.vx[index],
        vecs.cm[index], vecs.cmw[index], vecs.cmwv[index],
        vecs.cmev[index], vars.cp0, vecs.cv[index], vars.ft, vars.fu, vars.fv, vars.fw, vars.fug, vars.ubs20)
end

"""
Build the reference state expected by the legacy step equations.

In particular, the prior `vg` field is used rather than `vg0`; preserving this
mapping keeps both integration backends aligned with the legacy loop.
"""
function _slab_steady_reference_state(state::SLAB_Steady_Phase_State)
    # The legacy loop carries state.vg (not state.vg0) into the next reference.
    return SLAB_Steady_Reference_State(state.bbv,state.bv,state.zc,state.r,
        state.qint,state.t,state.cmev,state.cm,state.cmw,state.cmwv,state.cp,state.h,
        state.u,state.uab,state.b,state.bb,state.rho,state.vg,state.wc,state.htp,
        state.beta,state.ubs2)
end


"""
Prepare a phase state for the next steady substep.

All evolving physical fields are retained; only integration accumulators are
reset because each substep starts its solve relative to a fresh base state.
"""
function _slab_steady_loop_state(state::SLAB_Steady_Phase_State{F}) where {F}
    return SLAB_Steady_Phase_State(state.r,state.bbv,state.bv,
        zero(F),zero(F),zero(F),zero(F),zero(F),zero(F),state.zc,state.qint,
        state.h,state.b,state.bb,state.rho,state.t,state.u,state.uab,state.beta,
        state.vg0,state.vg,state.wc,state.htp,state.w,state.v,state.vx,state.cm,
        state.cmw,state.cmwv,state.cmev,state.cp,state.cv,state.ft,state.fu,state.fv,
        state.fw,state.fug,state.ubs2)
end


