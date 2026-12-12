Base.@kwdef struct SolverOptions{I<:Integer,F<:AbstractFloat}
    legacy_flag::Bool = true
    thermo_max_iterations::I = 15
    thermo_abs_error::F = 0.001
    eval_max_iterations::I = 11
    eval_rel_error::F = 0.001
end