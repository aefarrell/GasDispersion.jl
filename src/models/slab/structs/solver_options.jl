struct SolverOptions{I<:Integer,F<:AbstractFloat}
    legacy_flag::Bool
    thermo_max_iterations::I
    thermo_abs_error::F
    eval_max_iterations::I
    eval_rel_error::F
end

function SolverOptions(::Type{I}=Int64, ::Type{F}=Float64;
                       legacy_flag=true,
                       thermo_max_iterations=15,
                       thermo_abs_error=0.001,
                       eval_max_iterations=11,
                       eval_rel_error=0.001) where {I<:Integer,F<:AbstractFloat}
    SolverOptions{I,F}(legacy_flag,
                       I(thermo_max_iterations), 
                       F(thermo_abs_error),
                       I(eval_max_iterations),
                       F(eval_rel_error))
end