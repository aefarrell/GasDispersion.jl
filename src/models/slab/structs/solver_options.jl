struct SolverOptions{I,F}
    legacy_flag::Bool
    thermo_max_iterations::I
    thermo_abs_error::F
    
    function SolverOptions(;legacy_flag=true, thermo_max_iterations::I=15, thermo_abs_error::F=0.001) where {I,F}
        new{I,F}(legacy_flag, thermo_max_iterations, thermo_abs_error)
    end
end