using Test, Documenter, GasDispersion
using DelimitedFiles: readdlm

const GROUP = get(ENV,"GROUP","All")

if GROUP ∈ ["All", "Base"]
    @testset "GasDispersion.jl tests" begin
        @test_throws MethodError scenario_builder()

        @test_throws MethodError plume()

        @test_throws MethodError puff()
    end
    # base tests
    include("base/base_types_tests.jl")

    # testing plot recipes
    include("base/recipe_tests.jl")

    # testing utilities
    include("utils/util_tests.jl")
    include("depreciation/depreciation_tests.jl")

    # testing source models
    include("source_models/jet_source_tests.jl")

    # testing dispersion models
    include("models/gaussian_plume_tests.jl")
    include("models/gaussian_ml_tests.jl")
    include("models/gaussian_puff_tests.jl")
    include("models/intpuff_tests.jl")
    include("models/palazzi_tests.jl")
    include("models/simple_jet_tests.jl")
    include("models/britter_mcquaid_plume_tests.jl")
    include("models/britter_mcquaid_puff_tests.jl")

end

if GROUP ∈ ["All", "Base", "SLAB"]
    # submodule tests
    include("models/slab_sub_thermo_tests.jl")

    # testing full expected behaviour of SLAB
    include("models/slab_tests.jl")
end

# some doc tests don't work with julia 1.3, because of Documenter
# but I still want to run them in the tests sometimes
if GROUP ∈ ["All", "Doc"] && VERSION >= v"1.4"
    doctest(GasDispersion, fix=false)
end

# package extension tests only run on versions that can use
# package extensions
if GROUP ∈ ["All", "Ext"] && VERSION >= v"1.9"
    proj_root = normpath(joinpath(@__DIR__, ".."))
    ext_test_dir = joinpath(@__DIR__, "exts")
    
    import Pkg
    Pkg.activate(ext_test_dir)
    Pkg.develop(path=proj_root)
    Pkg.instantiate()

    include(joinpath(ext_test_dir,"clapeyron_ext_tests.jl"))
end