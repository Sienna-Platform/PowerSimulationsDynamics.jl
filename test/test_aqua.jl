@testset "Aqua" begin
    Aqua.test_unbound_args(PSID)
    Aqua.test_undefined_exports(PSID)
    Aqua.test_ambiguities(PSID)
    Aqua.test_stale_deps(PSID)
    Aqua.test_deps_compat(PSID)
end
