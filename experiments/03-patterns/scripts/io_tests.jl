# Serialization-only check: no numerical module, solver or experiment is loaded.
using Test, TOML, Printf
include(joinpath(@__DIR__, "..", "src", "io.jl"))
include(joinpath(@__DIR__, "io_testcases.jl"))
