# Shared by the full experiment suite and the serialization-only entrypoint.
@testset "io_roundtrip" begin
    data = Dict{String,Any}(
        "meta" => Dict{String,Any}("version" => "1.10.11", "count" => 3,
            "ok" => true, "values" => [1.5, -2.25e-9], "label" => "exp03"),
        "nested" => Dict{String,Any}("inner" => Dict{String,Any}("x" => 0.25)),
        "quoted.key" => "line\n\"quote\"\\path α",
        "empty" => String[],
        "sentinels" => [toml_safe(NaN), toml_safe(Inf), toml_safe(-Inf)],
    )
    io = IOBuffer()
    @test dump_toml(io, data) === nothing
    @test TOML.parse(String(take!(io))) == data
    @test toml_safe(2.5) === 2.5
    @test toml_safe("kept") == "kept"
    @test data["sentinels"] == ["NA", "NA", "NA"]

    hdr = ["a", "b", "c"]
    rows = [Any[1, 2.5, "x"], Any[3, NaN, true]]
    io = IOBuffer()
    @test write_csv(io, hdr, rows) === nothing
    csv = String(take!(io))
    @test split(csv, '\n') == ["a,b,c", "1,2.5,x", "3,NA,true", ""]
    @test fmt_val(nothing) == "-"

    mktempdir() do dir
        path = joinpath(dir, "summary.toml")
        @test dump_toml(path, data) === nothing
        @test TOML.parsefile(path) == data
        path = joinpath(dir, "summary.csv")
        @test write_csv(path, hdr, rows) === nothing
        @test read(path, String) == csv
    end
    failures = FailLog()
    @test record!(failures, Any["test", "failure retained"]) === failures
    @test failures.rows == [Any["test", "failure retained"]]
end
