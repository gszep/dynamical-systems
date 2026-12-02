# Artifact I/O: CSV writers, a structured failure log, and TOML output.
#
# CSV values are pre-formatted: floats via %.10g (non-finite -> "NA"), bools as
# true/false, everything else via string(). The declared Julia >=1.10 runtime
# provides TOML.print. Callers use toml_safe for the artifact's "NA" sentinel
# convention; vector-valued diagnostics use homogeneous string arrays.

mutable struct FailLog
    rows::Vector{Vector{Any}}
end

FailLog() = FailLog(Vector{Vector{Any}}())

function record!(fl::FailLog, vals::Vector{Any})
    push!(fl.rows, vals)
    return fl
end

fmt_val(v::Float64) = isfinite(v) ? @sprintf("%.10g", v) : "NA"
fmt_val(v::Int) = string(v)
fmt_val(v::Bool) = v ? "true" : "false"
fmt_val(v::UInt64) = string(v)
fmt_val(v::Symbol) = string(v)
fmt_val(v::AbstractString) = String(v)
fmt_val(::Nothing) = "-"
fmt_val(v) = string(v)

function write_csv(io::IO, header::Vector{String}, rows::Vector{Vector{Any}})
    println(io, join(header, ","))
    for row in rows
        println(io, join([fmt_val(v) for v in row], ","))
    end
    return nothing
end

function write_csv(path::AbstractString, header::Vector{String}, rows::Vector{Vector{Any}})
    open(path, "w") do io
        write_csv(io, header, rows)
    end
    return nothing
end

# Preserve this artifact's "NA" convention (TOML itself supports nonfinite floats).
toml_safe(v::Float64) = isfinite(v) ? v : "NA"
toml_safe(v) = v

function dump_toml(io::IO, data::Dict{String,Any})
    TOML.print(io, data)
    return nothing
end

function dump_toml(path::AbstractString, data::Dict{String,Any})
    open(path, "w") do io
        dump_toml(io, data)
    end
    return nothing
end
