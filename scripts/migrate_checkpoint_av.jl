# Migrate a checkpoint written before the tensor-AV port: stored TOML keys av_coeff / av_linear / av_zone_width are replaced by
# the production AV keys (av_zone = 2, cq1 = 0, cq2 = 1, cqvis = 4/3; there is no numerical map from the old von Neumann-Richtmyer
# C_Q).  Writes a NEW file (never in place); state arrays are untouched.
#   julia --project=. scripts/migrate_checkpoint_av.jl <in.h5> <out.h5>
using HDF5

function migrate_checkpoint_av(src::AbstractString, dst::AbstractString)
    abspath(src) == abspath(dst) && error("refusing to migrate in place: give a new output path")
    ispath(dst) && error("output exists: $dst")
    cp(src, dst)
    h5open(dst, "r+") do f
        t = read_attribute(f, "config_toml")
        if occursin("av_coeff", t)
            old_vals = [m.match for m in eachmatch(r"(av_coeff|av_linear|av_zone_width) = [^\n]*", t)]
            println("migrating $src: replacing OLD AV settings [", join(old_vals, ", "), "]")
            println("  NEW AV settings: cq1 = 0.0, cq2 = 1.0, cqvis = 1.3333333333333333, av_zone = 2.0 (no numerical map from the old C_Q)")
            t = replace(t, r"av_coeff = [^\n]*\n" => "av_zone = 2.0\ncq1 = 0.0\ncq2 = 1.0\ncqvis = 1.3333333333333333\n")
            t = replace(t, r"av_linear = [^\n]*\n" => "")
            t = replace(t, r"av_zone_width = [^\n]*\n" => "")
            delete_attribute(f, "config_toml"); write_attribute(f, "config_toml", t)
        end
    end
    return dst
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: migrate_checkpoint_av.jl <in.h5> <out.h5>")
    println("wrote ", migrate_checkpoint_av(ARGS[1], ARGS[2]))
end
