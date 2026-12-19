# Check an unmodified, fully checkpointed restart against a parent trajectory.
# Run with the longer run directory first and the fresh-process branch second.
using Titan, Test
include("../scripts/experiment.jl")

function history(dir,file,lo,hi)
    lines = readlines(joinpath(dir,file))
    rows = filter(lines[2:end]) do row
        lo <= parse(Float64,first(split(row,','))) <= hi
    end
    first(lines),rows
end

@testset "H₂ coupled continuation from a saved step" begin
    parent,branch = ARGS
    st,cfg,bc = Experiment.restore(branch)
    files = sort(filter(f->occursin(r"^ck_\d+\.h5$",f),readdir(joinpath(branch,"ck"))))
    initial,_ = load_checkpoint(joinpath(branch,"ck",first(files)))
    lo,hi = initial.step,st.step
    @test 0 < lo < hi && length(files) == hi-lo+1
    @test st.nh2lev > 0 && cfg.microphysics.include_h2_ali
    @test read(joinpath(parent,"boundary.toml")) == read(joinpath(branch,"boundary.toml"))
    for (i,file) in enumerate(files)
        a,ca = load_checkpoint(joinpath(parent,"ck",file))
        b,cb = load_checkpoint(joinpath(branch,"ck",file))
        @test a.step == lo+i-1
        @test ca == cb == cfg
        @test isequal(a,b)
    end
    for file in ("diagnostics.csv","export/track.csv","conservation.csv","h2_stages.csv")
        start = file in ("diagnostics.csv","export/track.csv") ? lo : lo+1
        header,rows = history(branch,file,start,hi)
        @test length(rows) >= hi-start+1
        @test (header,rows) == history(parent,file,start,hi)
    end
    # Offsets and file sizes differ because the parent starts at zero.
    function frames(dir)
        index = joinpath(dir,"export","frames.json")
        fields,units,scalars,records = Titan.ExplorerFrame._read_index(index)
        (fields,units,scalars),records
    end
    schema,reference = frames(parent)
    other,records = frames(branch)
    @test schema == other
    @test length(records) == length(files)
    step = only(findall(==("step"),schema[3]))
    function payload(dir,fr)
        open(joinpath(dir,"export","frames.f32")) do io
            seek(io,fr.off)
            read!(io,Vector{UInt8}(undef,sizeof(Float32)*fr.n*length(schema[1])))
        end
    end
    for (i,b) in enumerate(records)
        @test b.s[step] == lo+i-1
        a = only(filter(r->r.s[step]==b.s[step],reference))
        @test isequal(a.s,b.s) && a.n == b.n
        @test payload(parent,a) == payload(branch,b)
    end
end
