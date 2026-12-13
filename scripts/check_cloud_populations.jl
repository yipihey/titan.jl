# Quantify discrepancies when exact endpoint replay fails. Never substitute
# reconstructed populations for saved ones or authorize a restart here.
using Titan
using Titan.Trbdf2: H2Coupling, check_h2_mode, _line_snapshot, _transfer!, build_old_stage
using Printf: @sprintf
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function population_errors(saved,replayed)
    size(saved) == size(replayed) || error("Inconsistent line grid")
    all(v -> all(x -> 0 <= x < Inf,v),(saved,replayed)) || error("Invalid population")
    d = abs.(saved-replayed)
    relative(x,y) = x == y ? 0. : abs(x-y)/max(x,y)
    # Nonnegative Float64 bit patterns order the representable values.
    spacing(x,y) = abs(reinterpret(Int64,abs(x))-reinterpret(Int64,abs(y)))
    (;different=count(!iszero,d),entries=length(d),peak=findmax(d),
      relative=findmax(relative.(saved,replayed)),ulps=findmax(spacing.(saved,replayed)))
end

function check_populations(tables,root,manifest,steps)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    for step in steps
        verify_cloud_inputs(root,manifest,step,step)
        s,cfg = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        s.step == step || error("Wrong step")
        lines = H2Coupling(tables,s.nz)
        check_h2_mode(s,cfg,lines)
        L = Experiment.check_layout(s,cfg)
        snap = _line_snapshot(s,build_old_stage(s,cfg),cfg,bc,L,s.dt_next,1.,nothing)
        _transfer!(lines,snap,cfg,bc)
        println((;step,population_errors(s.h2_pops,lines.ws.pops)...))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=4 || error("Expected TABLES RUN PREFIX STEP [...]")
    check_populations(replay_tables(ARGS[1],ARGS[2]),ARGS[2],ARGS[3],parse.(Int,ARGS[4:end]))
end
