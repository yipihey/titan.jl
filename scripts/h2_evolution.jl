# Experimental line-coupled time integration. Keep distinct from the flagship.
include("experiment.jl")
include("h2_inputs.jl")
import Titan
using Titan.Trbdf2: H2Coupling, initialize_h2!

function run_coupled(args)
    root,dir,action,count = args[1:4]
    tables = H2Inputs.load(root)
    if action == "resume"
        length(args) == 4 || error("Resume uses saved inputs only")
        prob = Experiment.restore(dir)
        lines = H2Coupling(tables,prob.st.nz)
    else
        action == "start" || error("Use start or resume")
        nz = parse(Int,args[5])
        st,cfg,bc = Titan.ABN02.production(:eulerian;nz,h2_tables=tables)
        d = Titan.Config.config_to_dict(cfg)
        d["hydro"]["compatible_gravity_work"] = true
        if length(args)>5
            d["solver"]["h2_coupling_tol"] = parse(Float64,args[6])
        end
        cfg = Titan.Config.config_from_dict(d)
        lines = H2Coupling(tables,nz)
        mkdir(dir)
        initialize_h2!(st,cfg,bc,lines)
        prob = (;st,cfg,bc)
        Experiment.initialize(dir,prob)
        Experiment.toml(joinpath(dir,"study.toml"),Dict("argv"=>args,"purpose"=>"experimental coupled H2",
            "source"=>readchomp(`git rev-parse HEAD`),"dirty"=>!isempty(readchomp(`git status --porcelain`)),
            "julia"=>string(VERSION),"threads"=>Threads.nthreads()))
    end
    Experiment.run(dir,prob,parse(Int,count),Inf,1,1,Inf;lines)
end
abspath(PROGRAM_FILE) == (@__FILE__) && run_coupled(ARGS)
