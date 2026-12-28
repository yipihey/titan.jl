# Apply only the prediction acceptance change from f9823f8d in a private process.
include(abspath("scripts/graded_line_options.jl"))

if ARGS[4]!="science"
    include("../adapter.jl")
    method[] = :opaque
end

if ARGS[4]=="upstream"
    path = joinpath(dirname(pathof(Titan)),"solver","H2Coupling.jl")
    source = read(path,String)
    first = findfirst("function _solve_stage!(lines::H2Coupling",source)
    stop = findnext("\n_with_budget(",source,last(first))
    body = source[first.start:stop.start-1]
    for (a,b) in (("(θ == 0.5 || predicted)","θ == 0.5"),("if small && !predicted","if small"))
        @assert count(a,body)==1
        global body = replace(body,a=>b)
    end
    Base.include_string(Titan.Trbdf2,body,path)
end

function sample(lit,root,out,label,steps...)
    @assert label in ("baseline","upstream","science","first")
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    mkdir(out)
    tables = replay_tables(lit,root)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    initial = nothing
    for (n,i) in enumerate(parse.(Int,steps))
        paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",k)) for k in (i-1,i)]
        (st,a),(ref,b) = load_checkpoint.(paths)
        @assert a==b && st.step+1==ref.step==i
        d = Titan.Config.config_to_dict(a)
        label=="science" && (d["solver"]["h2_opaque_core"] = true)
        cfg = Titan.Config.config_from_dict(d)
        @assert Titan.Config.config_to_dict(cfg)==d
        result = line_trial(tables,st,ref,cfg,bc,out,n==1 ? "warmup" : label)
        @assert result !== nothing
        if n==1
            initial = result.st
        else
            i==parse(Int,steps[1]) && @assert isequal(initial,result.st)
            save_checkpoint(joinpath(out,"$i.h5"),result.st,cfg)
            Experiment.append_row(joinpath(out,"inputs.csv"),(;step=i,start=Experiment.digest(paths[1]),stop=Experiment.digest(paths[2])))
        end
    end
end
sample(ARGS...)
