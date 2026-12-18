# Compare the actual solver option to the archived process-local experiments.
using Titan, LinearAlgebra
using Titan.NewtonKrylov: NKWorkspace
using Titan.Trbdf2: advance_step!
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("burning_fixture.jl")

function check_state(trial,ref,location)
    if !isequal(trial,ref)
        fields = [k for k in fieldnames(typeof(ref)) if !isequal(getfield(trial,k),getfield(ref,k))]
        error("Changed saved state at $location in $fields")
    end
end

function replay(archive,out,name,n)
    last_only = name in TYPED_BURNING_TRIALS
    @assert last_only || name in ("native","gravity","finer","balanced","refined","guard","guardfine")
    (;st,cfg,bc) = Experiment.reference("deuterium",-1.)
    final_clock = Titan.State.clock_after(st.time,st.time_lo,st.dt_next)
    base = Titan.Config.config_to_dict(cfg)
    base["hydro"]["compatible_gravity_work"] = name!="native"
    expected = Titan.Config.config_from_dict(base)
    if last_only || name in ("balanced","refined","guard","guardfine")
        base["hydro"]["balanced_isotope_flux"] = true
    end
    if last_only || name in ("guard","guardfine")
        base["solver"]["isotope_projection"] = "underflow"
    end
    cfg = Titan.Config.config_from_dict(base)
    last_only && (expected=cfg)
    L = Experiment.check_layout(st,cfg)
    fresh() = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    nk = fresh()
    dir = joinpath(archive,name)
    header,rows... = readlines(joinpath(dir,"steps.csv"))
    keys = Tuple(Symbol.(split(header,',')))
    count_steps = count(line->parse(Int,first(split(line,',')))==n,rows)
    i = 0
    for line in rows
        r = NamedTuple{keys}(Tuple(split(line,',')))
        parse(Int,r.n)==n || continue
        i += 1
        @assert parse(Int,r.i)==i
        path = joinpath(dir,string(n))
        if last_only
            i==count_steps || continue
            @assert i>1
            st,restored = load_checkpoint(joinpath(path,"end-$(i-1).h5"))
            @assert cfg==restored
        end
        ref,c = load_checkpoint(joinpath(path,"end-$i.h5"))
        tr,d = load_checkpoint(joinpath(path,"tr-$i.h5"))
        @assert c==d==expected
        dt_cap = parse(Float64,r.dt_cap)
        mid = copy(st)
        gm = nk.gmres_total
        timing = @timed advance_step!(st,nk,cfg,bc,L;dt_cap,st_g_out=mid)
        sol = timing.value
        @assert sol.ok && sol.mode==:trbdf2 && sol.dt_used==parse(Float64,r.dt_used)
        check_state(mid,tr,(name,n,i,:tr))
        check_state(st,ref,(name,n,i,:end))
        gmres = nk.gmres_total-gm
        @assert gmres==parse(Int,r.gmres) && sol.niters==parse(Int,r.niters)
        @assert sol.err_est==parse(Float64,r.err_est)
        # Before each subsequent step check serialized settings and
        # continue with the actual reloaded state and a fresh workspace.
        file = joinpath(out,"$name-$n-$i.h5")
        save_checkpoint(file,st,cfg)
        loaded,restored = load_checkpoint(file)
        @assert cfg==restored
        check_state(loaded,st,(name,n,i,:reload))
        st,cfg,nk = loaded,restored,fresh()
        row = (;name,n,i,sol.dt_used,sol.niters,gmres,sol.err_est,
               wall_s=timing.time,compile_s=timing.compile_time,bytes=timing.bytes,
               peak_rss_bytes=Sys.maxrss())
        Experiment.append_row(joinpath(out,"work.csv"),row)
        println(row)
        flush(stdout)
    end
    @assert i>0 && (st.time,st.time_lo)==final_clock
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
if first(ARGS)=="--last"
    _,archive,out,name = ARGS
    @assert name in TYPED_BURNING_TRIALS
    include("isotope_arithmetic.jl")
    burning_arithmetic(name)
    mkdir(out)
    for n in (8,16,32)
        Base.invokelatest(replay,archive,out,name,n)
    end
    exit()
end
archive,out = ARGS[1:2]
mkdir(out)
for item in ARGS[3:end]
    name,n = split(item,":")
    @assert !(name in TYPED_BURNING_TRIALS)
    replay(archive,out,name,parse(Int,n))
end
