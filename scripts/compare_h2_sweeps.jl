# Compare two implementations of the H₂ formal solution in one process.
# BASE is a trusted local solver checkout. Both solvers use the candidate's
# gas state extraction, collision data, quadrature controls and tolerance.
# By default the active project is the candidate. With --candidate,
# keep the active solver for input preparation and load only the candidate
# line module from the supplied checkout.
# Arguments: [--candidate] CHECKOUT TABLES NEW_OUT PAIRS RUN STEP [RUN STEP ...]
using Titan, SHA
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
using Titan.Trbdf2: _line_snapshot, _transfer_inputs, _line_continuum
using Titan.Residuals: build_old_stage, EqLayout

module Reference
using Titan: Constants, MeshMotion, H2Levels, FermiDirac
end

function inputs(root,k,tables,table_root)
    path = joinpath(root,"ck","ck_"*lpad(string(k),9,'0')*".h5")
    st,cfg = load_checkpoint(path)
    st.step == k && cfg.microphysics.include_h2_ali &&
        cfg.microphysics.h2_tables_sha256 == tables.source_sha256 || error("Invalid input")
    Experiment.CIAInputs.prepare(table_root,cfg,tables)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    sink = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,EqLayout(cfg),st.dt_next,1.,nothing)
    x = _transfer_inputs(sink,cfg,bc)
    spectrum = _line_continuum(x,tables.model.transitions)
    (;x,spectrum,st,sha=Experiment.digest(path))
end

function transfer(solve!,ws,tables,x,continuum)
    solve!(ws,x.r,x.T,x.n...,continuum;u=x.u,T_cmb=x.T_cmb,tables,tol=1e-12)
end

function runner(code,tables,input)
    ws = code.H2ALIWorkspace(input.st.nz,tables.model)
    s = input.spectrum
    continuum = code.SpectralContinuum(s.χ,s.jν)
    solve! = code.solve_h2_ali!
    run = () -> transfer(solve!,ws,tables,input.x,continuum)
    (;ws,run)
end

const FIELDS = (:pops,:Jbar,:Lstar,:β_eff,:J_eff,:Λ_net,:Λ_coll,:Λ_cont,:luminosity)
bits(a) = reinterpret(UInt64,vec(a))

# Count velocity samples per transition in one formal sweep. Verify the
# optimized interval against every shell on each leg independently.
function ray_work(code,x,stats)
    grid = Titan.H2Lines._grid(x.T,x.u,2)
    rays = Titan.H2Lines._rays(x.r,x.u,1)
    length(grid.v)==stats.bins && length(rays)==stats.rays || error("Unexpected quadrature")
    total = active = local_bins = population = diagnostic = 0
    spans = Vector{UnitRange{Int}}(undef,length(x.T))
    nested = applicable(code._ray_bins,first(rays),grid,spans)
    for ray in rays
        bins = nested ? code._ray_bins(ray,grid,spans) : code._ray_bins(ray,grid)
        for leg in (-1,1), k in ray.first:length(x.T)
            total += stats.bins
            active += length(bins)
            kept = nested ? spans[k] : bins
            population += length(kept)
            diagnostic += leg==1 ? length(bins) : length(kept)
            if nested && k>ray.first
                issubset(kept,spans[k-1]) || error("Inconsistent Doppler envelope")
            end
            for b in eachindex(grid.v)
                if abs((grid.v[b]-leg*ray.shift[k])/grid.widths[k]) < 6
                    b in bins && b in kept || error("Omitted a nonzero profile")
                    local_bins += 1
                end
            end
        end
    end
    nested ? (;total,active,local_bins,population,diagnostic) : (;total,active,local_bins)
end

function compare_runs(out,root,k,tables,reps,table_root,implementations)
    input = inputs(root,k,tables,table_root)
    a,b = (runner(code,tables,input) for code in implementations)
    for i in 0:reps
        # Warm both implementations before sampling, alternating the order
        # to reduce systematic temperature and scheduling bias.
        function sample()
            if iseven(i)
                ta = @timed a.run()
                tb = @timed b.run()
            else
                tb = @timed b.run()
                ta = @timed a.run()
            end
            ta,tb
        end
        ta,tb = sample()
        stats = ta.value
        stats.converged && stats === tb.value || error("ALI iteration mismatch")
        bits(a.ws.pops) == bits(input.st.h2_pops) || error("Archived population mismatch")
        for name in FIELDS
            x,y = getproperty(a.ws,name),getproperty(b.ws,name)
            size(x)==size(y) && bits(x)==bits(y) || error("Different $name at step $k")
        end
        id = (;run=basename(root),step=k)
        if i==0
            if isdefined(last(implementations),:_ray_bins)
                counts = ray_work(last(implementations),input.x,stats)
                Experiment.append_row(joinpath(out,"support.csv"),(;id...,counts...))
            end
            for name in FIELDS
                x = getproperty(a.ws,name)
                sha = bytes2hex(sha256(reinterpret(UInt8,vec(x))))
                Experiment.append_row(joinpath(out,"fields.csv"),
                    (;id...,checkpoint=input.sha,name,count=length(x),sha))
            end
        else
            row = (;id...,pair=i,nz=input.st.nz,lines=a.ws.ntrans,stats...,
                base_s=ta.time,trial_s=tb.time,base_bytes=ta.bytes,trial_bytes=tb.bytes,
                escape_erg_s=last(a.ws.luminosity))
            Experiment.append_row(joinpath(out,"timings.csv"),row)
            println(row)
            flush(stdout)
        end
    end
end

function main(args;candidate=false)
    base,root,out = args[1:3]
    reps = parse(Int,args[4])
    length(args)>=6 && iseven(length(args)) && reps>0 || error("Expected BASE TABLES NEW_OUT PAIRS RUN STEP [RUN STEP ...]")
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("Expected a single CPU")
    tables = Experiment.H2Inputs.load(root)
    implementations = (Reference.H2Lines,Titan.H2Lines)
    candidate && (implementations=reverse(implementations))
    mkdir(out)
    for i in 5:2:length(args)
        compare_runs(out,args[i],parse(Int,args[i+1]),tables,reps,root,implementations)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    candidate = first(ARGS)=="--candidate"
    candidate && popfirst!(ARGS)
    Base.include(Reference,abspath(ARGS[1],"src","kinetics","H2Lines.jl"))
    Base.invokelatest(main,ARGS;candidate)
end
