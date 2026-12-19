# Compare two implementations of the H₂ formal solution in one process.
# BASE is a trusted local solver checkout. Both solvers use the candidate's
# gas state extraction, collision data, quadrature controls and tolerance.
# Arguments: BASE TABLES NEW_OUT PAIRS RUN STEP [RUN STEP ...]
include("experiment.jl")
using Titan, SHA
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

function compare_runs(out,root,k,tables,reps,table_root)
    input = inputs(root,k,tables,table_root)
    a,b = (runner(code,tables,input) for code in (Reference.H2Lines,Titan.H2Lines))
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

function main(args)
    base,root,out = args[1:3]
    reps = parse(Int,args[4])
    length(args)>=6 && iseven(length(args)) && reps>0 || error("Expected BASE TABLES NEW_OUT PAIRS RUN STEP [RUN STEP ...]")
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("Expected a single CPU")
    tables = Experiment.H2Inputs.load(root)
    mkdir(out)
    for i in 5:2:length(args)
        compare_runs(out,args[i],parse(Int,args[i+1]),tables,reps,root)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    Base.include(Reference,abspath(ARGS[1],"src","kinetics","H2Lines.jl"))
    Base.invokelatest(main,ARGS)
end
