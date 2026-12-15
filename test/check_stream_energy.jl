# Compare only independently accepted states. A changed duration is a
# controller result and never an equal-time error estimate.
include("check_stream_projection.jl")
include("../scripts/thin_flux.jl")

function energy_rows(path)
    header,data=Iterators.peel(readlines(path))
    keys=Tuple(Symbol.(split(header,',')))
    [NamedTuple{keys}(Tuple(split(line,','))) for line in data]
end

function check_gas(out,k,mode,dir,seed)
    held=mode in (:held,:combined,:free_held,:free_combined)
    exits=held ? energy_rows(joinpath(dir,"held.csv")) : []
    limit=seed.cfg.solver.h2_coupling_tol
    num(x)=parse(Float64,x)
    passes=Dict{Int,Float64}()
    corrections=stalled=0
    for r in exits
        @assert parse(Int,r.step)==k && num(r.limit)==limit
        @assert 0<=num(r.ratio)<Inf && (num(r.ratio)<=limit)==parse(Bool,r.pass)
        solve=parse(Int,r.solve)
        @assert !haskey(passes,solve)
        if parse(Bool,r.pass)
            passes[solve]=num(r.ratio)
        elseif r.site=="correction"
            corrections+=1
        else
            @assert r.site=="stalled"
            stalled+=1
        end
    end
    # Gas row in erg/s includes the held H₂ loss with positive sign.
    # change is (fresh minus held) * stage duration / shell acoustic energy.
    rows=energy_rows(joinpath(dir,"gas.csv"))
    stages=energy_rows(joinpath(dir,"stages.csv"))
    nz=seed.st.nz
    @assert length(rows)==nz*length(stages)
    for (i,s) in enumerate(stages)
        r=rows[(i-1)*nz+1:i*nz]
        solve=parse(Int,s.solve)
        @assert all(x->x.step==s.step && x.solve==s.solve && 0<num(x.scale)<Inf,r)
        @assert parse.(Int,getproperty.(r,:zone))==1:nz
        @assert parse(Int,s.thermalized)==0
        power=num.(getproperty.(r,:row))
        change=num.(getproperty.(r,:change))
        scale=num.(getproperty.(r,:scale))
        gas=num(s.dt).*power./scale
        fresh=gas.+change
        @assert findmax(abs,gas)==(num(s.ratio),parse(Int,s.node))
        @assert maximum(abs,change)==num(s.thermal)
        @assert num(s.dt)*sum(power)==num(s.gas_erg)
        held && @assert passes[solve]==num(s.ratio)<=limit
        retained=i>length(stages)-2
        Experiment.append_row(joinpath(out,"energy.csv"),
            (;step=k,mode,solve,retained,theta=num(s.theta),held_peak=maximum(abs,gas),
              change_peak=maximum(abs,change),fresh_peak=maximum(abs,fresh),
              fresh_shell=argmax(abs.(fresh)),held_erg=num(s.gas_erg),
              fresh_erg=sum(scale.*fresh),limit))
    end
    Experiment.append_row(joinpath(out,"exits.csv"),
        (;step=k,mode,checked=length(exits),passes=length(passes),corrections,stalled))
end

# For fully thin interior faces only, the local algebraic flux tie is
# independent of the old state. thin_faces requires bitwise agreement
# with the solver's raw flux residual. Skip the distinct transient IR row.
function check_lw(out,k,mode,st,cfg,bc)
    faces=thin_faces(st,cfg,bc;groups=3:3)
    @assert !isempty(faces)
    peak,zone=findmax(st.E[3,:])
    worst=argmax(r->abs(r.defect),faces)
    largest=argmax(r->r.relative,faces)
    ratios=[abs(r.flux+r.bath)/(C_LIGHT*max(r.left,r.right)) for r in faces
            if max(r.left,r.right)>0]
    power=maximum(r->face_area(st.r[r.face],true)*abs(C_LIGHT*r.defect),faces)
    Experiment.append_row(joinpath(out,"band.csv"),
        (;step=k,mode,thin=length(faces),peak,zone,face=worst.face,
          flux=worst.flux,target=C_LIGHT*worst.target-worst.bath,
          gap=abs(worst.defect)*C_LIGHT,over_peak=abs(worst.defect)/peak,
          relative=largest.relative,relative_face=largest.face,power,
          bound=isempty(ratios) ? missing : maximum(ratios),violations=count(>(1),ratios)))
    faces
end

function check_energy(lit,root,pin,schedule,control,out,folders)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    clocks=Dict((parse(Float64,r.time),parse(Float64,r.time_lo))=>parse(Int,r.step)
                for r in energy_rows(joinpath(control,"steps.csv")))
    cases=Dict{Int,Dict{Symbol,String}}()
    refinements=Dict{Tuple{Int,Int},String}()
    for folder in folders
        parts=startswith(folder,"--quarters=") ? 4 : startswith(folder,"--halves=") ? 2 : 0
        wien=startswith(folder,"--wien=")
        (parts>0 || wien) && (folder=split(folder,'=';limit=2)[2])
        for sub in readdir(folder)
            k=tryparse(Int,sub)
            isnothing(k) && continue
            if parts>0
                @assert !haskey(refinements,(k,parts))
                refinements[k,parts]=joinpath(folder,sub)
                continue
            end
            group=get!(cases,k,Dict{Symbol,String}())
            if wien
                @assert !haskey(group,:wien)
                group[:wien]=joinpath(folder,sub)
                continue
            end
            for dir in readdir(joinpath(folder,sub);join=true)
                mode=Symbol(basename(dir))
                @assert mode in (:held,:combined,:fixed,:control,:free,:free_held,:free_combined)
                @assert !haskey(group,mode)
                group[mode]=dir
            end
        end
    end
    @assert !isempty(cases) && all(key->haskey(cases,first(key)),keys(refinements))
    mkdir(out)
    for k in sort!(collect(keys(cases)))
        seed=native_trial(control,k-1,base)
        @assert seed.cfg==cfg
        @assert seed.cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
        geo=Rays.geometry(seed.st.r)
        inspect(mode,path,c)=inspect_path(out,k,mode,path,c,seed,geo,1)
        original=inspect(:original,control,base)
        a=original.state.st
        check_lw(out,k,:original,a,seed.cfg,bc)
        byclock=Dict((a.time,a.time_lo)=>(:original,original))
        comparisons=[:original=>original]
        for mode in sort!(collect(keys(cases[k]));by=string)
            dir=cases[k][mode]
            c=mode==:wien ? wien_contract(base) : projection_contract(base,dir,k,mode,a.dt)
            b=inspect(mode,dir,c)
            x=b.state.st
            mode==:wien && @assert x.dt==a.dt
            push!(comparisons,mode=>b)
            check_lw(out,k,mode,x,seed.cfg,bc)
            mode==:wien || check_gas(out,k,mode,dir,seed)
            if mode==:control
                @assert isequal(original.state.data,b.state.data)
                @assert all(iszero,values(compare_ends(original.state,b.state)))
            end
            clock=(x.time,x.time_lo)
            if !haskey(byclock,clock) && haskey(clocks,clock)
                laststep=clocks[clock]
                @assert laststep>k
                name=Symbol("through",laststep)
                span=inspect_path(out,k,name,control,base,seed,geo,laststep-k+1)
                check_lw(out,k,name,span.state.st,seed.cfg,bc)
                push!(comparisons,name=>span)
                byclock[clock]=(name,span)
            end
            if haskey(byclock,clock)
                refname,ref=byclock[clock]
                matched(out,k,refname,ref,mode,b)
            else
                byclock[clock]=(mode,b)
            end
        end
        for (parts,label) in ((2,:half),(4,:quarter))
            folder=get(refinements,(k,parts),nothing)
            isnothing(folder) && continue
            path=joinpath(folder,"checkpoint-$k","stream.h5")
            wanted=h5open(f->TOML.parse(read(f,"contract"))["trial"]["reference"],path)
            # Identify the measured proposal whose duration was divided.
            references=Set{String}()
            for dir in (control,values(cases[k])...)
                line=only(filter(s->startswith(s,"$k,"),readlines(joinpath(dir,"steps.csv"))))
                bytes2hex(sha256(line))==wanted && push!(references,line)
            end
            c,n=subdivision(base,seed,folder,k,parts,only(references))
            q=inspect_path(out,k,label,folder,c,seed,geo,n)
            check_lw(out,k,label,q.state.st,seed.cfg,bc)
            count=0
            for (name,item) in comparisons
                x,y=item.state.st,q.state.st
                if (x.time,x.time_lo)==(y.time,y.time_lo)
                    matched(out,k,label,q,name,item)
                    count+=1
                end
            end
            @assert count>0
            push!(comparisons,label=>q)
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=7 || error("Expected TABLES RUN PIN SCHEDULE CONTROL OUT TRIAL_DIR... [--halves=DIR] [--quarters=DIR] [--wien=DIR]")
    check_energy(ARGS[1:6]...,ARGS[7:end])
end
