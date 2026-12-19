# Read back with the pristine solver. Recompute the unshifted and split
# energy on *each* trajectory to distinguish rounding from changed states.
include("precision_storage.jl")
include("observed_energy.jl")

function measure_split(lit,root,work,out,names;first_step=623,last_step=627,first_outer=90)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,first_step:last_step)
    start = archived_cloud_state(root,cfg,first_step)
    outer = first_outer:start.nz
    @assert 1<=first_outer<=start.nz
    replay_tables(lit,root)
    mkdir(out)
    for name in names
        dir = joinpath(work,name)
        @assert name in ("control","split","paired","group2")
        write_storage(dir,out,name,start,cfg,name!="control";both=true)
        held = numeric_table(joinpath(dir,"held.csv"))
        steps = unique(Int(x.step) for x in held)
        @assert steps==collect(first_step+1:last(steps)) && length(held)==2*length(steps)*start.nz
        seq = readlines(joinpath(dir,"sequence.csv"))
        columns = split(popfirst!(seq),',')
        @assert length(seq)==length(steps)
        previous = start
        for (step,record) in zip(steps,seq)
            mid,m = load_checkpoint(joinpath(dir,"tr-$step.h5"))
            b,c = load_checkpoint(joinpath(dir,"trial-$step.h5"))
            @assert c==m==cfg && b.step==step && b.r==mid.r==start.r
            @assert _clock(b)==Titan.State.clock_after(_clock(previous)...,b.dt)
            values = split(record,',')
            field(k) = parse(Float64,values[only(findall(==(k),columns))])
            @assert field("step")==step
            book = observed_energy(previous,mid,b,cfg,bc,field("escaped_erg"))
            @assert book.src_net==field("src_net")
            if name=="control"
                @assert isequal(b,archived_cloud_state(root,cfg,step))
                @assert book.imbalance==field("imbalance")
            end
            Experiment.append_row(joinpath(out,"$name-native.csv"),
                (;step,book.dE_tot,book.flux_work,book.src_net,book.imbalance))
            for (j,state,dt,w) in ((1,mid,GAMMA*b.dt,1+B_BDF),(2,b,C2*b.dt,1.))
                # The row type depends on the stage state and duration.
                # It is independent of the energy zero.
                mask = compute_scales(state,cfg;dt).rad_therm
                @assert !any(mask[outer])
                selected = filter(x->x.step==step && x.j==j,held)
                @assert [x.k for x in selected]==collect(1:b.nz)
                residuals = [x.residual*(w*dt) for x in selected]
                row = (;step,j,seconds=w*dt,combined=count(mask),actual=sum(residuals),
                       outer=sum(residuals[outer]),outer_abs=sum(abs,residuals[outer]),
                       line=sum(x->x.loss*(w*dt),selected))
                Experiment.append_row(joinpath(out,"$name-stages.csv"),row)
            end
            previous = b
        end
        @assert _clock(previous)==_clock(stop)
    end
    verify_cloud_inputs(root,pin,first_step:last_step)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    define_reference()
    Base.invokelatest(measure_split,ARGS[1:4]...,ARGS[5:end])
end
