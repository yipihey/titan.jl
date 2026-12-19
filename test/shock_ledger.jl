# Replay the accepted energy rows with their saved H2 rates. The original
# solver must match the run. Nothing here advances a state.
include("hot_ledger.jl")

function shock_partition(lit,root,window,out,counts)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,bc=verified_replay_context(root,pin,1947:1948)
    @assert cfg.hydro.compatible_gravity_work && cfg.hydro.gravity==:newtonian
    @assert cfg.radiation.compensated_exchange && cfg.hydro.compensated_density
    @assert cfg.mesh.mode==:eulerian && bc.outer_kind==:inflow && target.nz==101
    L=Experiment.check_layout(target,cfg)
    replay_tables(lit,cfg)
    mkdir(out)
    for bins in counts
        dir=joinpath(window,"bins-$bins")
        a=archived_cloud_state(root,cfg,1947)
        ledger=numeric_table(joinpath(dir,"conservation.csv"))
        power=numeric_table(joinpath(dir,"held.csv"))
        @assert length(ledger)==bins && length(power)==2*bins*a.nz
        for (seq,c) in enumerate(ledger)
            step=1947+seq
            b,p=Titan.load_checkpoint(joinpath(dir,"step-$step.h5"))
            mid,q=Titan.load_checkpoint(joinpath(dir,"tr-only-$step.h5"))
            @assert b.step==c.step==step && p==q==cfg && a.r==mid.r==b.r
            @assert _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
            id=(;step=1948,bins,seq)
            function stage(j)
                start=(2*(seq-1)+j-1)*a.nz
                slice=view(power,start+1:start+a.nz)
                @assert all(k->(slice[k].step,slice[k].j,slice[k].k)==(step,j,k),1:a.nz)
                slice
            end
            tr,last=stage(1),stage(2)
            r=(;c...,dt_used=b.dt,held_erg=c.h2_held_erg,escaped_erg=c.h2_escaped_erg,
               tr_held_erg_s=sum(x->x.loss,tr),bdf_held_erg_s=sum(x->x.loss,last))
            cells=[(;id...,k,tr=tr[k].residual,bdf=last[k].residual) for k in 1:a.nz]
            record_partition(out,id,a,mid,b,cfg,bc,L,r,cells)
            a=b
        end
        @assert _clock(a)==_clock(target) && (bins!=1 || isequal(a,target))
        println("Verified ",bins," substeps")
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,1947:1948)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    shock_partition(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
