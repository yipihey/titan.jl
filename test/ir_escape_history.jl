# Re-evaluate the signed continuum coefficients at pinned Run 100 endpoints.
# No evolution, iteration of the source or flux matching in the reference.
include("ir_schedule.jl")

function extract(lit,root,out)
    steps=vcat(288:360,364:4:576,608:32:992,1021)
    pin=joinpath(root,"pin","prefix.sha256")
    last,cfg,bc=verified_replay_context(root,pin,steps)
    @assert last.step==1021 && last.nz==101 && Threads.nthreads()==BLAS.get_num_threads()==1
    replay_tables(lit,cfg)
    @assert cfg.radiation.reconstruct_ir && cfg.radiation.slab_flux && !ispath(out)
    open(out,"w") do io
        println(io,"step,time_s,time_lo_s,k,r,chi,q,bath")
        for i in steps
            s=archived_cloud_state(root,cfg,i)
            @assert s.r==last.r
            (;χ,q,bath)=frozen_medium(s,cfg,bc)
            for k in eachindex(χ)
                println(io,join((i,s.time,s.time_lo,k,s.r[k+1],χ[k],q[k],bath),','))
            end
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

extract(ARGS...)
