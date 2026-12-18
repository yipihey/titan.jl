# Offline angular refinement. Hold the material, stored initial means
# and the actual interface gains fixed. No feedback on the gas or moments.
include("../scripts/cloud_ir_stages.jl")
import Titan.TimeRays as Rays
using LinearAlgebra: BLAS

const LEVELS=(1,2,4,8,16,32)
function sweep(r,old,chi,q,bath,gain,h,p,ratio,carry)
    n=length(chi)
    power=zeros(n+1)
    gross=zeros(n+1)
    volume=zeros(n)
    chord=zeros(n)
    inward=zeros(n)
    next=carry ? similar(old) : nothing
    weights=isinf(h) ? zeros(size(old,1)) : nothing
    function exit(I,id,col,k)
        l=chord[k]
        if isinf(h)
            # Solve stationary transfer in total intensity for an angular
            # shape only. No limit of an extrapolated time history is used.
            x=chi[k]*l
            w,v,_=Rays.ray_weights(x)
            Q=(q[k]+chi[k]*bath)*l
            next[id,col]=w*(I+bath)+v*Q
            @assert next[id,col]>0
            return exp(-x)*(I+bath)+w*Q-bath
        end
        ex,_,source,mean,lo=Rays.reconstructed_segment(I,old[id,col],old[id,col+2],q[k]*l,chi[k]*l,l/h,bath)
        if carry
            correction=ratio[k]*((bath+mean)+lo)
            next[id,col],next[id,col+2]=Rays._store(mean,lo+correction)
        end
        ex*I+source
    end
    for i in 1:n
        first=(i-1)*n-(i-1)*(i-2)÷2+1
        # Uniform in tangent height, with exact projected weights.
        radius(j)=j==0 ? r[i] : j==p ? r[i+1] : sqrt(r[i+1]^2-((p-j)/p)^2*(r[i+1]^2-r[i]^2))
        for m in 1:p
            a,b=radius(m-1),radius(m)
            area=π*(b-a)*(b+a)
            offset=carry ? (m-1)*n*(n+1)÷2 : 0
            I=0.
            for k in n:-1:i
                inward[k]=I
                # The turning segment has no intersection with the inner sphere.
                if k==i
                    u,v=Rays.height(r[k+1],a),Rays.height(r[k+1],b)
                    chord[k]=(2/3)*(u+v-u*v/(u+v))
                else
                    chord[k]=Rays.half_path(a,b,r[k],r[k+1])
                end
                volume[k]+=2area*chord[k]
                if isinf(h)
                    weights[offset+first+k-i]=area*chord[k]
                end
                I=exit(I,offset+first+k-i,1,k)
            end
            for k in i:n
                # The ray turns in i, never reaching that shell's inner face.
                if k>i
                    I+=(gain[k]-1)*(bath+I)
                end
                I=exit(I,offset+first+k-i,2,k)
                power[k+1]+=area*(I-inward[k])
                gross[k+1]+=area*(abs(I)+abs(inward[k])+2bath)
            end
        end
    end
    (;power,gross,volume,next,weights)
end

function shape_history(prev,cfg,bc,L)
    old=build_old_stage(prev,cfg)
    sink=_line_snapshot(prev,old,cfg,bc,L,prev.dt_next,1.,nothing)
    bath=sink[:ir_bath]
    w=_resid_ws(Float64,prev.nz,L.ng,L.ns,prev.nnuc)
    chi,q=similar(prev.rho),similar(prev.rho)
    _ir_coefficients!(chi,q,w,bc,bath,true)
    @assert chi==sink[:ir_chi]
    hist=prev.ir_history
    nr=size(hist,1)
    histories=Dict{Tuple{Int,Symbol},Matrix{Float64}}()
    for p in LEVELS
        flat=repeat(hist,p,1)
        shaped=copy(flat)
        if p>1
            a=sweep(prev.r,flat,chi,q,bath,ones(prev.nz),Inf,p,nothing,true)
            for col in 1:2,id in 1:nr
                idx=id:nr:nr*p
                weight=sum(view(a.weights,idx))
                total=sum(a.weights[l]*a.next[l,col] for l in idx)
                target=(bath+hist[id,col])+hist[id,col+2]
                for l in idx
                    value=target*(a.next[l,col]*weight/total)
                    shaped[l,col],shaped[l,col+2]=Rays._store(value,-bath)
                end
                mean=sum(a.weights[l]*((bath+shaped[l,col])+shaped[l,col+2]) for l in idx)/weight
                @assert abs(mean-target)<=8p*eps()*target
            end
        end
        histories[p,:flat]=flat
        histories[p,:shaped]=shaped
    end
    histories
end

function probe(history,dir,parts,i,point,st,old,cfg,bc,L,dt,theta)
    n=st.nz
    h=C_LIGHT*dt*theta
    function rays(sink,chi,q)
        @assert sink[:ir_match].valid && chi==sink[:ir_chi]
        disk=old.ir.grid.disk
        bath=sink[:ir_bath]
        gain=sink[:ir_match].gains
        ratio=sink[:ir_shift]./(bath .+ sink[:ir_excess])
        for p in LEVELS, mode in (:localstage,:flat,:shaped)
            carry=mode!=:localstage
            start=carry ? history[p,mode] : old.ir.old
            trial=sweep(st.r,start,chi,q,bath,gain,h,p,ratio,carry)
            discrepancy=0.
            low=0.
            negative=0
            if carry
                next=trial.next
                if point==:tr
                    # Recover the midpoint and form the extrapolated BDF input.
                    Rays.extrapolate!(next,start,next,1.)
                end
                low=minimum(bath+next[t,d]+next[t,d+2] for d in 1:2,t in axes(next,1))
                negative=count(x->x<0,(bath+next[t,d]+next[t,d+2] for d in 1:2,t in axes(next,1)))
                if p==1
                    discrepancy=maximum(abs,next-st.ir_history)
                end
                if point==:tr
                    Rays.extrapolate!(next,start,next,B_BDF)
                end
                history[p,mode]=next
            end
            # Each shell sums at most n*p annuli. Allow rounding in each
            # volume and product as well as the sum.
            error=maximum(abs.(trial.volume./disk.volume .- 1))
            @assert error<=16n*p*eps()
            for j in 26:44
                k=j-1
                scale=C_LIGHT/face_area(st.r[j],true)
                flux=scale*trial.power[j]
                solver=scale*sink[:ir_power_c][j]
                gross=scale*trial.gross[j]
                # The native algorithm propagates gain perturbations separately.
                # Compare to direct intensities on a gross two-hemisphere scale.
                if p==1 && !carry
                    @assert abs(flux-solver)<=32n*eps()*gross
                end
                Experiment.append_row(joinpath(dir,"angular.csv"),
                    (;parts,i,point,j,p,mode,negative,flux,solver,gross,error,discrepancy,low,gain=gain[j],radius=st.r[j],
                      source=q[k],chi=chi[k],bath))
            end
        end
    end
    rows=ir_forces(st,old,cfg,bc,L,dt,theta,1:43;moment_comparison=true,observe_rays=rays)
    for row in rows[25:end]
        j=row.face+1
        factor=C_LIGHT*row.mass/face_area(st.r[j],true)
        moment=factor*row.moment_error
        tie=row.transported-row.lab
        residual=(1-row.weight)*moment+row.weight*tie
        scale=factor*(abs(row.gradient)+abs(row.force)+abs(row.inertia))+abs(row.transported)+abs(row.lab)
        # Averages, products and the conversion to flux units round independently.
        @assert abs(residual-row.residual)<=64eps()*scale
        Experiment.append_row(joinpath(dir,"balance.csv"),
            (;parts,i,point,j,flux=st.F[1,j],moment_flux=moment,tie,reassembled=residual,row...))
    end
end

function analyze(lit,window,stages,out,parts)
    prev,cfg=Titan.load_checkpoint(joinpath(window,"precision","initial.h5"))
    replay_tables(lit,cfg)
    bc=Experiment.read_boundary(joinpath(window,"cloud","boundary.toml"))
    L=Experiment.check_layout(prev,cfg)
    dir=mkdir(joinpath(out,string(parts)))
    history=shape_history(prev,cfg,bc,L)
    for i in 1:parts
        mid,c=Titan.load_checkpoint(joinpath(stages,string(parts),"tr-only-$i.h5"))
        last,d=Titan.load_checkpoint(joinpath(stages,string(parts),"trial-$(prev.step+1).h5"))
        @assert c==d==cfg && mid.step==prev.step && last.step==prev.step+1 && last.r==prev.r==mid.r
        @assert Titan.State.clock_after(_clock(prev)...,last.dt)==_clock(last)
        old_n=build_old_stage(prev,cfg)
        old_s=combine_bdf2_old(prev,mid,cfg;bc,old_n)
        probe(history,dir,parts,i,:tr,mid,old_n,cfg,bc,L,GAMMA*last.dt,0.5)
        probe(history,dir,parts,i,:bdf,last,old_s,cfg,bc,L,C2*last.dt,1.)
        prev=last
    end
    println("Checked ",parts," substeps")
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)>=5
    for p in ARGS[5:end]
        analyze(ARGS[1:4]...,parse(Int,p))
    end
end
