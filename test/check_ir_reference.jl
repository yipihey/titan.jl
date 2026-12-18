# Prescribed stages at Run 99 step 1396. No fluid solution or moment
# update. The laboratory power is held at the original comoving flux
# where the angular tie is incomplete, as in precision_ir_length.jl.
include("ir_schedule.jl")
include("../scripts/cloud_gas_rows.jl")
include("ir_reference.jl")
using Titan.MultigroupRad: planck_dB_group_fracs!
using Titan.Constants: A_RAD

# Compare a persistent change in emission to a control over the same
# fraction of the shortest vacuum transit. In the tracked case the
# last stage gives the actual projection. The inferred case re-estimates
# it from the updated material and intensity at each new physical step.
function front(out,sweep,w,geo,limit,bath,χ,q,edge,cfg)
    for source in (34,30), (p,depth) in vcat([(i,8) for i in (1,2,4,8,16,32)],
                                              [(2,i) for i in (32,128,512,2048)])
        r=geo.r
        gap=max(r[source]-r[33],r[33]-r[source+1])
        duration=gap/(depth*C_LIGHT)
        dt=duration/p
        for kind in (:original,:inferred,:tracked), changed in (false,true)
            history=limit.trial
            d=limit.shift
            emit=copy(q)
            changed && (emit[source]*=2)
            method=kind==:original ? :original : prior_input
            defect=0.
            low=Inf
            flux=0.
            for i in 1:p
                if kind==:inferred
                    freeze_projection(w,geo,history,bath,χ,i==1 ? q : emit,edge,cfg)
                elseif kind==:tracked
                    energy=IR.moments!(IR.field(geo.disk,history),geo.disk) .+ bath
                    past_projection[]=(χ,d ./ energy)
                end
                a=sweep(history,C_LIGHT*(GAMMA*dt/2),method,emit)
                mid=IR.extrapolate!(similar(history),history,a.trial,1.)
                old=IR.extrapolate!(similar(history),history,mid,B_BDF)
                b=sweep(old,C_LIGHT*(C2*dt),method,emit)
                tr=minimum((bath+mid[k,j])+mid[k,j+2] for k in axes(mid,1),j in 1:2)
                low=min(low,tr,b.low)
                defect=max(defect,a.defect,b.defect)
                history,d,flux=b.trial,b.shift,b.flux
            end
            Experiment.append_row(joinpath(out,"front.csv"),
                (;source,p,depth,duration,kind,changed,low,defect,flux))
        end
    end
end

# For the chord-only test the entries inside an original shell are
# path segments, not spherical shells. Do not form pressure factors or
# use their intermediate face powers. Their lengths and volumes sum
# to the original chord lengths and volume by construction.
function chord_disk(r,counts,parent)
    g=IR.disk(r)
    n=length(parent)
    starts=cumsum(counts) .- counts .+ 1
    turn=starts[g.turn]
    paths=[g.length[g.offset[i]+parent[j]]/counts[parent[j]]
           for i in eachindex(turn) for j in turn[i]:n]
    volume=g.volume[parent] ./ counts[parent]
    IR.Disk(g.area,volume,paths,g.rings,turn,cumsum(n+1 .- turn) .- n)
end

# Direct characteristics on the same piecewise-constant medium.
# Resolve angle alone, chord history alone, or radius and angle together.
# No gains, moment constraints or projection are applied in this control.
function spatial(out,r,bath,χ,q)
    for source in (34,30), mode in (:both,:chord,:angle), bins in (1,2,4,8,16)
        counts=[mode!=:angle && min(source,32)<=i<=max(source,33) ? bins : 1 for i in eachindex(q)]
        faces=[a for j in eachindex(q) for a in range(r[j],r[j+1],length=counts[j]+1)[1:end-1]]
        push!(faces,r[end])
        parent=[j for j in eachindex(q) for _ in 1:counts[j]]
        g=mode==:chord ? chord_disk(r,counts,parent) : IR.disk(faces,mode==:angle ? bins : 1)
        j=sum(counts[1:32])+1
        @assert faces[j]==r[33]
        gap=max(r[source]-r[33],r[33]-r[source+1])
        duration=gap/(8C_LIGHT)
        extinction=χ[parent]
        emit=q[parent]
        function stage(history,h,e)
            trial=similar(history)
            dest=IR.field(g,trial)
            IR.advance!(dest,IR.field(g,history),g,extinction,e,h,0.;profile_bath=bath)
            trial,C_LIGHT*dest.power_c[j]/face_area(faces[j],true)
        end
        initial,_=stage(zeros(length(g.length),4),2r[end]/eps(Float64),emit)
        for p in (8,32), changed in (false,true)
            history=initial
            e=copy(emit)
            changed && (e[parent.==source].*=2)
            dt=duration/p
            low=Inf
            flux=0.
            for _ in 1:p
                a,_=stage(history,C_LIGHT*(GAMMA*dt/2),e)
                tr=IR.extrapolate!(similar(history),history,a,1.)
                old=IR.extrapolate!(similar(history),history,tr,B_BDF)
                history,flux=stage(old,C_LIGHT*(C2*dt),e)
                for field in (tr,history)
                    low=min(low,minimum((bath+field[k,d])+field[k,d+2] for k in axes(field,1),d in 1:2))
                end
            end
            Experiment.append_row(joinpath(out,"spatial.csv"),
                (;source,mode,bins,p,duration,changed,low,flux,segments=length(g.length)))
        end
    end
end

function tests(lit,root,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,pin,1396:1397)
    replay_tables(lit,cfg)
    s=archived_cloud_state(root,cfg,1396)
    (;w,geo,χ,q,bath)=frozen_medium(s,cfg,bc)
    g=geo.disk
    exact=record_medium(s,cfg,out,w,geo,χ,q,bath)
    ng=cfg.radiation.ngroups
    T=cfg.radiation.t_cmb
    dip=planck_dB_group_fracs!(zeros(ng),T,ng,cfg.radiation.edges_ev)
    edge=(4/3)*A_RAD*T^4*dip[1]-(4/3)*bath
    function sweep(history,h,method,emit=q,chi=χ)
        local gap,source,old
        input,offset=method==:original ? (IR.field(g,history),zero(χ)) :
            method(w,geo,history,bath,chi,emit,edge,cfg)
        trial=similar(history)
        dest=IR.field(g,trial)
        exits=similar(dest.outward)
        IR.advance!(dest,input,g,chi,emit,h,0.;exits,profile_bath=bath)
        f=view(w.f_edd,1,:)
        IR.factors!(f,geo,dest,bath)
        m=_match_ir!(w,geo,dest,exits,bath,h,chi,edge,cfg)
        @assert m.valid
        lab=copy(dest.power_c)
        for j in 2:s.nz
            wt=_face_tie(w,1,j,cfg.radiation)
            wt==1 && continue
            lab[j]=_ir_face_power(w,j,f[j],wt,edge)
        end
        flux=C_LIGHT*dest.power_c[33]/w.Aθ[33]
        shift=IR.split_reference!(dest,g,chi,h,lab,bath,m.increments,offset)
        @assert !isnothing(shift)
        # Direct sum from both original and final histories (both words).
        old=IR.field(g,history)
        change=zeros(s.nz)
        for i in eachindex(g.turn), k in g.turn[i]:s.nz
            l=g.offset[i]+k
            d=(dest.inward[l]-old.inward[l])+(dest.in_lo[l]-old.in_lo[l])+
              (dest.outward[l]-old.outward[l])+(dest.out_lo[l]-old.out_lo[l])
            change[k]+=g.area[i]*g.length[l]*d
        end
        E=IR.moments!(dest,g)
        defect=0.
        for k in eachindex(χ)
            V=g.volume[k]
            storage=change[k]/h
            loss=V*chi[k]*E[k]
            source=V*emit[k]
            scale=abs(storage)+abs(loss)+abs(source)+abs(lab[k+1])+abs(lab[k])
            gap=storage+loss-source+(lab[k+1]-lab[k])
            scale==0 ? (@assert gap==0) : (defect=max(defect,abs(gap)/scale))
        end
        low=minimum((bath+trial[i,d])+trial[i,d+2] for i in axes(trial,1),d in 1:2)
        (;trial,flux,shift,offset,defect,low)
    end
    limit=sweep(exact.history,2s.r[end]/eps(Float64),:original)
    freeze_projection(w,geo,limit.trial,bath,χ,q,edge,cfg)
    for method in (:original,reference_input,adjacent_input,prior_input)
        label=string(method)
        for p in (1,2,4,8,16,32,64,128)
            dt=stop.dt/p
            a=sweep(limit.trial,C_LIGHT*(GAMMA*dt/2),method)
            mid=IR.extrapolate!(similar(a.trial),limit.trial,a.trial,1.)
            old=IR.extrapolate!(similar(a.trial),limit.trial,mid,B_BDF)
            b=sweep(old,C_LIGHT*(C2*dt),method)
            Experiment.append_row(joinpath(out,"steady.csv"),
                (;label,p,dt,reference=limit.flux,tr=a.flux,last=b.flux,
                  defect=max(a.defect,b.defect),low=min(a.low,b.low),removed=a.offset[32]))
            # Change one source outside, inside or adjoining the
            # transition. Direct transport attenuates across the gap.
            for source in (40,34,30)
                gap=max(s.r[source]-s.r[33],s.r[33]-s.r[source+1])
                pulse=copy(q)
                pulse[source]*=2
                h=gap/p
                base=sweep(limit.trial,h,method)
                alt=sweep(limit.trial,h,method,pulse)
                Experiment.append_row(joinpath(out,"distant.csv"),
                    (;label,p,source,gap,h,base=base.flux,perturbed=alt.flux,
                      difference=alt.flux-base.flux,offset=alt.offset[32]-base.offset[32]))
            end
        end
    end
    front(out,sweep,w,geo,limit,bath,χ,q,edge,cfg)
    spatial(out,s.r,bath,χ,q)
    freeze_projection(w,geo,limit.trial,bath,χ,q,edge,cfg)
    # Sudden transition to vacuum. The initial projected history,
    # including the earlier correction, must all enter the ray sweep.
    fill!(w.chi_m,0.)
    for p in (1,16,128)
        h=2s.r[33]/p
        base=sweep(limit.trial,h,:original,zero(q),zero(χ))
        for method in (reference_input,adjacent_input,prior_input)
            alt=sweep(limit.trial,h,method,zero(q),zero(χ))
            @assert iszero(alt.offset) && alt.flux==base.flux && alt.trial==base.trial
            Experiment.append_row(joinpath(out,"vacuum.csv"),
                (;label=string(method),p,h,flux=alt.flux,low=alt.low,defect=alt.defect))
        end
    end
    verify_cloud_inputs(root,pin,1396:1397)
end

install_reference()
Base.invokelatest(tests,ARGS...)
