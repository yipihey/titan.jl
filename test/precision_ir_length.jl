# Hold material, emissivity, scattering source and interior moment data
# fixed. Test only the angular history update, never a physical trajectory.
include("ir_schedule.jl")
using Titan.MultigroupRad: planck_dB_group_fracs!
using Titan.Constants: A_RAD
using Titan.Residuals: _ir_face_power, _match_ir!

# Keep the shell-integrated difference between angular and moment
# energies in a separate scalar. This experiment still computes the
# angular shape and its face gains in every stage. Check conservation
# against lab flux divergence, without using the correction formula.
function carry_scalar(dest,g,χ,q,h,lab,inc,prior,bath)
    delta=dest.power_c .- lab
    shift=similar(prior)
    defect=0.
    for k in eachindex(χ)
        V=g.volume[k]
        rate=(delta[k+1]-(delta[k]+inc[k]))/V
        shift[k]=(prior[k]+h*rate)/(1+h*χ[k])
        E=dest.energy[k]+shift[k]
        @assert bath+E>0
        storage=V*((dest.change[k]+(shift[k]-prior[k]))/h)
        absorption=V*χ[k]*E
        emission=V*q[k]
        escape=lab[k+1]-lab[k]
        scale=abs(storage)+abs(absorption)+abs(emission)+abs(lab[k+1])+abs(lab[k])
        if scale>0
            defect=max(defect,abs(storage+escape+absorption-emission)/scale)
        end
    end
    shift,defect
end

function scalar_test(out,sweep,unscaled,limit,χ,stop)
    # With stationary angular data the forcing stays constant. Test
    # both the steady fixed point and relaxation from zero correction
    # over one extinction time in shell 32.
    k=32
    for init in (:steady,:relax), parts in (1,2,4,8,16,32)
        duration=init==:steady ? stop.dt : inv(C_LIGHT*χ[k])
        dt=duration/parts
        old=unscaled
        d=init==:steady ? limit.shift : zeros(length(χ))
        defect=fluxerr=0.
        for i in 1:parts
            tr=sweep(old,C_LIGHT*(GAMMA*dt/2),:separate,d)
            mid=Rays.extrapolate!(similar(old),old,tr.trial,1.)
            history=Rays.extrapolate!(similar(old),old,mid,B_BDF)
            extrap=d .+ (2*(1+B_BDF)).*(tr.shift .- d)
            last=sweep(history,C_LIGHT*(C2*dt),:separate,extrap)
            for stage in (tr,last)
                defect=max(defect,stage.defect)
                fluxerr=max(fluxerr,abs(stage.flux[k]-limit.flux[k]))
            end
            old,d=last.trial,last.shift
        end
        Experiment.append_row(joinpath(out,"scalar.csv"),
            (;init,parts,k,duration,steady=limit.shift[k],value=d[k],
              flux=limit.flux[k],fluxerr,defect))
    end
end

# A moment correction can outlive the material mismatch. In vacuum,
# every photon originally inside a sphere must leave within a diameter
# crossing time. Check the same isotropic positive excess in two stores.
function release_test(out,r,bath,amount,bins)
    # Refine radius and impact annuli together up to the diagnostic
    # sphere. The outer material is transparent with zero excess inflow.
    faces=[a for j in 1:32 for a in range(r[j],r[j+1],length=bins+1)[1:end-1]]
    g=Rays.disk(vcat(faces,r[33:end]))
    k=32bins
    duration=2r[33]/C_LIGHT
    dark=zeros(length(g.volume))
    scalar=copy(dark)
    scalar[k-bins+1:k].=amount
    @assert amount>0
    initial=zeros(length(g.length),4)
    for j in k-bins+1:k, i in 1:j
        initial[g.offset[i]+j,1:2].=amount
    end
    empty=Rays.field(g,zeros(size(initial)))
    lab=zeros(length(dark)+1)
    function stage(old,h)
        trial=similar(old)
        Rays.advance!(Rays.field(g,trial),Rays.field(g,old),g,dark,dark,h,0.;profile_bath=bath)
        trial
    end
    low(a)=minimum((bath+a[i,d])+a[i,d+2] for d in 1:2, i in axes(a,1))
    for parts in (1,2,4,8,16,32,64,128)
        dt=duration/parts
        history=initial
        d=scalar
        min_total=low(history)
        for _ in 1:parts
            trial=stage(history,C_LIGHT*(GAMMA*dt/2))
            mid=Rays.extrapolate!(similar(history),history,trial,1.)
            old=Rays.extrapolate!(similar(history),history,mid,B_BDF)
            history=stage(old,C_LIGHT*(C2*dt))
            min_total=min(min_total,low(mid),low(history))
            # With zero extinction, emissivity and incident excess,
            # the unperturbed rays remain dark. Neither moment power
            # matching nor absorption can remove the stored scalar.
            d,_=carry_scalar(empty,g,dark,dark,C_LIGHT*(C2*dt),lab,dark,d,bath)
        end
        energy=Rays.moments!(Rays.field(g,history),g)
        fraction(E)=sum(g.volume[i]*E[i] for i in 1:k)/sum(g.volume .* scalar)
        Experiment.append_row(joinpath(out,"release.csv"),
            (;bins,parts,k,duration,amount,in_rays=fraction(energy),separate=fraction(d),min_total))
    end
end

function length_trial(lit,root,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,pin,1396:1397)
    replay_tables(lit,cfg)
    s=archived_cloud_state(root,cfg,1396)
    @assert stop.dt==s.dt_next && cfg.radiation.reconstruct_ir
    (;w,geo,χ,q,bath)=frozen_medium(s,cfg,bc)
    g=geo.disk
    @assert g.rings==1
    exact=record_medium(s,cfg,out,w,geo,χ,q,bath)
    ng=cfg.radiation.ngroups
    T=cfg.radiation.t_cmb
    dip=planck_dB_group_fracs!(zeros(ng),T,ng,cfg.radiation.edges_ev)
    edge=(4/3)*A_RAD*T^4*dip[1]-(4/3)*bath
    tie=[j in (1,s.nz+1) ? 1. : _face_tie(w,1,j,cfg.radiation) for j in 1:s.nz+1]
    f=view(w.f_edd,1,:)
    # Recompute the pressure work after matching. At a fully tied
    # interface use the ray prediction as the laboratory flux, as in
    # the converged moment equation. At other faces prescribe F from s.
    function sweep(history,h,mode,prior=nothing)
        trial=similar(history)
        dest=Rays.field(g,trial)
        exits=similar(dest.outward)
        Rays.advance!(dest,Rays.field(g,history),g,χ,q,h,0.;exits,profile_bath=bath)
        Rays.factors!(f,geo,dest,bath)
        gain=ones(s.nz)
        shift=zeros(s.nz)
        defect=0.
        power=dest.power_c
        if mode!=:direct
            m=_match_ir!(w,geo,dest,exits,bath,h,χ,edge,cfg)
            @assert m.valid
            gain=m.gains
            if mode in (:split,:separate)
                # Keep the angular prediction before split_streaming!
                # replaces powers by their prescribed moment values.
                power=copy(dest.power_c)
                lab=copy(dest.power_c)
                for j in 2:s.nz
                    tie[j]==1 && continue
                    lab[j]=_ir_face_power(w,j,f[j],tie[j],edge)
                end
                if mode==:separate
                    shift,defect=carry_scalar(dest,g,χ,q,h,lab,m.increments,prior,bath)
                else
                    shift=Rays.split_streaming!(dest,g,χ,h,lab,bath,m.increments)
                    @assert !isnothing(shift)
                end
            end
        end
        flux=power[2:end].*(C_LIGHT ./ w.Aθ[2:end])
        (;trial,flux,gain,shift,defect,energy=dest.energy .+ bath)
    end
    # The stationary reference for direct rays comes from independent
    # chord integrals. For the matched controls combine stationary rays
    # with the solver's gain and shell rescaling in the long-step limit.
    # Bound the time depth through the entire diameter by one binary64
    # relative spacing. The direct stationary solution is checked separately.
    length_limit=2s.r[end]/eps(Float64)
    for mode in (:direct,:gain,:split)
        limit=sweep(exact.history,length_limit,mode)
        stationary=mode==:direct ? exact.history : limit.trial
        if mode==:split
            # Replace only one shell's old angular means in a scratch
            # copy by those before the scalar correction. Keep the same
            # incident bath and the same current stage, including gains.
            unscaled=sweep(exact.history,length_limit,:gain).trial
            scalar_test(out,sweep,unscaled,limit,χ,stop)
            for bins in (1,2,4)
                release_test(out,s.r,bath,limit.shift[32],bins)
            end
            for parts in (1,4,16,64)
                h=C_LIGHT*(GAMMA*(stop.dt/parts)/2)
                base=sweep(stationary,h,mode)
                for k in eachindex(χ)
                    iszero(limit.shift[k]) && continue
                    probe=copy(stationary)
                    for ray in 1:k
                        idx=g.offset[ray]+k
                        probe[idx,:]=unscaled[idx,:]
                    end
                    alt=sweep(probe,h,mode)
                    Experiment.append_row(joinpath(out,"influence.csv"),
                        (;parts,k,shift=limit.shift[k],energy=limit.energy[k],
                          steady=limit.flux[32],base=base.flux[32],trial=alt.flux[32]))
                end
            end
        end
        for (init,hist) in ((:steady,stationary),(:checkpoint,s.ir_history)),
            parts in (1,2,4,8,16,32,64,128)
            dt=stop.dt/parts
            tr=sweep(hist,C_LIGHT*(GAMMA*dt/2),mode)
            mid=Rays.extrapolate!(similar(hist),hist,tr.trial,1.)
            old=Rays.extrapolate!(similar(hist),hist,mid,B_BDF)
            bdf=sweep(old,C_LIGHT*(C2*dt),mode)
            for k in eachindex(χ)
                Experiment.append_row(joinpath(out,"response.csv"),
                    (;mode,init,parts,dt,k,steady=limit.flux[k],tr=tr.flux[k],last=bdf.flux[k],
                    gain=tr.gain[k],shift=tr.shift[k],energy=tr.energy[k]))
            end
        end
    end
    verify_cloud_inputs(root,pin,1396:1397)
end

length_trial(ARGS...)
