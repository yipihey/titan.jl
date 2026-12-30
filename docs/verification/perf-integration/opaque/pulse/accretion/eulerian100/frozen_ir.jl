# Offline diagnostic for 9dabf9be. Hold the gas, emissivity, extinction,
# scattering source and moment-equation inputs at one checkpoint.
using Titan
using Titan.Constants: C_LIGHT,A_RAD
using Titan.MultigroupRad: planck_group_fracs!,planck_dB_group_fracs!
using Titan.Trbdf2: GAMMA,B_BDF,C2
import Titan.TimeRays as Rays
import Titan.Residuals as Res
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))

include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function snapshot(root,lit)
    path=joinpath(root,"ck","ck_000007213.h5")
    @assert Experiment.digest(path)=="c8ddd70e1c4e4aba63839a7b132e85a6e364ee1f8a307911320617412d7b1e4a"
    bd=joinpath(root,"boundary.toml")
    @assert Experiment.digest(bd)=="0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"
    bc=Experiment.read_boundary(bd)
    st,cfg=load_checkpoint(path)
    replay_tables(lit,cfg)
    L=Experiment.check_layout(st,cfg)
    old=Res.build_old_stage(st,cfg;ir_snapshot=true)
    z=zeros((st.nz+1)*L.neqn)
    Res.residual!(similar(z),z,st,old,Res.compute_scales(st,cfg),cfg,bc,L,st.dt_next,1.;
                  prepare_h2=true,diag_out=Dict{Symbol,Any}())
    w=Res._resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert w.Tθ==st.T && w.dθ==st.rho && w.Eθ==st.E && w.Fθ==st.F
    temp=cfg.radiation.t_cmb
    @assert bc.rad_outer===:cmb && bc.T_rad_outer==temp && temp==54.5
    edges=cfg.radiation.edges_ev
    bath=A_RAD*temp^4*planck_group_fracs!(zeros(L.ng),temp,L.ng,edges)[1]
    dip=planck_dB_group_fracs!(zeros(L.ng),temp,L.ng,edges)[1]
    edge=dip*((4/3)*A_RAD*temp^4)-(4/3)*bath
    chi=zeros(st.nz)
    emit=similar(chi)
    Res._ir_coefficients!(chi,emit,w,bc,bath,true)
    geo=old.ir.grid
    start=st.ir_history
    E0=Rays.moments!(Rays.field(geo.disk,start),geo.disk).+bath
    @assert maximum(abs.(E0[129:133]./st.E[1,129:133].-1))<1e-10
    (;w,geo,bath,edge,chi,emit,cfg,start,E0)
end

function sweep(s,history,h,matched,reconstruct;face_log=nothing,stream=false)
    (;geo,chi,emit,bath,w,edge,cfg)=s
    g=geo.disk
    old=Rays.field(g,history)
    data=similar(history)
    out=Rays.field(g,data)
    exits=matched ? similar(out.outward) : nothing
    Rays.advance!(out,old,g,chi,emit,h,0.;exits,profile_bath=reconstruct ? bath : nothing)
    raw=face_log===nothing ? nothing : copy(out.power_c)
    if matched
        Rays.factors!(view(w.f_edd,1,:),geo,out,bath)
        match=Res._match_ir!(w,geo,out,exits,bath,h,chi,edge,cfg)
        @assert match.valid
        @assert face_log===nothing || stream
        if stream
            # Fully tied faces carry the sweep power. Else prescribe
            # checkpoint moments instead of solving their dynamic rows.
            lab=copy(out.power_c)
            for j in 2:length(chi)
                wt=Res._face_tie(w,1,j,cfg.radiation)
                if wt!=1
                    lab[j]=Res._ir_face_power(w,j,w.f_edd[1,j],wt,edge)
                end
            end
            matched_power=face_log===nothing ? nothing : copy(out.power_c)
            shift=Rays.split_streaming!(out,g,chi,h,lab,bath,match.increments)
            @assert shift!==nothing
        end
        if face_log!==nothing
            for k in 129:134
                power(p)=p*C_LIGHT/3.828e33
                push!(face_log,(;k,tie=Res._face_tie(w,1,k,cfg.radiation),gain=match.gains[k],
                           before=power(raw[k]),after=power(matched_power[k]),
                           assigned=power(match.increments[k]),
                           lab=power(lab[k]),unused=power(lab[k]-matched_power[k]-match.increments[k]),
                           shift=shift[k],chi=chi[k],invh=inv(h),volume=g.volume[k]))
            end
        end
    end
    data
end

function advance(s,start,dt,matched,reconstruct;stream=false)
    tr=sweep(s,start,C_LIGHT*(GAMMA/2)*dt,matched,reconstruct;stream)
    mid=Rays.extrapolate!(similar(start),start,tr,1.)
    pseudo=Rays.extrapolate!(similar(start),start,mid,B_BDF)
    final=sweep(s,pseudo,C_LIGHT*C2*dt,matched,reconstruct;stream)
    energy(x)=Rays.moments!(Rays.field(s.geo.disk,x),s.geo.disk).+s.bath
    minimum_I(x)=minimum(x[i,j]+x[i,j+2]+s.bath for j in 1:2 for i in axes(x,1))
    (;mid=energy(mid),last=energy(final),final,minI=min(minimum_I(mid),minimum_I(final)))
end

function partition(s,out,interval,n,stream)
    h=s.start
    dt=interval/n
    peak=0.
    peak_t=0.
    minI=Inf
    last=s.E0
    for i in 1:n
        r=advance(s,h,dt,true,true;stream)
        minI=min(minI,r.minI)
        @assert minI>=0
        for (clock,E) in (((i-1+GAMMA)*dt,r.mid),(i*dt,r.last))
            change=E[131]-s.E0[131]
            if change>peak
                peak,peak_t=change,clock
            end
        end
        h=r.final
        last=r.last
    end
    # Identical short readout after the partition, then independently
    # apply one long step to its endpoint and repeat the readout.
    probe=2.5222503537796226
    short=advance(s,h,probe,true,true;stream)
    if stream && n==4096
        for duration in (probe,interval)
            face_log=NamedTuple[]
            sweep(s,h,C_LIGHT*(GAMMA/2)*duration,true,true;face_log,stream)
            for face in face_log
                Experiment.append_row(joinpath(out,"settled.csv"),(;duration,face...))
            end
        end
    end
    long=advance(s,h,interval,true,true;stream)
    again=advance(s,long.final,probe,true,true;stream)
    @assert min(short.minI,long.minI,again.minI)>=0
    row=(;stream,n,dt,peak,peak_t,E130=last[130],E131=last[131],E133=last[133],E148=last[148],minI,
         probe130=short.last[130]-last[130],probe131=short.last[131]-last[131],
         long130=long.last[130]-last[130],long131=long.last[131]-last[131],
         repeat130=again.last[130]-long.last[130],repeat131=again.last[131]-long.last[131])
    Experiment.append_row(joinpath(out,"partition.csv"),row)
    println(row);flush(stdout)
end

function report(root,checks,out,lit)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    s=snapshot(root,lit)
    original=copy(s.start)
    mkdir(out)
    for line in readlines(checks)[2:end]
        a=split(line,',')
        a[2]=="1" || continue
        dt=parse(Float64,a[4])
        k=parse(Int,a[9])
        weight,scale,before,mid,last=parse.(Float64,a[12:16])
        @assert isapprox(s.E0[k],before;rtol=1e-10)
        face_log=NamedTuple[]
        sweep(s,s.start,C_LIGHT*(GAMMA/2)*dt,true,true;face_log,stream=true)
        for face in face_log
            Experiment.append_row(joinpath(out,"match.csv"),(;dt,face...))
        end
        for matched in (false,true), reconstruct in (true,false), stream in (false,true)
            !matched && stream && continue
            r=advance(s,s.start,dt,matched,reconstruct;stream)
            score(b,c)=weight*abs(log(b+scale)-(1-GAMMA)*log(before+scale)-GAMMA*log(c+scale))/(3GAMMA*parse(Float64,a[5]))
            @assert isapprox(score(mid,last),parse(Float64,a[11]);rtol=1e-10)
            row=(;dt,k,matched,reconstruct,stream,full=score(mid,last),fixed=score(r.mid[k],r.last[k]),
                  before,mid,last,mid_fixed=r.mid[k],last_fixed=r.last[k],
                  d130=r.last[130]-s.E0[130],d131=r.last[131]-s.E0[131],r.minI)
            Experiment.append_row(joinpath(out,"response.csv"),row)
        end
    end
    for stream in (true,false), power in 0:12
        partition(s,out,5182.14917544759,2^power,stream)
    end
    @assert isequal(original,s.start)
end
abspath(PROGRAM_FILE)==(@__FILE__) && report(ARGS...)
