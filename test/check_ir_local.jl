# Prescribed angular tests. No evolution, no managed checkpoint edits.
using Titan.MultigroupRad: flux_tie_weight

function material_weight(w,k,rad)
    depth=w.dθ[k]*w.chi_m[1,k]*(w.rθ[k+1]-w.rθ[k])
    # Form the same complement as the moment row. A ray weight that
    # rounds to unity gives exactly zero contribution here as well.
    1-flux_tie_weight(depth,rad.flux_tie_lo,rad.flux_tie_hi)
end

# Series combination of the two contributions. Equals the original
# coefficient at equal shell depth and vanishes if either is zero.
function shared_weight(left,right)
    iszero(value(left+right)) ? zero(left+right) : 2left*right/(left+right)
end

function install_policy(policy)
    policy=="native" && return
    @assert policy=="series"
    path=joinpath(pkgdir(Titan),"src/hydro/IRPower.jl")
    file,body=pinned_method(path,"_face_tie";
        supported=("c5bfe8f81c49501a72289f6bc7f5cd9bebeabe12336abd1e0024e3f437d475a1",))
    marker="    depth(k) ="
    @assert count(marker,body)==1
    method=replace(body,marker=>"""
        if g==1
            a=Main.material_weight(w,j-1,radiation)
            b=Main.material_weight(w,j,radiation)
            return 1-Main.shared_weight(a,b)
        end
        $marker""")
    Base.include_string(Titan.Residuals,method,file)
end

function local_input(w,geo,history,bath,χ,q,edge,cfg)
    support,ratio=past_projection[]
    orig=IR.field(geo.disk,history)
    energy=IR.moments!(orig,geo.disk) .+ bath
    removed=similar(χ)
    for k in eachindex(χ)
        a=support[k]
        b=material_weight(w,k,cfg.radiation)
        # The same symmetric least-squares fit as the face experiment,
        # now using the contribution of this shell alone.
        retained=iszero(a+b) ? 0. : 2a*b/(a*a+b*b)
        removed[k]=retained*ratio[k]*energy[k]
    end
    subtract_offset(geo.disk,history,bath,orig,orig,removed)
end

function local_tests(out,root,file,s,w,geo,χ,q,bath,cfg,sweep,exact,stop,policy)
    p=read_projection(file,s,joinpath(root,"ck","ck_000001396.h5"))
    g=geo.disk
    rad=cfg.radiation
    dr=diff(s.r)
    original=copy(w.chi_m[1,:])
    depth=w.dθ .* original .* dr
    support=[material_weight(w,k,rad) for k in eachindex(χ)]
    limit=sweep(exact.history,2s.r[end]/eps(Float64),:original)
    J=IR.moments!(IR.field(g,limit.trial),g) .+ bath
    past_projection[]=(support,limit.shift ./ J)
    for k in eachindex(χ)
        Experiment.append_row(joinpath(out,"weights.csv"),(;k,depth=depth[k],local_weight=support[k],
            moment=k==s.nz ? 0. : 1-_face_tie(w,1,k+1,rad),correction=limit.shift[k]))
    end
    # Same equilibrium with three input treatments. Full undoing of
    # the known stationary correction is the positive control.
    durations=(1/16,1.,16.)
    for (parts,h) in vcat([(p,C_LIGHT*GAMMA*stop.dt/(2p)) for p in (1,4,16,64,256)],
                          [(0,tau*dr[32]) for tau in durations])
        raw=sweep(limit.trial,h,:original)
        kept=sweep(limit.trial,h,local_input)
        past_projection[]=(copy(χ),limit.shift ./ J)
        full=sweep(limit.trial,h,prior_input,q,χ)
        released=limit.shift ./ J
        released[33]=0.
        past_projection[]=(copy(χ),released)
        release33=sweep(limit.trial,h,prior_input,q,χ)
        past_projection[]=(support,limit.shift ./ J)
        Experiment.append_row(joinpath(out,"equilibrium.csv"),(;parts,h,steady=limit.flux,
            raw=raw.flux,kept=kept.flux,control=full.flux,release33=release33.flux,
            defect=max(kept.defect,release33.defect,full.defect),low=min(kept.low,release33.low,full.low)))
    end
    past_projection[]=(support,p.shift ./ p.mean)
    timing_tests(out,s,w,χ,q,sweep;methods=(("local",local_input),))
    # Transparent media including a shell left entirely untouched. Both
    # neighbors then have depth below 2*lo-depth[k] even with the native
    # arithmetic pair. Nonzero finite opacity distinguishes this from vacuum.
    for k in (0,33,34), factor in (1.,0.5,0.25,0.)
        cap=k==0 ? rad.flux_tie_lo : min(rad.flux_tie_lo,(2rad.flux_tie_lo-depth[k])/2)
        @assert cap>0
        scale=[iszero(d) ? 1. : min(1.,factor*cap/d) for d in depth]
        k>0 && (scale[k]=1.)
        w.chi_m[1,:].=original .* scale
        @assert Base.all(j->_face_tie(w,1,j,rad)==1,2:s.nz)
        ext,emit=χ .* scale,q .* scale
        for tau in durations
            h=tau*dr[32]
            base=sweep(s.ir_history,h,:original,emit,ext)
            trial=similar(s.ir_history)
            dest=IR.field(g,trial)
            IR.advance!(dest,IR.field(g,s.ir_history),g,ext,emit,h,0.;profile_bath=bath)
            @assert trial==base.trial && iszero(base.shift)
            kept=sweep(s.ir_history,h,local_input,emit,ext)
            if k==33
                # Identical initial steady history and unchanged local
                # coefficients as above. This time the incident radiation
                # crosses no face with a moment contribution.
                past_projection[]=(support,limit.shift ./ J)
                direct=sweep(limit.trial,h,:original,emit,ext)
                trapped=sweep(limit.trial,h,local_input,emit,ext)
                @assert iszero(direct.shift)
                Experiment.append_row(joinpath(out,"isolate.csv"),(;factor,tau,h,
                    direct=direct.flux,trapped=trapped.flux,offset=trapped.offset[k],
                    defect=trapped.defect,low=trapped.low))
                past_projection[]=(support,p.shift ./ p.mean)
            end
            if k!=33
                @assert iszero(kept.offset) && kept.trial==trial
            end
            Experiment.append_row(joinpath(out,"transparent.csv"),(;k,factor,cap,h,tau,
                direct=base.flux,kept=kept.flux,same=kept.trial==trial,
                max_offset=maximum(abs,kept.offset),defect=kept.defect,low=kept.low))
        end
    end
    w.chi_m[1,:].=original
end
