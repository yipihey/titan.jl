using Test: @test_throws
using ForwardDiff: derivative

# Limit where every physical face uses the direct angular solution.
# In this case the projected and direct histories should agree for
# any input and any opacity. The unused material rows stay fixed.
function release_tests(out,root,file,s,w,geo,χ,q,bath,edge,cfg,sweep)
    p=read_projection(file,s,joinpath(root,"ck","ck_000001396.h5"))
    @test_throws AssertionError read_projection(file,s,joinpath(root,"ck","ck_000001397.h5"))
    modified=copy(s)
    modified.ir_history[1,4]=nextfloat(modified.ir_history[1,4])
    @test_throws AssertionError verify_record(p,modified)
    old=s.ir_history
    ratio=p.shift ./ p.mean
    past_projection[]=(p.chi,ratio)
    previous_faces[]=face_weights(w,cfg,Float64)
    # A derivative of the retention factor alone, with weights from
    # the transition. In fully constrained shells D is identically zero.
    oldwt=previous_faces[]
    for k in 30:34
        function evaluate(x)
            newwt=oldwt .+ zero(x)
            newwt[k]*=1+x
            retention(oldwt,newwt,k)
        end
        @assert evaluate(0.)==1.
        x=-0.25
        step=cbrt(eps())
        fd=(evaluate(x+step)-evaluate(x-step))/(2step)
        @assert isapprox(derivative(evaluate,x),fd;atol=sqrt(eps()),rtol=sqrt(eps()))
    end
    g=geo.disk
    J=IR.moments!(IR.field(g,old),g) .+ bath
    _,inferred=adjacent_input(w,geo,old,bath,χ,q,edge,cfg)
    for k in eachindex(χ)
        Experiment.append_row(joinpath(out,"start.csv"),(;k,chi=χ[k],accepted=p.chi[k],
            shift=p.shift[k],mean=p.mean[k],summed=J[k],fraction=ratio[k],inferred=inferred[k]/J[k]))
    end
    original=copy(w.chi_m[1,:])
    timing_tests(out,s,w,χ,q,sweep)
    @assert w.chi_m[1,:]==original
    # Cap both extinction depths by the existing full-tie threshold
    # and successively halve it. Scale emissivity by the same factor
    # as extinction to leave the material source function unchanged.
    dr=diff(s.r)
    for factor in (1.,0.5,0.25,0.125,0.)
        cap=factor*cfg.radiation.flux_tie_lo
        total=dr .* max.(χ,w.dθ .* original)
        scale=[iszero(factor) ? 0. : iszero(t) ? 1. : min(1.,cap/t) for t in total]
        w.chi_m[1,:].=original .* scale
        @assert all(j->_face_tie(w,1,j,cfg.radiation)==1,2:s.nz)
        ext=χ .* scale
        emit=q .* scale
        for tau in (1/16,1.,16.)
            h=dr[32]*tau
            base=sweep(old,h,:original,emit,ext)
            @assert iszero(base.shift)
            # Check against a sweep with no matching or projection.
            trial=similar(old)
            dest=IR.field(g,trial)
            IR.advance!(dest,IR.field(g,old),g,ext,emit,h,0.;profile_bath=bath)
            @assert base.trial==trial && base.flux==C_LIGHT*dest.power_c[33]/w.Aθ[33]
            tracked=sweep(old,h,prior_input,emit,ext)
            faces=sweep(old,h,face_input,emit,ext)
            @assert iszero(faces.offset) && iszero(faces.shift)
            @assert faces.flux==base.flux && faces.trial==trial
            @assert tracked.shift==tracked.offset ./ (1 .+ h .* ext)
            if iszero(factor)
                @assert iszero(tracked.shift) && tracked.trial==trial && tracked.flux==base.flux
            end
            Experiment.append_row(joinpath(out,"release.csv"),(;cap,tau,h,ext32=ext[32],
                original=base.flux,tracked=tracked.flux,faces=faces.flux,difference=tracked.flux-base.flux,
                offset=tracked.offset[32],residue=tracked.shift[32],largest=maximum(abs,tracked.shift),
                defect=max(base.defect,tracked.defect),low=min(base.low,tracked.low)))
        end
    end
end

# One implicit stage. A change beyond the intervening shell must be
# exponentially suppressed at the observer as the stage length shrinks.
# Include the momentum opacity so the face weights respond as well.
function timing_tests(out,s,w,χ,q,sweep;methods=(
    ("direct",:original),("tracked",prior_input),("faces",face_input)))
    for k in (34,30)
        gap=max(s.r[k]-s.r[33],s.r[33]-s.r[k+1])
        observer=k==34 ? 33 : 32
        original=w.chi_m[1,k]
        for depth in (8,32,128,512,2048,8192), (name,method) in methods
            h=gap/depth
            base=sweep(s.ir_history,h,method)
            for factor in (0.5,2.)
                ext,emit=copy(χ),copy(q)
                ext[k]*=factor
                emit[k]*=factor
                w.chi_m[1,k]=original*factor
                alt=sweep(s.ir_history,h,method,emit,ext)
                w.chi_m[1,k]=original
                Experiment.append_row(joinpath(out,"signals.csv"),
                    (;k,depth,name,factor,gap,h,observer,base=base.flux,alt=alt.flux,
                    delta=alt.flux-base.flux,offset=alt.offset[observer]-base.offset[observer],
                    low=min(base.low,alt.low),defect=max(base.defect,alt.defect)))
            end
        end
    end
end
