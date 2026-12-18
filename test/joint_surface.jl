# Recompute both stages with the experimental closure. Compare the
# matched rays with a direct pass through the same material and jumps.
include("hot_background.jl")
include("../scripts/cloud_gas_rows.jl")
include("install_ir_interface.jl")
using LinearAlgebra: isposdef, Symmetric

function response_checks(g,chi,h,faces)
    d=[(chi[k]+inv(h))*g.length[g.offset[i]+k]
       for i in eachindex(g.turn) for k in g.turn[i]:length(chi)]
    T=exp.(-d)
    old=response(g,T,faces,1:length(chi)+1)
    new=reciprocal_response(g,d,T,faces;allrows=true)
    square=reciprocal_response(g,d,T,faces)
    @assert new[faces,:]==square==transpose(square)
    norm=cumsum(g.area)[(faces.-1).*g.rings]
    scaled=square./(sqrt.(norm)*transpose(sqrt.(norm)))
    @assert isposdef(Symmetric(scaled))
    # Each column is power per intensity jump, divided by the
    # projected area at that jump. Report the worst entry.
    (;active=length(faces),difference=maximum(abs,(old.-new)./transpose(norm)),
      condition=cond(scaled))
end

function repeat_pressure(stage,w,cfg,bath,chi,q,h,match)
    g=stage.grid.disk
    raw=similar(stage.old)
    direct=IR.field(g,raw)
    IR.advance!(direct,IR.field(g,stage.old),g,chi,q,h,0.;profile_bath=bath)
    # Both pressure iterations see the same material and old rays.
    # Use private pressure factors so the live diagnostic stays unchanged.
    workspace=(;f_edd=copy(w.f_edd),w.rθ,w.rcθ,w.Aθ,w.dmθ,w.Eθ,w.Fθ,w.uθ,w.ur,w.chi_m,w.dθ)
    original=match_power(workspace,stage.grid,cfg,bath,chi,h,raw,direct)
    @assert original.trial==match.trial && original.b==match.b && original.predicted==match.predicted
    repeat=match_power(workspace,stage.grid,cfg,bath,chi,h,raw,direct;reciprocal=true)
    changed=maximum(abs((repeat.trial[l,d]-original.trial[l,d])+
                        (repeat.trial[l,d+2]-original.trial[l,d+2]))/
                    (bath+abs(original.trial[l,d])) for l in axes(raw,1),d in 1:2)
    prediction=maximum(C_LIGHT*abs(repeat.predicted[j]-original.predicted[j])/w.Aθ[j]
                       for j in 2:length(w.rθ))
    (;changed,prediction,repeat_iterations=repeat.iterations)
end

function joint_surface(lit,root,dir,path,start,stop)
    beams=joinpath(dirname(path),"beams.csv")
    @assert !ispath(beams)
    function beam_check(row,sink,w,stage,bc,dt,cfg)
        g=stage.grid.disk
        match=sink[:ir_match]
        bath=row.bath
        chi,q=similar(w.dθ),similar(w.dθ)
        Titan.Residuals._ir_coefficients!(chi,q,w,bc,bath,true)
        @assert chi==sink[:ir_chi] && match.trial==sink[:ir_trial]
        power=zeros(length(w.rθ))
        h=C_LIGHT*row.theta*dt
        response_stats=response_checks(g,chi,h,match.faces)
        repeated=repeat_pressure(stage,w,cfg,bath,chi,q,h,match)
        stats=check_beams(g,stage.old,h,bath,chi,q,
                          match.b,match.trial;power)
        # The intensity scale remains finite at zero net flux.
        err=0.
        for j in 2:length(w.rθ)
            scale=π*w.rθ[j]^2*max(bath,w.Eθ[1,j-1],w.Eθ[1,min(j,length(chi))])
            err=max(err,abs(power[j]-match.lab[j])/scale)
        end
        field=match.trial
        minimum_mean=minimum((bath+field[l,d])+field[l,d+2] for l in axes(field,1),d in 1:2)
        Experiment.append_row(beams,(;row.parts,row.seq,row.theta,stats...,response_stats...,repeated...,minimum_mean,
            relative_power_error=err,match.pressure,match.mismatch,match.iterations,
            direct33=C_LIGHT*power[33]/w.Aθ[33],jump33=match.b[33]))
    end
    window_background(lit,root,dir,path,start,stop;beam_check)
end

install_interface()
Base.invokelatest(joint_surface,ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
