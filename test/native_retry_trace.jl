# Trace the saved pre-search residual and the exit taken by every Newton solve.
include("native_cloud_lw.jl")
const calls = Ref(0)
const starts = NamedTuple[]
const endings = NamedTuple[]

function start_row(nk,L,dt,theta,it,scale,w,trueres,reuse)
    largest = -Inf
    row = 0
    for i in eachindex(scale)
        v=abs(nk.R0[i])/(scale[i]>0 ? scale[i] : 1.)*w[i]
        v>largest && ((largest,row)=(v,i))
    end
    @assert largest==trueres
    push!(starts,(;call=calls[],dt,theta,it,reuse,gmres=nk.gmres_total,largest,
                  zone=cld(row,L.neqn),eq=mod1(row,L.neqn),weight=w[row],
                  residual=nk.R0[row],scale=scale[row]))
end

function finish_row(result,line,dt,theta,gmres)
    push!(endings,(;call=calls[],dt,theta,line,gmres,result...))
    println(last(endings))
    flush(stdout)
    result
end

function trace(body)
    marker="ω_mer = nk.ωm"
    @assert count(marker,body)==1
    lines=split(body,"\n")
    for (i,s) in enumerate(lines)
        if occursin("return (converged =",s)
            a,b=split(s,"return ")
            lines[i]=a*"return Main.finish_row("*b*",$i,dt,θ,nk.gmres_total)"
        end
    end
    src=join(lines,"\n")
    replace(src,marker=>"Main.start_row(nk,L,dt,θ,it,row_mer,w_row,trueres,used_reuse)\n            "*marker,
                "for it in 1:maxit"=>"Main.calls[] += 1\n    for it in 1:maxit")
end

function audit_split(sink,w,lab,grid,h)
    bath=sink[:ir_bath]
    n=length(grid.volume)
    power=sink[:ir_power_c]
    records=map(1:n) do k
        mean=bath+sink[:ir_excess][k]
        raw=power[k+1]-power[k]
        target=lab[k+1]-lab[k]
        chi=sink[:ir_chi][k]
        volume=grid.volume[k]
        shift=((power[k+1]-lab[k+1])-(power[k]-lab[k]))/volume/(chi+inv(h))
        (;k,h,mean,raw,target,chi,volume,shift,corrected=mean+shift,energy=w.Eθ[1,k],
          T=w.Tθ[k],rho=w.dθ[k],inner=w.rθ[k],outer=w.rθ[k+1])
    end
    sink[:probe]=argmin(r->min(r.mean,r.corrected),records)
end

function install_split(root)
    file,src=source_function(root,"hydro/ResidualAssembly.jl","_ir_history!";
        supported=("d500000c65672243c8e7ca0d2ca4631f8f73311ecd67936f67097b4397bbba66",))
    marker="sink[:ir_shift] ="
    @assert count(marker,src)==1
    Base.include_string(Titan.Residuals,replace(src,marker=>"Main.audit_split(sink,w,lab,stage.grid.disk,h)\n    "*marker),file)
end

const radiation = NamedTuple[]

function ray_check(st,old,sink,theta,dt,ok)
    bath=sink[:ir_bath]
    split=sink[:ir_shift]!==nothing
    h=split ? st.ir_history : sink[:ir_trial]
    total(x,i,d)=(bath+x[i,d])+x[i,d+2]
    i=0
    lowest=Inf
    local sample
    # TimeRays traverses the upper triangle by tangent shell, then radius.
    for j in 1:st.nz, k in j:st.nz
        i+=1
        for d in 1:2
            y=total(h,i,d)
            if y<lowest
                lowest=y
                sample=(;call=calls[],dt,theta,ok,split,tangent=j,zone=k,direction=d,bath,
                    old=total(old.ir.old,i,d),trial=total(sink[:ir_trial],i,d),minimum=y,
                    mean=bath+sink[:ir_excess][k],shift=split ? sink[:ir_shift][k] : NaN,
                    chi=sink[:ir_chi][k],width=st.r[k+1]-st.r[k])
            end
        end
    end
    @assert i==size(h,1)
    push!(radiation,(;sample...,probe=sink[:probe].k,
                     (Symbol("probe_",key)=>value for (key,value) in pairs(sink[:probe]) if key!=:k)...))
    ok
end

function install_rays(root)
    file,src=source_function(root,"solver/H2Coupling.jl","_finish_ir!";
        supported=("c41d0df58ea8d2d8d25b31ad9d1528ed627b749b4b416abbdc05819208de0730",))
    marker="_accept_ir!(st,old,sink,θ)"
    @assert count(marker,src)==1
    Base.include_string(Titan.Trbdf2,replace(src,marker=>"Main.ray_check(st,old,sink,θ,dt,"*marker*")"),file)
end

function execute(root,lit,out,step,cap="Inf")
    replay(root,lit,out,"step",step,cap)
    @assert calls[]==length(endings)>0
    for (file,rows) in (("residuals",starts),("returns",endings),("rays",radiation)),row in rows
        Experiment.append_row(joinpath(out,file*".csv"),row)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    newton_only = first(ARGS)=="--newton"
    newton_only && popfirst!(ARGS)
    install_observer(ARGS[1];transform=trace)
    if !newton_only
        install_rays(ARGS[1])
        install_split(ARGS[1])
    end
    Base.invokelatest(execute,ARGS...)
end
