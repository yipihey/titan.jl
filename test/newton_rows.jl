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

function trace(body;observer="start_row")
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
    replace(src,marker=>"Main.$observer(nk,L,dt,θ,it,row_mer,w_row,trueres,used_reuse)\n            "*marker,
                "for it in 1:maxit"=>"Main.calls[] += 1\n    for it in 1:maxit")
end
