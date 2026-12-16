# Independent dense rate matrix at fixed final radiation. Keep the data
# and the ortho fraction entering the collision matrices unchanged.
include("ion_line_transport.jl")
using Titan.H2Levels: downward!
using Titan.Constants: K_BOLTZ
using LinearAlgebra: Diagonal

function stationary(lines,s,k)
    (;tables,ws)=lines
    model=tables.model
    levels=model.levels
    n=length(levels)
    p=view(ws.pops,:,k)
    @assert all(>=(0.),p) && abs(sum(p)-1)<64eps()
    Q=zeros(n,n)
    downward!(Q,tables,s.T,s.z[1],s.z[3],s.z[8],s.z[4],sum(p[model.ortho_idx]))
    E=BigFloat.([l.E_erg for l in levels])
    C=BigFloat.(Q)
    R=zeros(BigFloat,n,n)
    for u in 2:n, l in 1:u-1
        iszero(C[u,l]) && continue
        arg=(E[l]-E[u])/(BigFloat(K_BOLTZ)*s.T)
        # The independent solve includes even the thermally suppressed
        # upward rates that are unrepresentable in ordinary arithmetic.
        C[l,u]=C[u,l]*levels[u].g/levels[l].g*exp(arg)
    end
    for (j,t) in enumerate(model.transitions)
        J=BigFloat(ws.J_eff[j,k])
        R[t.u,t.l]+=BigFloat(ws.β_eff[j,k])*t.Aul+J*t.Bul
        R[t.l,t.u]+=J*t.Blu
    end
    A=C+R
    M=Matrix(transpose(A))-Diagonal(vec(sum(A,dims=2)))
    b=zeros(BigFloat,n)
    b[1]=1
    M[1,:].=1
    z=M\b
    @assert all(>=(0),z) && abs(sum(z)-1)<sqrt(eps(BigFloat))
    function energy(matrix,y)
        net=gross=BigFloat(0)
        for u in 2:n, l in 1:u-1
            up=matrix[l,u]*y[l]
            down=matrix[u,l]*y[u]
            net+=(up-down)*(E[u]-E[l])
            gross+=(up+down)*(E[u]-E[l])
        end
        net*s.z[3],gross*s.z[3]
    end
    collision,cscale=energy(C,z)
    rad,rscale=energy(R,z)
    # Check stationary power against its gross exchange scale. Also
    # retain the errors in dimensional units to see cancellation.
    @assert abs(collision+rad)<sqrt(eps(BigFloat))*(cscale+rscale)
    stored,_=energy(C,p)
    (;k,T=s.T,levels=n,transitions=length(model.transitions),native_coll=ws.Λ_coll[k],
        native_rad=ws.Λ_net[k],native_cont=ws.Λ_cont[k],coll_stored=Float64(stored),
        coll=Float64(collision),rad=Float64(-rad),gross_coll=Float64(cscale),
        gross_rad=Float64(rscale),power_defect=Float64(abs(collision+rad)),
        population_gap=Float64(maximum(abs,z.-p)))
end

function check_stationary(series,root,tables,out)
    mkdir(out)
    for n in (292,254,260)
        function inspect(key,lines,coupled)
            gas=coupled.result.state.gas
            peak=argmax(abs.(coupled.power))
            for k in sort!(unique([1,22,32,peak,100])), bits in (144,224)
                row=setprecision(BigFloat,bits) do
                    stationary(lines,gas[k],k)
                end
                Experiment.append_row(joinpath(out,"levels.csv"),(;n,peak,bits,row...))
            end
        end
        line_transport(series,root,tables,joinpath(out,"one$n"),n,1,0.;inspect)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && check_stationary(ARGS...)
