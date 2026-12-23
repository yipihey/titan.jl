# Independent stationary balance at fixed Float64 radiation and downward rates.
# Use a dense normalized linear system instead of Titan's GTH elimination.
include("graded_ray_input.jl")
using LinearAlgebra

function reference(ws,tables,x,k)
    nH,nH2,nHe,nHp,_ = x.n
    model = tables.model
    levels = model.levels
    n = length(levels)
    p = view(ws.pops,:,k)
    Q = zeros(n,n)
    HL.downward!(Q,tables,x.T[k],nH[k],nH2[k],nHe[k],nHp[k],HL._ortho(p,model))
    E = [BigFloat(l.E_erg) for l in levels]
    C = zeros(BigFloat,n,n)
    kT = BigFloat(HL.K_BOLTZ)*x.T[k]
    for u in 2:n, l in 1:u-1
        Q[u,l]>0 || continue
        C[u,l] = Q[u,l]
        ex = (E[l]-E[u])/kT
        if ex > -700
            C[l,u] = C[u,l]*(BigFloat(levels[u].g)/levels[l].g)*exp(ex)
        end
    end
    R = zeros(BigFloat,n,n)
    for (j,tr) in enumerate(model.transitions)
        J = BigFloat(ws.J_eff[j,k])
        R[tr.u,tr.l] += BigFloat(tr.Aul)*ws.β_eff[j,k]+tr.Bul*J
        R[tr.l,tr.u] += tr.Blu*J
    end
    P = C+R
    M = Matrix(transpose(P))-Diagonal(vec(sum(P;dims=2)))
    M[end,:] .= 1
    b = zeros(BigFloat,n)
    b[end] = 1
    y = M \ b
    minimum(y)>=0 || error("Negative reference population")
    function loss(rates,z)
        nH2[k]*sum((E[j]-E[i])*rates[i,j]*z[i] for j in 1:n for i in 1:n)
    end
    coll = loss(C,y)
    rad = -loss(R,y)
    # Tabulated photon energies can differ slightly from level differences.
    tab = nH2[k]*HL._net_power(y,model.transitions,ws.β_eff[:,k],ws.J_eff[:,k])
    (;k,precision=precision(BigFloat),p_peak=Float64(maximum(abs,y.-p)),
      cpu_coll=ws.Λ_coll[k],cpu_rad=ws.Λ_net[k],fixed_pop=Float64(loss(C,p)),
      ref_coll=Float64(coll),ref_rad=Float64(rad),ref_tab=Float64(tab),
      closure=Float64(abs(coll-rad)/abs(rad)))
end

function verify(lit,root,out,args...)
    tables = Experiment.H2Inputs.load(lit)
    mkdir(out)
    for arg in args
        step,k = parse.(Int,split(arg,','))
        input = inputs(root,step,tables,lit)
        r = runner(HL,tables,input)
        stats = r.run()
        stats.converged && bits(r.ws.pops)==bits(input.st.h2_pops) || error("CPU mismatch")
        for prec in (128,256)
            row = setprecision(prec) do
                reference(r.ws,tables,input.x,k)
            end
            Experiment.append_row(joinpath(out,"reference.csv"),(;step,sha=input.sha,row...))
            println((;step,row...))
            flush(stdout)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && verify(ARGS...)
