# Static IR comparison with the gas coefficients prescribed. Flux is
# represented internally as F/c and intensity as 4pi I/c.
using Titan
using LinearAlgebra: BLAS, Tridiagonal
using Titan.Constants: C_LIGHT
using Titan.Residuals: _match_ir!, vefq
using Titan.MultigroupRad: interface_chi
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("ir_interface_kernel.jl")

function read_medium(path)
    lines=readlines(path)
    fields=Tuple(Symbol.(split(first(lines),',')))
    [NamedTuple{fields}(Tuple(parse.(Float64,split(s,',')))) for s in lines[2:end]]
end

function geometry(data,bins,rings,cfg)
    r=[0.]
    parent=Int[]
    for (k,row) in enumerate(data)
        m=26<=k<=36 ? bins : 1
        append!(r,range(last(r),row.r,length=m+1)[2:end])
        append!(parent,fill(k,m))
    end
    geo=IR.geometry(r,rings)
    g=geo.disk
    n=length(g.volume)
    bath=only(unique(x.bath for x in data))
    χ=[data[i].chi for i in parent]
    q=[data[i].q for i in parent]
    km=[data[i].km for i in parent]
    ρ=[data[i].rho for i in parent]
    A=4π .* r.^2
    mass=ρ .* g.volume
    S=bath .+ q./χ
    # Static test. No advection or velocity work at a face. Prescribe the
    # signed volumetric transfer source including its frozen material terms.
    w=(;rθ=r,rcθ=(r[1:end-1].+r[2:end])./2,dmθ=mass,dθ=ρ,Aθ=A,
        Fθ=zeros(1,n+1),Eθ=reshape(copy(S),1,n),uθ=zeros(n+1),ur=zeros(n+1),
        chi_m=reshape(km,1,n),f_edd=zeros(1,n))
    weight=[_face_tie(w,1,j,cfg.radiation) for j in 2:n]
    if bins==1
        @assert weight==[data[i].weight for i in 1:n-1]
    end
    resistance=[(mass[j-1]+mass[j])/(2A[j])*interface_chi(km[j-1],km[j],
        mass[j-1],mass[j],A[j],cfg.radiation.slab_flux) for j in 2:n]
    # Use zero history and the constant source path. Choose h so that
    # chi + 1/h rounds to chi in every shell, eliminating the time term.
    h=floatmax(Float64)
    @assert all(x->x>0 && x+inv(h)==x,χ)
    raw=zeros(length(g.length),4)
    base=IR.field(g,raw)
    exits=zeros(length(g.length))
    IR.advance!(base,IR.isotropic(g,zeros(n)),g,χ,q,h,0.;exits)
    (;geo,parent,bath,χ,q,S,w,cfg,weight,resistance,h,raw,base,exits)
end

# Eliminate the shell energies with the stationary zeroth moment.
# J_k = S_k - (A_right x_right - A_left x_left)/(chi_k V_k)
# x = F/c. Solve the remaining first moments exactly at fixed angular
# predictions and pressure factors, including origin and surface rows.
function solve_faces(m,power,f,response,x)
    (;geo,χ,S,w,weight,resistance)=m
    n=length(χ)
    D=χ .* geo.disk.volume
    r,A=w.rθ,w.Aθ
    lo,diag,hi=zeros(n),ones(n+1),zeros(n)
    rhs=zeros(n+1)
    rhs[end]=power[end]/A[end]
    for j in 2:n
        i=j-1
        wt=weight[i]
        qs=vefq(f[i],f[j],r[i],r[j],r[j+1],true)
        l=(1-wt)*f[i]/qs
        u=(1-wt)*f[j]*qs
        lo[i]=-l*A[i]/D[i]
        hi[j]=-u*A[j+1]/D[j]
        diag[j]=wt+(1-wt)*resistance[i]+A[j]*(l/D[i]+u/D[j])
        rhs[j]=l*S[i]-u*S[j]+wt*power[j]/A[j]
    end
    L=Tridiagonal(lo,diag,hi)
    isnothing(response) && return L\rhs
    # The incident prediction is affine in the flux at matched faces.
    # Include that dependence exactly at fixed Eddington factors.
    (;columns,D)=response
    coupled=Matrix(L)
    coupled[:,columns] .-= D
    rhs .-= D*x[columns]
    coupled\rhs
end

function coupling(m)
    g=m.geo.disk
    n=length(m.χ)
    A=m.w.Aθ
    columns=findall(<(1.),m.weight).+1
    isempty(columns) && return nothing
    d=[m.χ[k]*g.length[g.offset[i]+k] for i in eachindex(g.turn) for k in g.turn[i]:n]
    M=reciprocal_response(g,d,exp.(-d),columns;allrows=true)
    # M maps intensity jumps to net power/c, including the local
    # contribution. Only the incident part enters the thin residual.
    jumps=M[columns,:] ./ A[columns]
    area=cumsum(g.area)
    for (i,j) in enumerate(columns)
        M[j,i]-=area[(j-1)*g.rings]
    end
    D=M/jumps
    D[2:end,:] .*= [m.weight;1.] ./ A[2:end]
    (;columns,D)
end

function evaluate(m,x,method,response)
    (;geo,bath,χ,q,w,cfg,h,raw,base,exits)=m
    g=geo.disk
    w.Fθ[1,:] .= C_LIGHT .* x
    field=IR.field(g,copy(raw))
    field.power_c .= base.power_c
    IR.moments!(field,g)
    f=view(w.f_edd,1,:)
    IR.factors!(f,geo,field,bath)
    valid=true
    minimum_in=Inf
    if method===:direct
        predicted=base.power_c
        next=copy(x)
    elseif method===:control
        match=_match_ir!(w,geo,field,exits,bath,h,χ,0.,cfg)
        predicted=copy(field.power_c)
        next=solve_faces(m,predicted,f,nothing,x)
        lab=w.Aθ .* x
        # Keep the exact ray prediction at fully transparent faces.
        for j in 2:length(x)
            if j==length(x) || m.weight[j-1]==1
                lab[j]=predicted[j]
            end
        end
        shift=IR.split_streaming!(field,g,χ,h,lab,bath,match.increments)
        valid=match.valid && !isnothing(shift)
    else
        @assert method===:joint
        match=match_power(w,geo,cfg,bath,χ,h,raw,base;reciprocal=true)
        predicted=match.predicted
        field=IR.field(g,match.trial)
        IR.moments!(field,g)
        next=solve_faces(m,predicted,f,response,x)
        valid=max(match.pressure,match.mismatch)<=
              max(bath,maximum(abs,field.energy))*length(χ)*eps()
        minimum_in=check_beams(g,zero(raw),h,bath,χ,q,match.b,match.trial).incoming
    end
    (;next,field,valid,minimum_in,predicted,f=copy(f))
end

function stationary(m,method)
    (;geo,base,w,χ,S,weight,resistance,bath,q)=m
    g=geo.disk
    A=w.Aθ
    x=[0.;base.power_c[2:end]./A[2:end]]
    response=method===:joint ? coupling(m) : nothing
    for iteration in 1:100
        z=evaluate(m,x,method,response)
        change=maximum(abs,z.next.-x)
        # Sum over the full ray path to bound rounding in a flux update.
        if change<=length(χ)*eps(maximum(abs,x))
            E=bath .+ z.field.energy
            low=minimum(min.(bath .+ z.field.inward .+ z.field.in_lo,
                             bath .+ z.field.outward .+ z.field.out_lo))
            budget=0.
            residual=0.
            for k in eachindex(E)
                terms=(g.volume[k]*χ[k]*z.field.energy[k],-g.volume[k]*q[k],A[k+1]*x[k+1],-A[k]*x[k])
                scale=sum(abs,terms)
                iszero(scale) || (budget=max(budget,abs(sum(terms))/scale))
                if k<length(E) && method!==:direct
                    j=k+1
                    qs=vefq(z.f[k],z.f[j],geo.r[k],geo.r[j],geo.r[j+1],true)
                    wt=weight[k]
                    moment=(qs*z.f[j]*E[j]-z.f[k]*E[k]/qs+resistance[k]*x[j])
                    err=(1-wt)*moment+wt*(x[j]-z.predicted[j]/A[j])
                    residual=max(residual,abs(err)/max(E[k],E[j]))
                end
            end
            @assert z.valid && low>0 && z.minimum_in>0
            return (;x,E,iteration,change,budget,residual,low)
        end
        x=z.next
    end
    error("Static angular iteration failed to converge")
end

function compare_static(medium,config,out,bins,rings)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    data=read_medium(medium)
    cfg=Titan.load_config(config)
    for b in bins, a in rings
        m=geometry(data,b,a,cfg)
        for method in (:direct,:control,:joint)
            z=stationary(m,method)
            for (k,id) in enumerate(m.parent)
                m.geo.r[k+1]==data[id].r || continue
                j=k+1
                wt=j>length(m.χ) ? 1. : m.weight[k]
                Experiment.append_row(out,(;bins=b,rings=a,method,face=id+1,r_cm=m.geo.r[j],
                      flux=C_LIGHT*z.x[j],weight=wt,z.iteration,z.change,z.budget,z.residual,z.low))
            end
            println((;b,a,method,z.iteration,z.change,z.budget,z.residual,z.low))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    compare_static(ARGS[1:3]...,parse.(Int,split(ARGS[4],',')),parse.(Int,split(ARGS[5],',')))
end
