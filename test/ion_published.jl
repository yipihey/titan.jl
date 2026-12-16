# Offline sensitivity to the published sum over all 423 H₂⁺ levels.
# Keep the two previous bounds as independent controls.
include("ion_sound.jl")
using SHA

# Slightly larger than the ground-state binding wavenumber, 21375.91
# per cm. It bounds the excitation of every *bound* level in the table.
const WIDTH=21376.0*6.62607015e-27*2.99792458e10/K_BOLTZ

struct PublishedH2p
    name::Symbol
    x::Vector{Float64}
    v::Vector{Float64}
end

function published(path,levels)
    @assert bytes2hex(sha256(read(path)))=="967b4e3438ef307661b58c9b95fdb14ac0f18b445939640b37ae9904f531b3f1"
    rows=split.(readlines(path)[7:14])
    Q=sum(last,spectra(levels)[end].levels)
    @assert Q==44350
    x=[0.]
    v=[Q]
    # Equation 27 divides by the nuclear spin multiplicity. Titan
    # keeps both proton spins explicitly, hence the factor four.
    for row in reverse(rows)
        T,q=parse.(Float64,row[1:2])
        T>=5040 || continue
        push!(x,WIDTH/T)
        push!(v,4q*exp(x[end]/2))
    end
    @assert length(x)==6
    # In-place Newton divided differences of the centered sum.
    for k in 1:length(x)-1, i in length(x):-1:k+1
        v[i]=(v[i]-v[i-1])/(x[i]-x[i-k])
    end
    PublishedH2p(:published,x,v)
end

# At the endpoint test only the physical temperature, independently
# of the sign of a differentiation seed or a nested derivative.
physical_T(T)=T
physical_T(T::IE.ForwardDiff.Dual)=physical_T(IE.ForwardDiff.value(T))

function IE.partition(T,model::PublishedH2p)
    physical_T(T)>=5040 || throw(DomainError(T,"Outside published interpolation"))
    x=WIDTH/T
    p=last(model.v)
    for i in length(model.x)-1:-1:1
        p=model.v[i]+(x-model.x[i])*p
    end
    p*exp(-x/2)
end

function measured(r,model,volumes,y,key,dir)
    id=(;key...,dissolve=!isnothing(volumes))
    Experiment.append_row(joinpath(dir,"published.csv"),
        (;id...,T=y.T,P=y.p,u=y.u,Hm=y.gas.hm,H2p=2y.gas.mp,y.cv,y.chi_T,y.chi_rho,y.gamma,y.err))
    for h in (1e-4,5e-5,2.5e-5)
        fd=differences(r,model,volumes,y,h)
        Experiment.append_row(joinpath(dir,"direct.csv"),(;id...,fd...))
    end
end

function study(ref,levels,targets,table,out)
    mkdir(out)
    model=published(table,levels)
    for line in readlines(ref)[2:end]
        rs,T,_,_,e,de=parse.(Float64,split(line,','))
        (rs==2.6 && T==15625 || rs in (3,4) && T in (31250,62500)) || continue
        r=pure_input(3*M_H/(4π*(rs*A_BOHR)^3),T,e*EV_ERG/M_H)
        for volumes in (nothing,ion_volumes())
            a=IE.solve(r,model;volumes,fixed_T=true)
            b=IE.solve(r,model;volumes,initial=a.x)
            for (phase,y) in ((:temperature,a),(:energy,b))
                measured(r,model,volumes,y,(;rs,T0=T,step=0,k=0,phase),out)
            end
        end
    end
    for line in readlines(targets)[2:end]
        r=target(line)
        r.k<=13 || continue
        for volumes in (nothing,ion_volumes())
            a=IE.solve(r,model;volumes)
            measured(r,model,volumes,a,(;rs=0.,T0=r.T,step=r.step,k=r.k,phase=:core),out)
        end
    end
    for T in (5040.,8400.,12600.,15625.,16800.,25200.,31250.,51864.,62500.)
        f(x)=IE.partition(WIDTH/x,model)
        df(x)=IE.ForwardDiff.derivative(f,x)
        x=WIDTH/T
        Experiment.append_row(joinpath(out,"moments.csv"),
            (;T,x,Q=f(x),first=df(x),second=IE.ForwardDiff.derivative(df,x)))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && study(ARGS...)
