# Re-evaluate the Coulomb correction two ways on the same pure-H gas.
# Import the archived module separately and retain its physical constants.
module Legacy
include("../archive/julia/Z0Physics.jl")
include("../archive/julia/StellarEOS.jl")
include("../archive/julia/FreeEnergyEOS.jl")
end
import Titan.FreeEnergyEOS as Current
import ForwardDiff as AD
using Titan.Constants: M_H,K_BOLTZ
const Old=Legacy.FreeEnergyEOS

function compare_plasma(file,out)
    header,lines...=readlines(file)
    keys=Symbol.(split(header,','))
    count=0
    maxima=zeros(4)
    for line in lines
        fields=split(line,',')
        row=NamedTuple{Tuple(keys)}(fields)
        row.step=="0" || continue
        T,n,h,e,m=map(x->parse(Float64,x),(row.T,row.rho,row.Hp,row.e,row.H2p))
        n/=M_H
        function excess(archive,f,x)
            N=n*exp(x[1])
            temp=T*exp(x[2])
            if archive
                a=Old.f_coulomb(N*e,((N*h,1.),(f*N*m/2,1.)),temp)
                return a/(Old.kB*temp*N)
            end
            b=Current.f_coulomb(N*e,N*h,0.,0.,Current.empty_heavy_ions(Float64),temp;n_extra1=f*N*m/2)
            b/(K_BOLTZ*temp*N)
        end
        function shifts(archive)
            f(x)=excess(archive,0,x)-excess(archive,1,x)
            a=zeros(2)
            g=AD.gradient(f,a)
            [f(a),g[1],-g[2]]
        end
        old,new=shifts(true),shifts(false)
        # Include the measured molecular contribution from ion_coulomb.jl.
        error=abs(new[1]-parse(Float64,row.shift))
        maxima=max.(maxima,[abs.(old-new);error])
        count+=1
    end
    @assert count==644
    @assert all(isfinite,maxima) && maxima[end]<=64eps()
    @assert !ispath(out)
    open(out,"w") do io
        println(io,"samples,free_energy,pressure,energy,shift_residual")
        println(io,join((count,maxima...),","))
    end
end
compare_plasma(ARGS...)
