# Local spatial refinement of the Run 69 moving cloud. Reconstruct only
# the initial data. There is no remap or mass exchange during evolution.
include("ion_clock.jl")
using Titan.MeshMotion: vanleer_slope

# All limiting shells in the 100-zone time study, plus the three-shell
# reach of the moving work flux on either side.
const FRONT_BAND=11:25

# Integral of r dV / integral dV, avoiding subtraction of neighbouring powers.
centroid(a,b)=0.75*(a+b)*(a*a+b*b)/(a*a+a*b+b*b)

# Volume averages of x, x², x³ with x=(r-origin)/scale. Integrating
# the cubic times r² is exact with a three-point Gauss rule. Evaluate
# on the local interval to avoid differences of large radial powers.
function radial_moments(a,b,origin,scale)
    s=sqrt(3/5)
    d=b-a
    v=m1=m2=m3=0.
    for (t,w) in (((1-s)/2,5.),(0.5,8.),((1+s)/2,5.))
        q=w*(a+t*d)^2
        x=((a-origin)+t*d)/scale
        v+=q
        m1+=q*x
        m2+=q*x*x
        m3+=q*x*x*x
    end
    (m1/v,m2/v,m3/v)
end

# Fit a cubic to the two volume averages on each side of the face.
# Use a common face value unless monotonicity requires limiting it.
function shared_face(r,y,j)
    3<=j<=length(y)-1 || throw(ArgumentError("Need two cells on each side"))
    A=Matrix{Float64}(undef,4,4)
    for (row,k) in enumerate(j-2:j+1)
        A[row,:].=(1.,radial_moments(r[k],r[k+1],r[j],r[j+1]-r[j-1])...)
    end
    ref=y[j-1]
    fit=A\(y[j-2:j+1].-ref)
    clamp(ref+fit[1],minmax(ref,y[j])...)
end

# p(x)=L+(R-L)x+C x(1-x). Its mean fixes C. The two endpoint
# derivatives have the same sign if |C| ≤ |R-L|. Enforce this by
# moving only the more distant endpoint, never clipping a child mean.
function parabolic_means(r,y,k,edges)
    a,b=r[k],r[k+1]
    L,R=shared_face(r,y,k),shared_face(r,y,k+1)
    avg=y[k]
    low,high=minmax(L,R)
    low<avg<high || return fill(avg,length(edges)-1)
    x,xx,_=radial_moments(a,b,a,b-a)
    t=(avg-L)/(R-L)
    if t<xx
        R=L+(avg-L)/xx
    elseif t>2x-xx
        L=R+(avg-R)/(1-2x+xx)
    end
    C=((avg-L)-(R-L)*x)/(x-xx)
    map(1:length(edges)-1) do i
        z,zz,_=radial_moments(edges[i],edges[i+1],a,b-a)
        L+(R-L)*z+C*(z-zz)
    end
end

function minmod_slope(r,x,k)
    l=(x[k]-x[k-1])/(r[k]-r[k-1])
    h=(x[k+1]-x[k])/(r[k+1]-r[k])
    signbit(l)==signbit(h) ? copysign(min(abs(l),abs(h)),l) : 0.
end

# Use the existing advection limiter. On stretched grids constrain the
# whole slope (not individual children) to keep the mean unchanged.
function split_slope(method,r,x,k,l,h,center)
    method===false && return 0.
    method===true && return minmod_slope(r,x,k)
    method===:vanleer || throw(ArgumentError("Unknown reconstruction"))
    slope=vanleer_slope(x,r,k,length(x))
    left=abs(x[k]-x[k-1])/(center-l)
    right=abs(x[k+1]-x[k])/(h-center)
    copysign(min(abs(slope),left,right),slope)
end

# In the graded comparison halve the subdivision count at each
# successive parent toward the centre. Keep the entire front and
# its outer interface unchanged so we can isolate the inner join.
function split_counts(n,band,parts,graded)
    parts>=1 && 1<first(band)<=last(band)<n || error("Invalid split")
    counts=ones(Int,n)
    counts[band].=parts
    if graded
        ispow2(parts) || throw(ArgumentError("Expected a power of two"))
        for k in first(band)-1:-1:1
            counts[k]=max(1,counts[k+1]÷2)
        end
        counts[1]==1 || throw(ArgumentError("Grading would split the central cell"))
    end
    counts
end

# Redistribute neutral hydrogen only. The neutral atomic reservoir
# supplies two nuclei per molecule. This leaves every ionic and
# deuterium abundance per gram unchanged and preserves charge locally.
function neutral_partition(z,molecules)
    atoms=z[1]-2*(molecules-z[3])
    atoms>0 && molecules>0 || throw(DomainError((atoms,molecules),"Nonpositive neutral inventory"))
    setindex(setindex(z,atoms,1),molecules,3)
end

function subdivide(model,state,parts,linear;band=FRONT_BAND)
    counts=split_counts(length(model.mass),band,parts,linear===:graded)
    linear===:graded && (linear=true)
    parts==1 && return model,state
    centers=centroid.(state.r[1:end-1],state.r[2:end])
    temperature=getproperty.(state.gas,:T)
    density=getproperty.(state.gas,:rho)
    molecular=linear===:molecular
    molecular && (linear=:parabolic)
    molecules=molecular ? [s.z[3] for s in state.gas] : nothing
    parent=reduce(vcat,[fill(k,counts[k]) for k in eachindex(model.mass)])
    n=length(parent)
    r=zeros(n+1)
    u=zeros(n+1)
    F=zeros(size(state.F,1),n+1)
    E=state.E[:,parent]
    gas=state.gas[parent]
    cells=model.cells[parent]
    j=1
    for k in eachindex(model.mass)
        l,h=state.r[k],state.r[k+1]
        count=counts[k]
        idx=j:j+count-1
        for i in idx
            r[i+1]=i==last(idx) ? h : l+(h-l)*((i-j+1)/count)
        end
        u[last(idx)+1]=state.u[k+1]
        F[:,last(idx)+1]=state.F[:,k+1]
        if count>1
            vol=[RS.volume(r[i],r[i+1]) for i in idx]
            if linear===:parabolic
                edges=view(r,j:last(idx)+1)
                rho=parabolic_means(state.r,density,k,edges)
            else
                c=[centroid(r[i],r[i+1]) for i in idx]
                drho=split_slope(linear,centers,density,k,l,h,centers[k])
                rho=density[k].+drho.*(c.-centers[k])
            end
            mass=rho.*vol
            all(>(0.),mass) || error("Nonpositive child mass")
            if linear===:parabolic
                temp=parabolic_means(state.r,temperature,k,edges)
                if molecular
                    h2=parabolic_means(state.r,molecules,k,edges)
                end
            else
                center=sum(mass.*c)/sum(mass)
                dT=split_slope(linear,centers,temperature,k,l,h,center)
                temp=temperature[k].+dT.*(c.-center)
            end
            for (t,i) in enumerate(idx)
                s=state.gas[k]
                z=s.z*(rho[t]/s.rho)
                molecular && (z=neutral_partition(z,h2[t]))
                gas[i]=merge(s,(rho=rho[t],z=z,T=temp[t]))
                if i<last(idx)
                    # Linear in mass preserves radial momentum under the
                    # dual-cell trapezoid. Interpolate luminosity in volume
                    # so the initial flux divergence is uniform in the parent.
                    w=sum(mass[1:t])/sum(mass)
                    u[i+1]=state.u[k]+w*(state.u[k+1]-state.u[k])
                    f=RS.volume(l,r[i+1])/RS.volume(l,h)
                    F[:,i+1]=((1-f)*l^2*state.F[:,k]+f*h^2*state.F[:,k+1])/r[i+1]^2
                end
            end
        end
        j+=count
    end
    cols=Flow.columns(gas,diff(r))
    mass=[s.rho*RS.volume(r[i],r[i+1]) for (i,s) in enumerate(gas)]
    for i in eachindex(gas)
        parent[i]>last(band) && break
        s=gas[i]
        H,D,He,nn=s.totals*s.rho
        d=TR.material(merge(cells[i].d,(nH_tot=H,nD_tot=D,nHe_tot=He)),s.z)
        x=merge(cells[i],(;d,s.rho,E=view(E,:,i),interval=(0.,cols[i][4],r[i+1]-r[i])))
        now=properties(x,cols[i][1:3],s.z,s.T,nn;neutral_reference=true)
        gas[i]=merge(s,now)
        cells[i]=Cell.at_temperature(x,gas[i].T)
    end
    # A parent energy gradient includes changes in chemical binding.
    # At each reconstructed composition use the EOS at the preliminary temperatures,
    # then remove the parent-mean specific energy defect. Recover T again
    # at fixed energy, including changes to overlying atomic columns.
    for k in 1:last(band)
        idx=searchsorted(parent,k)
        original=state.gas[k].energy
        mean=sum(mass[i]*gas[i].energy for i in idx)/sum(mass[idx])
        for i in idx
            s=gas[i]
            energy=length(idx)==1 ? original : original+(s.energy-mean)
            energy==s.energy && continue
            target=(nn=s.totals[4]*s.rho,energy=energy)
            g=internal_thermo(cells[i],cols[i][1:3],s.z,target;neutral_reference=true)
            gas[i]=merge(s,(;g.T,g.energy,g.pressure))
            cells[i]=Cell.at_temperature(cells[i],g.T)
        end
    end
    m=Transport.geometry(r,cells,model.ot,model.rad)
    dual=(mass[1:end-1]+mass[2:end])/2
    refined=merge(model,m,(;mass,dual,enclosed=[0.;cumsum(mass)]))
    refined,(;gas,r,u,E,F,ir_lo=state.ir_lo[parent])
end

function mesh_run(source,boundary,tables,out,parts,linear,limit,target,prior=nothing)
    contract=clock_contract(source,boundary,260,limit)
    contract["driver"]["ion_mesh"]=Experiment.digest(@__FILE__)
    contract["grid"]=Dict("parts"=>parts,"linear"=>linear!==false,"band"=>collect(FRONT_BAND))
    linear in (:vanleer,:parabolic,:molecular) && (contract["grid"]["limiter"]=String(linear))
    linear===:graded && (contract["grid"]["inner_grading"]="dyadic")
    base,initial,cfg,data=clock_seed(source,boundary,tables,260)
    model,state=subdivide(base,initial,parts,linear)
    evolve_clock(model,state,cfg,data,contract,out,target,prior)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (8,9) || error("Expected SOURCE BOUNDARY TABLES NEW_OUT PARTS LINEAR LIMIT SECONDS [PRIOR]")
    method=ARGS[6] in ("vanleer","graded","parabolic","molecular") ? Symbol(ARGS[6]) : parse(Bool,ARGS[6])
    mesh_run(ARGS[1:4]...,parse(Int,ARGS[5]),method,parse.(Float64,ARGS[7:8])...,ARGS[9:end]...)
end
