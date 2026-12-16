# Local spatial refinement of the Run 69 moving cloud. Reconstruct only
# the initial data. There is no remap or mass exchange during evolution.
include("ion_clock.jl")

# All limiting shells in the 100-zone time study, plus the three-shell
# reach of the moving work flux on either side.
const FRONT_BAND=11:25

# Integral of r dV / integral dV, avoiding subtraction of neighbouring powers.
centroid(a,b)=0.75*(a+b)*(a*a+b*b)/(a*a+a*b+b*b)

function minmod_slope(r,x,k)
    l=(x[k]-x[k-1])/(r[k]-r[k-1])
    h=(x[k+1]-x[k])/(r[k+1]-r[k])
    signbit(l)==signbit(h) ? copysign(min(abs(l),abs(h)),l) : 0.
end

function subdivide(model,state,parts,linear;band=FRONT_BAND)
    parts>=1 && 1<first(band)<=last(band)<length(model.mass) || error("Invalid split")
    parts==1 && return model,state
    centers=centroid.(state.r[1:end-1],state.r[2:end])
    energy=getproperty.(state.gas,:energy)
    density=getproperty.(state.gas,:rho)
    parent=reduce(vcat,[fill(k,k in band ? parts : 1) for k in eachindex(model.mass)])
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
        count=k in band ? parts : 1
        idx=j:j+count-1
        for i in idx
            r[i+1]=i==last(idx) ? h : l+(h-l)*((i-j+1)/count)
        end
        u[last(idx)+1]=state.u[k+1]
        F[:,last(idx)+1]=state.F[:,k+1]
        if count>1
            c=[centroid(r[i],r[i+1]) for i in idx]
            vol=[RS.volume(r[i],r[i+1]) for i in idx]
            drho=linear ? minmod_slope(centers,density,k) : 0.
            de=linear ? minmod_slope(centers,energy,k) : 0.
            rho=density[k].+drho.*(c.-centers[k])
            mass=rho.*vol
            all(>(0.),mass) || error("Nonpositive child mass")
            # A density slope must average to zero in volume. Specific
            # energy must instead average to the parent value in mass.
            center=sum(mass.*c)/sum(mass)
            for (t,i) in enumerate(idx)
                s=state.gas[k]
                z=s.z*(rho[t]/s.rho)
                gas[i]=merge(s,(rho=rho[t],z=z,energy=s.energy+de*(c[t]-center)))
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
    for i in eachindex(gas)
        parent[i]>last(band) && break
        s=gas[i]
        H,D,He,nn=s.totals*s.rho
        d=TR.material(merge(cells[i].d,(nH_tot=H,nD_tot=D,nHe_tot=He)),s.z)
        x=merge(cells[i],(;d,s.rho,E=view(E,:,i),interval=(0.,cols[i][4],r[i+1]-r[i])))
        target=(;nn,s.energy)
        now=properties(x,cols[i][1:3],s.z,s.T,nn;neutral_reference=true)
        if now.energy!=s.energy
            g=internal_thermo(x,cols[i][1:3],s.z,target;neutral_reference=true)
            gas[i]=merge(s,(;g.T,g.energy,g.pressure))
        else
            gas[i]=merge(s,now)
        end
        cells[i]=Cell.at_temperature(x,gas[i].T)
    end
    m=Transport.geometry(r,cells,model.ot,model.rad)
    mass=[s.rho*RS.volume(r[i],r[i+1]) for (i,s) in enumerate(gas)]
    dual=(mass[1:end-1]+mass[2:end])/2
    refined=merge(model,m,(;mass,dual,enclosed=[0.;cumsum(mass)]))
    refined,(;gas,r,u,E,F,ir_lo=state.ir_lo[parent])
end

function mesh_run(source,boundary,tables,out,parts,linear,limit,target,prior=nothing)
    contract=clock_contract(source,boundary,260,limit)
    contract["driver"]["ion_mesh"]=Experiment.digest(@__FILE__)
    contract["grid"]=Dict("parts"=>parts,"linear"=>linear,"band"=>collect(FRONT_BAND))
    base,initial,cfg,data=clock_seed(source,boundary,tables,260)
    model,state=subdivide(base,initial,parts,linear)
    evolve_clock(model,state,cfg,data,contract,out,target,prior)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (8,9) || error("Expected SOURCE BOUNDARY TABLES NEW_OUT PARTS LINEAR LIMIT SECONDS [PRIOR]")
    mesh_run(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Bool,ARGS[6]),parse.(Float64,ARGS[7:8])...,ARGS[9:end]...)
end
