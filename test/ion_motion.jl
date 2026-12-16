include("ion_thermal.jl")
include(joinpath(dirname(Base.active_project()),"scripts/reacting_shells.jl"))
import .ReactingShells as RS
using LinearAlgebra: Tridiagonal

function location(st,mass)
    k=searchsortedfirst(st.m,mass)
    a,b=st.r[k-1],st.r[k]
    frac=(mass-st.m[k-1])/(st.m[k]-st.m[k-1])
    r=cbrt(a^3+frac*(b^3-a^3))
    u=st.u[k-1]+(st.u[k]-st.u[k-1])*((r-a)/(b-a))
    (;r,u)
end

# One piecewise constant radiation field and column integrand on the
# original Eulerian grid. Project onto both moving shells at evaluation.
function source(item)
    (;st,cfg)=item
    pt=Net.get_photo_table(st.ngroups,cfg.radiation.edges_ev)
    material=map(1:st.nz) do i
        d=inputs(st,cfg,pt,i,0.).d
        (d.nH,d.nHe,d.nHep,d.nH2)
    end
    (;st.r,st.E,material)
end

function forcing(first,last,t,r,R)
    @assert first.r==last.r
    a=zeros(size(first.E,1))
    b=zero(a)
    cols=(0.,0.,0.,0.)
    for k in reverse(eachindex(first.material))
        lo,hi=first.r[k],first.r[k+1]
        if hi>R
            d=(1-t).*first.material[k] .+ t.*last.material[k]
            cols=cols .+ (hi-max(lo,R)).*d
        end
        if lo<R
            E=(1-t).*view(first.E,:,k) .+ t.*view(last.E,:,k)
            lo<r && (a .+= RS.volume(lo,min(r,hi)).*E)
            hi>r && (b .+= RS.volume(max(r,lo),min(R,hi)).*E)
        end
    end
    a./RS.volume(0.,r),b./RS.volume(r,R),cols
end

function prepare(series,halo,snap)
    st=snap.st
    function shell(k)
        x,cols,nn=ion_inputs(series,st.step,k;with_neutrons=true)
        z=TR.inventory(x.d,(nHm=0.,nH2p=0.))
        gas=properties(x,cols,z,x.T,nn)
        mass=x.rho*RS.volume(st.r[k],st.r[k+1])
        (;x,nn,mass),(;x.T,x.rho,z,gas...)
    end
    left,l=shell(1)
    right,q=shell(2)
    base=(;left,right,halo_radius=halo["r_tab"][1],halo_density=halo["rho_tab"][1])
    old=(r=st.r[2],u=st.u[2],outer=st.r[3],left=l,right=q)
    base,old
end

function drive(a,b,dt,t,mode)
    mode==:linear && return a.r+t*(b.r-a.r)
    @assert mode in (:hermite,:spline)
    a.r+t*t*(3-2t)*(b.r-a.r)+dt*t*(1-t)*((1-t)*a.u-t*b.u)
end

# Match both end velocities and require continuous acceleration at
# every interior clock. The measured interior velocities are withheld.
function spline_boundary(profiles)
    h=[p.dt for p in profiles[2:end]]
    slopes=diff([p.outer.r for p in profiles])./h
    w=1 ./ h
    off=w[2:end-1]
    matrix=Tridiagonal(off,2 .* (w[1:end-1]+w[2:end]),off)
    b=3 .* slopes .* w
    rhs=b[1:end-1]+b[2:end]
    rhs[1]-=w[1]*first(profiles).outer.u
    rhs[end]-=w[end]*last(profiles).outer.u
    v=matrix\rhs
    for (j,u) in enumerate(v)
        p=profiles[j+1]
        profiles[j+1]=merge(p,(outer=(;p.outer.r,u),))
    end
end

function trace_pair(series,root,out,mode,levels)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    @assert mode in (:linear,:hermite,:spline) && !isempty(levels) && all(>(0),levels)
    mkdir(out)
    contract=TOML.parsefile(joinpath(RESTART,"contract.toml"))
    file=joinpath(root,"boundary.toml")
    @assert Experiment.digest(file)==contract["run"]["boundary.toml"]
    halo=TOML.parsefile(file)["ext_halo"]
    ref=mixed_trial_contract(contract,200)
    samples=[native_trial(series,n,ref) for n in 279:292]
    base,initial=prepare(series,halo,first(samples))
    function track(sample)
        st=sample.st
        inner=location(st,base.left.mass)
        outer=location(st,base.left.mass+base.right.mass)
        (;inner,outer,field=source(sample),dt=st.dt)
    end
    profiles=track.(samples)
    mode==:spline && spline_boundary(profiles)
    for N in levels
        old=initial
        for j in 2:length(profiles)
            start,stop=profiles[j-1],profiles[j]
            dt=stop.dt/N
            for i in 1:N
                t=i/N
                outer=drive(start.outer,stop.outer,stop.dt,t,mode)
                input=(r,R)->forcing(start.field,stop.field,t,r,R)
                key=(;mode,N,step=278+j,i)
                result=RS.step(base,old,outer,input,dt)
                (;state,a,iter,defect,scale)=result
                Experiment.append_row(joinpath(out,"motion.csv"),(;key...,dt,state.r,state.u,outer,
                    a.gravity,a.pressure,iter,defect,scale,ref=stop.inner.r,speed=stop.inner.u))
                for (k,cell,previous) in ((1,a.left,old.left),(2,a.right,old.right))
                    q=cell.state
                    prior=previous.z*(q.rho/previous.rho)
                    @assert prior==TR.inventory(cell.part.trial.d,cell.part.prior)
                    sums=stage_fields(cell.part)
                    flux=maximum((sums.minus,sums.plus,sums.h2,sums.hp,sums.electron,sums.he1,sums.he2))
                    Experiment.append_row(joinpath(out,"cells.csv"),(;key...,k,q.rho,q.T,q.energy,q.pressure,
                        sums.defect,flux,NamedTuple{TR.SPECIES}(Tuple(q.z))...))
                end
                old=state
            end
        end
        println((;mode,N,old.r,old.u,old.left.T))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && trace_pair(ARGS[1:3]...,Symbol(ARGS[4]),parse.(Int,ARGS[5:end]))
