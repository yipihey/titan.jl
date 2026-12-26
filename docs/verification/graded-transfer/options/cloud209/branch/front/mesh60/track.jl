# Offline geometry experiment. No projected state is fed into Titan.
using Titan
using Titan.MeshMotion: adaptive_grid_velocity
using Titan.Constants: A_RAD, R_SUN
using Titan.PrimordialNet: I_H2
using Titan.StellarDiagnostics: surfaces

function project(st, r)
    @assert first(r)==first(st.r)==0 && last(r)==last(st.r) && all(>(0),diff(r))
    n = length(r)-1
    volume = zeros(n)
    mass = zeros(n)
    heat = zeros(n)
    molecular = zeros(n)
    energy = zeros(n)
    j = 1
    for k in 1:st.nz
        while r[j] < st.r[k+1]
            lo,hi = max(r[j],st.r[k]),min(r[j+1],st.r[k+1])
            dv = (hi-lo)*(hi^2+hi*lo+lo^2) # 4π/3 cancels
            dm = dv*st.rho[k]
            volume[j] += dv
            mass[j] += dm
            molecular[j] += dm*st.x_chem[I_H2,k]
            heat[j] += dm*st.T[k]
            energy[j] += dv*sum(@view st.E[:,k])
            r[j+1] >= st.r[k+1] && break
            j += 1
        end
        r[j+1] == st.r[k+1] && (j += 1)
    end
    @assert all(>(0),volume)
    ref = diff(st.r.^3).*st.rho
    @assert isapprox(sum(mass),sum(ref);rtol=1e-12)
    @assert isapprox(sum(molecular),sum(ref.*st.x_chem[I_H2,:]);rtol=1e-12)
    rho,T = mass./volume,heat./mass
    return rho,T,max.(energy./volume,A_RAD.*T.^4,1e-30),molecular./mass
end

# Optimistic geometric bound. Keep the original four core shells and the
# twelve shells surrounding the known shock. Space other faces logarithmically.
function fitted(r, j, n)
    a,b = j-6,j+6
    @assert 5 < a < b < length(r)
    free = n-4-(b-a)
    inner,outer = log(r[a]/r[5]),log(r[end]/r[b])
    ni = round(Int,free*inner/(inner+outer))
    between(x,y,count) = exp.(range(log(x),log(y);length=count+1)[2:end-1])
    vcat(r[1:5],between(r[5],r[a],ni),r[a:b],between(r[b],r[end],free-ni),r[end])
end

# Best-case nested redistribution with direct access to the resolved profile.
# Split the interval with the largest temperature ratio, H2 fraction range
# or contribution to the total absolute molecular column error.
function targeted(st,j,n)
    r = st.r
    x = @view st.x_chem[I_H2,:]
    col = diff(r).*st.rho.*x
    total = sum(col)
    mol = diff(r.^3).*st.rho.*x
    function cost(a,b)
        b == a+1 && return 0.
        idx = a:b-1
        predicted = sum(@view mol[idx])*(r[b]-r[a])/(r[b]^3-r[a]^3)
        tmin,tmax = extrema(@view st.T[idx])
        xmin,xmax = extrema(@view x[idx])
        max(log(tmax/tmin),xmax-xmin,abs(predicted-sum(@view col[idx]))/total)
    end
    faces = vcat(1:5,j-6:j+6,length(r))
    while length(faces)<n+1
        q = argmax([cost(a,b) for (a,b) in zip(faces,faces[2:end])])
        a,b = faces[q],faces[q+1]
        split = argmin(k->max(cost(a,k),cost(k,b)),a+1:b-1)
        insert!(faces,q+1,split)
    end
    return r[faces]
end

function measure(io, step, label, st, r, j)
    rho,T,_,x = project(st,r)
    shock = st.r[j]
    face = argmin(abs.(r.-shock))
    gap = abs(r[face]/shock-1)
    # Fractional shell count in the two original shells bordering the shock.
    count = sum(max(0.,min(hi,st.r[j+1])-max(lo,st.r[j-1]))/(hi-lo)
                for (lo,hi) in zip(r[1:end-1],r[2:end]))
    column = sum(diff(r).*rho.*x)
    original = sum(diff(st.r).*st.rho.*st.x_chem[I_H2,:])
    # Sample the projected shell mean at each original volume midpoint.
    mids = cbrt.((st.r[1:end-1].^3 .+ st.r[2:end].^3)./2)
    idx = searchsortedlast.(Ref(r),mids)
    terr = maximum(abs.(T[idx]./st.T.-1))
    xerr = maximum(abs.(x[idx].-st.x_chem[I_H2,:]))
    println(io,join((step,label,length(r)-1,shock/R_SUN,r[2]/R_SUN,gap,count,column/original-1,terr,xerr),','))
end

function track(root,small,out)
    load(dir,i) = load_checkpoint(joinpath(dir,"ck","ck_"*lpad(string(i),9,'0')*".h5"))
    fixed = load(small,0)[1].r
    moving = copy(fixed)
    pinned = copy(fixed)
    open(out,"w") do io
        println(io,"step,grid,n,shock_rsun,first_face_rsun,nearest_face_fraction,shells_across_two,column_fraction,max_relative_T,max_absolute_xH2")
        for i in 681:2631
            st,cfg = load(root,i)
            if i in (954,1092,1287,1725,2123,2631)
                rs = surfaces(st,cfg).R_accretion_shock
                @assert isfinite(rs)
                j = argmin(abs.(st.r./R_SUN.-rs))
                for (label,r) in (("reference",st.r),("fixed",fixed),("adaptive",moving),
                                  ("pinned",pinned),("fitted60",fitted(st.r,j,60)),("fitted100",fitted(st.r,j,100)),
                                  ("target60",targeted(st,j,60)),("target100",targeted(st,j,100)))
                    measure(io,i,label,st,r,j)
                end
                flush(io)
            end
            rho,T,E,_ = project(st,moving)
            # dt cancels against the inverse relaxation time in the existing monitor.
            moving .+= adaptive_grid_velocity(moving,rho,T,E,1.)
            rho,T,E,_ = project(st,pinned)
            pinned[5:end] .+= adaptive_grid_velocity(pinned[5:end],rho[5:end],T[5:end],E[5:end],1.)
        end
    end
end

include(joinpath(dirname(Base.active_project()),"scripts","h2_inputs.jl"))
H2Inputs.load(ARGS[1])
track(ARGS[2:end]...)
