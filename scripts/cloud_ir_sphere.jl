# Offline stationary transfer through the original group 1 source and
# extinction at a checkpoint. No closure factor or evolved flux is imposed.
include("cloud_ray.jl")
include("replay_tables.jl")

function chord_pair(r, extinction, source, bath, k, μ)
    # Start on the near outer boundary. Stop once on each side of
    # the turning point, at the same shell midpoint radius. Use 4πI/c.
    radius = (r[k]+r[k+1])/2
    b = radius*sqrt((1-μ)*(1+μ))
    z(x) = sqrt((x-b)*(x+b))
    traverse(I,i,ds) = ray_segment(I,source[i],extinction[i]*ds).outgoing
    I = bath
    for i in length(source):-1:k+1
        I = traverse(I,i,z(r[i+1])-z(r[i]))
    end
    near = traverse(I,k,z(r[k+1])-radius*μ)
    turn = searchsortedlast(r,b)
    if turn==k
        return near,traverse(near,k,2radius*μ)
    end
    ds = radius*μ-z(r[k])
    I = traverse(near,k,ds)
    for i in k-1:-1:turn+1
        I = traverse(I,i,z(r[i+1])-z(r[i]))
    end
    I = traverse(I,turn,2z(r[turn+1]))
    for i in turn+1:k-1
        I = traverse(I,i,z(r[i+1])-z(r[i]))
    end
    near,traverse(I,k,ds)
end

function angular(r,extinction,source,bath,k,n)
    # Integrate the constant bath analytically. For the remaining
    # intensity use midpoint samples and exact μ² bin weights.
    E = P = 0.
    for i in 1:n
        μ = (i-0.5)/n
        a,b = chord_pair(r,extinction,source,bath,k,μ)
        excess = ((a-bath)+(b-bath))/2
        E += excess/n
        P += excess*(μ^2+1/(12n^2))/n
    end
    (;energy=bath+E,pressure=bath/3+P)
end

function ir_sphere(tables,root,manifest,out,first,last)
    verify_cloud_inputs(root,manifest,first,last)
    replay_tables(tables,root)
    function observe(st,cfg,bc,w)
        bc.rad_outer==:cmb && bc.rad_inner==:reflect && st.r[1]==0 ||
            error("Need a full sphere with external CMB illumination")
        T = bc.T_rad_outer >= 0 ? bc.T_rad_outer : cfg.radiation.t_cmb
        ng = cfg.radiation.ngroups
        bath = A_RAD*T^4*planck_group_fracs!(zeros(ng),T,ng,cfg.radiation.edges_ev)[1]
        chi = st.rho .* w.chi_m[1,:]
        S = [(4π/C_LIGHT)*vef_source(w.emiss[1,k],w.kap_P[1,k],w.sig_s_m[1,k],
                   st.E[1,k],st.rho[k],st.T[k]) for k in 1:st.nz]
        all(x->0<=x<Inf,chi) && all(x->0<=x<Inf,S) || error("Invalid transfer input")
        for n in (16,64,256), k in 1:3
            m = angular(st.r,chi,S,bath,k,n)
            E = st.E[1,k]
            row = (;step=st.step,time_s=st.time,zone=k,angles=n,bath,
                    evolved=E,stress=E*w.f_edd[1,k],m.energy,m.pressure,
                    tau=sum(chi.*diff(st.r)))
            all(isfinite,values(row)) || error("Invalid angular integral")
            Experiment.append_row(joinpath(out,"ir.csv"),row)
        end
    end
    energy_history(root,out,first,last,3;observe)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected TABLES RUN PREFIX OUT FIRST LAST")
    ir_sphere(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
