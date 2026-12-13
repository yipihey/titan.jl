# Compare both momentum weights and both mass derivatives on the
# archived, unsmoothed flow. No time integration or state repair.
include("balance.jl")
using Titan.Gravity: shell_face, shell_outer_energy, add_gravity_work!

function shell_terms(st,bc)
    (;r,u,m,n,V,dm,M,F) = transport_inputs(st,bc)
    h = bc.ext_halo
    adv,W = zeros(n-1),zeros(n-1)
    for j in 2:n
        g,q = shell_face(r,m,dm,j,h)
        adv[j-1] = F[j]*q
        W[j-1] = -M[j]*u[j]*g
    end
    boundary = -F[end]*shell_outer_energy(r[n],r[n+1],m[n],dm[n],h)
    (;r,n,V,dm,F,adv,boundary,W)
end

function check_ledger(st,cfg,bc,t)
    d = Titan.Config.config_to_dict(cfg)
    d["hydro"]["gravity_weight"] = "shell"
    d["hydro"]["compatible_gravity_work"] = true
    cfg = Titan.Config.config_from_dict(d)
    # Repeat the symmetric finite transfer and tolerance of balance.jl.
    function energy(dt)
        y = copy(st)
        y.rho .-= dt .* diff(t.F) ./ t.V
        y.m .-= dt .* t.F
        @assert minimum(y.rho)>0
        energy_snapshot(y,cfg;ext_halo=bc.ext_halo).E_grav
    end
    dt = 1.0e5
    slope = (energy(dt)-energy(-dt))/(2dt)
    exact = sum(t.adv)+t.boundary
    @show slope exact slope/exact-1
    @assert isapprox(slope,exact;rtol=1e-6)

    L = EqLayout(cfg)
    R = zeros(L.neqn*(st.nz+1))
    add_gravity_work!(R,L,st.r,st.m,st.u,t.dm,t.F,bc.ext_halo,:shell)
    gap = t.adv .+ t.W
    # Compare sums taken before and after splitting each interior face
    # over its adjacent rows. Bound accumulation on the gross scale.
    power = sum(R[L.it:L.neqn:st.nz*L.neqn])
    @show power sum(gap)
    @assert abs(power-sum(gap)) <= (st.nz+4)*eps()*sum(abs,gap)
end

function compare_shell(out,table)
    (ispath(out) || ispath(table)) && error("Choose fresh paths")
    (;st,cfg,bc) = Experiment.reference("massive",-1.0)
    @assert st.step == 6400
    t = shell_terms(st,bc)
    check_ledger(st,cfg,bc,t)
    for j in 2:t.n
        Experiment.append_row(out,(;face=j,r_rsun=t.r[j]/R_SUN,flux_g_s=t.F[j],
            potential_rate=t.adv[j-1],gravity_power=t.W[j-1],gap_erg_s=t.adv[j-1]+t.W[j-1]))
    end
    for linear in (false,true), factor in (1,2,4,8,16)
        sample = factor == 1 ? st : subdivide(st,factor,linear)
        node = terms(sample,bc)
        shell = shell_terms(sample,bc)
        @assert node.F == shell.F
        for (weight,a,b) in ((:node,node,node),(:force_only,node,shell),(:shell,shell,shell))
            gap = a.adv .+ b.W
            force = sum(b.W)
            Experiment.append_row(table,(;reconstruction=linear ? :linear_volume : :constant,
                nz=sample.nz,weight,transport=sum(a.adv),boundary=a.boundary,force,
                correction=-sum(gap),gross_correction=sum(abs,gap),fraction=sum(gap)/force))
        end
    end
end

compare_shell(ARGS...)
