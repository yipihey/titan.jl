include(abspath("scripts/graded_line_interval.jl"))
using Titan.StellarDiagnostics: surfaces
using Titan.Residuals: eval_eos

function structure(st,cfg)
    s = surfaces(st,cfg)
    @assert s.has_protostar && s.M_surface > 0.2 && isfinite(s.R_accretion_shock)
    # Truncate the last intersected shell in enclosed mass, assuming
    # uniform density and specific internal energy within each cell.
    m = 0.2*M_SUN
    face = searchsortedfirst(st.m,m)
    @assert st.m[1]==0 && st.r[1]==0 && 1 < face <= s.j_surface
    k = face-1
    f = (m-st.m[k])/(st.m[face]-st.m[k])
    radius = cbrt(st.r[k]^3 + f*(st.r[face]^3-st.r[k]^3))/R_SUN
    gas = 0.0
    for i in 1:k
        dm = min(m,st.m[i+1])-st.m[i]
        @assert dm>0
        _,e,_ = eval_eos(st.rho[i],st.T[i],cfg;
                         x_chem=view(st.x_chem,:,i),Y_nuc=view(st.Y_nuc,:,i))
        gas += dm*e
    end
    (;s.M_surface,s.R_surface,s.R_accretion_shock,s.M_enclosed_shock,s.Mdot_surface,
      radius_02=radius,gas_02=gas,rho_c=st.rho[1],T_c=st.T[1])
end

function sample(lit,root,out,dest)
    replay_tables(lit,root)
    @assert !isfile(dest)
    for line in Iterators.drop(eachline(joinpath(out,"results","curves.csv")),1)
        label,step = split(line,',')[1:2]
        i = parse(Int,step)
        path = i==5200 || (label=="reference" && i<5500) ?
               joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) :
               joinpath(out,label,"step-$i.h5")
        @assert Experiment.digest(path) in split(line,',')
        st,cfg = load_checkpoint(path)
        @assert st.step==i && st.nz==209
        data = structure(st,cfg)
        @assert all(isfinite,values(data))
        Experiment.append_row(dest,(;label,step=i,st.time,st.time_lo,data...))
    end
end
sample(ARGS...)
