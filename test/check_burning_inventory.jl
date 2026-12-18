# Independent fixed-grid inventory of the accepted deuterium-burning steps.
# Always evaluate the ordinary EOS even on the shifted trial states.
using Titan, LinearAlgebra
using Titan.EnergyLedger: check_trbdf2_energy
using Titan.MeshMotion: zone_volume, face_area, vanleer_face
using Titan.Trbdf2: GAMMA, C2, B_BDF
using Titan.NucNet: network_rates!, Q_DP, Q_PP, ENU_PP
using Titan.Constants: MEV_ERG, N_AVOG, G_NEWTON
using Titan.Gravity: halo_mass, halo_potential, grav_accel, outer_specific_energy
using Titan.EnergyLedger: _energy_components
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("burning_fixture.jl")
include("balanced_faces.jl")

# Trace radiation error weights on the same accepted states twice.
# The only change between calls is a constant added to specific energy.
using Titan.FreeEnergyEOS: E0_H
using Titan.Constants: M_H
function controller_probe()
    file = joinpath(pkgdir(Titan),"src/solver/ErrorControl.jl")
    @assert Experiment.digest(file)=="bedefb4152c51647b76c2739b2e91a11be1f28a67743d8b10f8d54f33be0742b"
    code = read(file,String)
    anchor = "emax = max(emax, e_E)"
    thermal = "emax = max(emax, e_rho, e_T)"
    for key in ("function estimate_error(","ρk * eint_z[k]",anchor,thermal)
        @assert count(key,code)==1
    end
    trace = """
    if peak===nothing || e_E>peak.value
        peak = (;k,g,value=e_E,w_rad,wc,egas_th,f_therm)
    end
    """
    code = replace(code,"function estimate_error("=>"function burn_error(offset,temperatures,",
                   "emax = 0.0"=>"emax = 0.0; peak = nothing",
                   "ρk * eint_z[k]"=>"ρk * (eint_z[k]+offset)",
                   thermal=>"isnothing(temperatures) || push!(temperatures,(;k,wc,e_T,raw=e_T/wc))\n        "*thermal,
                   anchor=>trace*anchor,"return emax"=>"return emax,peak")
    Base.include_string(Titan.Trbdf2,code,file)
end

function tally(st,k)
    V = zone_volume(st.r[k],st.r[k+1],true)
    m = BigFloat(st.rho[k])*V
    [m; m.*view(st.Y_nuc,:,k)]
end

function sources(a,b,bc,dt,theta,mode)
    # Mixing and interior advection telescope. Integrate external mass
    # and isotope fluxes and compare with the two endpoint inventories.
    @assert a.r==b.r && bc.outer_kind==:inflow
    avg(x,y) = theta*y+(1-theta)*x
    u = avg(a.u[end],b.u[end])
    @assert u<0
    inflow = -face_area(b.r[end],true)*u*bc.rho_outer
    Y_in = isnothing(bc.Y_outer) ? avg.(a.Y_nuc[:,end],b.Y_nuc[:,end]) : bc.Y_outer
    faces = (BigFloat(dt)*inflow).*[1.;Y_in]
    changes = zeros(BigFloat,b.nnuc)
    power = zeros(9,b.nz)
    work = zeros(b.nz-1)
    masses = zeros(b.nz)
    dy,process = zeros(b.nnuc),zeros(9)
    for k in 1:b.nz
        rho = avg(a.rho[k],b.rho[k])
        T = avg(a.T[k],b.T[k])
        Y = avg.(a.Y_nuc[:,k],b.Y_nuc[:,k])
        network_rates!(dy,rho,T,Y;proc_out=process)
        V = zone_volume(b.r[k],b.r[k+1],true)
        mass = avg(a.rho[k]*V,b.rho[k]*V)
        masses[k] = mass
        if k>1
            M = (mass+masses[k-1])/2
            m = avg(a.m[k],b.m[k])+halo_mass(bc.ext_halo,b.r[k])
            g = grav_accel(b.r[k],m,0.,0.,0.,:newtonian,true)
            work[k-1] = -dt*M*avg(a.u[k],b.u[k])*g
        end
        changes .+= BigFloat(dt)*mass.*dy
        power[:,k] .= mass.*process
    end
    # Differentiate the full nodal energy with respect to each shell
    # mass. Include changes in all the exterior enclosed masses.
    r = b.r
    M = ([0.;masses].+[masses;0.])./2
    coeff = [j==1 ? 0. : -G_NEWTON/r[j] for j in eachindex(r)]
    phi = coeff.*avg.(a.m,b.m) .+ halo_potential.(Ref(bc.ext_halo),r)
    grad = [(phi[k]+phi[k+1])/2 + sum(M[j]*coeff[j] for j in k+1:length(r)) for k in 1:b.nz]
    centres = (r[1:end-1].+r[2:end])./2
    density = avg.(a.rho,b.rho)
    D = avg.(a.Y_nuc[2,:],b.Y_nuc[2,:])
    density_face = mode=="allfaces" ? graded_face : vanleer_face
    isotope_face = mode in ("bounded","allfaces") ? graded_face : vanleer_face
    joint = (mode in JOINT_TRIALS || mode in TYPED_BURNING_TRIALS) ?
        balanced_faces!(similar(b.Y_nuc),avg.(a.Y_nuc,b.Y_nuc),r,centres,avg.(a.u,b.u),b.nz) : nothing
    advected = Float64[]
    violation = zeros(b.nz-1)
    negative = similar(violation)
    transport = similar(work)
    for j in 2:b.nz
        v = avg(a.u[j],b.u[j])
        flux = face_area(r[j],true)*v*density_face(density,r,centres,v,j,b.nz)
        value = isnothing(joint) ? isotope_face(D,r,centres,v,j,b.nz) : joint[2,j]
        lo,hi = minmax(D[j-1],D[j])
        push!(advected,value)
        violation[j-1] = max(lo-value,value-hi,0.)
        negative[j-1] = abs(dt*flux)*max(-value,0.)
        transport[j-1] = dt*flux*(grad[j]-grad[j-1])
    end
    (;faces,changes,energy=dt.*power,work,transport,boundary=-dt*inflow*grad[end],
      negative,violation,advected)
end

function quadratic(a,b)
    result = 0.
    for k in 1:b.nz
        dm = (b.rho[k]-a.rho[k])*zone_volume(b.r[k],b.r[k+1],true)
        ratio(j) = j==1 ? 0. : (b.m[j]-a.m[j])/b.r[j]
        result -= (G_NEWTON/2)*dm*(ratio(k)+ratio(k+1))
    end
    result
end

function step(row,a,mid,b,cfg,bc,faces_out,mode,species_out)
    # dt weights include the contribution of the first stage to BDF history.
    tr = sources(a,mid,bc,GAMMA*b.dt,0.5,mode)
    be = sources(mid,b,bc,C2*b.dt,1.,mode)
    combined(key) = (1+B_BDF).*getproperty(tr,key).+getproperty(be,key)
    energy = combined(:energy)
    faces = combined(:faces)
    reactions = combined(:changes)
    stored = sum(tally(b,k).-tally(a,k) for k in 1:a.nz)
    gap = stored.-faces.-[0;reactions]
    if !isnothing(species_out)
        for j in eachindex(AA)
            Experiment.append_row(species_out,(;n=Int(row.n),i=Int(row.i),j,
                name=Titan.Composition.SPECIES[j],A=Int(AA[j]),stored=Float64(stored[j+1]),
                inflow=Float64(faces[j+1]),reaction=Float64(reactions[j]),gap=Float64(gap[j+1])))
        end
    end
    # Independent count of net D destruction from channel energies,
    # with pp neutrino loss already removed in the heating diagnostic.
    dp = sum(energy[2,:])
    pp = sum(energy[1,:])
    burnt = dp/(Q_DP*MEV_ERG*N_AVOG)-pp/((Q_PP-ENU_PP)*MEV_ERG*N_AVOG)
    k = argmax(energy[2,:])
    ordinary = check_trbdf2_energy(a,mid,b,cfg,bc,b.dt)
    original_error = Titan.Trbdf2.estimate_error(a,mid,b,cfg;dt=b.dt)
    temperatures = mode in TYPED_BURNING_TRIALS ? NamedTuple[] : nothing
    raw,peak = Titan.Trbdf2.burn_error(0.,temperatures,a,mid,b,cfg;dt=b.dt)
    shift = -E0_H*cfg.microphysics.x_primordial/M_H
    shifted,alt = Titan.Trbdf2.burn_error(shift,nothing,a,mid,b,cfg;dt=b.dt)
    @assert raw==original_error
    if !isnothing(temperatures)
        @assert length(temperatures)==a.nz
        hot = argmax(t->t.raw,temperatures)
        core = temperatures[2]
        diag = (;n=Int(row.n),i=Int(row.i),dt=b.dt,limit=Titan.Trbdf2.TRBDF2_ACCEPT_LIMIT,
                original_error,hot.k,hot.raw,hot.wc,hot.e_T,T2=a.T[2],stage2=mid.T[2],
                end2=b.T[2],weight2=core.wc,weighted2=core.e_T,raw2=core.raw)
        Experiment.append_row(joinpath(dirname(faces_out),mode*"-thermal.csv"),diag)
    end
    before,after = (_energy_components(s,cfg,bc.ext_halo) for s in (a,b))
    dU = Float64(after.E_grav-before.E_grav)
    work_faces = combined(:work)
    transport_faces = combined(:transport)
    negative = combined(:negative)
    work,boundary = sum(work_faces),combined(:boundary)
    transport = sum(transport_faces)
    temporal = B_BDF*quadratic(a,b)-(1+B_BDF)*quadratic(mid,b)
    potential_gap = dU-transport+boundary-temporal
    for j in 2:b.nz
        face = (;n=Int(row.n),i=Int(row.i),j,r_cm=b.r[j],work=work_faces[j-1],
                transport=transport_faces[j-1],dp_inner=energy[2,j-1],dp_outer=energy[2,j],
                D_tr=tr.advected[j-1],D_bdf=be.advected[j-1],negative=negative[j-1],
                outside=max(tr.violation[j-1],be.violation[j-1]))
        Experiment.append_row(faces_out,face)
    end
    uncancelled = work+dU
    @assert row.src_net==ordinary.src_net && b.T[1]==row.T && b.rho[1]==row.rho
    @assert b.Y_nuc[1,1]-a.Y_nuc[1,1]==row.dYp && b.Y_nuc[2,1]-a.Y_nuc[2,1]==row.dYd
    (;n=Int(row.n),i=Int(row.i),dt=b.dt,dp,pp,nuclear=sum(energy),row.src_net,
      k,dp_peak=energy[2,k],T_K=b.T[k],centre_K=b.T[1],D_c=b.Y_nuc[2,1],Y3_c=b.Y_nuc[3,1],
      max_dY=maximum(abs,b.Y_nuc-a.Y_nuc),mass_in=Float64(faces[1]),mass_gap=Float64(gap[1]),
      D_in=Float64(faces[3]),D_stored=Float64(stored[3]),D_reactions=Float64(reactions[2]),
      D_destroyed=burnt,D_gap=Float64(gap[3]),He3_gap=Float64(gap[4]),H_gap=Float64(gap[2]),
      row.imbalance,ordinary_imbalance=ordinary.imbalance,original_error,shifted,
      shell=peak.k,group=peak.g,rad_error=peak.value,weight=peak.w_rad,core=peak.wc,
      shifted_shell=alt.k,shifted_group=alt.g,shifted_rad=alt.value,shifted_weight=alt.w_rad,
      dU,work,boundary,transport,temporal,potential_gap,
      uncancelled,remaining=cfg.hydro.compatible_gravity_work ? ordinary.imbalance : ordinary.imbalance-uncancelled)
end

function audit(label,root,out,species)
    first_grid = minimum(parse.(Int,filter(s->isdir(joinpath(root,s)),readdir(root))))
    _,trial = Titan.load_checkpoint(joinpath(root,string(first_grid),"end-1.h5"))
    (;st,cfg,bc) = fixture(label,trial.hydro.compatible_gravity_work;
                          joint=basename(root) in TYPED_BURNING_TRIALS)
    @assert st.nh2lev==0 && cfg.mesh.mode==:eulerian && cfg.microphysics.include_nucnet
    function load(file)
        b,c = Titan.load_checkpoint(file)
        @assert c==cfg && all(isfinite,b.Y_nuc) && minimum(b.Y_nuc)>=0
        b
    end
    header,data... = readlines(joinpath(root,"energy.csv"))
    fields = Tuple(Symbol.(split(header,',')))
    faces_out = first(splitext(out))*"-faces.csv"
    species_out = species ? first(splitext(out))*"-species.csv" : nothing
    @assert !species || !ispath(species_out)
    @assert !isempty(data) && !ispath(out) && !ispath(faces_out)
    for entry in data
        row = NamedTuple{fields}(Tuple(parse.(Float64,split(entry,','))))
        n,i = Int(row.n),Int(row.i)
        dir = joinpath(root,string(n))
        a = i==1 ? st : load(joinpath(dir,"end-$(i-1).h5"))
        b = load(joinpath(dir,"end-$i.h5"))
        mid = load(joinpath(dir,"tr-$i.h5"))
        @assert b.step==a.step+1==st.step+i
        @assert (b.time,b.time_lo)==Titan.State.clock_after(a.time,a.time_lo,b.dt)
        result = step(row,a,mid,b,cfg,bc,faces_out,basename(root),species_out)
        Experiment.append_row(out,result)
        println(result)
    end
end

species = first(ARGS)=="--species"
species && popfirst!(ARGS)
@assert Threads.nthreads()==BLAS.get_num_threads()==1 && length(ARGS)>=3
controller_probe()
label,root = ARGS[1:2]
for mode in ARGS[3:end]
    Base.invokelatest(audit,label,joinpath(root,mode),joinpath(root,mode*".csv"),species)
end
