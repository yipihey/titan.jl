# Hold the actual cloud and speed fixed. Separate buoyant driving from
# photon losses and separate parcel physics from the ambient gradient.
include("cloud_shell.jl")
using Titan.Constants: C_LIGHT
using Titan.PrimordialNet: I_H2

parcel_modes(dyn) = ((:full,p->p.full),(:lte_frozen,p->lresp_frozen(p.d)),
                     (:gas,p->p.gas),(:gas_dyn,p->lresp(p.d,dyn;include_rad=false)),
                     (:gas_frozen,p->lresp_frozen(p.d;include_rad=false)))

# Linear response of the power through face k to a heat increment in
# each of its two shells. Density, chemistry, radiation and speed are
# fixed, while the residual reevaluates the EOS and parcel response.
function face_derivative(st,cfg,bc,L,k,dyn,h)
    area = face_area(st.r[k+1],true)
    par = _tdc_par(cfg)
    function sample(i,f)
        s = copy(st)
        s.T[i] *= f
        (;old,w) = gas_endpoint(s,cfg,bc,L,k+1)
        x,y = [parcel(w,j,cfg,bc.ext_halo,s.ngroups,s.nspecies) for j in k:k+1]
        function flux(select)
            face_response(w,k,select(x),select(y),cfg,bc.ext_halo,par).flux
        end
        values = [flux(select) for (_,select) in parcel_modes(dyn)]
        values[1]==w.F_conv[k+1] || error("Perturbed flux mismatch")
        (;values,e=old.e_int[i],dm=old.dm[i])
    end
    function column(i)
        lo,hi = sample(i,1-h),sample(i,1+h)
        hi.dm==lo.dm && hi.e>lo.e || error("Invalid thermal perturbation")
        (hi.values .- lo.values) .* (area/(hi.dm*(hi.e-lo.e)))
    end
    donor,receiver = column(k),column(k+1)
    [(;step=st.step,h,mode,donor=a,receiver=b,rate=b-a)
     for ((mode,_),a,b) in zip(parcel_modes(dyn),donor,receiver)]
end

function drivers(root,manifest,out,last,k; first=1)
    steps = first:last
    verify_cloud_inputs(root,manifest,steps)
    latest,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(latest,cfg)
    par = _tdc_par(cfg)
    mkdir(out)
    for step in steps
        st,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        st.step==step && c==cfg && st.r==latest.r || error("Invalid endpoint")
        (;w,sink) = gas_endpoint(st,cfg,bc,L,k+1)
        z = contrast_row(st,cfg,bc,w,k)
        x,y = [parcel(w,i,cfg,bc.ext_halo,st.ngroups,st.nspecies) for i in k:k+1]
        dr = w.rcθ[k+1]-w.rcθ[k]
        dyn = sqrt(z.g/z.r_cm)
        for (i,p) in zip(k:k+1,(x,y))
            # Unlike turnover near rest, the dynamical frequency stays
            # finite. This is a frequency comparison on the same Jacobian.
            gas = isobaric_response(p.d,p.ω;radiation=false)
            d = isobaric_response(p.d,dyn;radiation=false)
            frozen = lresp_frozen(p.d;include_rad=false)
            x2 = st.x_chem[I_H2,i]
            dx = sink[:dxH2_dt][i]
            row = (;step,zone=i,omega=p.ω,dyn,x2,dx,cp=gas.cp,
                   cp_h2=gas.species_cp[I_H2],cp_species=sum(gas.species_cp),
                   cp_frozen=frozen.cp,cp_dyn=d.cp,amp=gas.amplitude[I_H2],
                   amp_dyn=d.amplitude[I_H2],backward=max(gas.backward,d.backward))
            all(isfinite,values(row)) || error("Nonfinite chemical response")
            Experiment.append_row(joinpath(out,"chemistry.csv"),row)
        end
        for (mode,select) in parcel_modes(dyn)
            a,b = select(x),select(y)
            for background in (:evolved,:material)
                pl,pr = background==:material ? (w.pθ[k],w.pθ[k+1]) : (w.Pambient_z[k],w.Pambient_z[k+1])
                face = face_response(w,k,a,b,cfg,bc.ext_halo,par;ambient=(pl,pr))
                isfinite(face.flux) || error("Undefined flux $mode $step")
                if mode==:full && background==:evolved
                    face.flux==z.flux || error("Inconsistent endpoint")
                end
                gamma,delta,cp = (a.gam1+b.gam1)/2,(a.del+b.del)/2,(a.cp+b.cp)/2
                scale = (pl+pr)/(2*z.rho*z.g)
                ell = cfg.convection.alpha_mlt*scale*z.r_cm/(scale+z.r_cm)
                opacity = (w.kap_z[k]+w.kap_z[k+1])/2
                A = log(w.dθ[k+1]/w.dθ[k])-log(pr/pl)/gamma
                drive = z.rho*z.T*(cp/delta)*z.speed*ell/(2dr)*A
                tau = opacity*z.rho*ell
                loss = 8*A_RAD*C_LIGHT*z.T^4*opacity*z.rho*z.speed^2/(z.g*delta*(1+tau^2/3))
                row = (;step,mode,background,dr,ell,A,gamma,delta,cp,tau,
                       drive,loss,face.flux,face.local_acc)
                Experiment.append_row(joinpath(out,"transfer.csv"),row)
            end
        end
        # The residual workspace is shared. Perturb only after saving
        # all unperturbed observables. Halve the thermal probe to check it.
        for h in (2.0^-12,2.0^-13),row in face_derivative(st,cfg,bc,L,k,dyn,h)
            Experiment.append_row(joinpath(out,"feedback.csv"),row)
        end
    end
    verify_cloud_inputs(root,manifest,steps)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    drivers(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
end
