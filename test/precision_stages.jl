include("replay_molecular_ions.jl")
include("../scripts/replay_tables.jl")
include("../scripts/verified_cloud.jl")
include("ion_spectra.jl")
using LinearAlgebra: BLAS
using StaticArrays
for file in ("molecular_inventory","hydrogen_inventory","primordial_cell","ion_material",
             "primordial_trbdf2","reacting_flow","ion_exchange","ion_radiation","ion_transport","ion_stages")
    include(joinpath(pkgdir(Titan),"scripts",file*".jl"))
end
import .IonTransport as RT
import .IonStages as Stages
import .PrimordialCell as Cell
import .PrimordialTR as TR

function initial(st,cfg,par)
    rad=cfg.radiation
    pt=Net.get_photo_table(6,rad.edges_ev)
    ot=Titan.MultigroupOpacity.get_opacity_table(6,rad.edges_ev,cfg.microphysics.cia_tables_sha256)
    cells=[inputs(st,cfg,pt,k,0.) for k in 1:st.nz]
    mesh=RT.geometry(st.r,cells,ot,rad)
    zero_ions=(nHm=0.,nH2p=0.)
    z=[TR.inventory(x.d,zero_ions) for x in cells]
    cols=ReactingFlow.columns([(;z=v) for v in z],mesh.width)
    gas=map(eachindex(cells)) do k
        x=cells[k]
        (;rho,T,d,E)=x
        nn=last(_chem_comp_from_nuc(Float64,rho,cfg,view(st.Y_nuc,:,k)))
        totals=SVector(d.nH_tot,d.nD_tot,d.nHe_tot,nn)/rho
        eq=Net.equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne;par)
        cr=Cell.atomic_state(T,d,E,pt,cols[k][1:3],mesh.width[k],eq;par)
        g=Cell.gas(rho,T,d,zero_ions,nn,Cell.atomic_energy(cr),Cell.atomic_pressure(cr);
                   neutral_reference=true,par)
        (;rho,T,g...,z=z[k],totals)
    end
    old=(;gas,E=copy(st.E),F=copy(st.F),ir_lo=collect(st.ir_lo))
    mesh,old
end

# Keep all initial energies, face fluxes, and species fixed. Rescale only
# the incident intensity entering the stationary angular and flux closure.
# This discontinuous boundary perturbation is a sensitivity test.
function probe(out,m,old,mat,span)
    path=joinpath(out,"probe.csv")
    saved=deepcopy(old)
    for (dt,factor) in ((span,1.),(span,0.),(span,2.),(1.,1.),(1.e-10,1.),(1.e-14,1.))
        mesh=merge(m,(bath=factor.*m.bath,))
        a=Stages.attempt(mesh,old,dt,mat)
        @assert old==saved
        f=a.failure
        mid=a.tr.state
        be=Stages.backward(mesh,old,dt,mat)
        @assert old==saved
        result=isnothing(f) ? a.bdf : be
        @assert max(a.tr.t.score,be.t.score,result.t.score)<=mat.tol
        Experiment.append_row(path,(;dt,factor,
            shell=isnothing(f) ? 0 : f.shell,field=isnothing(f) ? :none : f.field,
            first=isnothing(f) ? 0. : f.value,
            old_ne=old.gas[21].z[2],mid_ne=mid.gas[21].z[2],internal_ne=a.internal.gas[21].z[2],
            be_ne=be.state.gas[21].z[2],end_ne=result.state.gas[21].z[2],
            mid_F=mid.F[1,end],be_F=be.state.F[1,end],be_T=be.state.gas[1].T,
            tr_iter=a.tr.iter,be_iter=be.iter,bdf_iter=isnothing(f) ? a.bdf.iter : 0))
    end
end
