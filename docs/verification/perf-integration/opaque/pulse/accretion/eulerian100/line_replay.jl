# Frozen transport only. Never change a checkpoint or grant a restart.
include(abspath("scripts/check_cloud_populations.jl"))
using Serialization
using Titan.Trbdf2: _transfer_inputs, _line_continuum
using Titan.H2Lines: material_field!, SpectralContinuum
using Titan.MeshMotion: zone_volume

function solve_snapshot(tables,x,χ,jν)
    ws = H2Coupling(tables,length(x.T)).ws
    material_field!(ws,tables,x.r,x.ρ,x.T,x.n...,SpectralContinuum(χ,jν);
                    u=x.u,T_cmb=x.T_cmb,tol=1e-12,opaque_core=x.opaque_core)
    (;pops=ws.pops,loss=ws.Λ_net,absorption=ws.Λ_cont,power=ws.luminosity)
end

function report(label,step,trial,saved,ref,dv)
    err = population_errors(saved,trial.pops)
    amount(q) = sum(abs,q .* dv)
    scale = amount(ref.loss)
    scale>0 || error("No line power")
    gas = amount(trial.loss-ref.loss)/scale
    absorbed = amount(trial.absorption-ref.absorption)/scale
    escape = (last(trial.power)-last(ref.power))/scale
    closure = sum(abs,(trial.loss-trial.absorption).*dv .- diff(trial.power))/scale
    println(join((step,label,err.entries,err.different,err.peak[1],Tuple(err.peak[2])...,
                  err.relative[1],err.ulps[1],scale,gas,absorbed,escape,closure),","))
    flush(stdout)
end

function run_case(root,tables,step,folder,write_reference)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    file = joinpath(root,@sprintf("ck/ck_%09d.h5",step))
    sha = Experiment.digest(file)
    s,cfg = load_checkpoint(file)
    @assert s.step==step && cfg.mesh.geometry==:spherical
    check_h2_mode(s,cfg,H2Coupling(tables,s.nz))
    L = Experiment.check_layout(s,cfg)
    snap = _line_snapshot(s,build_old_stage(s,cfg;ir_snapshot=true),cfg,bc,L,s.dt_next,1.,nothing)
    x = _transfer_inputs(snap,cfg,bc)
    spec = _line_continuum(x,tables.model.transitions)
    χ,jν = spec.χ,spec.jν
    result = solve_snapshot(tables,x,χ,jν)
    dv = [zone_volume(x.r[k],x.r[k+1],true) for k in eachindex(x.T)]
    path = joinpath(folder,"$step.bin")
    if write_reference
        @assert !ispath(path)
        serialize(path,(;sha,x,χ,jν,result))
        report("original",step,result,s.h2_pops,result,dv)
    else
        base = deserialize(path)
        @assert base.sha==sha
        ref = base.result
        report("current",step,result,s.h2_pops,ref,dv)
        @assert (x.r,x.u,x.ρ,x.T,x.n,x.T_cmb,x.opaque_core)==
                (base.x.r,base.x.u,base.x.ρ,base.x.T,base.x.n,base.x.T_cmb,base.x.opaque_core)
        frozen = solve_snapshot(tables,x,base.χ,base.jν)
        report("original_continuum",step,frozen,s.h2_pops,ref,dv)
        println(stderr,(;step,sha,background=x==base.x,extinction=χ==base.χ,emission=jν==base.jν,
                        exact_frozen=frozen==ref))
    end
end

function main_replay(mode,lit,root,out,steps...)
    @assert mode in ("reference","compare")
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    tables = replay_tables(lit,root)
    println("step,mode,count,different,max_abs,level,zone,max_rel,max_ulps,scale_erg_s,gas_l1,absorption_l1,escape_signed,closure")
    for step in steps
        run_case(root,tables,parse(Int,step),out,mode=="reference")
    end
end
main_replay(ARGS...)
