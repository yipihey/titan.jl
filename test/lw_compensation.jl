# Process-local Run 104 experiment. Keep every solver check in force.
# Never include these replacements in a live solver.
function compensate_lw()
    @assert Titan.ModelAtom.COMPENSATED_LINE_GROUPS == 1:2
    # Add the stage remainder after each cache lookup and retain
    # product precision before subtraction.
    for (mod,path,method,digest,n) in (
        (Titan.Residuals,"hydro/ResidualAssembly.jl","_correct_atomic_lines!",
         "051b0994a0d74d8a4554285b327b4200132e6e5794343c6853544112e46d6dbf",1),
        (Titan.ModelAtom,"kinetics/AtomSolve.jl","_solve_atom_qss_impl",
         "3bcb8335deee4b8132317c5dd4c3a661088d82c67c3c3eb8d224a39ac0c6660e",2))
        file,body=pinned_method(joinpath(pkgdir(Titan),"src",path),method;supported=(digest,))
        @assert count("COMPENSATED_LINE_GROUPS",body)==n
        Base.include_string(mod,replace(body,"COMPENSATED_LINE_GROUPS"=>"(1:3)"),file)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    include("shock_transport_window.jl")
    lit,root,out=ARGS[1:3]
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.solver.compensated_atomic_lines && cfg.radiation.compensated_exchange
    @assert length(cfg.radiation.edges_ev)==5 && cfg.radiation.edges_ev[2]==11.2
    compensate_lw()
    observe_lines()
    Base.invokelatest(refine_window,lit,root,out,1947,1948,32,parse.(Int,ARGS[4:end]);
                      control=false,radiation_budget=true,observe_step=capture)
end
