import Titan

# Each standalone process has an empty opacity registry. The active
# solver can predate CIA or the shared prepare() helper. Never attach
# newer tables to an old solver that did not request them.
uses_cia(cfg) = hasproperty(cfg.microphysics,:cia_tables_sha256) &&
                !isempty(cfg.microphysics.cia_tables_sha256)
replay_tables(path,run::AbstractString) = replay_tables(path,Titan.load_config(joinpath(run,"config.toml")))

# The historical reader only prepares the transfer subset. Use the
# solver's own verified reader for the full thermodynamic spectrum.
if isdefined(Titan.FreeEnergyEOS,:eos_parameters)
    include(joinpath(pkgdir(Titan),"scripts","h2_inputs.jl"))
end

function replay_tables(path,cfg)
    m = cfg.microphysics
    reader = hasproperty(m,:h2_spectrum) && m.h2_spectrum === :racppk ?
        H2Inputs : Experiment.H2Inputs
    tables = reader.load(path)
    tables.source_sha256 == m.h2_tables_sha256 || error("Line table manifest mismatch")
    if uses_cia(cfg)
        Experiment.CIAInputs.register(path,cfg,tables)
    end
    tables
end

# These endpoint diagnostics also support older checkpoints that did
# not use CIA. Require the original tables only when the run needs them.
function shell_replay_args(args)
    length(args) in (6,7) || error("Expected [TABLES] RUN MANIFEST NEW_OUT FIRST LAST INNER_ZONE")
    root,pin,out,first,last,k = args[end-5:end]
    interval = parse.(Int,(first,last,k))
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    if length(args)==7
        replay_tables(args[1],cfg)
    elseif uses_cia(cfg)
        error("This run uses collision-induced absorption. Pass TABLES before RUN.")
    end
    (root,pin,out,interval...)
end
