# Each standalone process has an empty opacity registry. The active
# solver can predate CIA or the shared prepare() helper. Never attach
# newer tables to an old solver that did not request them.
uses_cia(cfg) = hasproperty(cfg.microphysics,:cia_tables_sha256) &&
                !isempty(cfg.microphysics.cia_tables_sha256)
replay_tables(path,run::AbstractString) = replay_tables(path,Titan.load_config(joinpath(run,"config.toml")))

function replay_tables(path,cfg)
    tables = Experiment.H2Inputs.load(path)
    m = cfg.microphysics
    tables.source_sha256 == m.h2_tables_sha256 || error("Line table manifest mismatch")
    if uses_cia(cfg)
        Experiment.CIAInputs.register(path,cfg,tables)
    end
    tables
end
