# Recompute diagnostic frames from a snapshot of available checkpoints.
# julia --project=. scripts/export_checkpoints.jl RUN NEW_DIRECTORY [--legacy-abn02 | --h2-tables ROOT] [--steps 0,17]
using Titan, Titan.IO, Titan.ExplorerFrame
include("experiment.jl")
using Titan.Trbdf2: H2Coupling

function select_steps!(files,step,selection)
    isnothing(selection) && return files
    requested = parse.(Int,split(selection,','))
    all(>=(0),requested) && allunique(requested) ||
        throw(ArgumentError("Choose distinct nonnegative checkpoint steps"))
    steps = Set(requested)
    filter!(file -> step(file) in steps,files)
    step.(files) == sort(requested) || error("Missing or duplicate requested checkpoints")
    files
end

function main(args)
    selection = nothing
    if length(args)>=4 && args[end-1]=="--steps"
        selection = last(args)
        args = args[1:end-2]
    end
    legacy = length(args) == 3 && last(args) == "--legacy-abn02"
    coupled = length(args) == 4 && args[3] == "--h2-tables"
    length(args) == 2 || legacy || coupled ||
        error("Expected RUN NEW_DIRECTORY [--legacy-abn02 | --h2-tables ROOT] [--steps 0,17]")
    lines = nothing
    rundir,outdir = args[1:2]
    ckdir = joinpath(rundir,"ck")
    files = filter(f -> occursin(r"^ck_\d+\.h5$",basename(f)), readdir(ckdir;join=true))
    step(f) = parse(Int,basename(f)[4:end-3])
    sort!(files;by=step)
    isempty(files) && error("No checkpoints in $ckdir")
    managed = isfile(joinpath(rundir,"boundary.toml"))
    if managed
        legacy && error("Use the recorded boundary for this run")
        prob = Experiment.restore(rundir)
        root = coupled ? args[4] : nothing
        tables = coupled ? Experiment.H2Inputs.load(root) : nothing
        coupled && (lines = H2Coupling(tables,prob.st.nz))
        Titan.Trbdf2.check_h2_mode(prob.st,prob.cfg,lines)
        Experiment.CIAInputs.prepare(root,prob.cfg,tables)
        # Never include an unpublished or orphaned checkpoint ahead of latest.toml.
        filter!(f -> step(f) <= prob.st.step,files)
        bc_for = (_,_) -> prob.bc
    elseif legacy && !isfile(joinpath(rundir,"provenance.json"))
        @warn "Assuming historical ABN02 production boundaries for this legacy export"
        bcs = Dict{Int,Any}()
        bc_for = (st,cfg) -> get!(bcs,st.nz) do
            Titan.ABN02.production(:abn02; nz=st.nz).bc
        end
    else
        error("Missing boundary.toml. Only use --legacy-abn02 for confirmed historical ABN02 production data.")
    end
    select_steps!(files,step,selection)
    function checked_load(file)
        st,cfg = load_checkpoint(file)
        step(file) == st.step || error("Checkpoint step does not match filename")
        managed && cfg != prob.cfg && error("Inconsistent checkpoint configuration")
        Experiment.check_layout(st,cfg)
        st,cfg
    end
    nok,nskip = export_checkpoint_dir(files,outdir,bc_for;load=checked_load,lines)
    println("frames=$nok skipped=$nskip")
    nskip == 0 && nok > 0 || error("Incomplete export")
end
main(ARGS)
