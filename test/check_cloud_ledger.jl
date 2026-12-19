# Compare the step ledger to the independent 256-bit shell reduction.
# julia --project=. test/check_cloud_ledger.jl RUN PREFIX REFERENCE_CSV
include("../scripts/h2_interval.jl")
include("../scripts/verified_cloud.jl")

function audit_ledger(root, prefix, reference)
    target = rows(reference)
    n = length(target)
    verify_cloud_inputs(root,joinpath(prefix,"prefix.sha256"),0,n)
    snapshot = cloud_snapshot(root,n)
    (;cfg,bc) = snapshot
    original = rows(joinpath(prefix,"conservation.csv"),n)
    function read_state(k)
        s,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",k)))
        s.step == k && s.r == snapshot.st.r && c == cfg || error("Inconsistent step $k")
        s
    end
    a = read_state(0)
    lost = recovered = 0
    maxrelative = maxscaled = 0.
    for k in 1:n
        b = read_state(k)
        row = target[k]
        row["run"] == basename(root) && parse(Int,row["nz"]) == b.nz &&
            string(k) == row["step"] == original[k]["step"] || error("Different record at $k")
        expected = parse(Float64,row["dE_erg"])
        change,stored = Titan.EnergyLedger._energy_change(a,b,cfg,bc.ext_halo)
        # This fixture has one dominant, sign-definite stored energy.
        # Allow one spacing for rounding the increment, plus linear
        # accumulation of second-order roundoff at the stored scale.
        terms = b.nz * (b.ngroups + 4) + 2
        bound = eps(expected) + terms*eps()^2*stored
        gap = abs(change-expected)
        gap <= bound || error("Step $k: expected $expected, got $change, allowance $bound")
        maxscaled = max(maxscaled,gap/bound)
        if !iszero(expected)
            maxrelative = max(maxrelative,gap/abs(expected))
            if iszero(parse(Float64,original[k]["dE_tot"]))
                lost += 1
                recovered += !iszero(change)
            end
        end
        a = b
    end
    recovered == lost > 0 || error("Missing sub-spacing test cases")
    println((;run=basename(root),steps=n,lost,recovered,maxrelative,maxscaled))
end

# Run the same script against the old and new solver projects. Include
# the local EOS evaluation but exclude checkpoint reads and compilation.
function ledger_cost(root,prefix,step)
    k = parse(Int,step)
    verify_cloud_inputs(root,joinpath(prefix,"prefix.sha256"),k-1,k)
    a = cloud_snapshot(root,k-1)
    b = cloud_snapshot(root,k)
    snap(s) = Titan.EnergyLedger.energy_snapshot(s.st,s.cfg;ext_halo=s.bc.ext_halo)
    pair() = (snap(a),snap(b))
    before = pair()
    samples = [@timed pair() for _ in 1:21]
    all(x -> isequal(x.value,before),samples) || error("Changing snapshot")
    println((;step=k,pairs=length(samples),median_seconds=sort([x.time for x in samples])[11],
            median_bytes=sort([x.bytes for x in samples])[11]))
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    if first(ARGS) == "--cost"
        ledger_cost(ARGS[2:end]...)
    else
        audit_ledger(ARGS...)
    end
end
