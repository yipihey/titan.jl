# Restarting the atomic line calculation

A fresh Julia process reproduced the eight saved states after restarting
the [coupled experiment](../README.md). Each of four advances records
the TR stage and the final state. Julia compared the loaded states and
configurations and `h5diff` compared every saved HDF5 object. The H₂
losses in all 101 shells at both stages, 13 timestep controller maxima
per advance, radiation budgets and Newton and GMRES counts also agreed.

The [four restarted steps](compared.csv) start from the first accepted
quarter or half step. Clocks are reconstructed from the original 1651
checkpoint and the duration of step 1652. On the first step of each
restart the solver computed six H₂ fields. The uninterrupted process
computed five and reused one. Later steps retained the original cache
counts. A restart can therefore take longer with identical physics.

This check restarts from the intermediate experimental checkpoints in
a new process using the original trial methods. The archived solver
configuration alone cannot reproduce the arithmetic of an in-memory
method override. These results describe a single 37,718.54 s interval
across the molecular front. They do not demonstrate convergence over
a full accretion history.

## Reproduce

Follow the [coupled trial instructions](../README.md#reproduce) through
the creation of `$w/coupled`. From the verification checkout use a new
output directory. Keep the one-thread environment. Use Python 3.11 or
later with the HDF5 command line utilities available.

```sh
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/formation_line_restart.jl "$LIT" "$w/r102" "$w/coupled" "$w/restart"
PYTHONPATH=scripts:test python3 -B test/check_formation_line_restart.py \
  "$w/coupled" "$w/restart" "$w/compared.csv"
cmp "$d/restart/compared.csv" "$w/compared.csv"
```

## Integrated solver

Use a separate checkout `$P` of `science-atomic-precision` at
`7c9555731060fcfd8f68859959f830eacdd18114` with the same Julia
manifest as the original solver. The replay uses the new solver's
configuration builder and the same fixed-grid driver as the original
trial. There are no overrides to the solver methods. Run from the
verification checkout in a separate Julia process.

```sh
julia --project="$P" --startup-file=no --compiled-modules=existing -t1 \
  test/formation_line_native.jl "$LIT" "$w/r102" "$w/coupled" "$w/native"
PYTHONPATH=scripts:test python3 -B test/check_formation_line_native.py \
  "$w/r102" "$w/coupled" "$w/native"
```

With the option off the original Run 102 checkpoint at step 1652
matched in full, including its controller and angular IR history.
With the option on, all 14 saved stages matched the corresponding
process-local trial. The only configuration change on this input was
`solver.compensated_atomic_lines = true`. Both the step and radiation
tables agreed byte for byte at all three resolutions. The independent
check covers all state, metadata and controller groups, the parsed
configuration, both clock words and finite profile values.

The integrated solver records the choice in each new checkpoint. The
fresh-process restart above used the experimental methods. A managed
restart with the new option still needs a separate test. Neither
test changes the live simulation. Compilation and paused intervals
make these runs unsuitable for a speed comparison.
