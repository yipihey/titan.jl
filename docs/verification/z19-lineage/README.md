# One z19 trajectory through early protostellar accretion

The packed explorer follows 2,060 accepted TR-BDF2 steps from the initial
cloud. There are 2,061 profiles, each with 101 zones and 133 Float32 fields.
The last sample is 4,354,284.067264322 yr after initialization. The surface
diagnostic encloses 0.1173004 M☉, the central temperature is 100,528 K
and the nuclear luminosity is still negligible. This is an interim
calculation. Stellar ignition, ionizing feedback and death remain open.

| Managed run | Retained frames | Solver commit | Compensated atomic lines |
|---|---|---|---|
| 100 | 0–1454 | d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb | off |
| 102 | 1455–1772 | b5830409d6b7bbd651134ec692a7624db3da94f2 | off |
| 103 | 1773–1862 | 7c9555731060fcfd8f68859959f830eacdd18114 | on |
| 104 | 1863–2060 | fd831f992e68da368b9c986de41b22e928c1544f | on |

A child inherits the checkpoint at the last retained parent frame.
Its first new step starts the next segment. Later steps taken separately
by the parents are excluded. Step error estimates are available from
1863. When comparing elapsed costs, allow for compilation and pauses
for verification.

## Rebuild

Use the verification checkout, Python 3.11+ with lzma, h5dump and h5diff.
Set R100, R102, R103 and R104 to the original managed run directories.
The output directory must be new and outside the managed directories.

```sh
PYTHONPATH=test:scripts python3 -B -m unittest test_cloud_lineage test_cloud_resume test_explorer_server
python3 -B scripts/cloud_lineage.py --through 2060 --enable-atomic-at 1772 \
  --out trajectory "$R100" "$R102" "$R103" "$R104"
python3 -I -B bin/titan explore trajectory
```

Use **Solver revision** to navigate to the first retained frame of each
segment. **Revision history CSV** includes the source, configuration,
provenance, input and checkpoint inventory digest, and parent checkpoint
digest. Profile and history exports include the revision and the segment
provenance digest. To check the served replay at phone width, install
Playwright with Chromium and run the following in another terminal with
the printed loopback URL in VIEWER_URL.

```sh
node test/explorer_lineage.cjs "$VIEWER_URL" trajectory/frames.json
```

## Verification and limits

The builder checks launch histories, archived file hashes, an empty patch,
the Julia manifest, boundary data, parent provenance and checkpoint digests.
It checks HDF5 schema and values on unchanged restarts. The declared
change at 1772 uses the state comparison that permits just that arithmetic
switch. All three overlaps agree in exported scalars and binary profiles.
Every checkpoint clock including its low word is compared to the ledgers.
The hashes establish content identity relative to the recorded inputs.
They cannot establish the physical adequacy of a solver revision.

Independent rereading of all decoded profile blocks, including the three
overlaps, matched the original exports. The 110,741,652 profile bytes
compress to 18,785,732 bytes, or 22,030,746 bytes including uncompressed
metadata, performance table and checksums. The decoded SHA-256 is
`b32677af9cb208d3e719485f1e25488118ce1d8147b933e879736016d72d738d`.
The viewer retains the export precision. For continuation use the
managed HDF5 checkpoints and their original inputs.

Summing the signed conservation ledger over the retained steps gives
−1.838764 × 10⁴⁰ erg. The sum of absolute escaped H₂ energies is
3.848211 × 10⁴⁷ erg, giving a ratio of −4.77823 × 10⁻⁸.
Both totals were checked at every prefix without resetting at a handoff.
The denominator gives a scale for cooling. Cancellation can hide large
individual residuals. This ratio alone cannot bound local errors or
predict the error in stellar mass or formation time.
