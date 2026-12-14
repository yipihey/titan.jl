# Explorer transfer and storage

## Run 60 with both line histories

The [Funnel measurement](depth-phone.jsonl) used a 375 × 812 Chromium
viewport, 10 Mbit/s and 50 ms latency. With 250 frames through step
249, navigation took 3.392 s cold and 0.585 s on reopen. The profile
response used 3,278,356 bytes and then zero with HTTP 304. Total
response bodies including the page and metadata used 3,517,811 and
239,460 bytes. Both decoded profiles matched the SHA-256 of the first
13,300,000 bytes of the live Float32 export. This is a single host
measurement. It does not measure the speed of a specific phone.

Use the [line replay setup](../../z19-gravity-time/thick/README.md).
Repeat with a stable frame count during the two loads. The reference
is the full export for that frame count. With the original 250 frames
the follow-up checks matched 3,094 H₂ and 2,750 HD values and
verified selection, hover and CSV export. Later frames have gaps
where those independent replays end.

```sh
node test/explorer_transfer.cjs --reopen "${URL}?run=run60&view=h2-depth" "$Z/export/frames.f32"
```

## Browser work after download

The browser now sorts each panel's finite samples once in numeric
order for both percentile limits. Derived profiles are written directly
into Float64 arrays. The percentile ranks, frame sampling and physical
formulas are unchanged.

| Source | Pairs | Median before | Median after | Numeric entries checked |
|---|---:|---:|---:|---:|
| [Run 57, 329 frames](rank57.jsonl) | 5 | 627 ms | 278 ms | 5,352,830 |
| [Packed Run 60, 219 frames](rank60.jsonl) | 3 | 702 ms | 279 ms | 3,567,510 |

The [paired browser test](../../../../test/explorer_decode.cjs)
alternates the order on loopback in fresh mobile Chromium contexts.
Version 0 is the page at bcc61ef3. Version 1 includes these changes.
Time starts at the last profile, index or performance response end and
ends at the ready check. Each pair matched the schema, numeric digest
of zone arrays and frame scalars with canonical NaNs, and initial axis
limits. The [public Run 57 check](rankphone.jsonl) at 10 Mbit/s and
50 ms latency took 4.450 s from navigation and 0.630 s on reopen.
The cached profile used zero additional body bytes. These are host
measurements with a phone viewport. Device performance can differ.

The packed Run 60 copy through step 218 occupies 3,324,200 bytes
including index, timing and manifest. Profiles alone occupy 2,924,719
bytes versus 11,650,800 originally. The decoded SHA-256 matched the
writer prefix. The mobile HD replay test checked 2,750 values through
step 110 and the missing samples thereafter, including hover and CSV.

For the paired test use a stable run and a loopback URL. Open the
packed copy separately as run1. See [snapshot commands](../../../RUNS.md).

```sh
git show bcc61ef3:explorer/index.html > "$OUT/previous.html"
node test/explorer_decode.cjs "${URL}?run=run57" "$OUT/previous.html" explorer/index.html 5
node test/explorer_decode.cjs "${PACKED}?run=run1" "$OUT/previous.html" explorer/index.html 3
node test/explorer_hd_loss.cjs "$PACKED" run1 "$AUDIT"
```

## Current format and mobile measurements

The [60-run check](delta.csv) compared both encodings with the raw bytes
of 8,619 profiles at matched versions. Across the catalog the original
streams total 472,976,432 bytes. Byte planes and gzip use 157,090,412
bytes. Adding frame differences uses 130,284,402 bytes, another 17.1%
reduction. All 55 eligible entries shrank. Five entries used the
previous encoding. The catalog includes overlapping runs.

| Run 57, 329 frames | Profile bytes | Cold (s) | Reopen (s) |
|---|---:|---:|---:|
| [Previous server, local](before-after.jsonl) | 5,469,043 | 5.519 | 0.949 |
| [New server, local](before-after.jsonl) | 4,544,596 | 4.758 | 0.956 |
| [New server, public Funnel](delta-phone.jsonl) | 4,544,596 | 4.788 | 0.947 |
| [New packed copy, local](delta-frozen.jsonl) | 4,544,596 | 4.648 | 0.909 |

All four used the same browser code and mobile settings described
below. The first two used the same 60-entry catalog. These are
individual measurements from the host. The SHA-256 matched the raw
profile every time. Reopens transferred zero profile bytes. The
complete packed Run 57 copy takes 5,041,350 bytes including the
index, performance data and manifest.

In a separate [live check through Funnel](delta-live.jsonl), the
browser followed Run 60 from step 185 to 187. It downloaded 24,595
and 24,631 profile bytes on refresh, reusing 9,895,200 and 9,948,400
bytes respectively. At all three steps the profile digest matched
the writer, and temperature and timestep matched the solver history.
The commands under live updates below also check both text files.

For `frame-delta-v1`, treat each frame as a little-endian unsigned
integer. Subtract its predecessor modulo 256 raised to the frame size
in bytes, then shuffle byte planes and gzip. Borrow passes between
words within each frame. The browser reverses this by adding bytes
with carry. Each response starts with a literal frame, including a
suffix after a verified prefix. A partial last frame uses its actual
length. The stride comes from the frame index, appears in both the
catalog and response, and participates in the cache validator. This
preserves all Float32 bit patterns. No physical values are subtracted.

Use the catalog command below to check both formats. For the browser
comparison, serve the same runs with the previous server at `3ced00e6`
and the current server, using the current page for both.

```sh
node test/explorer_transfer.cjs --reopen "${OLD}?run=run57" "${URL}?run=run57" "$RUN/export/frames.f32"
node test/explorer_append.cjs "$RUN/export"
python3 -B test/test_explorer_server.py
```

## Original byte-plane measurements

Run 57 has 329 frames, 100 zones and 133 stored profile fields.
The raw Float32 stream is 17,502,800 bytes. The packed profile is
5,469,043 bytes. The complete managed export directory occupies
17,963,006 bytes of file contents. The separate packed viewer copy
occupies 5,965,796 bytes including joined metadata, a manifest and
performance data. It omits the redundant track CSV. Explorer history
CSV export still works from the index. No original files are removed.

## Catalog check

The [59-run sample](streams.csv) contains 8,434 frames. The profile
streams total 463,134,432 bytes before compression and 153,939,676
bytes on the wire, a 66.8% reduction. Every stream was smaller.
Run 58 went from 11,327,876 to 3,205,271 bytes. These counts cover
the profile response bodies only. The catalog includes overlapping
replays and original runs. The totals describe transfer volume for
one complete read of each entry, not unique simulation storage.

The [catalog check](../../../../test/check_explorer_transport.py)
requests the original and packed profiles at the same version from
the local server. It decompresses each response, checks all four
byte planes against the interleaved original and records its SHA-256.
Run against the loopback URL including its trailing slash. Comparisons
against the saved table require the same catalog and frame counts.

```sh
python3 -B test/check_explorer_transport.py "$URL" > streams.csv
```

## Cold loads

[Browser observations](mobile.jsonl) in order, one cold load each,
375 × 812 CSS pixels in headless Chromium, 10 Mbit/s download and
upload, 50 ms configured latency. Timing runs from navigation to
the ready signal and includes derived diagnostics. Transfer counts
are encoded response bodies, excluding headers. Real device latency,
CPU speed and network capacity can differ.

| Target | Bytes | Seconds |
|---|---:|---:|
| Previous server and client at bfa5000a, loopback | 18,268,867 | 15.573 |
| Compressed live adapter, loopback | 5,717,381 | 5.475 |
| Packed snapshot, loopback | 5,699,943 | 5.364 |
| Compressed live adapter, public Funnel | 5,717,380 | 5.495 |

The first two tests used the same 59 entries and attached replays.
The third used a two-run catalog and the built-in managed histories.
The fourth used the same 59 entries as the first two. All four
decoded streams matched SHA-256
`5adc89bc91dcbedc42b9f831e82e2f49c8008c03affd9840e5954a99f447d405`.
The Funnel test used the public route from the host.

## Format and live behavior

The [codec](../../../../scripts/explorer_profiles.py) writes the first
byte of every four-byte word, then the second, third and fourth
planes, followed by gzip compression. It never converts numbers.
Signed zeros, very small values, NaN payloads and exponents retain
their original bits. The server verifies the stored file digests,
shape and decoded profile digest when opening a frozen snapshot.

An updated browser requests `X-Titan-Layout: byteplanes-v1` only
when the manifest advertises that layout. Old callers get ordinary
interleaved bytes. HTTP gzip requires client support. On refresh
`X-Titan-Prefix` offers the previous length and digest. The server
checks the prefix before shuffling just the suffix. The response
offset must be zero or the exact offered length. All requests still
use the run version, including when performance history and metadata
load concurrently. Requests keep the no-store policy.

The [restart test](../../../../test/explorer_append.cjs) publishes
the first 328 Run 57 frames in a scratch directory. An unchanged
refresh reads no profiles. Appending frame 329 reuses 17,449,600
bytes and sends 31,852 compressed profile bytes. A one-bit change
at the same file size and then a rollback to 328 frames both cause
complete transfers. The browser checks the decoded SHA-256 at
each step. This tests publication using real saved bytes, without
advancing the solver.

The browser also reuses derived profiles for the matching part of
the history. It checks the field definitions, scalar names, geometry,
provenance, frame offsets, zone counts and scalar values. Reuse stops
at the first change since later frames can depend on their predecessors.
The first frame registers derived field descriptions on every load.
The browser rebuilds views into the new buffer and recomputes timeline
offsets relative to the latest frame.

The same test compares all displayed profile arrays and scalars, field
descriptions and availability with a fresh browser load after an append,
a change to the penultimate timestep with identical binary bytes, and
a one-bit replacement. It checks that the append reused the earlier
zone array and that no profile retained the previous raw buffer. For
the corrected timestep it verifies that both affected frames were
recomputed even though the server sent zero profile bytes.

An earlier stuck client blocked the only server thread inside a socket
write. The server now permits eight pending connections, enough for
two simultaneous three-file loads plus two catalogs. A single
compressor bounds CPU cost. An idle socket times out after 90 s,
three polling intervals. This is an I/O timeout on a blocked operation,
not a duration limit for a progressing download.

## Repeat

Use the verification checkout and [run guide](../../../RUNS.md).
Set `RUN` to Run 57 and `PACK` to a fresh directory. The browser tests
need Playwright and Chromium. Start the viewer separately and put
its printed URL, including the final slash, in `URL`. The transfer
test accepts multiple URLs followed by their common reference file.

```sh
bin/titan pack-explorer "$RUN" "$PACK"
bin/titan explore "$RUN" "$PACK"
```

```sh
python3 -B test/test_explorer_server.py
node test/explorer_append.cjs "$RUN/export"
node test/explorer_transfer.cjs "${URL}?run=run1" "${URL}?run=run2" "$RUN/export/frames.f32"
node test/explorer_conflict.cjs "${URL}?run=run1"
node test/explorer_pair.cjs "$RUN" "$FINE"
```

## Comparing two histories

The browser starts the primary run and a comparison together. Each can
request three files. A two-run limit leaves capacity in the eight-slot
viewer for a catalog request and other traffic. Additional comparisons
load sequentially. Refresh and selection share pending downloads for the
same run and version. Different versions of one history load in order.

The [paired test](../../../../test/explorer_pair.cjs) uses Run 57 as
`RUN` and Run 58 as `FINE`. It delays both binary requests until a
second selection and a refresh overlap. The primary request starts
first. Each history downloads exactly once and the browser verifies
both hashes against the original exports.

In a separate timing check on loopback, the same two managed runs
loaded with Run 58 selected, Run 57 overlaid and no attached replays.
The mobile browser settings above gave 8.193 and 8.225 seconds with
the sequential client at 532ca016, and 7.975 and 7.988 seconds with
the concurrent client. The order was sequential, concurrent, concurrent,
sequential. The two profile bodies still total 8,674,314 bytes.
The small sample suggests a modest cold-load improvement at this
bandwidth. The overlapping-request test checks duplicate work separately.

## Reopening an unchanged run

[Three mobile trials](reopen.jsonl) loaded Run 57 through the public
Funnel in a new browser context, navigated away and reopened the same
URL. The catalog contained 60 runs. The network and viewport settings
were the same as above. The median time to ready fell from 5.423 s
(range 5.415–5.431) to 0.923 s (0.918–0.933). Median response body
bytes fell from 5,718,674 to 249,633. All six decoded profiles matched
the original SHA-256. The test reads the network status from Chromium
because Resource Timing can report the cached body size on a 304.
Header bytes are excluded. A browser with no retained entry pays
the full cold load cost.

A full byte-plane request permits private storage with mandatory
revalidation. The server verifies the version before and after reading
the file and hashes its contents before deciding whether to send a
304. This also catches a rewrite preserving size, inode and timestamp
on reopen. The weak validator includes the layout and distinguishes
packed from raw inputs. Partial requests and other files stay uncached.
The local viewer uses HTTP/1.1 so Chromium sends the validator. It closes
each response to release the connection slot, including on a cache hit.

Use the URL of a saved run with its run query parameter. Each supplied
URL starts a separate browser context. Live appends and truncation
are checked separately by the append test above.

```sh
node test/explorer_transfer.cjs --reopen "$SAVED" "$SAVED" "$SAVED" "$RUN/export/frames.f32"
```

A [packed Run 57 check](packed-repeat.jsonl) in the local two-run
viewer took 5.362 s on first load and 0.910 s on reopening. The
[Run 60 live test](../../z19-gravity-time/README.md#live-restart-from-step-23)
measured partial transfers through the public route after a solver
restart and checked the decoded buffers against the growing export.

## Live history and performance rows

The viewer at `1a685214` also offers SHA-256 prefixes for the exact
UTF-8 index and performance CSV bytes using `X-Titan-Layout: text-v1`.
The index places the growing frame array last. The browser omits the
closing two bytes `]}` from its proposed prefix. It offers the entire
previous CSV, including a partial last line if one was present. The
parser uses only complete lines. The server compares against the
current joined index and CSV independently. An insert, edit or
truncation within a proposed prefix results in a whole file response.
Each request still checks the run version. The browser keeps the
original byte arrays alongside parsed values for open histories.
Fetching a suffix saves bandwidth. The server still reads, joins and
hashes history, and the browser still parses the reconstructed text.

The [public mobile check](text-public.jsonl) used Run 60 through
Tailscale Funnel. The [loopback trial](text-live.jsonl) ended at the
same step where the public test began. Both decoded the identical
5,798,800 profile bytes at step 108. Sizes below are response body
bytes for each new step. The baseline combines the same incremental
profile response with a full compressed index and performance CSV.
The test requested both complete text files separately at the same
version to measure that baseline and verify their reconstructed
prefixes. Ordinary browsing omits those extra requests. The unchanged
catalog request and HTTP headers are excluded from both totals.

| Step | Profile | Index | Performance | Previous total | New total |
|---|---:|---:|---:|---:|---:|
| 109 | 24,424 | 581 | 130 | 81,553 | 25,135 |
| 110 | 24,893 | 582 | 131 | 82,492 | 25,606 |

The [loopback reopen check](text-reopen.jsonl) on Run 57 took
5.506 s cold and 0.963 s on reopening with the mobile settings above.
These are individual observations. Cold loads require all history.
To repeat, use the [live test](../../../../test/explorer_cloud_live.cjs)
on a growing run and the scratch restart and cache tests above.
The live test waits for two newer frames and requires that each
version stay available through its independent verification reads.

```sh
python3 -B test/test_explorer_server.py
node test/explorer_cloud_live.cjs "${URL}?run=run60" "$Z"
```

## Portable cooling histories

The [Run 60 HD replay](../../z19-gravity-time/hd/README.md) covers
steps 1–110. Packing that replay with the managed run preserved its
identifier and all 2,750 measurements. The mobile test checked hover,
seek, unavailable data and CSV after reopening the frozen directory
alone. The verifier compared its 148 frames with the original run.
The [snapshot manifest](hd-snapshot.json) identifies the frozen files.
The complete snapshot takes 2,817,095 bytes, including metadata,
performance history and the 2,527,107-byte profile. The original
profile alone is 7,873,600 bytes. This copy cannot resume the solver.

| HD view at the mobile settings above | Frames | Cold (s) | Reopen (s) | Profile bytes on reopen |
|---|---:|---:|---:|---:|
| [Live through Funnel](hd-reopen.jsonl) | 147 | 2.961 | 0.800 | 0 |
| [Frozen on loopback](frozen-reopen.jsonl) | 148 | 2.865 | 0.775 | 0 |

Each pair was measured once. The live run advanced between tests.
For each pair the browser compared the decoded SHA-256 against that
version's original binary stream. The replay test deliberately rejects
a clock mismatch in the low word before creating the snapshot. A
changed replay identifier in the manifest also fails on opening.

Use the HD instructions above to prepare the pinned audit. Choose a
new directory for PACK. With the original run at the same frame count,
start the viewer and then run the checks in a second terminal.

```sh
bin/titan pack-explorer "$Z" "$PACK" --ir-replay "$Z" "$pin" "$OUT/replay.csv"
bin/titan explore "$PACK"
```

```sh
python3 -B scripts/explorer/verify.py "$URL" run1 "$Z" --ir-replay "$pin" "$OUT/replay.csv"
node test/explorer_hd_loss.cjs "$URL" run1 "$OUT/replay.csv"
node test/explorer_transfer.cjs --reopen "${URL}?run=run1&view=hd-cooling" "$Z/export/frames.f32"
```
