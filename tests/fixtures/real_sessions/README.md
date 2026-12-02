# Real-session discovery regression

These fixtures retain the September 16 recording from Xinxin's 860083 manifest.
The twelve rows cover ProbeA, ProbeB and ProbeC, each split into four recorded
collections. The main recording is experiment1; each collection also has two
compatible recordings used as presumed surface recordings.

The source is the production discovery computation
`b8bae44d-0cce-4a07-9aa0-08d8f1b6ff1c` in
[the worker capsule](https://codeocean.allenneuraldynamics.org/capsule/3646731/tree?results=b8bae44d-0cce-4a07-9aa0-08d8f1b6ff1c_computation).
Captured on December 2, 2026, `860083.json.gz` is the worker's
`ephys_inventory.json`, restricted with `inventory_slice` to sorted asset
`83b41233-a35c-4a00-a2d9-30c8f38800ca` and its raw source.
`860083_manifest.csv` retains that asset's twelve rows from the worker's
`manifest.csv`. Probe geometry, sample counts, analyzer membership and source
references are unchanged. No signals, spikes, credentials or executable pickles
are included.

The tests exercise manifest parsing, converter planning and the surface-only
discovery gate together, using the installed converter dependency. They must
run in ordinary offline CI, without a sibling checkout or mounted data assets.
Converter 0.9.1 labels these blocks unknown and fails this contract; 0.9.2
restores the supported workflow.

Keep expectations about the acquisition workflow explicit. Do not regenerate
them from a changed implementation merely to make tests pass. Signal extraction,
histology and final package validation require separate tests and production
checks; passing this fixture does not establish that the complete asset converts.
