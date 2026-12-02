# Main-only ephys with NI-DAQ-only experiments

`main_only_856493.json.gz` retains recording inventory observations for sorted
asset `c826f966-f39c-4a91-a44e-7c1d973a1d60` and its raw source
`ecephys_856493_2026-07-23_15-12-36`. It was captured from production discovery
computation `d519fe8f-040f-4fce-b4c8-4146026943f3` on December 2, 2026, then
restricted to that sorting and its source with `inventory_slice`.

Experiment1 contains ProbeC-1 through ProbeC-4 and NI-DAQ. Experiments2–4
contain NI-DAQ only. Geometry, segment lengths, stream membership and sorting
metadata are unchanged. The fixture contains no signals, spikes or executable
pickles and needs no network or credentials during testing.

These probe collections must remain alignable when surface-only coherency is
requested. Their plans stay ready, carry a warning that optional surface QC
will be omitted, and retain only their real main ephys input. The auxiliary
experiments must not become surface blocks. This fixture does not resolve the
separate missing histology layer in the original manifest.
