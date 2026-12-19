# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.12.6 (2026-12-19)

### Fix

- inspect native recording metadata during discovery

## v0.12.5 (2026-12-15)

### Fix

- persist effective processing settings at discovery
- deduplicate locally discovered recording sources

## v0.12.4 (2026-12-03)

### Fix

- keep main-only alignment runnable without surface QC (#15)

## v0.12.3 (2026-12-02)

### Fix

- require restored surface roles and test real-session discovery

## v0.12.2 (2026-12-02)

### Fix

- group equivalent coherency failures in human reports

## v0.12.1 (2026-12-02)

### Fix

- explain missing histology inputs and coherency blocks (#12)

## v0.12.0 (2026-12-01)

### Feat

- retain structured discovery diagnostics (#11)

## v0.11.5 (2026-11-25)

### Fix

- support bounded timestamp metadata reads

## v0.11.4 (2026-11-24)

### Fix

- require converter with retained source provenance

## v0.11.3 (2026-11-21)

### Fix

- accept annotation filenames with their extension

## v0.11.2 (2026-11-21)

### Fix

- apply minimal manifest defaults consistently

## v0.11.1 (2026-11-21)

### Fix

- **deps**: require converter with compatible local shank indices

## v0.11.0 (2026-11-20)

### Feat

- inventory recordings during discovery and preserve manifest choices (#9)

## v0.10.0 (2026-11-13)

### Feat

- **manifest**: resolve probe-and-shank rows onto per-shank streams

## v0.9.2 (2026-11-13)

### Fix

- **histology**: place channel volumes with corrected pyramid geometry

## v0.9.1 (2026-11-12)

### Fix

- keep external input assets out of the pack merge

## v0.9.0 (2026-11-12)

### Refactor

- drop the iblatlas dependency

## v0.8.2 (2026-10-26)

### Fix

- **deps**: require aind-zarr-utils 0.18 for level-correct origins

## v0.8.1 (2026-10-24)

### Fix

- discover mounted inputs from paths and metadata

## v0.8.0 (2026-10-23)

### BREAKING CHANGE

- template_to_ccf_asset directories with syn_* file names are
no longer found.

### Feat

- expect template_to_ccf_* file names in template_to_ccf_asset

## v0.7.0 (2026-10-23)

### BREAKING CHANGE

- registration_asset directories must carry
ls_to_template_transform_information.json or transform_information.json, and
template_to_ccf_asset requires a registration_asset.

### Feat

- write template_to_ccf_asset from the manifest mapping

### Fix

- refuse override transforms whose frame or template is unverified
- keep per-brain override columns on the rows discover keeps

## v0.6.0 (2026-10-22)

### Feat

- add per-brain template_to_ccf_asset manifest column
- add manifest builder

### Fix

- match override transforms through the S3 cache prefix

## v0.5.2 (2026-09-30)

### Fix

- accept any platform prefix on raw asset names

## v0.5.1 (2026-09-22)

### Fix

- **deps**: require converter 0.5.0 from PyPI

## v0.5.0 (2026-09-15)

### Feat

- **ephys**: forward coherency block selection

## v0.4.5 (2026-08-26)

### Fix

- **ephys**: read the input recording from data_description schema 1 or 2

## v0.4.4 (2026-08-26)

### Fix

- **resolver**: accept asset names without the modality prefix

## v0.4.3 (2026-08-26)

### Fix

- decide the frame relatively, and never warp onto a header stub
- take the anatomical size from the caller, not the header stub

## v0.4.2 (2026-08-25)

### Fix

- give the domain tolerance headroom over its own bound

## v0.4.1 (2026-08-25)

### Fix

- honor a documented transform domain instead of always re-gridding

## v0.4.0 (2026-08-18)

### Feat

- **discovery**: let the manifest pin a separate registration asset
- **manifest**: declare the CSV contract in one place
- drop the CCF-space registration pass-through
- **discover**: record and enforce manifest coverage
- datapackage 4.0.0 drops the pipeline volume for its sidecar
- emit the pipeline image's geometry as a sidecar (schema 3.2.0)
- resample histology onto one 30 um isotropic grid
- pass content-resolved raw session to extract_spikes
- add ephys launch stage
- resolve session dirs by name-walk, dropping the raw/sorted sibling assumption
- forward producer_record from stage_discover for fan-out provenance
- export the datapackage contract as a bundled JSON Schema
- add pack fan-in merge for pipeline outputs
- add find_ephys_stream_config for single-read ephys dispatch
- add --stage fan-out entry points for the CO pipeline
- skip failed-sorting probes instead of aborting datapackage
- gate GUI-unused QC outputs behind emit_qc flag (default off)
- add Code Ocean asset resolver (DISCOVER) for the preprocessing trigger
- **datapackage**: expose optional channel contact IDs
- **datapackage**: emit durable asset references
- **datapackage**: encode ephys geometry mapping

### Fix

- **discover**: refuse an empty manifest, and stop resolving records by accident
- **ephys**: match sorting output on the parsed collection, not a substring
- **discover**: match sortings by input recording, not by pinned name
- **resolver**: resolve raw ecephys from sorting provenance
- bring the sync histology path back in line with the async one
- resample the base/pipeline pair together, not independently
- rehydrate geometry as a 1x1x1 stub, not a full allocation
- the resample target was in um but image spacing is mm -- 1000x
- make the geometry sidecar say which space and which axes it means
- timing spans overlap under asyncio -- say so, and emit a timeline
- fall back to the mount name when asset name and metadata disagree
- NWB internals are not raw ecephys sessions
- resolve a pinned sorting to its published capture, and report gaps
- datapackage listed no probes on a qc=0 run
- resolve ephys fan-out sessions by content, not asset name
- namespace ephys stage output by fan-out unit
- point datapackage ephys at the probe folder + validate paths before writing

### Refactor

- make discover the up-front probe-viability gate

### Perf

- build the ANTs warp domains from headers, not written volumes
- time the histology steps, and stop shipping bytes nobody needs
- target 35 um voxels so histology selects the coarser level

## v0.3.0 (2026-07-08)

### BREAKING CHANGE

- datapackage schema bumped to 1.1.0. Consumers must
resolve transform paths against the datapackage directory.

### Feat

- nest probes by recording_id (schema 2.0.0)
- record transforms as paths relative to the manifest root

## v0.2.0 (2026-04-26)

### Feat

- **validation**: probe ecephys_clipped/structure.oebin pre-flight

## v0.1.3 (2026-03-24)

### Fix

- use aind-ephys-ibl-gui-conversion>=0.2.2

## v0.1.2 (2026-03-24)

### Fix

- limit OOM by setting number of ephys extract_continuous workers

## v0.1.1 (2026-03-24)

### Fix

- publish to pypi, use published aind-ephys-ibl-gui-conversion

## v0.1.0 (2026-03-23)

### Fix

- Add Manifest (#1)
