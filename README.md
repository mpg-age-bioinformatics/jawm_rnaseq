# jawm_rnaseq

This is a jawm rnaseq module.

Installing jawm:
```
pip install git+ssh://git@github.com/mpg-age-bioinformatics/jawm.git
```
For more information on jawm please visit jawm's repo on [GitHub.com](https://github.com/mpg-age-bioinformatics/jawm/tree/main).

Example usage:
```
# clone this module
git clone git@github.com:mpg-age-bioinformatics/jawm_rnaseq.git

cd jawm_rnaseq

# download test data
jawm-test -r download

# docker
jawm rnaseq.py rnaseq -p ./yaml/docker.yaml

# slurm & apptainer with multiple yaml files
jawm rnaseq.py rnaseq -p ./yaml/vars.yaml ./yaml/hpc.yaml
```

Additional jawm workflows are available [here (GitHub.com)](https://github.com/mpg-age-bioinformatics?q=jawm_&type=all&language=&sort=).

## STRING network outputs

Each annotated `<comparison>.results.tsv` produces a network under
`<project_folder>/string-networks/<comparison>/`. Files directly inside that
directory use the prefix `<comparison>_`, for example
`daf12_vs_WT_network.graphml`, `daf12_vs_WT_nodes.tsv`, and
`daf12_vs_WT_manifest.json`. The report lists the new GraphML and manifest paths.
Rerunning generates this layout while reusing cached STRING data; existing
`metadata/string-networks/<hash>/` outputs are left in place.

The copied `reference/` folder contains the STRING species catalog used to resolve
organism names to taxonomy IDs, its source/checksum/license metadata, and the
scientific workflow snapshot's provenance. Its files retain their original names.
Bulk STRING databases and API caches are stored separately.

## Raw-file checksums

The `raw_md5sums` Process uses `python:3.12-slim` to hash a list of files and
write one `<file>\t<md5sum>` row per file, without a header. It hashes the exact
file bytes, including compression for `.gz` files.

```python
checksums = _rnaseq.configure_raw_md5sums(files, "/path/to/checksums.tsv")
checksums.execute()
```

For local inputs, the RNA-seq workflow hashes the original filenames in the
first two columns of `groups`, resolved against `source_folder`. Each lane is
recorded separately, using its original path rather than a renamed or
concatenated read file. The job runs after raw-file listing, before FastQC, and writes
`metadata/raw-inputs.md5.tsv`. The file is included under `raw_inputs` in the
report file list.

For existing local inputs, set
`--global.var.md5sums_file /path/to/recorded-checksums.txt` to verify those
files against existing checksums by **basename**, ignoring recorded directories.
The reference may use standard `md5sum` format (`<md5sum>  <file>`) or the TSV
format above. Missing entries, mismatches, or conflicting entries for the same
basename fail the job before FastQC. Entries are compared against the original
raw filenames, including individual lanes before concatenation.

For local inputs, `md5sums_file` also accepts inline checksum content. In a YAML
configuration, use a literal block under `global.var`:

```yaml
- scope: global
  var:
    md5sums_file: |
      d41d8cd98f00b204e9800998ecf8427e  N2.Rep_1.READ_1.fastq.gz
      098f6bcd4621d373cade4e832627b4f6  N2.Rep_2.READ_1.fastq.gz
```

Replace these illustrative hashes with the actual checksums and include every
input file selected in `groups`. Inline content accepts the same formats,
comments, and basename matching as a checksum file. A multiline value or a
single checksum entry is treated as content; other values are treated as paths.
The Python `configure_raw_md5sums` helper accepts either form too.

For service-provider downloads, `download_link` must also download the provider's
checksum file specified by `md5sums_file` (relative to `source_folder` or absolute).
The download step extracts its FASTQ entries to `fastq.md5sums.txt` (or
`fastq.md5sums.1.txt` if that file already exists), matches the flattened file
basenames, and checks them before preprocessing. Successful verification is
recorded in `fastq.md5sums.check.log`. The later checksum job records
the original raw files selected in `groups`.

Without an external file, existing checksum reports are skipped on resume.
With an external file, checksums are always verified. Missing inputs fail the
job; the report is published only after all files have been hashed and verified.
SRA downloads skip this checksum step because the SRA tools already verify them.


## Exported workflow tag provenance

JAWM writes `.jawm-source.json` in the exported workflow
folder. The JSON stamp records schema version 1, repository URL (without HTTPS
credentials), requested ref (such as `last-tag`), resolved ref (the actual tag),
ref type and exact commit. Keep this file when copying a run's
`jawm_rnaseq/` snapshot to another machine or packing it with `studio-pack rnaseq`.
A separate `.commit` file is no longer required. The packer/importer validate the
JSON commit and ref fields and preserve them for the app UI
and re-export. No `.git`, CLI log or submodule content is required to read the tag.

`last-tag` chooses the most recently created tag; `latest-tag` chooses the highest
version-like tag. A tag is recorded only when the selected ref is a tag. Multiple
tags can share a commit, so `.commit` alone cannot recover which tag was requested.
Existing run folders without the JSON stamp retain their commit-only provenance.
Install the updated JAWM package on the machine running the analysis to generate
new stamps. The workflow itself does not need to parse or generate this file.
