# ref-collapse

Reduces a virus reference database by clustering near-identical isolate sequences
within each OTU and removing redundant isolates. An optional validation step
measures read-mapping performance against the original database to confirm no
meaningful coverage is lost.

## Requirements

- [mise](https://mise.jdx.dev/) and Docker

The Docker image bundles all required bioinformatics tools:
[cd-hit](https://github.com/weizhongli/cdhit),
[bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/),
[ART](https://www.niehs.nih.gov/research/resources/software/biostatistics/art/),
and [samtools](https://www.htslib.org/).

## Usage

All commands are run via `mise docker-run`, which builds the image if needed
and mounts the current directory into the container.

### `collapse` — reduce a reference

```bash
mise run docker-run -- collapse \
  --source-ref reference.json.gz \
  [-i 0.99] \
  [--results-dir ./results] \
  [--output collapsed_reference.json.gz] \
  [--work-dir ./work] \
  [--threads 4] \
  [--validate]
```

| Flag | Default | Description |
|------|---------|-------------|
| `--source-ref` | *(required)* | Path to the source `reference.json.gz` |
| `-i, --identity` | `0.99` | Sequence identity threshold for cd-hit clustering (0.8–1.0) |
| `-r, --results-dir` | `./results` | Directory for output files |
| `-o, --output` | `collapsed_reference.json.gz` | Output filename within results-dir |
| `-w, --work-dir` | `./work` | Directory for intermediate files |
| `-t, --threads` | `1` | Number of threads |
| `--validate` | off | Run the validation pipeline after collapsing |

The collapsed reference is written to `<results-dir>/<output>`. When
`--validate` is given, a summary and plot are also written to `<results-dir>`.

### `validate` — compare two references

Runs the validation pipeline against an already-collapsed reference without
repeating the collapse step.

```bash
mise run docker-run -- validate \
  --source-ref reference.json.gz \
  --collapsed results/collapsed_reference.json.gz \
  [--results-dir ./results] \
  [--work-dir ./work] \
  [--threads 4]
```

Outputs written to `<results-dir>`:

| File | Description |
|------|-------------|
| `validation_summary.txt` | Per-threshold alignment rate table |
| `comparison_plot.png` | OTU count vs read-mapping threshold (original vs collapsed) |

### `summarize` — re-generate results from a previous validation

Re-reads bowtie2 summary files from a previous validation run and rewrites
the summary text and plot without re-running alignments.

```bash
mise run docker-run -- summarize \
  [--results-dir ./results] \
  [--work-dir ./work]
```

## Typical workflow

```bash
# 1. Collapse and validate in one step
mise run docker-run -- collapse \
  --source-ref reference.json.gz --validate -t 8

# 2. Inspect results
cat results/validation_summary.txt
open results/comparison_plot.png

# 3. Re-generate summary without re-running alignments
mise run docker-run -- summarize
```

## Development

Run the test suite (requires Docker):

```bash
mise run test
```

Run lint and format checks:

```bash
mise run lint
mise run format-check
```
