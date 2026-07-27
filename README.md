# ModView

[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.txt)
[![Python](https://img.shields.io/badge/python-3.8%2B-blue.svg)](pyproject.toml)

**ModView** is an interactive viewer for RNA modification data from Nanopore sequencing. It lets you visualize per-base modification calls (e.g. m6A, pseU, m5C) across a gene, transcript, or genomic region, and compare them side by side across multiple conditions.

-----

## Table of Contents

- [Why ModView](#why-modview)
- [Features](#features)
- [Screenshots](#screenshots)
- [Installation](#installation)
- [Getting Started](#getting-started)
  - [GUI](#gui)
  - [CLI](#cli)
- [Input Data](#input-data)
- [License](#license)

## Why ModView

Tools like [modkit](https://github.com/nanoporetech/modkit) produce per-base modification calls from Nanopore reads, but the raw output (bedmethyl tables or annotated BAMs) isn't easy to inspect directly. ModView turns that data into an interactive plot anchored to a gene, transcript, or genomic coordinate range, with the reference sequence and exon structure lined up alongside the modification signal — so you can zoom into a region and see the actual evidence, rather than a static summary.

## Features

- **Genomic or transcriptomic alignment** — visualize data aligned to the genome or directly to transcripts.
- **.bed or .bam input** — load modkit bedmethyl tables directly, or aligned reads, from which ModView runs `modkit pileup` for you.
- **Multiple conditions** — group input files by condition (e.g. control vs. treatment) and view them together.
- **Flexible targeting** — zoom to a gene name, transcript ID, or an explicit genomic position (genomic alignment only).
- **Configurable filtering** — drop low-coverage or low-frequency modification calls before they're plotted.
- **Interactive exploration** — pan/zoom the plot or type an exact range, with the underlying sequence rendered live as you zoom in.
- **GUI and CLI** — drive an analysis from a browser-based interface, or script it for reproducible, repeatable runs.

## Screenshots

> Drop the corresponding image files into `docs/images/` — the paths below are already wired up.

| Genomic input configuration | Transcriptomic input configuration |
| --- | --- |
| ![Genomic configuration screen](docs/images/config-genomic.png) | ![Transcriptomic configuration screen](docs/images/config-transcriptomic.png) |

| Interactive plot view |
| --- |
| ![Interactive modification plot](docs/images/plot-view.png) |

## Installation

ModView isn't published on PyPI yet, so install it directly from a clone of this repository:

```console
git clone https://github.com/lennartbraun/modview.git
cd modview
python -m venv .venv
source .venv/bin/activate
pip install -e .
```

This installs the `modview` CLI command and all Python dependencies (Dash, Polars, Plotly, pysam, ...).

### External dependency: modkit

If you're working with **.bam** input, ModView shells out to [`modkit`](https://github.com/nanoporetech/modkit) (`modkit pileup`) to compute per-region modification calls from your reads. Install it separately and make sure it's on your `PATH`:

```console
modkit --version
```

**.bed** input (pre-computed modkit bedmethyl tables) does not require `modkit` to be installed, since the pileup step has already been done.

## Getting Started

Every analysis needs:

- One or more sample files (`.bed` or `.bam`), optionally grouped by condition
- A Gencode annotation file (`.gtf`)
- A reference FASTA — genome-wide for genomic alignment, transcript sequences for transcriptomic alignment
- A target: a gene name, a transcript ID, or (genomic alignment only) an explicit `chrom:start-end` position

### GUI

Launch the app:

```console
python -m modview.app.main
```

Then open the printed local URL (defaults to `http://127.0.0.1:8050`) in your browser. From the landing page:

1. Pick the **Genomic** or **Transcriptomic** tab.
2. Choose your input file type (`.bed` or `.bam`) and add your sample files, grouped by condition.
3. Set optional filters (minimum coverage / modification frequency).
4. Point to your GTF and FASTA reference files.
5. Enter a target (gene, transcript, or position) and click **Run analysis**.

The resulting plot view lets you pan/zoom the graph directly, or type an exact start/end range and click **Apply**.

### CLI

The CLI runs the same pipeline non-interactively and opens the resulting plot in your browser. Files for the same condition are passed together after the condition name.

**Genomic alignment, .bed input, targeting a gene:**

```console
modview \
  --alignment genomic --file-type bed \
  --files HEK /data/hek_rep1.bed /data/hek_rep2.bed \
  --files UHRR /data/uhrr_rep1.bed \
  --gtf /data/gencode.v49.annotation.gtf \
  --fasta /data/GRCh38.primary_assembly.genome.fa \
  --gene-name METTL3 \
  --min-coverage 20 --min-mod-freq 10.0
```

**Genomic alignment, .bam input, targeting an explicit region:**

```console
modview \
  --alignment genomic --file-type bam \
  --files HEK /data/hek_rep1.bam \
  --gtf /data/gencode.v49.annotation.gtf \
  --fasta /data/GRCh38.primary_assembly.genome.fa \
  --genomic-position chr14:21500986-21511294
```

**Transcriptomic alignment, .bed input, targeting a transcript:**

```console
modview \
  --alignment transcriptomic --file-type bed \
  --files HEK /data/hek_transcriptome.bed \
  --gtf /data/gencode.v49.annotation.gtf \
  --fasta /data/gencode.v49.transcripts.fa \
  --transcript-id ENST00000264670.11
```

Note: transcriptomic alignment only supports `--transcript-id` as a target — `--gene-name` and `--genomic-position` require `--alignment genomic`.

Run `modview --help` for the full list of options.

## Input Data

- **.bed** input is expected in [modkit bedmethyl](https://github.com/nanoporetech/modkit) format (chromosome, start, end, modification code, score, strand, coverage, percent modified, ...).
- **.bam** input must be aligned and carry the `MM`/`ML` base-modification tags (as produced by basecallers like Dorado); ModView extracts reads for the target region and runs `modkit pileup` to derive per-base calls.
- Reference files follow [Gencode](https://www.gencodegenes.org/) conventions: a GTF annotation and a matching FASTA (genome assembly for genomic alignment, transcript sequences for transcriptomic alignment).

## License

`modview` is distributed under the terms of the [MIT](https://spdx.org/licenses/MIT.html) license.
