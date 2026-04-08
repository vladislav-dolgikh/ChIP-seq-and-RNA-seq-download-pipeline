# GEO Metadata Pipeline — Tutorial

A command-line pipeline for extracting structured metadata from GEO RNA-seq and ChIP-seq series, downloading raw FASTQ files, and renaming them consistently.

---

## Contents

1. [Requirements](#1-requirements)
2. [Installation](#2-installation)
3. [Usage](#3-usage)
4. [Output files](#4-output-files)
5. [Column reference](#5-column-reference)
6. [Worked examples](#6-worked-examples)
7. [Troubleshooting](#7-troubleshooting)

---

## 1. Requirements

| Dependency | Version | Purpose |
|---|---|---|
| Python 3 | ≥ 3.8 | Core scripting |
| GEOparse | ≥ 2.0 | GEO series download |
| pandas | ≥ 1.3 | Table handling |
| requests | ≥ 2.25 | NCBI API calls |
| SRA Toolkit (`fasterq-dump`) | ≥ 3.0 | FASTQ download (optional) |

---

## 2. Installation

```bash
# Python packages
pip install GEOparse pandas requests

# SRA Toolkit (for FASTQ download)
# Linux:
wget https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-ubuntu64.tar.gz
tar -xzf sratoolkit.current-ubuntu64.tar.gz
export PATH=$PATH:$(pwd)/sratoolkit*/bin

# macOS (Homebrew):
brew install sratoolkit
```

Both scripts must be in the same directory:

```
geo_pipeline.sh
geo_metadata.py
```

---

## 3. Usage

### Bash wrapper (recommended)

```bash
bash geo_pipeline.sh <GEO_ID> <data_type> [options]
```

**Arguments:**

| Argument | Description |
|---|---|
| `GEO_ID` | GEO series accession (e.g. `GSE132861`) |
| `data_type` | `rnaseq` or `chipseq` |

**Options:**

| Flag | Default | Description |
|---|---|---|
| `-o DIR` | `./<GEO_ID>` | Output directory |
| `-t INT` | `4` | Threads for fasterq-dump |
| `-s` | off | Skip FASTQ download (metadata only) |
| `-h` | — | Show help |

### Python script (metadata only)

```bash
python3 geo_metadata.py <GEO_ID> <data_type> <output_dir>
```

---

## 4. Output files

All outputs are written to `<output_dir>/` (default: `./<GEO_ID>/`):

| File | Description |
|---|---|
| `metadata_1.tsv` | Per-sample metadata (one row per sample) |
| `metadata_2.tsv` | Experiment-level metadata (one row per series) |
| `srr_list.txt` | Plain list of SRR accessions, one per line |
| `fastq/` | Downloaded and renamed FASTQ files |
| `geo_cache/` | Cached GEO soft files (avoids re-downloading) |

---

## 5. Column reference

### metadata_1.tsv — RNA-seq

| Column | Description | Example |
|---|---|---|
| `GEO` | GEO series accession | `GSE132861` |
| `SRX` | SRA experiment accession | `SRX6218929` |
| `SRR` | SRA run accession(s), comma-separated | `SRR9312929` |
| `ecotype` | Genetic background / ecotype | `Col-0` |
| `genotype` | Full plant line description | `Col-0` |
| `growth_time` | Seedling age at harvest | `3 days` |
| `organ` | Tissue / organ | `Seedling` |
| `treatment` | Applied treatment; `none` = untreated/mock | `light` |
| `treatment_dose` | Dose or concentration | `none` |
| `treatment_time` | Duration of treatment | `15 min` |
| `sample_name` | Concise group label (not unique) | `Col-0_light_15min_Seedling` |
| `replicate` | Biological replicate number | `1` |

### metadata_1.tsv — ChIP-seq

Same as RNA-seq, with one additional column:

| Column | Description | Example |
|---|---|---|
| `TF_name` | Transcription factor name; `IgG_control` for negative controls | `MYC3` |

### metadata_2.tsv — RNA-seq

| Column | Description | Example |
|---|---|---|
| `treatment` | Treatments applied across the series | `light` |
| `library` | Library layout: `single` or `paired` | `single` |
| `platform` | Sequencing instrument | `Illumina HiSeq 2500` |
| `ecotype` | Ecotype(s) in the series | `Col-0` |
| `growth_conditions` | Overall design text from GEO | `...` |
| `duration` | Treatment duration(s) | `15 min; 30 min; 1h; 3h; 6h; 12h` |
| `organ` | Tissue(s) profiled | `none` |
| `treatment_raw_samples` | SRX IDs for treated samples | `SRX6218929, SRX6218930, ...` |
| `control_raw_samples` | SRX IDs for control samples | `SRX6218925, SRX6218926, ...` |
| `data_processing_conditions` | Bioinformatics parameters (fill manually) | `0` |
| `up_regulated_degs` | Number of up-regulated DEGs (fill manually) | `0` |
| `down_regulated_degs` | Number of down-regulated DEGs (fill manually) | `0` |
| `reference` | PubMed ID | `32086365` |

### metadata_2.tsv — ChIP-seq

| Column | Description | Example |
|---|---|---|
| `TF_name` | Semicolon-separated list of all TFs profiled | `MYC3; MYC2; EIN3; ...` |
| `library` | Library layout | `single` |
| `platform` | Sequencing instrument | `Illumina HiSeq 2500` |
| `ecotype` | Ecotype(s) | `Col-0` |
| `growth_conditions` | Overall design text from GEO | `...` |
| `duration` | ChIP treatment duration | `2h` |
| `organ` | Tissue(s) | `none` |
| `treatment_raw_samples` | SRX IDs for TF ChIP samples | `SRX18695239, ...` |
| `control_raw_samples` | SRX IDs for IgG/input controls | `SRX18695287, SRX18695288` |
| `data_processing_conditions` | Peak-calling parameters (fill manually) | `0` |
| `peak_number` | Number of peaks called (fill manually) | `0` |
| `average_peak_length` | Mean peak length in bp (fill manually) | `0` |
| `reference` | PubMed ID | `36945593` |

---

## 6. Worked examples

### Example 1 — RNA-seq: de-etiolation time course (GSE132861)

**Dataset:** 28 single-end RNA-seq samples, *Arabidopsis thaliana* Col-0, Illumina HiSeq 2500.
Cotyledons+SAM and hypocotyls harvested after 3 days dark + 0/15 min/30 min/1 h/3 h/6 h/12 h light.
PMID: 32086365.

```bash
# Metadata only (no download)
bash geo_pipeline.sh GSE132861 rnaseq -s

# Full pipeline (metadata + download)
bash geo_pipeline.sh GSE132861 rnaseq -o ./GSE132861_output -t 8
```

**metadata_1.tsv** (28 rows, selected columns):

| SRX | SRR | ecotype | organ | treatment | treatment_time | replicate |
|---|---|---|---|---|---|---|
| SRX6218929 | SRR9312929 | Col-0 | none | Dark | 3 days | 1 |
| SRX6218930 | SRR9312930 | Col-0 | none | Dark | 3 days | 2 |
| SRX6218931 | SRR9312931 | Col-0 | none | light | 15 min | 1 |
| ... | ... | ... | ... | ... | ... | ... |

**metadata_2.tsv** (1 row):

| treatment | library | platform | duration | reference |
|---|---|---|---|---|
| light | single | Illumina HiSeq 2500 | 15 min; 1h; 12h; 30 min; 3h; 6h | 32086365 |

---

### Example 2 — ChIP-seq: multi-TF hormone response (GSE220957)

**Dataset:** 98 ChIP-seq samples (+ 30 RNA-seq skipped), *Arabidopsis thaliana* Col-0, Illumina HiSeq 2500.
14 TFs profiled across 5 hormone treatments (ET, JA, SA, BR, Air/mock), 2 h treatment, 1–3 biological replicates.
PMID: 36945593.

```bash
# Metadata only
bash geo_pipeline.sh GSE220957 chipseq -s

# Full pipeline
bash geo_pipeline.sh GSE220957 chipseq -o ./GSE220957_output -t 8
```

**metadata_1.tsv** (98 rows, selected columns):

| SRX | SRR | TF_name | treatment | treatment_time | replicate |
|---|---|---|---|---|---|
| SRX18695239 | SRR22733759 | RAP2.6L | none | 2h | 1 |
| SRX18695242 | SRR22733758 | RAP2.6L | ET | 2h | 1 |
| SRX18695287 | SRR22733711 | IgG_control | none | none | 1 |
| ... | ... | ... | ... | ... | ... |

> **Note on `treatment="none"`:** Samples with `treatment="none"` and a valid `TF_name` are Air (mock) controls — ChIP was performed without hormone treatment. These are distinct from `IgG_control` samples (negative antibody controls).

**metadata_2.tsv** (1 row):

| TF_name | library | platform | duration | reference |
|---|---|---|---|---|
| RAP2.6L; MYC3; EDF1; ... | single | Illumina HiSeq 2500 | 2h | 36945593 |

---

## 7. Troubleshooting

### SRR IDs show as `none`

NCBI E-utilities rate-limits unauthenticated requests. The script retries automatically (5×, with backoff), but heavy load can still cause failures.

**Fix:** Re-run the script — cached GEO soft files are reused, only the NCBI API calls are repeated. Alternatively, add your NCBI API key:

```bash
export NCBI_API_KEY=your_key_here
```

Then modify `srx_to_srr()` in `geo_metadata.py` to append `&api_key=${NCBI_API_KEY}` to the URL.

### Mixed-series (RNA-seq + ChIP-seq in same GSE)

The script automatically filters by `library_strategy`. Specify the correct `data_type`:

```bash
bash geo_pipeline.sh GSE220957 chipseq -s   # extracts only ChIP-seq samples
bash geo_pipeline.sh GSE220957 rnaseq  -s   # extracts only RNA-seq samples
```

### `fasterq-dump` not found

Install SRA Toolkit (see [Installation](#2-installation)) or use `-s` to skip download and obtain only the metadata tables.

### Unexpected `TF_name` values

The TF name is extracted from the `plant line` characteristic using the `GENE::GENE-tag` pattern. If your dataset uses a different naming convention, inspect the raw characteristics:

```python
import GEOparse
gse = GEOparse.get_GEO("GSEXXXXXX", destdir="/tmp")
for gsm_id, gsm in list(gse.gsms.items())[:3]:
    print(gsm_id, gsm.metadata.get("characteristics_ch1", []))
```

### `treatment` is `none` for non-control samples

"Air" (no hormone) and "non hormone treatment" are intentionally mapped to `treatment="none"` — they represent mock/vehicle controls. To distinguish them from IgG controls, use the `TF_name` column: samples with a valid `TF_name` and `treatment="none"` are Air-treated TF ChIP samples.

### Platform string shows redundant prefix

If `platform` shows `"ILLUMINA Illumina HiSeq 2500"`, the script uses the instrument model string directly. This is already fixed in the current version.
