#!/usr/bin/env bash
# =============================================================================
# geo_pipeline.sh
# =============================================================================
# Downloads and organises RNA-seq or ChIP-seq data from a GEO series.
#
# Usage:
#   bash geo_pipeline.sh <GEO_ID> <data_type> [options]
#
# Arguments:
#   GEO_ID       GEO series accession, e.g. GSE132861
#   data_type    rnaseq  or  chipseq
#
# Options:
#   -o DIR       Output directory (default: ./<GEO_ID>)
#   -t INT       Number of threads for fasterq-dump (default: 4)
#   -s           Skip download (generate metadata only)
#   -h           Show this help message
#
# Requirements:
#   - Python 3 with: GEOparse, pandas, requests
#   - fasterq-dump (SRA Toolkit) in PATH  [optional if -s is used]
#   - geo_metadata.py in the same directory as this script
#
# Outputs (inside <output_dir>/<GEO_ID>/):
#   metadata_1.tsv   Per-sample metadata table
#   metadata_2.tsv   Experiment-level metadata table
#   fastq/           Downloaded and renamed FASTQ files
#   srr_list.txt     Plain list of SRR accessions
# =============================================================================

set -euo pipefail

# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------
THREADS=4
SKIP_DOWNLOAD=false
OUTPUT_DIR=""
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_SCRIPT="${SCRIPT_DIR}/geo_metadata.py"

# ---------------------------------------------------------------------------
# Usage
# ---------------------------------------------------------------------------
usage() {
    sed -n '3,30p' "$0" | sed 's/^# \{0,1\}//'
    exit 0
}

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
if [[ $# -lt 2 ]]; then
    echo "ERROR: GEO_ID and data_type are required."
    echo "Run:  bash geo_pipeline.sh -h  for help."
    exit 1
fi

GEO_ID="$1"
DATA_TYPE="$2"
shift 2

while getopts "o:t:sh" opt; do
    case $opt in
        o) OUTPUT_DIR="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        s) SKIP_DOWNLOAD=true ;;
        h) usage ;;
        *) echo "Unknown option: -$OPTARG"; exit 1 ;;
    esac
done

# Validate data type
DATA_TYPE_LOWER=$(echo "$DATA_TYPE" | tr '[:upper:]' '[:lower:]')
if [[ "$DATA_TYPE_LOWER" != "rnaseq" && "$DATA_TYPE_LOWER" != "chipseq" ]]; then
    echo "ERROR: data_type must be 'rnaseq' or 'chipseq'. Got: '$DATA_TYPE'"
    exit 1
fi

# Validate GEO ID format
if ! echo "$GEO_ID" | grep -qE '^GSE[0-9]+$'; then
    echo "ERROR: GEO_ID must be in GSEXXXXX format. Got: '$GEO_ID'"
    exit 1
fi

# Set output directory
if [[ -z "$OUTPUT_DIR" ]]; then
    OUTPUT_DIR="./${GEO_ID}"
fi
mkdir -p "$OUTPUT_DIR"

# ---------------------------------------------------------------------------
# Check dependencies
# ---------------------------------------------------------------------------
echo "============================================================"
echo " GEO Pipeline"
echo "============================================================"
echo " GEO ID    : $GEO_ID"
echo " Data type : $DATA_TYPE_LOWER"
echo " Output    : $OUTPUT_DIR"
echo " Threads   : $THREADS"
echo " Skip DL   : $SKIP_DOWNLOAD"
echo "============================================================"

if ! command -v python3 &>/dev/null; then
    echo "ERROR: python3 not found in PATH."
    exit 1
fi

if [[ ! -f "$PYTHON_SCRIPT" ]]; then
    echo "ERROR: geo_metadata.py not found at: $PYTHON_SCRIPT"
    exit 1
fi

for pkg in GEOparse pandas requests; do
    if ! python3 -c "import $pkg" 2>/dev/null; then
        echo "ERROR: Python package '$pkg' is not installed."
        echo "       Install with:  pip install $pkg"
        exit 1
    fi
done

# ---------------------------------------------------------------------------
# Step 1: Generate metadata tables
# ---------------------------------------------------------------------------
echo ""
echo "[1/3] Generating metadata tables..."
python3 "$PYTHON_SCRIPT" "$GEO_ID" "$DATA_TYPE_LOWER" "$OUTPUT_DIR"

META1="${OUTPUT_DIR}/metadata_1.tsv"
META2="${OUTPUT_DIR}/metadata_2.tsv"
SRR_LIST="${OUTPUT_DIR}/srr_list.txt"

if [[ ! -f "$META1" ]]; then
    echo "ERROR: metadata_1.tsv was not created. Check Python script output above."
    exit 1
fi

echo ""
echo "  metadata_1.tsv: $(tail -n +2 "$META1" | wc -l) samples"
echo "  metadata_2.tsv: $(tail -n +2 "$META2" | wc -l) experiment row(s)"

# ---------------------------------------------------------------------------
# Step 2: Download FASTQ files via fasterq-dump
# ---------------------------------------------------------------------------
FASTQ_DIR="${OUTPUT_DIR}/fastq"
mkdir -p "$FASTQ_DIR"

if [[ "$SKIP_DOWNLOAD" == "true" ]]; then
    echo ""
    echo "[2/3] Skipping download (-s flag set)."
else
    if ! command -v fasterq-dump &>/dev/null; then
        echo ""
        echo "[2/3] WARNING: fasterq-dump not found in PATH. Skipping download."
        echo "      Install SRA Toolkit and re-run without -s to download files."
        echo "      SRR accessions are listed in: $SRR_LIST"
    else
        echo ""
        echo "[2/3] Downloading FASTQ files..."
        TOTAL=$(grep -c . "$SRR_LIST" 2>/dev/null || echo 0)
        COUNT=0
        while IFS= read -r SRR; do
            [[ -z "$SRR" ]] && continue
            COUNT=$((COUNT + 1))
            echo "  [$COUNT/$TOTAL] Downloading $SRR..."
            fasterq-dump "$SRR" \
                --outdir "$FASTQ_DIR" \
                --threads "$THREADS" \
                --progress \
                --split-files \
                2>&1 | sed 's/^/    /'
            # Compress
            for f in "${FASTQ_DIR}/${SRR}"*.fastq; do
                [[ -f "$f" ]] && gzip -f "$f" && echo "    Compressed: $(basename "$f").gz"
            done
        done < "$SRR_LIST"
        echo "  Download complete."
    fi
fi

# ---------------------------------------------------------------------------
# Step 3: Rename FASTQ files according to metadata_1 sample_name
# ---------------------------------------------------------------------------
echo ""
echo "[3/3] Renaming FASTQ files according to metadata..."

# Read metadata_1 header to find column indices
HEADER=$(head -1 "$META1")
IFS=$'\t' read -ra COLS <<< "$HEADER"

SRR_COL=-1
SAMPLE_COL=-1
REP_COL=-1

for i in "${!COLS[@]}"; do
    case "${COLS[$i]}" in
        SRR)         SRR_COL=$i ;;
        sample_name) SAMPLE_COL=$i ;;
        replicate)   REP_COL=$i ;;
    esac
done

if [[ $SRR_COL -eq -1 || $SAMPLE_COL -eq -1 ]]; then
    echo "  WARNING: Could not find SRR or sample_name columns in metadata_1.tsv. Skipping rename."
else
    RENAMED=0
    MISSING=0
    while IFS=$'\t' read -ra FIELDS; do
        SRR_VAL="${FIELDS[$SRR_COL]}"
        SAMPLE_VAL="${FIELDS[$SAMPLE_COL]}"
        REP_VAL="${FIELDS[$REP_COL]:-1}"

        # Handle multiple SRRs per SRX (comma-separated)
        IFS=',' read -ra SRRS <<< "$SRR_VAL"
        RUN_IDX=1
        for SRR in "${SRRS[@]}"; do
            SRR=$(echo "$SRR" | tr -d ' ')
            [[ -z "$SRR" || "$SRR" == "none" ]] && continue

            # Build new base name
            NEW_BASE="${SAMPLE_VAL}_rep${REP_VAL}"
            [[ ${#SRRS[@]} -gt 1 ]] && NEW_BASE="${NEW_BASE}_run${RUN_IDX}"

            # Rename single-end or paired-end files
            for SUFFIX in "" "_1" "_2"; do
                OLD="${FASTQ_DIR}/${SRR}${SUFFIX}.fastq.gz"
                if [[ -f "$OLD" ]]; then
                    NEW="${FASTQ_DIR}/${NEW_BASE}${SUFFIX}.fastq.gz"
                    mv "$OLD" "$NEW"
                    echo "  Renamed: $(basename "$OLD") -> $(basename "$NEW")"
                    RENAMED=$((RENAMED + 1))
                fi
            done
            RUN_IDX=$((RUN_IDX + 1))
        done
    done < <(tail -n +2 "$META1")

    echo "  Files renamed: $RENAMED"
fi

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo ""
echo "============================================================"
echo " Pipeline complete!"
echo "============================================================"
echo " Output directory : $OUTPUT_DIR"
echo " metadata_1.tsv   : per-sample metadata"
echo " metadata_2.tsv   : experiment-level metadata"
echo " fastq/           : FASTQ files (if downloaded)"
echo "============================================================"
