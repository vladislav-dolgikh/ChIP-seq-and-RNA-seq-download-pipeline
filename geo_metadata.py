#!/usr/bin/env python3
"""
geo_metadata.py
---------------
Extracts per-sample (metadata_1) and experiment-level (metadata_2) metadata
from a GEO series accession (GSE*) for RNA-seq or ChIP-seq plant experiments.

Usage:
    python geo_metadata.py <GEO_ID> <data_type> <output_dir>

Arguments:
    GEO_ID      GEO series accession, e.g. GSE132861
    data_type   rnaseq  or  chipseq
    output_dir  Directory where metadata_1.tsv and metadata_2.tsv are written
"""

import sys
import os
import re
import time
import requests
import GEOparse
import pandas as pd

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def safe(val):
    """Return 'none' for empty / None values."""
    if val is None:
        return "none"
    v = str(val).strip()
    return v if v else "none"


def srx_to_srr(srx_id, retries=5, delay=2.0):
    """
    Query NCBI SRA E-utils to get SRR run accession(s) for an SRX experiment.
    Returns a list of SRR strings (usually one, but can be multiple).
    """
    for attempt in range(retries):
        try:
            search_url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                f"?db=sra&term={srx_id}&retmode=json"
            )
            r = requests.get(search_url, timeout=20)
            ids = r.json().get("esearchresult", {}).get("idlist", [])
            if not ids:
                return []
            fetch_url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                f"?db=sra&id={','.join(ids)}&rettype=runinfo&retmode=text"
            )
            r2 = requests.get(fetch_url, timeout=20)
            lines = r2.text.strip().split("\n")
            if len(lines) < 2:
                return []
            header = lines[0].split(",")
            srrs = []
            for line in lines[1:]:
                if not line.strip():
                    continue
                vals = line.split(",")
                d = dict(zip(header, vals))
                run = d.get("Run", "").strip()
                if run.startswith("SRR"):
                    srrs.append(run)
            return srrs
        except Exception:
            time.sleep(delay)
    return []


def srx_to_layout_platform(srx_id, retries=5, delay=2.0):
    """
    Return (library_layout, platform_name, instrument_model) for an SRX.
    library_layout is 'single' or 'paired'.
    """
    for attempt in range(retries):
        try:
            search_url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                f"?db=sra&term={srx_id}&retmode=json"
            )
            r = requests.get(search_url, timeout=20)
            ids = r.json().get("esearchresult", {}).get("idlist", [])
            if not ids:
                return "none", "none", "none"
            fetch_url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                f"?db=sra&id={ids[0]}&rettype=runinfo&retmode=text"
            )
            r2 = requests.get(fetch_url, timeout=20)
            lines = r2.text.strip().split("\n")
            if len(lines) < 2:
                return "none", "none", "none"
            header = lines[0].split(",")
            vals = lines[1].split(",")
            d = dict(zip(header, vals))
            layout = d.get("LibraryLayout", "none").strip().lower()
            platform = d.get("Platform", "none").strip()
            model = d.get("Model", "none").strip()
            return layout, platform, model
        except Exception:
            time.sleep(delay)
    return "none", "none", "none"


def parse_characteristics(chars):
    """
    Parse a list of 'key: value' characteristic strings into a dict.
    Keys are lowercased and stripped.
    """
    d = {}
    for c in chars:
        if ":" in c:
            k, _, v = c.partition(":")
            d[k.strip().lower()] = v.strip()
        else:
            d[c.strip().lower()] = c.strip()
    return d


def extract_srx(relations):
    """Extract SRX accession from GEO relation list."""
    for rel in relations:
        m = re.search(r"(SRX\d+)", rel)
        if m:
            return m.group(1)
    return None


def extract_pubmed(metadata):
    """Extract first PubMed ID from series metadata."""
    pmids = metadata.get("pubmed_id", [])
    return pmids[0].strip() if pmids else "none"


def is_chipseq_sample(lib_strategy):
    """Return True if the library strategy indicates ChIP-seq."""
    ls = lib_strategy.strip().lower().replace("-", "").replace("_", "")
    return ls in ("chipseq", "chip")


def is_rnaseq_sample(lib_strategy):
    """Return True if the library strategy indicates RNA-seq."""
    ls = lib_strategy.strip().lower().replace("-", "").replace("_", "")
    return ls in ("rnaseq", "ssrnaseq", "mrna", "totalrna")


# ---------------------------------------------------------------------------
# Metadata field parsers
# ---------------------------------------------------------------------------

def parse_ecotype(chars_dict, title=""):
    """
    Infer ecotype (genetic background) from characteristics.
    For transgenic lines like 'Col-0 MYC3::MYC3-Ypet', the ecotype is Col-0.
    """
    for key in ("ecotype", "background"):
        val = chars_dict.get(key, "")
        if val:
            if re.search(r"col.?0|columbia", val, re.I):
                return "Col-0"
            return val

    # 'plant line' or 'genotype' may encode both ecotype and transgene
    for key in ("plant line", "genotype", "line"):
        val = chars_dict.get(key, "")
        if val:
            # If it starts with Col-0 (possibly followed by transgene), ecotype = Col-0
            if re.match(r"col.?0", val, re.I):
                return "Col-0"
            if re.search(r"columbia", val, re.I):
                return "Col-0"
            # Otherwise return the value as-is (could be a mutant ecotype)
            return val

    if re.search(r"col.?0|columbia", title, re.I):
        return "Col-0"
    return "none"


def parse_genotype(chars_dict, title=""):
    """
    Infer genotype (full line description, including transgene if present).
    """
    for key in ("genotype", "plant line", "line"):
        val = chars_dict.get(key, "")
        if val:
            return val
    return "none"


def parse_organ(chars_dict, title=""):
    """Infer organ/tissue."""
    for key in ("tissue", "organ", "cell type", "cell line"):
        val = chars_dict.get(key, "")
        if val:
            return val
    # Heuristic from title
    for kw in ("seedling", "root", "leaf", "shoot", "hypocotyl", "cotyledon",
               "flower", "seed", "stem", "petal", "stamen", "pistil"):
        if re.search(kw, title, re.I):
            return kw.capitalize()
    return "none"


def parse_growth_time(chars_dict, title="", summary=""):
    """Infer germination/growth time."""
    for key in ("growth time", "age", "growth_time", "days after germination",
                "days post germination", "germination", "seedling age"):
        val = chars_dict.get(key, "")
        if val:
            return val
    # Heuristic: look for patterns like "3-day", "7 day", "10 days" in title/summary
    for text in (title, summary):
        m = re.search(r"(\d+)\s*[-\s]?day", text, re.I)
        if m:
            return f"{m.group(1)} days"
    return "none"


def parse_condition_string(condition_str):
    """
    Parse a GEO 'condition' characteristic that encodes treatment + time.
    Examples:
      'Dark 3days'                     -> treatment='Dark', treatment_time='3 days'
      'Dark 3days + 15 min light'      -> treatment='light', treatment_time='15 min'
      'ABA treatment for 1 h'          -> treatment='ABA', treatment_time='1 h'
      'non hormone treatment for 1 h'  -> treatment='none', treatment_time='1 h'
    Returns dict with keys: treatment, treatment_dose, treatment_time
    """
    result = {"treatment": "none", "treatment_dose": "none", "treatment_time": "none"}
    if not condition_str or condition_str == "none":
        return result

    s = condition_str.strip()

    # Pattern: "X treatment for Y h/min"
    m = re.match(r"(.+?)\s+treatment\s+for\s+([\d.]+\s*(?:h|min|hour|minute|day|week)s?)", s, re.I)
    if m:
        agent = m.group(1).strip()
        ttime = m.group(2).strip()
        # Strip leading genotype/plant-line prefix: "Col-0 GENE::GENE-tag AGENT" -> "AGENT"
        # e.g. "Col-0 RAP2.6L::RAP2.6L-Ypet ET" -> "ET"
        agent = re.sub(r"^Col-0\s+[\w.]+::[\w.\-]+\s+", "", agent).strip()
        # Also strip JA_ChIP-Seq prefix
        agent = re.sub(r"^(?:JA|SA|ET|ABA|BR)_ChIP-Seq\s+Col-0\s+[\w.]+::[\w.\-]+\s+", "", agent, flags=re.I).strip()
        # "non hormone" / "non-hormone" / "Air" = no treatment
        if re.search(r"non.?hormone|mock|control|untreated|^air$", agent, re.I):
            result["treatment"] = "none"
        else:
            result["treatment"] = agent
        result["treatment_time"] = ttime
        return result

    # Pattern: "Dark Xdays + Y min/h light"  (de-etiolation experiments)
    m = re.match(r"dark\s+\d+\s*days?\s*\+\s*([\d.]+\s*(?:h|min|hour|minute)s?)\s+(.+)", s, re.I)
    if m:
        result["treatment_time"] = m.group(1).strip()
        result["treatment"] = m.group(2).strip()
        return result

    # Pattern: "Dark Xdays" alone = dark control
    m = re.match(r"dark\s+(\d+\s*days?)", s, re.I)
    if m:
        result["treatment"] = "Dark"
        result["treatment_time"] = m.group(1).strip()
        return result

    # Pattern: "X for Y h/min"
    m = re.match(r"(.+?)\s+for\s+([\d.]+\s*(?:h|min|hour|minute|day|week)s?)", s, re.I)
    if m:
        result["treatment"] = m.group(1).strip()
        result["treatment_time"] = m.group(2).strip()
        return result

    # Strip leading genotype prefix from fallback too
    s_clean = re.sub(r"^Col-0\s+[\w.]+::[\w.\-]+\s+", "", s).strip()
    s_clean = re.sub(r"^Col-0\s+", "", s_clean).strip()
    # "Air treatment" / "Air" alone = no treatment
    if re.search(r"^air\b|^air\s+treatment", s_clean, re.I):
        result["treatment"] = "none"
        return result
    # Fallback: use the cleaned string as treatment
    result["treatment"] = s_clean if s_clean else s
    return result


def parse_treatment_fields(chars_dict, title=""):
    """
    Returns a dict with keys: treatment, treatment_dose, treatment_time.
    Handles both explicit characteristic keys and encoded condition strings.
    """
    result = {"treatment": "none", "treatment_dose": "none", "treatment_time": "none"}

    # Explicit dose/concentration
    for key in ("treatment dose", "concentration", "dose"):
        val = chars_dict.get(key, "")
        if val:
            result["treatment_dose"] = val
            break

    # Explicit time
    for key in ("treatment time", "time point", "duration"):
        val = chars_dict.get(key, "")
        if val:
            result["treatment_time"] = val
            break

    # Explicit treatment key
    for key in ("treatment",):
        val = chars_dict.get(key, "")
        if val:
            parsed = parse_condition_string(val)
            result["treatment"] = parsed["treatment"]
            if result["treatment_time"] == "none":
                result["treatment_time"] = parsed["treatment_time"]
            if result["treatment_dose"] == "none":
                result["treatment_dose"] = parsed["treatment_dose"]
            return result

    # 'condition' key (common in de-etiolation / time-course experiments)
    for key in ("condition",):
        val = chars_dict.get(key, "")
        if val:
            parsed = parse_condition_string(val)
            result["treatment"] = parsed["treatment"]
            if result["treatment_time"] == "none":
                result["treatment_time"] = parsed["treatment_time"]
            if result["treatment_dose"] == "none":
                result["treatment_dose"] = parsed["treatment_dose"]
            return result

    return result


def parse_replicate(chars_dict, title=""):
    """
    Infer biological replicate number.
    Explicit characteristic keys take priority; title heuristics are conservative.
    """
    for key in ("replicate", "biological replicate", "rep", "biological rep",
                "biological_replicate"):
        val = chars_dict.get(key, "")
        if val:
            m = re.search(r"\d+", val)
            return m.group(0) if m else val

    # Title heuristic: look for explicit "replicate N" or "rep N" patterns only
    m = re.search(r"rep(?:licate)?\s*(\d+)", title, re.I)
    if m:
        return m.group(1)

    # Pattern like "-A", "-B", "-C" suffix (common in plant RNA-seq)
    # e.g. "Dark-ACot" -> rep A=1, B=2, C=3
    m = re.search(r"[-_]([A-C])(?:[A-Z]|$|\b)", title)
    if m:
        letter = m.group(1).upper()
        return str(ord(letter) - ord("A") + 1)

    return "none"


def parse_tf_name(chars_dict, title=""):
    """
    Infer TF name from ChIP-seq characteristics.

    Priority:
    1. If antibody is IgG -> 'IgG_control'
    2. If antibody is 'input' -> 'input_control'
    3. If antibody is a generic tag (anti-GFP, anti-HA, anti-FLAG, anti-Myc, anti-V5)
       -> extract TF from plant line (the tag is on the TF fusion protein)
    4. If antibody names a specific protein -> use that
    5. Extract from plant line GENE::GENE-tag pattern
    6. Extract from title
    """
    # Generic epitope-tag antibodies used in fusion-protein ChIP experiments
    TAG_ANTIBODY_RE = re.compile(
        r"anti.?(gfp|yfp|cfp|ha|flag|myc.tag|v5|his|strep|tap|6his|3xflag|"
        r"ypet|venus|mcherry|egfp|eyfp)",
        re.I
    )

    for key in ("chip antibody", "antibody", "target", "tf",
                "transcription factor", "chip target", "immunoprecipitation"):
        val = chars_dict.get(key, "")
        if not val:
            continue
        if re.search(r"\bigg\b", val, re.I):
            return "IgG_control"
        if re.search(r"\binput\b", val, re.I):
            return "input_control"
        if re.search(r"\bcontrol\b", val, re.I):
            return "none"
        # Generic tag antibody -> fall through to plant line extraction
        if TAG_ANTIBODY_RE.search(val):
            break
        # Specific antibody naming a protein -> use it directly
        return val

    # Extract TF from plant line: "Col-0 MYC3::MYC3-Ypet" -> "MYC3"
    for key in ("plant line", "genotype", "line"):
        val = chars_dict.get(key, "")
        # Pattern: GENE::GENE-tag  (e.g. MYC3::MYC3-Ypet, RAP2.6L::RAP2.6L-Ypet)
        m = re.search(r"([\w.]+)::\1", val)
        if m:
            return m.group(1)
        # Pattern: Col-0 GENE::...  (gene name may differ from tag name)
        m = re.search(r"(?:Col-0\s+)([\w.]+)::", val)
        if m:
            return m.group(1)

    # From title
    m = re.search(r"([\w.]+)::\1", title)
    if m:
        return m.group(1)

    return "none"


def build_sample_name(genotype, treatment, treatment_time, organ, tf_name=None):
    """
    Build a concise, filesystem-safe sample_name.
    For ChIP-seq: TF_treatment_time
    For RNA-seq:  genotype_treatment_time_organ
    """
    parts = []

    if tf_name and tf_name not in ("none", "IgG_control", "input_control"):
        parts.append(tf_name)
    elif genotype and genotype != "none":
        # Shorten: remove Col-0 prefix and tag suffix
        g = re.sub(r"^Col-0\s+", "", genotype).strip()
        g = re.sub(r"::\S+", "", g).strip()
        if g:
            parts.append(g)
        else:
            parts.append("Col-0")

    if treatment and treatment not in ("none", "Dark"):
        # Clean up verbose treatment strings
        t = re.sub(r"\s+treatment\s+for.*", "", treatment, flags=re.I).strip()
        t = re.sub(r"Col-0\s+\S+::\S+\s+", "", t).strip()
        t = re.sub(r"^(?:JA|SA|ET|ABA|BR)_ChIP-Seq\s+Col-0\s+\S+::\S+\s+", "", t, flags=re.I).strip()
        if t:
            parts.append(t)

    if treatment_time and treatment_time != "none":
        # Normalise time: "1 h" -> "1h", "15 min" -> "15min"
        tt = re.sub(r"\s+", "", treatment_time)
        parts.append(tt)

    if organ and organ != "none" and not tf_name:
        parts.append(organ)

    name = "_".join(p.replace(" ", "-") for p in parts if p)
    # Sanitise: keep only word chars, hyphens, dots
    name = re.sub(r"[^\w\-.]", "_", name)
    name = re.sub(r"_+", "_", name).strip("_")
    return name if name else "none"


# ---------------------------------------------------------------------------
# Main metadata builders
# ---------------------------------------------------------------------------

def build_rnaseq_metadata(gse, geo_id):
    """
    Build metadata_1 (per-sample) and metadata_2 (experiment-level)
    for an RNA-seq GEO series.
    """
    print(f"  Building RNA-seq metadata for {geo_id} ({len(gse.gsms)} samples)...")

    rows = []
    srx_list = []

    for gsm_id, gsm in gse.gsms.items():
        chars = parse_characteristics(gsm.metadata.get("characteristics_ch1", []))
        title = gsm.metadata.get("title", [""])[0]
        relations = gsm.metadata.get("relation", [])
        lib_strategy = gsm.metadata.get("library_strategy", [""])[0]

        # In mixed series, skip non-RNA-seq samples
        if lib_strategy and is_chipseq_sample(lib_strategy):
            continue

        srx = extract_srx(relations)
        if not srx:
            print(f"    WARNING: no SRX found for {gsm_id}, skipping")
            continue

        srx_list.append(srx)

        ecotype = parse_ecotype(chars, title)
        genotype = parse_genotype(chars, title)
        organ = parse_organ(chars, title)
        growth_time = parse_growth_time(chars, title)
        treatment_fields = parse_treatment_fields(chars, title)
        replicate = parse_replicate(chars, title)

        treatment = treatment_fields.get("treatment", "none")
        treatment_dose = treatment_fields.get("treatment_dose", "none")
        treatment_time = treatment_fields.get("treatment_time", "none")

        sample_name = build_sample_name(genotype, treatment, treatment_time, organ)

        row = {
            "GEO": geo_id,
            "SRX": srx,
            "SRR": "pending",
            "ecotype": safe(ecotype),
            "genotype": safe(genotype),
            "growth_time": safe(growth_time),
            "organ": safe(organ),
            "treatment": safe(treatment),
            "treatment_dose": safe(treatment_dose),
            "treatment_time": safe(treatment_time),
            "sample_name": safe(sample_name),
            "replicate": safe(replicate),
        }
        rows.append(row)

    if not rows:
        raise ValueError(f"No RNA-seq samples found in {geo_id}. "
                         "Check that the GEO series contains RNA-seq data.")

    # Resolve SRR IDs
    print(f"  Resolving SRR IDs for {len(rows)} samples (this may take a moment)...")
    for i, row in enumerate(rows):
        srrs = srx_to_srr(row["SRX"])
        row["SRR"] = ",".join(srrs) if srrs else "none"
        if (i + 1) % 10 == 0:
            print(f"    {i+1}/{len(rows)} done")
        time.sleep(0.4)

    meta1 = pd.DataFrame(rows)

    # ---- metadata_2 ----
    first_srx = srx_list[0] if srx_list else None
    layout, platform, model = "none", "none", "none"
    if first_srx:
        layout, platform, model = srx_to_layout_platform(first_srx)
    # Build clean platform string: avoid "ILLUMINA Illumina HiSeq 2500" redundancy
    if platform != "none" and model != "none":
        # If model already starts with the platform name (case-insensitive), use model only
        if model.lower().startswith(platform.lower()):
            platform_str = model
        else:
            platform_str = f"{model}"   # model is more informative (e.g. "Illumina HiSeq 2500")
    elif model != "none":
        platform_str = model
    elif platform != "none":
        platform_str = platform
    else:
        platform_str = "none"

    ecotypes = meta1["ecotype"].unique().tolist()
    ecotype_m2 = ecotypes[0] if len(ecotypes) == 1 else "; ".join(ecotypes)

    organs = [o for o in meta1["organ"].unique() if o != "none"]
    organ_m2 = organs[0] if len(organs) == 1 else ("; ".join(organs) if organs else "none")

    treatments = [t for t in meta1["treatment"].unique() if t not in ("none", "Dark")]
    treatment_m2 = "; ".join(treatments) if treatments else "none"

    durations = [t for t in meta1["treatment_time"].unique() if t != "none"]
    duration_m2 = "; ".join(sorted(set(durations))) if durations else "none"

    growth_cond = gse.metadata.get("overall_design", ["none"])[0] or "none"

    # Separate treatment vs control SRX IDs
    control_re = re.compile(r"dark|control|mock|untreated|non.?hormone|^air$|^none$", re.I)
    treatment_srx, control_srx = [], []
    for _, r in meta1.iterrows():
        if control_re.search(r["treatment"]):
            control_srx.append(r["SRX"])
        else:
            treatment_srx.append(r["SRX"])

    if not treatment_srx:
        treatment_srx = list(meta1["SRX"])
        control_srx = []

    def fmt_srx_list(lst):
        return ", ".join(lst) if lst else "none"

    pubmed = extract_pubmed(gse.metadata)

    meta2_row = {
        "treatment": treatment_m2,
        "library": layout,
        "platform": platform_str,
        "ecotype": ecotype_m2,
        "growth_conditions": safe(growth_cond),
        "duration": duration_m2,
        "organ": organ_m2,
        "treatment_raw_samples": fmt_srx_list(treatment_srx),
        "control_raw_samples": fmt_srx_list(control_srx),
        "data_processing_conditions": "0",
        "up_regulated_degs": "0",
        "down_regulated_degs": "0",
        "reference": pubmed,
    }
    meta2 = pd.DataFrame([meta2_row])

    return meta1, meta2


def build_chipseq_metadata(gse, geo_id):
    """
    Build metadata_1 (per-sample) and metadata_2 (experiment-level)
    for a ChIP-seq GEO series.
    """
    print(f"  Building ChIP-seq metadata for {geo_id} ({len(gse.gsms)} samples)...")

    rows = []
    srx_list = []

    for gsm_id, gsm in gse.gsms.items():
        chars = parse_characteristics(gsm.metadata.get("characteristics_ch1", []))
        title = gsm.metadata.get("title", [""])[0]
        relations = gsm.metadata.get("relation", [])
        lib_strategy = gsm.metadata.get("library_strategy", [""])[0]

        # In mixed series, only process ChIP-seq samples
        if lib_strategy and not is_chipseq_sample(lib_strategy):
            continue

        srx = extract_srx(relations)
        if not srx:
            print(f"    WARNING: no SRX found for {gsm_id}, skipping")
            continue

        srx_list.append(srx)

        ecotype = parse_ecotype(chars, title)
        genotype = parse_genotype(chars, title)
        organ = parse_organ(chars, title)
        growth_time = parse_growth_time(chars, title)
        tf_name = parse_tf_name(chars, title)
        treatment_fields = parse_treatment_fields(chars, title)
        replicate = parse_replicate(chars, title)

        treatment = treatment_fields.get("treatment", "none")
        treatment_dose = treatment_fields.get("treatment_dose", "none")
        treatment_time = treatment_fields.get("treatment_time", "none")

        sample_name = build_sample_name(genotype, treatment, treatment_time, organ,
                                        tf_name=tf_name)

        row = {
            "GEO": geo_id,
            "SRX": srx,
            "SRR": "pending",
            "ecotype": safe(ecotype),
            "genotype": safe(genotype),
            "growth_time": safe(growth_time),
            "organ": safe(organ),
            "TF_name": safe(tf_name),
            "treatment": safe(treatment),
            "treatment_dose": safe(treatment_dose),
            "treatment_time": safe(treatment_time),
            "sample_name": safe(sample_name),
            "replicate": safe(replicate),
        }
        rows.append(row)

    if not rows:
        raise ValueError(f"No ChIP-seq samples found in {geo_id}. "
                         "Check that the GEO series contains ChIP-seq data.")

    # Resolve SRR IDs
    print(f"  Resolving SRR IDs for {len(rows)} ChIP-seq samples...")
    for i, row in enumerate(rows):
        srrs = srx_to_srr(row["SRX"])
        row["SRR"] = ",".join(srrs) if srrs else "none"
        if (i + 1) % 10 == 0:
            print(f"    {i+1}/{len(rows)} done")
        time.sleep(0.4)

    meta1 = pd.DataFrame(rows)

    # ---- metadata_2 (ChIP-seq) ----
    first_srx = srx_list[0] if srx_list else None
    layout, platform, model = "none", "none", "none"
    if first_srx:
        layout, platform, model = srx_to_layout_platform(first_srx)
    # Build clean platform string
    if platform != "none" and model != "none":
        platform_str = model if model.lower().startswith(platform.lower()) else model
    elif model != "none":
        platform_str = model
    elif platform != "none":
        platform_str = platform
    else:
        platform_str = "none"

    ecotypes = meta1["ecotype"].unique().tolist()
    ecotype_m2 = ecotypes[0] if len(ecotypes) == 1 else "; ".join(ecotypes)

    organs = [o for o in meta1["organ"].unique() if o != "none"]
    organ_m2 = organs[0] if len(organs) == 1 else ("; ".join(organs) if organs else "none")

    durations = [t for t in meta1["treatment_time"].unique() if t != "none"]
    duration_m2 = "; ".join(sorted(set(durations))) if durations else "none"

    tfs = [t for t in meta1["TF_name"].unique()
           if t not in ("none", "IgG_control", "input_control")]
    tf_m2 = "; ".join(tfs) if tfs else "none"

    growth_cond = gse.metadata.get("overall_design", ["none"])[0] or "none"

    # Controls: IgG / input; treatment: everything else
    control_re = re.compile(r"igg|input|mock|control", re.I)
    treatment_srx, control_srx = [], []
    for _, r in meta1.iterrows():
        tf = r["TF_name"]
        if control_re.search(tf):
            control_srx.append(r["SRX"])
        else:
            treatment_srx.append(r["SRX"])

    if not treatment_srx:
        treatment_srx = list(meta1["SRX"])
        control_srx = []

    def fmt_srx_list(lst):
        return ", ".join(lst) if lst else "none"

    pubmed = extract_pubmed(gse.metadata)

    meta2_row = {
        "TF_name": tf_m2,
        "library": layout,
        "platform": platform_str,
        "ecotype": ecotype_m2,
        "growth_conditions": safe(growth_cond),
        "duration": duration_m2,
        "organ": organ_m2,
        "treatment_raw_samples": fmt_srx_list(treatment_srx),
        "control_raw_samples": fmt_srx_list(control_srx),
        "data_processing_conditions": "0",
        "peak_number": "0",
        "average_peak_length": "0",
        "reference": pubmed,
    }
    meta2 = pd.DataFrame([meta2_row])

    return meta1, meta2


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    if len(sys.argv) != 4:
        print("Usage: python geo_metadata.py <GEO_ID> <data_type> <output_dir>")
        print("  data_type: rnaseq or chipseq")
        sys.exit(1)

    geo_id = sys.argv[1].strip()
    data_type = sys.argv[2].strip().lower()
    output_dir = sys.argv[3].strip()

    if data_type not in ("rnaseq", "chipseq"):
        print(f"ERROR: data_type must be 'rnaseq' or 'chipseq', got '{data_type}'")
        sys.exit(1)

    os.makedirs(output_dir, exist_ok=True)
    geo_cache = os.path.join(output_dir, "geo_cache")
    os.makedirs(geo_cache, exist_ok=True)

    print(f"Fetching GEO metadata for {geo_id}...")
    gse = GEOparse.get_GEO(geo=geo_id, destdir=geo_cache, silent=True)
    print(f"  Title: {gse.metadata.get('title', ['N/A'])[0]}")
    print(f"  Samples: {len(gse.gsms)}")

    if data_type == "rnaseq":
        meta1, meta2 = build_rnaseq_metadata(gse, geo_id)
    else:
        meta1, meta2 = build_chipseq_metadata(gse, geo_id)

    out1 = os.path.join(output_dir, "metadata_1.tsv")
    out2 = os.path.join(output_dir, "metadata_2.tsv")
    meta1.to_csv(out1, sep="\t", index=False)
    meta2.to_csv(out2, sep="\t", index=False)

    print(f"\nDone.")
    print(f"  metadata_1 -> {out1}  ({len(meta1)} rows)")
    print(f"  metadata_2 -> {out2}  ({len(meta2)} rows)")

    # Write SRR list for the bash script to consume
    srr_list_path = os.path.join(output_dir, "srr_list.txt")
    all_srrs = []
    for srr_cell in meta1["SRR"]:
        for srr in str(srr_cell).split(","):
            srr = srr.strip()
            if srr and srr != "none":
                all_srrs.append(srr)
    with open(srr_list_path, "w") as fh:
        fh.write("\n".join(all_srrs) + "\n")
    print(f"  SRR list  -> {srr_list_path}  ({len(all_srrs)} runs)")


if __name__ == "__main__":
    main()
