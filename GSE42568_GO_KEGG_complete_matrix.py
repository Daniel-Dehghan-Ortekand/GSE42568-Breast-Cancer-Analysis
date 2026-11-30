# GSE42568: breast cancer versus normal breast tissue
# Complete microarray analysis: differential expression, GO, KEGG and GSEA
#
# Run this file directly in Spyder.
# The script downloads the processed GEO data and saves all results beside this file.
#
# Statistical note:
# Differential expression uses Welch's t-test and Benjamini-Hochberg correction.
# This is a Python workflow, not a limma empirical Bayes analysis.

import os
import re
import sys
import time
import subprocess
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

# ------------------------------------------------------------
# 1. Install missing packages
# ------------------------------------------------------------

REQUIRED_PACKAGES = {
    "pandas": "pandas",
    "numpy": "numpy",
    "scipy": "scipy",
    "statsmodels": "statsmodels",
    "matplotlib": "matplotlib",
    "seaborn": "seaborn",
    "sklearn": "scikit-learn",
    "gseapy": "gseapy",
    "requests": "requests"
}

missing = []

for module_name, package_name in REQUIRED_PACKAGES.items():
    try:
        __import__(module_name)
    except ImportError:
        missing.append(package_name)

if missing:
    print("Installing missing packages:", ", ".join(missing), flush=True)
    subprocess.check_call(
        [sys.executable, "-m", "pip", "install", *missing]
    )
    print("Package installation completed. Restart Spyder and run this file again.", flush=True)
    raise SystemExit

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import gseapy as gp
import requests

from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

# ------------------------------------------------------------
# 2. Settings
# ------------------------------------------------------------

GEO_ID = "GSE42568"
PLATFORM_ID = "GPL570"

EXPECTED_NORMAL = 17
EXPECTED_TUMOR = 104

PADJ_CUTOFF = 0.05
LOGFC_CUTOFF = 1.0

N_TOP_GENES = 50
N_PERMUTATIONS = 1000
RANDOM_SEED = 2026

BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "GSE42568_results"
DATA_DIR = OUT_DIR / "data"
TABLE_DIR = OUT_DIR / "tables"
PLOT_DIR = OUT_DIR / "plots"

for folder in (OUT_DIR, DATA_DIR, TABLE_DIR, PLOT_DIR):
    folder.mkdir(parents=True, exist_ok=True)

np.random.seed(RANDOM_SEED)


def log(message):
    print(
        f"[{time.strftime('%H:%M:%S')}] {message}",
        flush=True
    )


def save_table(data, filename):
    path = TABLE_DIR / filename
    data.to_csv(path, index=False)
    log(f"Saved {path.name}")


def first_value(values):
    if isinstance(values, (list, tuple)):
        return " ".join(str(x) for x in values)
    return str(values)


def clean_annotation(value):
    if pd.isna(value):
        return ""
    value = str(value).strip()
    if value.lower() in ("nan", "na", "---", "null"):
        return ""
    value = re.split(r"\s*///\s*", value)[0].strip()
    if value in ("---", "NA", "na"):
        return ""
    return value


def find_column(frame, candidates):
    lookup = {str(c).strip().lower(): c for c in frame.columns}

    for candidate in candidates:
        if candidate.lower() in lookup:
            return lookup[candidate.lower()]

    for column in frame.columns:
        name = str(column).strip().lower()
        if any(candidate.lower() in name for candidate in candidates):
            return column

    return None


def classify_sample(gsm):
    metadata = gsm.metadata

    title = first_value(metadata.get("title", ""))
    description = first_value(metadata.get("description", ""))

    text = (title + " " + description).lower()

    # GEO sample titles explicitly identify these groups.
    if "normal breast" in text or "normal breast tissue" in text:
        return "Normal"

    if "breast cancer" in text:
        return "Tumor"

    # Check characteristics if the title and description are not sufficient.
    for key, values in metadata.items():
        if str(key).lower().startswith("characteristics"):
            value = first_value(values).lower()
            if "normal breast" in value:
                return "Normal"
            if "breast cancer" in value:
                return "Tumor"

    return "Unknown"


def make_enrichment_plot(frame, title, filename, max_terms=20):
    if frame is None or frame.empty:
        return

    p_col = None
    for candidate in ("Adjusted P-value", "FDR q-val", "FDR"):
        if candidate in frame.columns:
            p_col = candidate
            break

    term_col = "Term" if "Term" in frame.columns else None

    if p_col is None or term_col is None:
        return

    plot_data = frame.copy()
    plot_data[p_col] = pd.to_numeric(plot_data[p_col], errors="coerce")
    plot_data = plot_data.dropna(subset=[p_col])
    plot_data = plot_data.sort_values(p_col).head(max_terms)

    if plot_data.empty:
        return

    plot_data["minus_log10"] = -np.log10(
        plot_data[p_col].clip(lower=1e-300)
    )
    plot_data = plot_data.sort_values("minus_log10")

    height = max(5, 0.32 * len(plot_data))
    plt.figure(figsize=(10, height))
    plt.barh(plot_data[term_col], plot_data["minus_log10"])
    plt.xlabel("-log10 adjusted p-value")
    plt.title(title)
    plt.tight_layout()
    plt.savefig(PLOT_DIR / filename, dpi=300, bbox_inches="tight")
    plt.close()


# ------------------------------------------------------------
# 3. Download and read the GEO series matrix
# ------------------------------------------------------------

import gzip
import urllib.request

log("Downloading the processed GEO series matrix.")

matrix_dir = DATA_DIR / "series_matrix"
matrix_dir.mkdir(parents=True, exist_ok=True)

matrix_file = matrix_dir / f"{GEO_ID}_series_matrix.txt.gz"
matrix_url = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/"
    "GSE42nnn/GSE42568/matrix/GSE42568_series_matrix.txt.gz"
)

if not matrix_file.exists() or matrix_file.stat().st_size == 0:
    log("Downloading the smaller series matrix file from NCBI.")
    urllib.request.urlretrieve(matrix_url, matrix_file)
else:
    log("Series matrix file already exists. Reusing it.")

log("Reading sample metadata from the series matrix.")

geo_metadata = {}

with gzip.open(matrix_file, "rt", encoding="utf-8", errors="replace") as handle:
    for line in handle:
        if line.startswith("!series_matrix_table_begin"):
            break
        if line.startswith("!"):
            parts = line.rstrip("\r\n").split("\t")
            key = parts[0]
            values = [x.strip().strip('"') for x in parts[1:]]
            geo_metadata.setdefault(key, []).append(values)

    log("Reading the expression matrix.")
    expression = pd.read_csv(
        handle,
        sep="\t",
        index_col=0,
        comment="!",
        low_memory=False
    )

expression.index = expression.index.astype(str)
expression.columns = expression.columns.astype(str)
expression = expression.apply(pd.to_numeric, errors="coerce")

log(
    f"Series matrix loaded: {expression.shape[0]} probes "
    f"and {expression.shape[1]} samples."
)


def metadata_row(key):
    rows = geo_metadata.get(key, [])
    if not rows:
        return [""] * len(expression.columns)
    return rows[0]


gsm_values = metadata_row("!Sample_geo_accession")
if len(gsm_values) != len(expression.columns):
    gsm_values = list(expression.columns)

titles = metadata_row("!Sample_title")
sources = metadata_row("!Sample_source_name_ch1")

characteristics = []
for key, rows in geo_metadata.items():
    if key.startswith("!Sample_characteristics_ch1"):
        characteristics.extend(rows)

sample_rows = []

for i, gsm_id in enumerate(gsm_values):
    title = titles[i] if i < len(titles) else ""
    source = sources[i] if i < len(sources) else ""

    char_values = []
    for row in characteristics:
        if i < len(row):
            char_values.append(row[i])

    combined = " ".join([title, source] + char_values).lower()

    normal_terms = [
        "normal breast", "normal tissue", "normal breast tissue",
        "non-tumor", "non tumour", "non-tumor", "healthy breast"
    ]
    tumor_terms = [
        "breast cancer", "tumor", "tumour", "carcinoma", "malignant"
    ]

    has_normal = any(term in combined for term in normal_terms)
    has_tumor = any(term in combined for term in tumor_terms)

    if has_normal and not has_tumor:
        group = "Normal"
    elif has_tumor and not has_normal:
        group = "Tumor"
    else:
        group = "Unknown"

    sample_rows.append({
        "GSM": gsm_id,
        "Title": title,
        "Source": source,
        "Characteristics": " | ".join(char_values),
        "Group": group
    })

sample_info = pd.DataFrame(sample_rows).set_index("GSM")
sample_info = sample_info.reindex(expression.columns)
sample_info.index.name = "GSM"

save_table(sample_info.reset_index(), "sample_metadata.csv")

# ------------------------------------------------------------
# 4. Verify sample groups
# ------------------------------------------------------------

log("Checking the sample groups.")

counts = sample_info["Group"].value_counts(dropna=False)
print("\\nSample counts:")
print(counts.to_string())

unknown = sample_info[sample_info["Group"] == "Unknown"]

if not unknown.empty:
    save_table(unknown.reset_index(), "unclassified_samples.csv")
    raise RuntimeError(
        "Some samples could not be classified from the GEO metadata. "
        "See tables/unclassified_samples.csv. "
        "The analysis stopped to prevent incorrect group assignment."
    )

normal_samples = sample_info.index[
    sample_info["Group"] == "Normal"
].tolist()

tumor_samples = sample_info.index[
    sample_info["Group"] == "Tumor"
].tolist()

if len(normal_samples) != EXPECTED_NORMAL or len(tumor_samples) != EXPECTED_TUMOR:
    raise RuntimeError(
        f"Unexpected group sizes: Normal={len(normal_samples)}, "
        f"Tumor={len(tumor_samples)}. Expected Normal=17 and Tumor=104. "
        "Check sample_metadata.csv before proceeding."
    )

expression = expression[normal_samples + tumor_samples]
log("Sample grouping verified.")
expression.to_csv(DATA_DIR / "expression_matrix_GC_RMA.csv")

# ------------------------------------------------------------
# 5. Prepare probe annotation using MyGene.info
# ------------------------------------------------------------

# Instead of downloading the large GPL570 platform file from GEO, probe IDs
# are mapped through MyGene.info. Its reporter field specifically supports
# Affymetrix probe set IDs and uses NetAffx annotation.

log("Preparing Affymetrix probe annotation through MyGene.info.")

# ------------------------------------------------------------
# 6. Quality control
# ------------------------------------------------------------

log("Performing expression quality control.")

missing_fraction = expression.isna().mean(axis=1)
expression = expression.loc[missing_fraction <= 0.20].copy()

# Fill the few remaining missing values using each probe's median.
expression = expression.T.fillna(expression.median(axis=1)).T

# Remove probes with no variation.
expression = expression.loc[expression.std(axis=1) > 0]

log(f"Probes remaining after QC: {expression.shape[0]}")

plt.figure(figsize=(15, 6))
sns.boxplot(data=expression, color="lightsteelblue", fliersize=0)
plt.xticks(rotation=90)
plt.ylabel("Log2 GC-RMA expression")
plt.title("GSE42568 expression distribution")
plt.tight_layout()
plt.savefig(PLOT_DIR / "expression_boxplot.png", dpi=300)
plt.close()

# ------------------------------------------------------------
# 7. Principal component analysis
# ------------------------------------------------------------

log("Calculating PCA.")

pca_matrix = expression.T
scaled = StandardScaler().fit_transform(pca_matrix)

pca_model = PCA(n_components=2)
coordinates = pca_model.fit_transform(scaled)

pca_table = pd.DataFrame({
    "GSM": pca_matrix.index,
    "PC1": coordinates[:, 0],
    "PC2": coordinates[:, 1],
    "Group": sample_info.loc[pca_matrix.index, "Group"].values
})

save_table(pca_table, "PCA_coordinates.csv")

plt.figure(figsize=(8, 6))
sns.scatterplot(
    data=pca_table,
    x="PC1",
    y="PC2",
    hue="Group",
    s=70
)
plt.title("PCA of GSE42568 samples")
plt.tight_layout()
plt.savefig(PLOT_DIR / "PCA_plot.png", dpi=300)
plt.close()

# ------------------------------------------------------------
# 8. Differential expression
# ------------------------------------------------------------

log("Running differential expression analysis.")

normal_values = expression[normal_samples].to_numpy()
tumor_values = expression[tumor_samples].to_numpy()

test = ttest_ind(
    tumor_values,
    normal_values,
    axis=1,
    equal_var=False,
    nan_policy="omit"
)

p_values = np.asarray(test.pvalue, dtype=float)

log_fold_change = (
    np.nanmean(tumor_values, axis=1)
    - np.nanmean(normal_values, axis=1)
)

valid = np.isfinite(p_values)
adjusted = np.full(p_values.shape, np.nan)

adjusted[valid] = multipletests(
    p_values[valid],
    method="fdr_bh"
)[1]

de = pd.DataFrame({
    "PROBE": expression.index.astype(str),
    "logFC": log_fold_change,
    "pvalue": p_values,
    "adj.P.Val": adjusted,
    "Mean_Normal": np.nanmean(normal_values, axis=1),
    "Mean_Tumor": np.nanmean(tumor_values, axis=1)
})

de = de.sort_values("adj.P.Val")
save_table(de, "differential_expression_all_probes.csv")

log("Differential expression completed.")

# ------------------------------------------------------------
# 9. Probe annotation through MyGene.info
# ------------------------------------------------------------

log("Mapping GPL570 Affymetrix probe IDs to gene symbols with MyGene.info.")

probe_ids = de["PROBE"].astype(str).drop_duplicates().tolist()
cache_file = DATA_DIR / "GPL570_MyGene_probe_annotation.csv"

if cache_file.exists() and cache_file.stat().st_size > 0:
    annotation = pd.read_csv(cache_file, dtype=str).fillna("")
    cached_probes = set(annotation["PROBE"].astype(str))
    if not set(probe_ids).issubset(cached_probes):
        log("Annotation cache is incomplete. Querying missing probes.")
        missing_probes = [x for x in probe_ids if x not in cached_probes]
    else:
        missing_probes = []
else:
    annotation = pd.DataFrame(columns=["PROBE", "SYMBOL", "ENTREZID"])
    cached_probes = set()
    missing_probes = probe_ids

if missing_probes:
    log(f"Submitting {len(missing_probes)} probe IDs to MyGene.info in batches.")
    annotation_rows = annotation.to_dict("records")
    endpoint = "https://mygene.info/v3/query"
    batch_size = 500

    for batch_start in range(0, len(missing_probes), batch_size):
        batch = missing_probes[batch_start:batch_start + batch_size]
        batch_number = batch_start // batch_size + 1
        total_batches = (len(missing_probes) + batch_size - 1) // batch_size
        log(f"MyGene.info batch {batch_number}/{total_batches} ({len(batch)} probes).")

        response_data = None
        last_error = None
        for attempt in range(1, 4):
            try:
                response = requests.post(
                    endpoint,
                    params={
                        "scopes": "reporter",
                        "fields": "reporter,symbol,entrezgene",
                        "species": "human"
                    },
                    data={"q": __import__("json").dumps(batch)},
                    timeout=90
                )
                response.raise_for_status()
                response_data = response.json()
                last_error = None
                break
            except Exception as exc:
                last_error = exc
                log(f"MyGene.info request failed on attempt {attempt}: {exc}")
                time.sleep(2 * attempt)

        if last_error is not None:
            raise RuntimeError(
                "MyGene.info could not complete the probe annotation request. "
                "The expression matrix and previous annotation cache are retained. "
                f"Last error: {last_error}"
            ) from last_error

        for item in response_data:
            probe = str(item.get("query", "")).strip()
            if not probe:
                continue

            symbol = item.get("symbol", "")
            entrez = item.get("entrezgene", "")

            if isinstance(symbol, list):
                symbol = symbol[0] if symbol else ""
            if isinstance(entrez, list):
                entrez = entrez[0] if entrez else ""

            annotation_rows.append({
                "PROBE": probe,
                "SYMBOL": clean_annotation(symbol),
                "ENTREZID": str(entrez) if entrez not in (None, "") else ""
            })

        # Save progress after every batch so an interrupted run can resume.
        annotation = pd.DataFrame(annotation_rows)
        annotation = annotation.drop_duplicates(subset="PROBE", keep="first")
        annotation.to_csv(cache_file, index=False)

    annotation = pd.DataFrame(annotation_rows)
    annotation = annotation.drop_duplicates(subset="PROBE", keep="first")
    annotation.to_csv(cache_file, index=False)

annotation["PROBE"] = annotation["PROBE"].astype(str)
annotation["SYMBOL"] = annotation["SYMBOL"].apply(clean_annotation)
annotation["ENTREZID"] = annotation["ENTREZID"].apply(clean_annotation)

annotated = de.merge(annotation, on="PROBE", how="left")
annotated = annotated[
    annotated["SYMBOL"].notna()
    & (annotated["SYMBOL"] != "")
].copy()

save_table(annotated, "annotated_probe_results.csv")

# One representative probe per gene: the probe with the smallest adjusted p-value.
gene_results = (
    annotated
    .sort_values("adj.P.Val")
    .drop_duplicates(subset="SYMBOL")
    .copy()
)

save_table(gene_results, "differential_expression_gene_level.csv")

log(f"Mapped genes: {gene_results['SYMBOL'].nunique()}")

# ------------------------------------------------------------
# 10. Significant genes
# ------------------------------------------------------------

significant = gene_results[
    (gene_results["adj.P.Val"] < PADJ_CUTOFF)
    & (gene_results["logFC"].abs() >= LOGFC_CUTOFF)
].copy()

upregulated = significant[significant["logFC"] > 0].copy()
downregulated = significant[significant["logFC"] < 0].copy()

save_table(significant, "significant_genes.csv")
save_table(upregulated, "upregulated_genes.csv")
save_table(downregulated, "downregulated_genes.csv")

log(f"Significant genes: {len(significant)}")
log(f"Upregulated genes: {len(upregulated)}")
log(f"Downregulated genes: {len(downregulated)}")

# ------------------------------------------------------------
# 11. Volcano plot
# ------------------------------------------------------------

log("Creating volcano plot.")

volcano = gene_results.copy()
volcano["Status"] = "Not significant"

volcano.loc[
    (volcano["adj.P.Val"] < PADJ_CUTOFF)
    & (volcano["logFC"] >= LOGFC_CUTOFF),
    "Status"
] = "Upregulated"

volcano.loc[
    (volcano["adj.P.Val"] < PADJ_CUTOFF)
    & (volcano["logFC"] <= -LOGFC_CUTOFF),
    "Status"
] = "Downregulated"

volcano["minus_log10_padj"] = -np.log10(
    volcano["adj.P.Val"].clip(lower=1e-300)
)

plt.figure(figsize=(9, 7))
sns.scatterplot(
    data=volcano,
    x="logFC",
    y="minus_log10_padj",
    hue="Status",
    alpha=0.7,
    s=25
)
plt.axhline(-np.log10(PADJ_CUTOFF), linestyle="--", color="grey")
plt.axvline(LOGFC_CUTOFF, linestyle="--", color="grey")
plt.axvline(-LOGFC_CUTOFF, linestyle="--", color="grey")
plt.xlabel("Log2 fold change")
plt.ylabel("-Log10 adjusted p-value")
plt.title("GSE42568: breast cancer versus normal")
plt.tight_layout()
plt.savefig(PLOT_DIR / "volcano_plot.png", dpi=300)
plt.savefig(PLOT_DIR / "volcano_plot.pdf")
plt.close()

# ------------------------------------------------------------
# 12. Heatmap
# ------------------------------------------------------------

log("Creating heatmap.")

top = significant.sort_values("adj.P.Val").head(N_TOP_GENES)

if len(top) >= 2:
    probes = top["PROBE"].astype(str).tolist()
    heat = expression.loc[probes].copy()

    heat = heat.sub(heat.mean(axis=1), axis=0)
    heat = heat.div(heat.std(axis=1).replace(0, 1), axis=0)

    plt.figure(figsize=(15, 9))
    sns.heatmap(
        heat,
        cmap="vlag",
        center=0,
        xticklabels=True,
        yticklabels=True
    )
    plt.title("Top differentially expressed probes")
    plt.xlabel("Samples")
    plt.ylabel("Probes")
    plt.xticks(rotation=90)
    plt.tight_layout()
    plt.savefig(PLOT_DIR / "top_genes_heatmap.png", dpi=300)
    plt.close()

# ------------------------------------------------------------
# 13. Select available Enrichr libraries
# ------------------------------------------------------------

log("Checking available Enrichr libraries.")

try:
    libraries = gp.get_library_name()
except Exception as error:
    libraries = []
    log(f"Could not retrieve Enrichr libraries: {error}")


def select_library(possible_names):
    for exact_name in possible_names:
        if exact_name in libraries:
            return exact_name

    for pattern in possible_names:
        for library in libraries:
            if pattern.lower() in library.lower():
                return library

    return None


go_bp = select_library([
    "GO_Biological_Process_2023",
    "GO_Biological_Process"
])

go_mf = select_library([
    "GO_Molecular_Function_2023",
    "GO_Molecular_Function"
])

go_cc = select_library([
    "GO_Cellular_Component_2023",
    "GO_Cellular_Component"
])

kegg = select_library([
    "KEGG_2021_Human",
    "KEGG_2022_Human",
    "KEGG_2023_Human",
    "KEGG_2024_Human",
    "KEGG_2025_Human",
    "KEGG"
])

print("\nEnrichr libraries selected:")
print("GO BP:", go_bp)
print("GO MF:", go_mf)
print("GO CC:", go_cc)
print("KEGG:", kegg)

# ------------------------------------------------------------
# 14. Over-representation analysis
# ------------------------------------------------------------

background = sorted(
    set(gene_results["SYMBOL"].dropna().astype(str))
)

up_genes = sorted(set(upregulated["SYMBOL"].dropna().astype(str)))
down_genes = sorted(set(downregulated["SYMBOL"].dropna().astype(str)))
all_sig_genes = sorted(set(significant["SYMBOL"].dropna().astype(str)))


def run_enrichment(genes, gene_sets, label):
    if gene_sets is None:
        log(f"Skipping {label}: no matching Enrichr library was found.")
        return

    if len(genes) < 5:
        log(f"Skipping {label}: fewer than five genes.")
        return

    log(f"Running enrichment: {label}")

    try:
        result = gp.enrichr(
            gene_list=genes,
            gene_sets=gene_sets,
            background=background,
            organism="Human",
            outdir=None,
            cutoff=1.0
        )

        result_table = result.results

        if result_table is None or result_table.empty:
            log(f"No terms returned for {label}.")
            return

        save_table(result_table, f"{label}.csv")
        make_enrichment_plot(
            result_table,
            label,
            f"{label}_dotplot.png"
        )

    except Exception as error:
        log(f"Enrichment failed for {label}: {error}")


libraries_to_run = [
    ("GO_BP", go_bp),
    ("GO_MF", go_mf),
    ("GO_CC", go_cc),
    ("KEGG", kegg)
]

for name, library in libraries_to_run:
    run_enrichment(up_genes, library, f"{name}_UP")
    run_enrichment(down_genes, library, f"{name}_DOWN")
    run_enrichment(all_sig_genes, library, f"{name}_ALL")

# ------------------------------------------------------------
# 15. GSEA
# ------------------------------------------------------------

log("Preparing ranked gene list for GSEA.")

ranking = (
    gene_results[["SYMBOL", "logFC"]]
    .dropna()
    .groupby("SYMBOL", as_index=False)["logFC"]
    .mean()
    .sort_values("logFC", ascending=False)
)

ranking = ranking[
    np.isfinite(ranking["logFC"])
]

ranking.to_csv(TABLE_DIR / "GSEA_ranked_genes.csv", index=False)


def run_gsea(ranked_data, gene_sets, label):
    if gene_sets is None:
        log(f"Skipping {label}: no matching gene set library.")
        return

    if len(ranked_data) < 100:
        log(f"Skipping {label}: fewer than 100 ranked genes.")
        return

    log(f"Running GSEA: {label}")

    try:
        result = gp.prerank(
            rnk=ranked_data[["SYMBOL", "logFC"]],
            gene_sets=gene_sets,
            min_size=10,
            max_size=500,
            permutation_num=N_PERMUTATIONS,
            seed=RANDOM_SEED,
            threads=4,
            outdir=None,
            verbose=True
        )

        if result.res2d is None or result.res2d.empty:
            log(f"No GSEA results for {label}.")
            return

        save_table(result.res2d, f"{label}.csv")
        make_enrichment_plot(
            result.res2d,
            label,
            f"{label}_dotplot.png"
        )

    except Exception as error:
        log(f"GSEA failed for {label}: {error}")


run_gsea(ranking, go_bp, "GSEA_GO_BP")
run_gsea(ranking, go_mf, "GSEA_GO_MF")
run_gsea(ranking, go_cc, "GSEA_GO_CC")
run_gsea(ranking, kegg, "GSEA_KEGG")

# ------------------------------------------------------------
# 16. Save summary and software information
# ------------------------------------------------------------

summary = [
    "GSE42568 analysis summary",
    "=========================",
    f"GEO accession: {GEO_ID}",
    f"Platform: {PLATFORM_ID}",
    "Probe annotation: MyGene.info reporter mapping (Affymetrix NetAffx)",
    "Organism: Homo sapiens",
    "Comparison: breast cancer versus normal breast tissue",
    "Expression values: processed log2 GC-RMA",
    "",
    f"Normal samples: {len(normal_samples)}",
    f"Tumor samples: {len(tumor_samples)}",
    f"Probes after quality control: {len(expression)}",
    f"Mapped genes: {len(gene_results)}",
    f"Significant genes: {len(significant)}",
    f"Upregulated genes: {len(upregulated)}",
    f"Downregulated genes: {len(downregulated)}",
    "",
    f"Adjusted p-value threshold: {PADJ_CUTOFF}",
    f"Absolute log2 fold-change threshold: {LOGFC_CUTOFF}",
    "Differential expression: Welch's t-test",
    "Multiple testing correction: Benjamini-Hochberg",
    "",
    "This analysis uses processed microarray data.",
    "The Python t-test workflow is not equivalent to limma.",
    "Interpret enrichment results in light of the study design and gene universe."
]

with open(OUT_DIR / "analysis_summary.txt", "w", encoding="utf-8") as handle:
    handle.write("\n".join(summary))

with open(OUT_DIR / "software_versions.txt", "w", encoding="utf-8") as handle:
    handle.write(f"Python: {sys.version}\n")
    for package in ("pandas", "numpy", "scipy", "statsmodels", "gseapy", "requests"):
        module = __import__(package)
        handle.write(f"{package}: {getattr(module, '__version__', 'unknown')}\n")

log("Analysis finished.")
log(f"Results folder: {OUT_DIR}")
