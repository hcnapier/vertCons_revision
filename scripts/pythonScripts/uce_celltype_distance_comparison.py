"""
Compare UCE embedding distances for cell types across multiple datasets.

Workflow:
  1. (Assumes you've already run UCE on each dataset, producing .h5ad files
     with UCE embeddings in .obsm["X_uce"].)
  2. Load and merge the embedded datasets, and map each specific cell type
     to a broad class (BROAD_CELL_TYPES).
  3. Correct for study-level batch effects (STUDY_CORRECTION; see
     apply_study_correction()), optionally followed by per-species centering.
  4. Compute cell-type centroid distances by species (pooling all datasets
     from the same species together).
  5. Compute a same-type-vs-different-type separation score.
  6. Run a study-controlled diagnostic that isolates genuine species/
     cell-type separation from study/technology batch effects, using the
     subset of datasets that share a single study (see
     study_controlled_diagnostic()).
  7. Score study mixing within each cell type, and species separation within
     the diagnostic study, for raw UCE and each study correction
     (run_mixing_checks()).
  8. Optionally write within-cell-type pairwise cell-cell distances, at the
     specific and/or broad cell type level (PAIRWISE_LEVELS).
  9. Save distance heatmaps (specific or broad cell types, optionally
     restricted to a selected subset; HEATMAP_LEVEL / HEATMAP_CELL_TYPES)
     and a UMAP colored by study / cell type / species.

python uce_celltype_distance_comparison.py

Options can also be set on the command line, e.g.:
  # choose the study correction (none, mean, celltype, project)
  python uce_celltype_distance_comparison.py --study-correction project
  # also mean-center each species after the study correction
  python uce_celltype_distance_comparison.py --center-species
  # broad cell types, only trophoblast and immune
  python uce_celltype_distance_comparison.py --heatmap-level broad \
      --heatmap-cell-types trophoblast immune
  # specific cell types, only a few trophoblast subtypes
  python uce_celltype_distance_comparison.py --heatmap-level specific \
      --heatmap-cell-types ctb evt stb
  # write both pairwise files
  python uce_celltype_distance_comparison.py --pairwise-levels specific broad
"""
import gzip
import os
import argparse
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy.spatial.distance import pdist, squareform
from sklearn.metrics import pairwise_distances
from sklearn.neighbors import NearestNeighbors
import matplotlib.pyplot as plt

# ============================== CONFIG ======================================

# Paths to UCE-embedded .h5ad files (output of eval_single_anndata /
# uce-eval-single-anndata — each should already have .obsm["X_uce"]).
# DATASET_PATHS = {
#     "dataset1": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded/Canis_lupus_familiaris_uce_adata.h5ad",
#     "dataset2": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded/Capra_hircus_uce_adata.h5ad",
#     "dataset3": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded/Homo_sapiens_uce_adata.h5ad",
#     "dataset4": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded/Macaca_fascicularis_uce_adata.h5ad",
#     "dataset5": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded/Mus_musculus_uce_adata.h5ad",
#     "dataset6": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded/Oryctolagus_cuniculus_uce_adata.h5ad",
#     "dataset7": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded/Rattus_norvegicus_shrutx_uce_adata.h5ad",
#     "dataset8": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded/Sus_scrofa_uce_adata.h5ad",
# }
# DATASET_PATHS = {
#     "dataset1": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoTrophSubset/Canis_lupus_familiaris_uce_adata.h5ad",
#     "dataset2": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoTrophSubset/Capra_hircus_uce_adata.h5ad",
#     "dataset3": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoTrophSubset/Homo_sapiens_uce_adata.h5ad",
#     "dataset4": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoTrophSubset/Macaca_fascicularis_uce_adata.h5ad",
#     "dataset5": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoTrophSubset/Mus_musculus_uce_adata.h5ad",
#     "dataset6": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoTrophSubset/Oryctolagus_cuniculus_uce_adata.h5ad",
#     "dataset7": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoTrophSubset/Rattus_norvegicus_shrutx_uce_adata.h5ad",
#     "dataset8": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoTrophSubset/Sus_scrofa_uce_adata.h5ad",
# }
DATASET_PATHS = {
    "dataset1": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoStbSubset/Canis_lupus_familiaris_uce_adata.h5ad",
    "dataset2": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoStbSubset/Capra_hircus_uce_adata.h5ad",
    "dataset3": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoStbSubset/Homo_sapiens_uce_adata.h5ad",
    "dataset4": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoStbSubset/Macaca_fascicularis_uce_adata.h5ad",
    "dataset5": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoStbSubset/Mus_musculus_uce_adata.h5ad",
    "dataset6": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoStbSubset/Oryctolagus_cuniculus_uce_adata.h5ad",
    "dataset7": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoStbSubset/Rattus_norvegicus_shrutx_uce_adata.h5ad",
    "dataset8": "/work/hcn4/260630_vertCons_wd/scTrx/uceEmbedded_MacEndoStbSubset/Sus_scrofa_uce_adata.h5ad",
}

# Name of the .obs column holding cell type labels in EACH dataset.
CELL_TYPE_COLS = {
    "dataset1": "napierCellTypes",
    "dataset2": "napierCellTypes",
    "dataset3": "napierCellTypes",
    "dataset4": "napierCellTypes",
    "dataset5": "napierCellTypes",
    "dataset6": "napierCellTypes",
    "dataset7": "napierCellTypes",
    "dataset8": "napierCellTypes",
}

# Species of each dataset (used only for bookkeeping/reporting here — UCE
# tokenizes genes via ESM2 protein embeddings rather than gene symbols, so
# it aligns homologous genes across species internally. No ortholog
# filtering needed; just make sure you ran UCE itself with the correct
# --species flag for each dataset when you generated the embeddings).
SPECIES = {
    "dataset1": "dog",
    "dataset2": "goat",
    "dataset3": "human",
    "dataset4": "macaque",
    "dataset5": "mouse",
    "dataset6": "rabbit",
    "dataset7": "rat",
    "dataset8": "pig",
}


# Order species should appear in the species-organized heatmap — e.g. by
# phylogenetic distance from human (closest first). Use the exact species
# names you set in SPECIES above. Any species present in your data but NOT
# listed here gets appended at the end (alphabetically), with a warning —
# it won't be silently dropped, just placed at the back.
SPECIES_PHYLO_ORDER = [
    "human",
    "macaque",
    "rat",
    "mouse",
    "rabbit",
    "pig",
    "goat",
    "dog"
]

# Study/publication each dataset came from
STUDY = {
    "dataset1": "Tan",
    "dataset2": "Tan",
    "dataset3": "Tsang",
    "dataset4": "Wang",
    "dataset5": "Jiang",
    "dataset6": "Tan",
    "dataset7": "Iqbal",
    "dataset8": "Tan"
}

# Sequencing/profiling technology used for each dataset
TECHNOLOGY = {
    "dataset1": "BGISEQ",
    "dataset2": "BGISEQ",
    "dataset3": "Illumina",
    "dataset4": "Illumina",
    "dataset5": "Illumina",
    "dataset6": "BGISEQ",
    "dataset7": "Illumina",
    "dataset8": "BGISEQ"
}

# Order cell types should appear in the cell-type-organized heatmap — e.g.
# by Cell Ontology (CL) hierarchy (broad lineage groupings together, related
# types adjacent). Use the exact lowercased values that end up in
# cell_type_std (i.e. however your CELL_TYPE_COLS values look after
# .str.strip().str.lower()). Anything present in your data but not listed
# here gets appended at the end (alphabetically), with a warning.
CELL_TYPE_ONTOLOGY_ORDER = [
    "ctb",
    "evt",
    "invasive",
    "stb",
    "s-tgc",
    "spt",
    "gc",
    "unc",
    "bnc",
    "epi",
    "stro",
    "mes",
    "endo",
    "leu",
    "bcell",
    "tcell",
    "nkcells",
    "mono",
    "mac",
    "dc",
    "neu"
]

# --- Cell type relabeling ---
# Merge or rename cell type labels right after loading, before anything else
# (distances, heatmaps, pairwise files, UMAP). Keys are the old labels and
# values the new ones, both lowercased as in cell_type_std. The original label
# is kept in .obs["cell_type_original"]. Set RELABEL_CELL_TYPES = False (or
# pass --no-relabel) to use the labels as they are.
RELABEL_CELL_TYPES = True
CELL_TYPE_RELABEL = {
    "invasive": "evt",
}

# Broad class for each cell_type_std label (lowercased, as in CELL_TYPE_ONTOLOGY_ORDER).
# Labels not listed here become "unassigned" and are skipped (with a warning).
BROAD_CELL_TYPES = {
    # trophoblast
    "ctb": "trophoblast", "evt": "trophoblast", "invasive": "trophoblast",
    "stb": "trophoblast", "s-tgc": "trophoblast", "spt": "trophoblast",
    "gc": "trophoblast", "unc": "trophoblast", "bnc": "trophoblast",
    # maternal / fetal non-trophoblast
    "epi": "epithelial",
    "stro": "stromal", "mes": "stromal",
    "endo": "endothelial",
    # immune
    "leu": "immune", "bcell": "immune", "tcell": "immune", "nkcells": "immune",
    "mono": "immune", "mac": "macrophage", "dc": "immune", "neu": "immune",
}

# Order broad cell types appear in broad-level heatmaps. None = derived
# automatically from CELL_TYPE_ONTOLOGY_ORDER + BROAD_CELL_TYPES (each broad
# class placed where its first specific type appears). Set a list to override.
BROAD_CELL_TYPE_ORDER = None

# --- Heatmap options ---
# Which cell type level the centroid heatmaps are drawn at:
#   "specific": one row/column per species | specific cell type (cell_type_std)
#   "broad":    one row/column per species | broad cell type (BROAD_CELL_TYPES),
#               i.e. centroids are averaged over all cells of that broad class.
HEATMAP_LEVEL = "broad"

# Optional subset of cell types to show in the heatmaps. Names must be at the
# HEATMAP_LEVEL level (specific labels like ["ctb", "evt", "stb"] when
# HEATMAP_LEVEL = "specific"; broad labels like ["trophoblast", "immune"]
# when HEATMAP_LEVEL = "broad"). Matching is case-insensitive. When set, the
# cell types appear in the heatmaps in the order you list them here.
# None = show all cell types.
HEATMAP_CELL_TYPES = ["trophoblast", "macrophage", "endothelial"]

# --- Pairwise cell-cell distance export ---
WRITE_PAIRWISE_DISTANCES = True
# Which pairwise files to write (either or both):
#   "specific" -> {OUT_PREFIX}_pairwise.csv(.gz): pairs of cells sharing the
#                 same specific cell type.
#   "broad"    -> {OUT_PREFIX}_pairwise_broad.csv(.gz): pairs of cells sharing
#                 the same broad cell type (they may differ in specific type;
#                 both specific types are recorded as cell_type1 / cell_type2).
PAIRWISE_LEVELS = ["broad"]
PAIRWISE_MAX_CELLS_PER_CELL_TYPE = 5000   # cap for "specific" file; None = all cells (rows grow as n^2!)
PAIRWISE_MAX_CELLS_PER_BROAD_TYPE = 5000  # cap for "broad" file; None = all cells (rows grow as n^2!)
PAIRWISE_COMPRESS = True                  # write .csv.gz
PAIRWISE_CHUNK_ROWS = 500                 # rows of the distance matrix held in memory at once
PAIRWISE_SEED = 0

# Distance metric for comparisons: "euclidean" or "cosine"
METRIC = "cosine"

# --- Study correction ---
# How to remove study-level batch effects before computing distances, UMAP,
# and scores. Can also be set per run with --study-correction.
#   "none":     use raw X_uce.
#   "mean":     subtract each study's overall mean embedding. Simple, but that
#               mean depends on the study's cell-type composition, so a study
#               that is mostly trophoblast and one that is mostly immune get
#               shifted by different amounts for reasons that aren't batch.
#   "celltype": one shift per study, estimated WITHIN cell types: the average,
#               over cell types shared with other studies (equal weight each),
#               of how far the study's centroid for that type sits from the
#               cross-study centroid of the same type. Like limma's
#               removeBatchEffect with cell type protected. Recommended default.
#   "project":  find the few directions along which study centroids differ
#               within cell types, and remove those directions from every
#               cell. Also handles study effects that differ between cell
#               types. Stronger — check the "% of total cell variance" it
#               reports, and the species check in the mixing table.
# NOTE: human, macaque, mouse and rat each come from a single study, so for
# them study and species are the same variable. Every study correction also
# removes whatever is uniform across all cell types of those species; only
# cell-type-specific species differences survive.
STUDY_CORRECTION = "mean"

# Cell type labels used to estimate the study effect for "celltype" and
# "project": "broad_cell_type" (more types shared across studies) or
# "cell_type_std" (finer, but fewer types are shared).
STUDY_CORRECTION_CT_KEY = "broad_cell_type"

# A (study, cell type) group needs at least this many cells to be used when
# estimating study effects.
STUDY_CORRECTION_MIN_CELLS = 20

# "project" only: number of directions to remove. None = as many as needed to
# explain STUDY_PROJECTION_VAR_FRAC of the within-cell-type study offsets.
STUDY_PROJECTION_N_DIMS = None
STUDY_PROJECTION_VAR_FRAC = 0.9

# If True, also compute the study corrections you did NOT pick, so the
# study-controlled diagnostic and the mixing table compare all of them side
# by side. Only STUDY_CORRECTION is used for distances, heatmaps, pairwise
# files and the UMAP; the extra embeddings are dropped before the .h5ad is
# saved. Each one is a full copy of the embedding in memory. --no-compare
# turns this off.
COMPARE_STUDY_CORRECTIONS = False

# If True, mean-center each species' embeddings (subtract that species'
# overall mean vector from every one of its cells) AFTER the study
# correction. Can also be set per run with --center-species /
# --no-center-species. Because every species except the Tan ones comes from
# a single study, this mostly undoes the point of a study-only correction.
CENTER_BY_SPECIES = False

# --- Study-controlled diagnostic ---
# Which .obs["study"] value to use as the "study-controlled" subset for
# study_controlled_diagnostic() and the species check in run_mixing_checks()
# — i.e. a study that profiled multiple species together (so study/
# technology are held constant and any remaining same-vs-different-type
# separation reflects genuine species/cell-type biology, not a study batch
# effect). If None, the script auto-picks the study with the most distinct
# species (ties broken alphabetically) and prints what it picked.
DIAGNOSTIC_STUDY = "Tan"

# --- Mixing check ---
# kNN mixing score computed separately inside each cell type, so studies
# having different cell-type compositions doesn't count as poor mixing.
# 1 = as mixed as random, 0 = completely separated. Reported for study
# (want higher after correction) and for species within DIAGNOSTIC_STUDY
# (want it to stay low: that's real biology).
RUN_MIXING_CHECK = True
MIXING_CT_KEY = "broad_cell_type"
MIXING_K = 30
MIXING_MAX_CELLS_PER_TYPE = 5000

# Where to save outputs
OUT_PREFIX = "/work/hcn4/260630_vertCons_wd/scTrx/uce_distances/261208_studyCenter_stbSubset"

# =============================================================================

# .obs column holding each cell type level
LEVEL_COLS = {"specific": "cell_type_std", "broad": "broad_cell_type"}

# .obsm key and plot-title label for each study correction
STUDY_CORRECTION_REPS = {"mean": "X_uce_study_centered",
                         "celltype": "X_uce_study_ctcentered",
                         "project": "X_uce_study_projected"}
STUDY_CORRECTION_LABELS = {"mean": "study mean-centered",
                           "celltype": "cell-type-aware study centering",
                           "project": "study directions projected out"}

# Cell type labels never used to estimate study effects or mixing
SKIP_LABELS = {"unassigned", "nan", ""}


def load_and_merge(dataset_paths, cell_type_cols, species_map, study_map, technology_map,
                   relabel=None):
    """Load each embedded dataset, standardize cell type column name, tag
    dataset origin, species, study, and technology, and concatenate into
    one AnnData. relabel: optional {old label: new label} dict applied to
    cell_type_std (lowercased); the pre-relabel label is kept in
    .obs['cell_type_original']."""
    relabel = {str(k).strip().lower(): str(v).strip().lower()
               for k, v in (relabel or {}).items()}
    adatas = []
    for name, path in dataset_paths.items():
        a = sc.read_h5ad(path)
        if "X_uce" not in a.obsm:
            raise ValueError(f"{name} ({path}) has no .obsm['X_uce'] — "
                              f"make sure you ran UCE on it first.")
        ct_col = cell_type_cols[name]
        if ct_col not in a.obs:
            raise ValueError(f"{name}: column '{ct_col}' not found in .obs. "
                              f"Available columns: {list(a.obs.columns)}")
        a.obs["cell_type_original"] = a.obs[ct_col].astype(str).str.strip().str.lower()
        a.obs["cell_type_std"] = a.obs["cell_type_original"].replace(relabel)
        n_changed = int((a.obs["cell_type_std"] != a.obs["cell_type_original"]).sum())
        if n_changed:
            moved = (a.obs.loc[a.obs["cell_type_std"] != a.obs["cell_type_original"],
                               "cell_type_original"].value_counts())
            print(f"{name}: relabeled {n_changed} cell(s): "
                  + ", ".join(f"{old} -> {relabel[old]} ({n})" for old, n in moved.items()))
        a.obs["dataset"] = name
        a.obs["species"] = species_map.get(name, "unknown")
        a.obs["study"] = study_map.get(name, "unknown")
        a.obs["technology"] = technology_map.get(name, "unknown")
        # keep only what we need to avoid var mismatch issues on concat
        a = ad.AnnData(X=a.X, obs=a.obs[["cell_type_std", "cell_type_original", "dataset",
                                          "species", "study", "technology"]].copy(),
                        obsm={"X_uce": a.obsm["X_uce"]})
        adatas.append(a)

    combined = ad.concat(adatas, join="outer", label="batch", index_unique="-")
    unused = sorted(set(relabel) - set(combined.obs["cell_type_original"].astype(str)))
    if unused:
        print(f"NOTE: CELL_TYPE_RELABEL entries {unused} matched no cells.")
    combined.obs["group"] = (combined.obs["species"].astype(str) + " | " +
                              combined.obs["cell_type_std"].astype(str))
    n_species = combined.obs["species"].nunique()
    print(f"Loaded {combined.n_obs} cells across {len(dataset_paths)} datasets "
          f"({n_species} species, "
          f"{combined.obs['study'].nunique()} studies, "
          f"{combined.obs['technology'].nunique()} technologies), "
          f"{combined.obs['cell_type_std'].nunique()} unique cell type labels.")
    return combined


def add_broad_cell_type(combined, broad_map):
    """Map cell_type_std to a broad class in .obs['broad_cell_type'].
    Fine types missing from broad_map become 'unassigned' (reported, then skipped
    in broad-level heatmaps, the broad pairwise file and study-effect estimates)."""
    combined.obs["broad_cell_type"] = (combined.obs["cell_type_std"].astype(str)
                                       .map(broad_map).fillna("unassigned"))
    unmapped = combined.obs.loc[combined.obs["broad_cell_type"] == "unassigned",
                                "cell_type_std"].value_counts()
    if len(unmapped):
        print(f"WARNING: {len(unmapped)} cell type(s) have no entry in BROAD_CELL_TYPES and "
              f"will be skipped at the broad level:\n{unmapped.to_string()}")
    print("Cells per broad cell type:\n"
          + combined.obs["broad_cell_type"].value_counts().to_string())
    return combined


# ------------------------------ study correction -----------------------------

def center_by_group(combined, key, use_rep="X_uce", out_rep=None):
    """
    Subtract each group's mean embedding (groups defined by .obs[key], e.g.
    "species" or "study") from every one of its cells. Reads .obsm[use_rep]
    and stores the result in .obsm[out_rep], leaving the input untouched so
    corrected vs. uncorrected results can be compared without re-loading.
    """
    if key not in combined.obs:
        raise ValueError(f"Can't center by '{key}': column not in .obs.")
    out_rep = out_rep or f"{use_rep}_{key}_centered"
    X = np.asarray(combined.obsm[use_rep])
    labels = combined.obs[key].astype(str).to_numpy()
    X_centered = np.empty_like(X)

    for g in np.unique(labels):
        mask = labels == g
        X_centered[mask] = X[mask] - X[mask].mean(axis=0, keepdims=True)

    combined.obsm[out_rep] = X_centered
    print(f"Per-{key} centering applied: subtracted each {key}'s mean embedding "
          f"({len(np.unique(labels))} groups) from its cells, {use_rep} -> "
          f".obsm['{out_rep}'].")
    return combined


def _study_celltype_offsets(X, study, ct, min_cells=20, min_studies=2):
    """Offsets of each (study, cell type) centroid from that cell type's
    reference centroid. Reference = unweighted mean of the per-study
    centroids, so a large study doesn't define it. Only cell types with
    >= min_cells cells in >= min_studies studies are used (a cell type seen in
    one study carries no information about the study effect).
    Returns ([(study, cell type, n_cells, offset vector), ...], shared types)."""
    df = pd.DataFrame({"study": study, "ct": ct})
    df = df[~df["ct"].isin(SKIP_LABELS)]
    n = df.groupby(["study", "ct"]).size()
    n = n[n >= min_cells]
    studies_per_ct = n.groupby(level="ct").size()
    shared = sorted(studies_per_ct[studies_per_ct >= min_studies].index)

    offsets = []
    for c in shared:
        cents = {s: X[(study == s) & (ct == c)].mean(axis=0)
                 for s in n.xs(c, level="ct").index}
        ref = np.mean(list(cents.values()), axis=0)
        for s, v in cents.items():
            offsets.append((s, c, int(n[(s, c)]), v - ref))
    return offsets, shared


def _report_shared(shared, offsets, study, ct_key):
    print(f"Cell types ({ct_key}) shared by 2+ studies, used to estimate study "
          f"effects: {shared}")
    used = {o[0] for o in offsets}
    unused = sorted(set(np.unique(study)) - used)
    if unused:
        print(f"WARNING: studies {unused} share no cell type with another study; "
              f"they are left uncorrected.")


def center_by_study_celltype_aware(combined, use_rep="X_uce", ct_key="broad_cell_type",
                                   study_key="study", out_rep="X_uce_study_ctcentered",
                                   min_cells=20):
    """Subtract one shift vector per study, estimated within cell types.
    Each study's shift = mean over its shared cell types (equal weight) of
    (study's centroid for that type - cross-study centroid for that type)."""
    X = np.asarray(combined.obsm[use_rep], dtype=np.float64)
    study = combined.obs[study_key].astype(str).to_numpy()
    ct = combined.obs[ct_key].astype(str).to_numpy()
    offsets, shared = _study_celltype_offsets(X, study, ct, min_cells)
    _report_shared(shared, offsets, study, ct_key)

    Xc = X.copy()
    for s in np.unique(study):
        vecs = [o[3] for o in offsets if o[0] == s]
        if vecs:
            Xc[study == s] -= np.mean(vecs, axis=0)
    combined.obsm[out_rep] = Xc.astype(np.float32)
    print(f"Cell-type-aware study centering ({ct_key}): {use_rep} -> .obsm['{out_rep}']")
    return combined


def project_out_study_subspace(combined, use_rep="X_uce", ct_key="broad_cell_type",
                               study_key="study", out_rep="X_uce_study_projected",
                               n_dims=None, var_frac=0.9, min_cells=20):
    """Remove the directions along which studies differ within cell types.
    Stacks all (study, cell type) offset vectors, takes their top singular
    directions (n_dims, or enough to explain var_frac of the offsets), and
    projects those directions out of every cell around the global mean.
    The removed directions are kept in .uns[f'{out_rep}_directions']."""
    X = np.asarray(combined.obsm[use_rep], dtype=np.float64)
    study = combined.obs[study_key].astype(str).to_numpy()
    ct = combined.obs[ct_key].astype(str).to_numpy()
    offsets, shared = _study_celltype_offsets(X, study, ct, min_cells)
    _report_shared(shared, offsets, study, ct_key)
    if not offsets:
        raise ValueError("No cell type is shared by 2+ studies; nothing to estimate from.")

    D = np.stack([o[3] for o in offsets])
    _, S, Vt = np.linalg.svd(D, full_matrices=False)
    frac = S ** 2 / (S ** 2).sum()
    k = n_dims or int(np.searchsorted(np.cumsum(frac), var_frac) + 1)
    k = min(k, len(S))
    V = Vt[:k].T

    mu = X.mean(axis=0, keepdims=True)
    removed = np.linalg.norm((X - mu) @ V, axis=1) ** 2
    total = np.linalg.norm(X - mu, axis=1) ** 2
    Xp = X - (X - mu) @ V @ V.T
    combined.obsm[out_rep] = Xp.astype(np.float32)
    combined.uns[f"{out_rep}_directions"] = V.astype(np.float32)
    print(f"Projected out {k} study direction(s) ({100 * frac[:k].sum():.1f}% of the "
          f"within-cell-type study offsets; {100 * removed.sum() / total.sum():.2f}% of "
          f"total cell variance): {use_rep} -> .obsm['{out_rep}']")
    return combined


def run_study_correction(combined, method, use_rep="X_uce"):
    """Apply one study correction ("mean", "celltype" or "project") to
    .obsm[use_rep], writing .obsm[STUDY_CORRECTION_REPS[method]]."""
    out_rep = STUDY_CORRECTION_REPS[method]
    if method == "mean":
        return center_by_group(combined, "study", use_rep=use_rep, out_rep=out_rep)
    if method == "celltype":
        return center_by_study_celltype_aware(
            combined, use_rep=use_rep, ct_key=STUDY_CORRECTION_CT_KEY, out_rep=out_rep,
            min_cells=STUDY_CORRECTION_MIN_CELLS)
    if method == "project":
        return project_out_study_subspace(
            combined, use_rep=use_rep, ct_key=STUDY_CORRECTION_CT_KEY, out_rep=out_rep,
            n_dims=STUDY_PROJECTION_N_DIMS, var_frac=STUDY_PROJECTION_VAR_FRAC,
            min_cells=STUDY_CORRECTION_MIN_CELLS)
    raise ValueError(f"Unknown study correction '{method}'. "
                     f"Use one of: none, {', '.join(STUDY_CORRECTION_REPS)}.")


def apply_study_correction(combined, method, center_species):
    """Apply the chosen study correction, then optionally species centering.
    Returns (combined, rep name to use downstream, plot-title suffix)."""
    print(f"\n--- Study correction: {method} ---")
    rep, parts = "X_uce", []
    if method != "none":
        combined = run_study_correction(combined, method)
        rep = STUDY_CORRECTION_REPS[method]
        parts.append(STUDY_CORRECTION_LABELS[method])
    if center_species:
        n_studies_per_species = combined.obs.groupby("species", observed=True)["study"].nunique()
        if method != "none" and (n_studies_per_species <= 1).all():
            print("NOTE: every species comes from a single study, so species centering after "
                  "the study correction removes each study's remaining mean shift as well. "
                  "Use --no-center-species for a study-only correction.")
        out_rep = "X_uce_centered" if rep == "X_uce" else f"{rep}_species_centered"
        combined = center_by_group(combined, "species", use_rep=rep, out_rep=out_rep)
        rep = out_rep
        parts.append("species-centered")
    label = f" ({', '.join(parts)})" if parts else ""
    print(f"Distances, heatmaps, pairwise files and UMAP use .obsm['{rep}'].")
    return combined, rep, label


def add_comparison_reps(combined, chosen):
    """Compute every study correction other than `chosen` (from raw X_uce) so
    the diagnostics can compare them. Returns (combined, list of rep names)."""
    added = []
    for method in STUDY_CORRECTION_REPS:
        if method == chosen:
            continue
        print(f"\n(For comparison only) study correction: {method}")
        combined = run_study_correction(combined, method)
        added.append(STUDY_CORRECTION_REPS[method])
    return combined, added


# ------------------------------ ordering helpers -----------------------------

def _make_rank_lookup(order_list, label_for_warning):
    """
    Build a dict mapping each value in order_list to its rank (0, 1, 2, ...).
    Returns a function that looks up any value's rank, falling back to
    (len(order_list), value) for anything not in order_list — i.e. unlisted
    values sort after all listed ones, alphabetically among themselves.
    """
    ranks = {val: i for i, val in enumerate(order_list)}
    warned = set()

    def rank(value):
        if value not in ranks:
            if value not in warned:
                print(f"WARNING: '{value}' not found in your {label_for_warning} "
                      f"ordering list — placing it at the end. Add it to the "
                      f"CONFIG list if you want explicit control over its position.")
                warned.add(value)
            return (len(order_list), value)
        return (ranks[value], "")

    return rank


def broad_cell_type_order(broad_map, specific_order, explicit_order=None):
    """Order of broad cell types for heatmaps: explicit_order if given, else each
    broad class in the position of its first specific type in specific_order."""
    if explicit_order is not None:
        return list(explicit_order)
    return list(dict.fromkeys(broad_map[c] for c in specific_order if c in broad_map))


def resolve_heatmap_cell_types(combined, level, selected):
    """Validate a user selection of cell types for the heatmap against the labels
    present at `level` ("specific" or "broad"). Returns the cleaned list (in the
    order given, duplicates removed), or None if nothing was selected."""
    if not selected:
        return None
    if level not in LEVEL_COLS:
        raise ValueError(f"HEATMAP_LEVEL must be one of {list(LEVEL_COLS)}, got '{level}'.")
    col = LEVEL_COLS[level]
    present = set(combined.obs[col].astype(str).unique())
    sel = list(dict.fromkeys(str(s).strip().lower() for s in selected))
    missing = [s for s in sel if s not in present]
    if missing:
        other_level = "broad" if level == "specific" else "specific"
        other_present = set(combined.obs[LEVEL_COLS[other_level]].astype(str).unique())
        wrong_level = [s for s in missing if s in other_present]
        print(f"WARNING: selected cell type(s) {missing} not found at the '{level}' level "
              f"and will be ignored. Available {level} cell types: {sorted(present)}")
        if wrong_level:
            print(f"NOTE: {wrong_level} are {other_level} cell types — set HEATMAP_LEVEL = "
                  f"'{other_level}' (or --heatmap-level {other_level}) to use them.")
    keep = [s for s in sel if s in present]
    if not keep:
        raise ValueError(f"None of the selected heatmap cell types {sel} exist at the "
                         f"'{level}' level. Available: {sorted(present)}")
    print(f"Heatmap restricted to {len(keep)} {level} cell type(s): {keep}")
    return keep


# ------------------------------ distances & scores ---------------------------

def centroid_distance_matrix(combined, metric="cosine", use_rep="X_uce",
                              species_order=None, cell_type_level="specific",
                              cell_types=None, cell_type_order=None):
    """Compute pairwise distances between (species, cell_type) centroids.

    Note: if a species has multiple datasets, all their cells are pooled
    together before averaging — i.e. this collapses dataset as a grouping
    dimension entirely.

    use_rep: which .obsm key to compute distances from — "X_uce" (raw) or
    one of the study-corrected / species-centered embeddings.

    cell_type_level: "specific" (cell_type_std) or "broad" (broad_cell_type).
    At the broad level, cells with broad_cell_type "unassigned" are dropped.

    cell_types: optional list of cell types (at cell_type_level) to keep;
    centroids for all other cell types are left out. None keeps all.

    species_order: optional list giving the desired species order (e.g.
    SPECIES_PHYLO_ORDER). Species are ordered primarily by this list,
    secondarily by cell type (cell_type_order, else alphabetical). If None,
    species fall back to alphabetical.
    """
    col = LEVEL_COLS[cell_type_level]
    obs = combined.obs
    ct = obs[col].astype(str).to_numpy()
    mask = np.ones(combined.n_obs, dtype=bool)
    if cell_type_level == "broad":
        mask &= ct != "unassigned"
    if cell_types is not None:
        mask &= np.isin(ct, cell_types)
    if not mask.any():
        raise ValueError("No cells left for the centroid distance matrix after filtering.")

    labels = (obs["species"].astype(str).to_numpy() + " | " + ct)[mask]
    X = np.asarray(combined.obsm[use_rep])[mask]
    centroids = pd.DataFrame(X, index=labels).groupby(level=0).mean()

    species_rank = (_make_rank_lookup(species_order, "SPECIES_PHYLO_ORDER")
                    if species_order is not None else None)
    cell_type_rank = (_make_rank_lookup(cell_type_order, "cell type")
                      if cell_type_order is not None else None)

    def sort_key(label):
        species, cell_type = label.split(" | ", 1)
        sp_key = species_rank(species) if species_rank else (0, species)
        ct_key = cell_type_rank(cell_type) if cell_type_rank else (0, cell_type)
        return (sp_key, ct_key)

    centroids = centroids.loc[sorted(centroids.index, key=sort_key)]

    dist = squareform(pdist(centroids.values, metric=metric))
    dist_df = pd.DataFrame(dist, index=centroids.index, columns=centroids.index)
    return dist_df


def same_vs_different_type_scores(combined, metric="cosine", max_cells_per_group=500,
                                   use_rep="X_uce", verbose=True):
    """
    For each cell type present in 2+ datasets, compare:
      - distances between cells of the SAME type across DIFFERENT datasets
      - distances between cells of DIFFERENT types (pooled, across datasets)
    A well-aligned embedding should show same-type-cross-dataset distances
    noticeably smaller than different-type distances.

    Returns (same_type_dists, diff_type_dists, ratio) where ratio is
    diff_type_dists.mean() / same_type_dists.mean(), or None if there
    weren't any same-type-cross-dataset pairs to compute it from.
    """
    X = combined.obsm[use_rep]
    obs = combined.obs.reset_index(drop=True)

    rng = np.random.default_rng(0)

    def subsample_idx(mask):
        idx = np.flatnonzero(mask.values)
        if len(idx) > max_cells_per_group:
            idx = rng.choice(idx, size=max_cells_per_group, replace=False)
        return idx

    same_type_dists = []
    datasets = obs["dataset"].values
    for ct in obs["cell_type_std"].unique():
        ct_mask = obs["cell_type_std"] == ct
        if obs.loc[ct_mask, "dataset"].nunique() < 2:
            continue
        idx = subsample_idx(ct_mask)
        if len(idx) < 2:
            continue
        d = pairwise_distances(X[idx], metric=metric)
        iu = np.triu_indices_from(d, k=1)
        cross = datasets[idx][iu[0]] != datasets[idx][iu[1]]
        if cross.any():
            same_type_dists.append(d[iu][cross])

    if not same_type_dists:
        if verbose:
            print("No cell type appears in 2+ datasets — can't compute "
                  "same-type-cross-dataset scores. Check your label harmonization.")
        same_type_dists = np.array([])
    else:
        same_type_dists = np.concatenate(same_type_dists)

    # different-type pairs: sample broadly across all cells
    idx_all = subsample_idx(pd.Series(True, index=obs.index))
    d_all = pairwise_distances(X[idx_all], metric=metric)
    types_all = obs["cell_type_std"].values[idx_all]
    iu = np.triu_indices_from(d_all, k=1)
    diff_mask = types_all[iu[0]] != types_all[iu[1]]
    diff_type_dists = d_all[iu][diff_mask]

    ratio = None
    if verbose:
        print("\n--- Same-type-vs-different-type separation ---")
    if len(same_type_dists):
        if verbose:
            print(f"Same cell type, different dataset: "
                  f"mean={same_type_dists.mean():.4f}, n={len(same_type_dists)}")
    if verbose:
        print(f"Different cell type (pooled):        "
              f"mean={diff_type_dists.mean():.4f}, n={len(diff_type_dists)}")
    if len(same_type_dists):
        ratio = diff_type_dists.mean() / same_type_dists.mean()
        if verbose:
            print(f"Separation ratio (diff/same): "
                  f"{ratio:.2f}x "
                  f"(>1 means the embedding separates cell types better than "
                  f"it separates datasets)")

    return same_type_dists, diff_type_dists, ratio


def pick_diagnostic_study(combined, study_name=None):
    """Return study_name if given (after checking it exists), else the study
    with the most distinct species (ties broken alphabetically)."""
    if study_name is None:
        species_per_study = combined.obs.groupby("study", observed=True)["species"].nunique()
        candidates = species_per_study[species_per_study > 1]
        if candidates.empty:
            raise ValueError(
                "No study in your data profiles more than one species — "
                "can't build a study-controlled subset. Set DIAGNOSTIC_STUDY "
                "explicitly if this is wrong, or skip this diagnostic."
            )
        top_studies = candidates[candidates == candidates.max()].sort_index()
        study_name = top_studies.index[0]
        print(f"DIAGNOSTIC_STUDY not set — auto-picked study '{study_name}' "
              f"({candidates[study_name]} species) as the study-controlled subset.")
    if study_name not in set(combined.obs["study"]):
        raise ValueError(f"study_name '{study_name}' not found in .obs['study']. "
                          f"Available: {sorted(combined.obs['study'].unique())}")
    return study_name


def study_controlled_diagnostic(combined, study_name=None, metric="cosine",
                                 max_cells_per_group=500, reps_to_compare=None):
    """
    Isolate genuine species/cell-type separation from study/technology
    batch effects.

    The same_vs_different_type_scores() ratio computed on the FULL dataset
    is ambiguous whenever species and study are confounded (i.e. whenever
    a species only appears in one study): "same cell type, different
    dataset" pairs for those species are simultaneously "different study"
    pairs, so you can't tell whether the embedding is separating species
    biology or just a study/technology batch effect.

    This function restricts the same computation to the subset of datasets
    sharing a single `study` value that itself contains multiple species
    (e.g. several species profiled together in one paper, one technology).
    Within that subset, study and technology are held constant, so "same
    cell type, different dataset" pairs are necessarily cross-species pairs
    that share study/technology — any remaining separation there reflects
    real species/cell-type biology rather than a study artifact.

    study_name: which combined.obs["study"] value defines the
        study-controlled subset. If None, auto-picks (see
        pick_diagnostic_study). Raises if the chosen study only has one
        species (nothing to isolate).
    reps_to_compare: list of .obsm keys to compute the diagnostic for. If
        None, uses every .obsm key starting with "X_uce".

    Returns a pandas DataFrame with one row per rep, comparing the
    full-dataset ratio to the study-controlled ratio.
    """
    if reps_to_compare is None:
        reps_to_compare = [r for r in combined.obsm if r.startswith("X_uce")]

    study_name = pick_diagnostic_study(combined, study_name)

    sub = combined[combined.obs["study"] == study_name].copy()
    n_species_sub = sub.obs["species"].nunique()
    n_datasets_sub = sub.obs["dataset"].nunique()
    species_list = sorted(sub.obs["species"].unique())

    print(f"\n=== Study-controlled diagnostic: study = '{study_name}' ===")
    print(f"{n_datasets_sub} dataset(s), {n_species_sub} species: {species_list}")
    print(f"{sub.obs['technology'].nunique()} technology value(s) in this subset: "
          f"{sorted(sub.obs['technology'].unique())}")
    if n_species_sub < 2:
        raise ValueError(
            f"Study '{study_name}' only has {n_species_sub} species in this "
            f"data — there's nothing to isolate species separation from "
            f"here. Pick a different DIAGNOSTIC_STUDY."
        )
    per_species_datasets = sub.obs.groupby("species", observed=True)["dataset"].nunique()
    if (per_species_datasets > 1).any():
        print("NOTE: some species in this subset have >1 dataset, so "
              "'same cell type, different dataset' pairs within the subset "
              "aren't guaranteed to be cross-species — interpret with that "
              "in mind:\n" + per_species_datasets.to_string())
    else:
        print("Each species in this subset has exactly one dataset, so "
              "'same cell type, different dataset' pairs below are "
              "necessarily cross-species, same-study, same-technology "
              "pairs — a clean read on species/cell-type separation.")

    rows = []
    for rep in reps_to_compare:
        if rep not in combined.obsm:
            print(f"Skipping rep '{rep}': not found in combined.obsm.")
            continue
        print(f"\n--- rep = {rep} ---")
        print("Full dataset (all species, all studies):")
        _, _, full_ratio = same_vs_different_type_scores(
            combined, metric=metric, max_cells_per_group=max_cells_per_group,
            use_rep=rep, verbose=True)
        print(f"\nStudy-controlled subset ('{study_name}' only, "
              f"{n_species_sub} species):")
        _, _, sub_ratio = same_vs_different_type_scores(
            sub, metric=metric, max_cells_per_group=max_cells_per_group,
            use_rep=rep, verbose=True)
        rows.append({
            "rep": rep,
            "full_dataset_ratio": full_ratio,
            f"study_controlled_ratio ({study_name})": sub_ratio,
        })

    result = pd.DataFrame(rows)
    print("\n=== Summary: full-dataset vs. study-controlled separation ratio ===")
    print(result.to_string(index=False))
    print(
        "\nInterpretation: if the study-controlled ratio is close to the "
        "full-dataset ratio, most of the apparent cell-type separation "
        "reflects genuine species/cell-type biology rather than a study "
        "batch effect. If the study-controlled ratio collapses toward 1.0 "
        "(or is much lower than the full-dataset ratio), a substantial "
        "part of the full-dataset separation was likely driven by study/"
        "technology confounds rather than biology."
    )
    return result


def mixing_within_celltype(combined, rep="X_uce", batch_key="study",
                           ct_key="broad_cell_type", k=30, metric="cosine",
                           max_cells_per_type=5000, seed=0):
    """For each cell type, the fraction of each cell's k nearest neighbours
    (within that cell type) that come from a different batch, divided by the
    fraction expected if batches were randomly mixed. Averaged per cell type.
    1 = random mixing, 0 = complete separation. Cell types found in only one
    batch are skipped."""
    rng = np.random.default_rng(seed)
    X_all = np.asarray(combined.obsm[rep])
    b_all = combined.obs[batch_key].astype(str).to_numpy()
    ct_all = combined.obs[ct_key].astype(str).to_numpy()
    rows = []
    for c in sorted(set(ct_all) - SKIP_LABELS):
        idx = np.flatnonzero(ct_all == c)
        if len(np.unique(b_all[idx])) < 2 or len(idx) <= k:
            continue
        if len(idx) > max_cells_per_type:
            idx = rng.choice(idx, max_cells_per_type, replace=False)
        X, b = X_all[idx], b_all[idx]
        nn = NearestNeighbors(n_neighbors=k + 1, metric=metric).fit(X)
        nbr = nn.kneighbors(X, return_distance=False)[:, 1:]
        observed = (b[nbr] != b[:, None]).mean(axis=1)
        p = pd.Series(b).value_counts(normalize=True)
        expected = 1 - p[b].to_numpy()  # chance a random other cell is another batch
        rows.append({"cell_type": c, "n_cells": len(idx), "n_batches": len(p),
                     "mixing_score": float(observed.mean() / expected.mean())})
    return pd.DataFrame(rows)


def run_mixing_checks(combined, reps, study_name=None, metric="cosine"):
    """For each rep: study mixing within cell types across all data (want
    higher after correction), and species mixing within cell types inside the
    diagnostic study (want it to stay low — that's biology, not batch).
    Returns (per-cell-type table, one-row-per-rep summary)."""
    study_name = pick_diagnostic_study(combined, study_name)
    sub = combined[combined.obs["study"] == study_name]
    checks = [("study mixing (all data)", combined, "study"),
              (f"species mixing (within {study_name})", sub, "species")]
    detail, summary = [], []
    for rep in reps:
        row = {"rep": rep}
        for check, data, batch_key in checks:
            t = mixing_within_celltype(data, rep=rep, batch_key=batch_key,
                                       ct_key=MIXING_CT_KEY, k=MIXING_K, metric=metric,
                                       max_cells_per_type=MIXING_MAX_CELLS_PER_TYPE)
            if t.empty:
                row[check] = np.nan
                continue
            t.insert(0, "check", check)
            t.insert(0, "rep", rep)
            detail.append(t)
            row[check] = float(np.average(t["mixing_score"], weights=t["n_cells"]))
        summary.append(row)
    detail = pd.concat(detail, ignore_index=True) if detail else pd.DataFrame()
    summary = pd.DataFrame(summary)
    print(f"\n=== Mixing within {MIXING_CT_KEY} (1 = random, 0 = separated; "
          f"cell-weighted mean over cell types) ===")
    print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print("Want: study mixing up relative to X_uce; species mixing within "
          f"{study_name} staying low. If species mixing rises a lot, the correction "
          "is removing species biology along with the batch effect.")
    return detail, summary


# ------------------------------ plots ----------------------------------------

def plot_heatmap(dist_df, out_path, title="UCE centroid distances: species | cell type"):
    fig, ax = plt.subplots(figsize=(0.55 * len(dist_df) + 3, 0.55 * len(dist_df) + 3))
    im = ax.imshow(dist_df.values, cmap="viridis")
    ax.set_xticks(range(len(dist_df)))
    ax.set_yticks(range(len(dist_df)))
    ax.set_xticklabels(dist_df.columns, rotation=90, fontsize=30)
    ax.set_yticklabels(dist_df.index, fontsize=30)
    cbar = fig.colorbar(im, ax=ax, label="distance")
    cbar.ax.tick_params(labelsize=30)
    cbar.set_label("distance", fontsize=30)
    ax.set_title(title, fontsize=50)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"Saved heatmap to {out_path}")


def reorder_by_celltype(dist_df, cell_type_order=None, species_order=None):
    """
    Reorder a (species | cell_type) distance matrix so cell types are
    grouped together (with species nested within each cell type), instead
    of the default species-first ordering. Groups' labels are expected in
    the "species | cell_type" format produced by centroid_distance_matrix.

    cell_type_order: optional list giving the desired cell type order (e.g.
    CELL_TYPE_ONTOLOGY_ORDER, or the broad order for broad-level matrices).
    If None, falls back to alphabetical.
    species_order: optional list giving the desired species order WITHIN
    each cell type block (e.g. SPECIES_PHYLO_ORDER). If None, falls back
    to alphabetical.
    """
    cell_type_rank = (_make_rank_lookup(cell_type_order, "cell type")
                       if cell_type_order is not None else None)
    species_rank = (_make_rank_lookup(species_order, "SPECIES_PHYLO_ORDER")
                    if species_order is not None else None)

    def sort_key(label):
        species, cell_type = label.split(" | ", 1)
        ct_key = cell_type_rank(cell_type) if cell_type_rank else (0, cell_type)
        sp_key = species_rank(species) if species_rank else (0, species)
        return (ct_key, sp_key)

    new_order = sorted(dist_df.index, key=sort_key)
    # flip label order to "cell_type | species" for readability in this view
    relabeled = {lbl: " | ".join(reversed(lbl.split(" | ", 1))) for lbl in new_order}
    reordered = dist_df.loc[new_order, new_order].rename(index=relabeled, columns=relabeled)
    return reordered


def plot_umap(combined, out_path, use_rep="X_uce"):
    sc.pp.neighbors(combined, use_rep=use_rep)
    sc.tl.umap(combined)

    multi_species = combined.obs["species"].nunique() > 1
    n_panels = 3 if multi_species else 2
    fig, axes = plt.subplots(1, n_panels, figsize=(7 * n_panels, 6))

    sc.pl.umap(combined, color="study", ax=axes[0], show=False, title="Study")
    sc.pl.umap(combined, color="cell_type_std", ax=axes[1], show=False,
               title="Cell type", legend_fontsize=6)
    if multi_species:
        sc.pl.umap(combined, color="species", ax=axes[2], show=False, title="Species")

    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"Saved UMAP to {out_path}")


# ------------------------------ pairwise export ------------------------------

def _sample_evenly_by_species(obs_sub, max_cells, rng):
    """Up to max_cells positions from obs_sub, split as evenly as possible
    across species (a species with fewer cells gives its share to the others)."""
    if max_cells is None or len(obs_sub) <= max_cells:
        return np.arange(len(obs_sub))
    by_sp = {sp: np.flatnonzero((obs_sub["species"] == sp).to_numpy())
             for sp in obs_sub["species"].unique()}
    quota, remaining = {}, max_cells
    for sp in sorted(by_sp, key=lambda s: len(by_sp[s])):  # smallest species first
        share = remaining // (len(by_sp) - len(quota))
        quota[sp] = min(len(by_sp[sp]), share)
        remaining -= quota[sp]
    picked = [rng.choice(idx, quota[sp], replace=False) for sp, idx in by_sp.items()]
    return np.sort(np.concatenate(picked))


def write_pairwise_distances_by_cell_type(combined, use_rep, out_path, broad_map,
                                          level="specific", metric="cosine",
                                          max_cells=5000, chunk_rows=500, seed=0):
    """Write every unique within-cell-type cell pair (i < j) into ONE file.

    level="specific": pairs share the same specific cell type (cell_type_std).
        Columns: cellID1, cellID2, species1, species2, cell_type,
        broad_cell_type, distance.
    level="broad": pairs share the same broad cell type (broad_cell_type), so
        the two cells may have different specific types. Columns: cellID1,
        cellID2, species1, species2, cell_type1, cell_type2, broad_cell_type,
        distance. Cells with broad_cell_type 'unassigned' are skipped.

    Distances are computed in .obsm[use_rep]. Cells are capped at max_cells per
    group (sampled evenly across species); max_cells=None keeps all cells.
    out_path ending in .gz is gzip-compressed. A per-group summary is written
    next to it as <out_path stem>_summary.csv."""
    if level not in LEVEL_COLS:
        raise ValueError(f"level must be one of {list(LEVEL_COLS)}, got '{level}'.")
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    rng = np.random.default_rng(seed)
    X_all = np.asarray(combined.obsm[use_rep])
    obs = combined.obs
    group_col = LEVEL_COLS[level]
    groups = obs[group_col].astype(str)
    fine_all = obs["cell_type_std"].astype(str).to_numpy()

    if level == "specific":
        unmapped = sorted(set(groups.unique()) - set(broad_map))
        if unmapped:
            print(f"WARNING: no BROAD_CELL_TYPES entry for {unmapped}; their rows get "
                  f"broad_cell_type='unassigned'.")
        header = "cellID1,cellID2,species1,species2,cell_type,broad_cell_type,distance\n"
        skip = {"nan", ""}
    else:
        header = ("cellID1,cellID2,species1,species2,cell_type1,cell_type2,"
                  "broad_cell_type,distance\n")
        skip = {"nan", "", "unassigned"}

    print(f"\n--- Pairwise distances ({level} cell types) -> {out_path} ---")
    opener = gzip.open(out_path, "wt") if out_path.endswith(".gz") else open(out_path, "w")
    summary = []
    with opener as fh:
        fh.write(header)
        for ct in sorted(groups.unique()):
            if ct in skip:
                continue
            pos = np.flatnonzero((groups == ct).to_numpy())
            keep = _sample_evenly_by_species(obs.iloc[pos], max_cells, rng)
            pos = pos[keep]
            n = len(pos)
            if n < 2:
                print(f"Skipping {level} cell type '{ct}': fewer than 2 cells.")
                continue
            n_pairs = n * (n - 1) // 2
            broad = broad_map.get(ct, "unassigned") if level == "specific" else ct
            ids = obs.index.to_numpy()[pos]
            species = obs["species"].astype(str).to_numpy()[pos]
            fine = fine_all[pos]
            n_sp = len(set(species))
            if n_sp < 2:
                print(f"NOTE: '{ct}' is found in only one species ({species[0]}); "
                      f"it contributes no cross-species pairs.")
            X = X_all[pos]
            if level == "specific":
                print(f"'{ct}' ({broad}): {n} cells ({n_sp} species) -> {n_pairs:,} pairs")
            else:
                print(f"'{ct}': {n} cells ({n_sp} species, {len(set(fine))} specific types) "
                      f"-> {n_pairs:,} pairs")
            for start in range(0, n - 1, chunk_rows):
                stop = min(start + chunk_rows, n - 1)
                D = pairwise_distances(X[start:stop], X[start:], metric=metric)
                # keep only j > i within the global index (upper triangle)
                r, c = np.nonzero(np.arange(start, n)[None, :] > np.arange(start, stop)[:, None])
                i, j = r + start, c + start
                cols = {"cellID1": ids[i], "cellID2": ids[j],
                        "species1": species[i], "species2": species[j]}
                if level == "specific":
                    cols["cell_type"] = ct
                else:
                    cols["cell_type1"] = fine[i]
                    cols["cell_type2"] = fine[j]
                cols["broad_cell_type"] = broad
                cols["distance"] = D[r, c]
                pd.DataFrame(cols).to_csv(fh, header=False, index=False, float_format="%.6g")
            row = {"cell_type" if level == "specific" else "broad_cell_type": ct}
            if level == "specific":
                row["broad_cell_type"] = broad
            else:
                row["specific_cell_types"] = pd.Series(fine).value_counts().to_dict()
            row.update({"n_cells": n, "n_pairs": n_pairs, "n_species": n_sp,
                        "cells_per_species": pd.Series(species).value_counts().to_dict()})
            summary.append(row)
    summary = pd.DataFrame(summary)
    base = out_path
    for suffix in (".csv.gz", ".csv"):
        if base.endswith(suffix):
            base = base[:-len(suffix)]
            break
    summary_path = base + "_summary.csv"
    summary.to_csv(summary_path, index=False)
    total = int(summary["n_pairs"].sum()) if len(summary) else 0
    print(f"Wrote {total:,} pairs to {out_path} "
          f"(level={level}, metric={metric}, space={use_rep}); per-group counts in "
          f"{summary_path}.")
    return summary


# ------------------------------ main -----------------------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description="Compare UCE embedding distances across species and cell types.")
    p.add_argument("--study-correction", choices=["none"] + list(STUDY_CORRECTION_REPS),
                   default=STUDY_CORRECTION,
                   help=f"Study batch correction (default: STUDY_CORRECTION = "
                        f"'{STUDY_CORRECTION}')")
    p.add_argument("--center-species", action=argparse.BooleanOptionalAction,
                   default=CENTER_BY_SPECIES,
                   help="Mean-center each species after the study correction "
                        f"(default: CENTER_BY_SPECIES = {CENTER_BY_SPECIES})")
    p.add_argument("--no-compare", action="store_true",
                   help="Don't compute the other study corrections for the diagnostic and "
                        "mixing tables")
    p.add_argument("--heatmap-level", choices=sorted(LEVEL_COLS), default=HEATMAP_LEVEL,
                   help="Draw heatmaps at the 'specific' or 'broad' cell type level "
                        f"(default: HEATMAP_LEVEL = '{HEATMAP_LEVEL}')")
    p.add_argument("--heatmap-cell-types", nargs="+", default=HEATMAP_CELL_TYPES,
                   metavar="CELL_TYPE",
                   help="Only show these cell types in the heatmaps (names at the "
                        "--heatmap-level level; shown in the order given). "
                        "Default: HEATMAP_CELL_TYPES (None = all)")
    p.add_argument("--no-relabel", action="store_true",
                   help="Skip CELL_TYPE_RELABEL (e.g. keep 'invasive' separate from 'evt')")
    p.add_argument("--pairwise-levels", nargs="+", default=PAIRWISE_LEVELS,
                   choices=sorted(LEVEL_COLS) + ["none"],
                   help="Which pairwise distance files to write: 'specific', 'broad', both, "
                        f"or 'none' (default: PAIRWISE_LEVELS = {PAIRWISE_LEVELS})")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(OUT_PREFIX)), exist_ok=True)
    relabel = CELL_TYPE_RELABEL if (RELABEL_CELL_TYPES and not args.no_relabel) else None
    combined = load_and_merge(DATASET_PATHS, CELL_TYPE_COLS, SPECIES, STUDY, TECHNOLOGY,
                              relabel=relabel)
    combined = add_broad_cell_type(combined, BROAD_CELL_TYPES)

    # --- Study correction (+ optional species centering) ---
    combined, use_rep, title_suffix = apply_study_correction(
        combined, args.study_correction, args.center_species)

    comparison_reps = []
    if COMPARE_STUDY_CORRECTIONS and not args.no_compare:
        combined, comparison_reps = add_comparison_reps(combined, args.study_correction)
    reps_to_compare = list(dict.fromkeys(["X_uce"] + [r for r in combined.obsm
                                                      if r.startswith("X_uce")]))

    # --- Pairwise cell-cell distance files (specific and/or broad) ---
    pairwise_levels = [] if "none" in args.pairwise_levels else list(dict.fromkeys(args.pairwise_levels))
    if WRITE_PAIRWISE_DISTANCES and pairwise_levels:
        ext = ".csv" + (".gz" if PAIRWISE_COMPRESS else "")
        for level in pairwise_levels:
            suffix = "_pairwise" if level == "specific" else "_pairwise_broad"
            max_cells = (PAIRWISE_MAX_CELLS_PER_CELL_TYPE if level == "specific"
                         else PAIRWISE_MAX_CELLS_PER_BROAD_TYPE)
            write_pairwise_distances_by_cell_type(
                combined, use_rep=use_rep, out_path=f"{OUT_PREFIX}{suffix}{ext}",
                broad_map=BROAD_CELL_TYPES, level=level, metric=METRIC,
                max_cells=max_cells, chunk_rows=PAIRWISE_CHUNK_ROWS, seed=PAIRWISE_SEED)

    # Full specific-level centroid matrix (all cell types).
    dist_df = centroid_distance_matrix(combined, metric=METRIC, use_rep=use_rep,
                                        species_order=SPECIES_PHYLO_ORDER)
    dist_df.to_csv(f"{OUT_PREFIX}_centroid_distances.csv")
    print(f"Saved centroid distance matrix to {OUT_PREFIX}_centroid_distances.csv")

    same_vs_different_type_scores(combined, metric=METRIC, use_rep=use_rep)

    diagnostic_df = study_controlled_diagnostic(
        combined, study_name=DIAGNOSTIC_STUDY, metric=METRIC,
        reps_to_compare=reps_to_compare)
    diagnostic_df.to_csv(f"{OUT_PREFIX}_study_controlled_diagnostic.csv", index=False)
    print(f"Saved study-controlled diagnostic to "
          f"{OUT_PREFIX}_study_controlled_diagnostic.csv")

    # --- Mixing check: study mixing up, species within the diagnostic study kept ---
    if RUN_MIXING_CHECK:
        mix_detail, mix_summary = run_mixing_checks(
            combined, reps_to_compare, study_name=DIAGNOSTIC_STUDY, metric=METRIC)
        mix_detail.to_csv(f"{OUT_PREFIX}_mixing_by_celltype.csv", index=False)
        mix_summary.to_csv(f"{OUT_PREFIX}_mixing_summary.csv", index=False)
        print(f"Saved mixing tables to {OUT_PREFIX}_mixing_summary.csv and "
              f"{OUT_PREFIX}_mixing_by_celltype.csv")

    # Comparison-only embeddings aren't needed past this point.
    for rep in comparison_reps:
        del combined.obsm[rep]
        combined.uns.pop(f"{rep}_directions", None)

    # --- Heatmaps: specific or broad level, optionally a selected subset ---
    heatmap_level = args.heatmap_level
    selected = resolve_heatmap_cell_types(combined, heatmap_level, args.heatmap_cell_types)
    if selected is not None:
        ct_order = selected  # user's listed order
    elif heatmap_level == "broad":
        ct_order = broad_cell_type_order(BROAD_CELL_TYPES, CELL_TYPE_ONTOLOGY_ORDER,
                                         BROAD_CELL_TYPE_ORDER)
    else:
        ct_order = CELL_TYPE_ONTOLOGY_ORDER

    heat_df = centroid_distance_matrix(combined, metric=METRIC, use_rep=use_rep,
                                        species_order=SPECIES_PHYLO_ORDER,
                                        cell_type_level=heatmap_level,
                                        cell_types=selected, cell_type_order=ct_order)

    # Default run (specific, all types) keeps the original file names.
    tag = "" if heatmap_level == "specific" else "_broad"
    if selected is not None:
        tag += "_selected"
    level_word = "broad cell type" if heatmap_level == "broad" else "cell type"
    subset_note = f" [{len(selected)} selected]" if selected is not None else ""
    if tag:
        heat_df.to_csv(f"{OUT_PREFIX}_centroid_distances{tag}.csv")
        print(f"Saved heatmap centroid distance matrix to "
              f"{OUT_PREFIX}_centroid_distances{tag}.csv")

    plot_heatmap(heat_df, f"{OUT_PREFIX}_heatmap{tag}.png",
                 title=f"UCE centroid distances: species (phylogenetic order) | "
                       f"{level_word}{subset_note}{title_suffix}")

    heat_df_by_celltype = reorder_by_celltype(heat_df, cell_type_order=ct_order,
                                               species_order=SPECIES_PHYLO_ORDER)
    order_word = "selected order" if selected is not None else "ontology order"
    plot_heatmap(heat_df_by_celltype, f"{OUT_PREFIX}_heatmap_by_celltype{tag}.png",
                 title=f"UCE centroid distances: {level_word} ({order_word}) | "
                       f"species{subset_note}{title_suffix}")

    plot_umap(combined, f"{OUT_PREFIX}_umap.png", use_rep=use_rep)

    combined.uns["study_correction"] = {"method": args.study_correction,
                                        "center_species": bool(args.center_species),
                                        "rep_used": use_rep,
                                        "ct_key": STUDY_CORRECTION_CT_KEY}
    combined.write_h5ad(f"{OUT_PREFIX}_combined.h5ad")
    print(f"Saved merged AnnData to {OUT_PREFIX}_combined.h5ad")


if __name__ == "__main__":
    main()
