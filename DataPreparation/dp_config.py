"""
Shared paths and TMA registry for the DataPreparation notebooks.

Every notebook in this folder does `from dp_config import *`, so the
TMA -> Space Ranger run mapping lives in exactly one place.

IMPORTANT (verified 2026-12-22, see 01_inventory_and_validation.ipynb):
F07835 and F07836 were segmented against the *_swapped* Space Ranger reruns
(rose_li_vishd_reruns_2025-04-25). Their cell coordinates are ~5,600 px off in
the original SpacerangerOut runs, so scalefactors / hires images / tissue
positions for those two TMAs MUST come from the *_swapped* folders.
"""
from pathlib import Path
import json

# ----------------------------------------------------------------------------
# Roots
# ----------------------------------------------------------------------------
PROJECT_ROOT = Path("/Users/janzules/Roselab/Spatial/Simone_fasting")
DATA_DIR = PROJECT_ROOT / "data"
DOCS_DIR = PROJECT_ROOT / "docs"
REPORTS_DIR = DOCS_DIR / "reports"

DRIVE_ROOT = Path("/Volumes/Li_Lab_2TB/SpatialData")
SPACERANGER_DIR = DRIVE_ROOT / "dietary_project/data/SpacerangerOut"
RERUN_DIR = DRIVE_ROOT / "dietary_project/data/rose_li_vishd_reruns_2025-04-25"

# Copy of the Windows folder
#   C:\Users\jonan\Documents\1Work\RoseLab\Spatial\dietary_droject\data\cell_segmentation
# (WSL path /mnt/c/... in the Legacy segmentation code)
CELL_SEG_DIR = DRIVE_ROOT / "dietary/data/cell_segmentation"
CELL_SEG_BY_TMA = CELL_SEG_DIR / "data_by_TMA"

# ----------------------------------------------------------------------------
# Inputs / outputs
# ----------------------------------------------------------------------------
# combined_adata.h5ad: byte-identical (md5 a75a9625...) to
#   CELL_SEG_DIR/concatenated/combined_adata.h5ad and
#   DRIVE_ROOT/dietary_project/data/segmented_data/combined_adata.h5ad
ADATA_ORIGINAL = DATA_DIR / "segmentedData_original/combined_adata.h5ad"
GEOMETRY_GPKG = CELL_SEG_DIR / "concatenated/combined_nuclei_geometry.gpkg"

ADATA_PREPARED = DATA_DIR / "segmentedData_prepared/combined_adata_prepared.h5ad"
# Zarr outputs are per project: see project_zarr() below

# Segmentation was done on the 2 um bins (see Legacy/python/segmentation/ReBinning.ipynb)
BIN_DIR = "square_002um"

# Name of the coordinate system the zarr uses (same as the CAR_T project)
CS_NAME = "downscale_to_hires"

_PREFIX = "BANOSSM_SSM0015_1_PR_Whole_C1_VISHD_"

# ----------------------------------------------------------------------------
# TMA registry
#   slide    : slide name from docs/Confirming_Tissue_Sections Qianhua.pdf
#   run_dir  : Space Ranger run whose full-res pixel frame matches the cells
#   cores    : expected core labels with their position in the PDF screenshots
#              (TL = top-left, TR = top-right, BL = bottom-left, BR = bottom-right)
# ----------------------------------------------------------------------------
TMAS = {
    "F07833": dict(slide="RL_MycCaP TMA2 Slide#2", model="MycCaP",
                   run_dir=SPACERANGER_DIR / f"{_PREFIX}F07833_22WJCYLT3",
                   cores={"8_CRRT": "TL", "9_KDRT": "TR", "5_RT": "BL", "28_LFRT": "BR"}),
    "F07834": dict(slide="RL_MycCaP TMA2 Slide#1", model="MycCaP",
                   run_dir=SPACERANGER_DIR / f"{_PREFIX}F07834_22WJCYLT3",
                   cores={"5_RT": "TL", "8_CRRT": "TR", "28_LFRT": "BL", "9_KDRT": "BR"}),
    "F07835": dict(slide="RL_MycCaP TMA1 Slide#1", model="MycCaP",
                   run_dir=RERUN_DIR / f"{_PREFIX}F07835_22WJCYLT3_swapped",
                   cores={"2_KDRT": "TL", "27_LFRT": "TR", "7_CRRT": "BL", "3_RT": "BR"}),
    "F07836": dict(slide="RL_MycCaP TMA3 Slide#1", model="MycCaP",
                   run_dir=RERUN_DIR / f"{_PREFIX}F07836_22WJCYLT3_swapped",
                   cores={"10_CRRT": "TL", "13_KDRT": "TR", "11_RT": "BL", "29_LFRT": "BR"}),
    "F07837": dict(slide="RL_SKO TMA1 Slide#1", model="SKO",
                   run_dir=SPACERANGER_DIR / f"{_PREFIX}F07837_22WJCYLT3",
                   cores={"35_LGIRT": "TL", "37_CRRT": "TR", "31_RT": "BL", "33_LGIRT": "BR"}),
    "F07838": dict(slide="RL_SKO TMA2 Slide#1", model="SKO",
                   run_dir=SPACERANGER_DIR / f"{_PREFIX}F07838_22WJCYLT3",
                   cores={"38_CRRT": "TL", "32_RT": "TR", "34_LGIRT": "BL", "36_CRRT": "BR"}),
}
# Not part of this dataset: F07839 / F07840 are the CAR-T mRT TMA4 / TMA5 slides.

# ----------------------------------------------------------------------------
# Projects and exclusions (decided 2026-12-22)
#   Model sources: ExperimentalDesign_Simone_and_Robin.docx (FID -> slide table) and
#   RL_TMAConstruction.pdf ("MycCap Project": TMA1/2/3 mouse layout). SKO = single
#   knockout, PTEN+/- (Report.docx).
# ----------------------------------------------------------------------------
EXCLUDED_TMAS = {
    "F07833": "MycCaP TMA2 Slide#2: serial section of the same block as F07834 (same 4 mice), "
              "so not an independent sample",
}
PROJECTS = {
    "MycCaP": ["F07834", "F07835", "F07836"],
    "SKO": ["F07837", "F07838"],
}
assert all(TMAS[t]["model"] == p for p, ts in PROJECTS.items() for t in ts)
assert not set(EXCLUDED_TMAS) & {t for ts in PROJECTS.values() for t in ts}


def project_zarr(project: str) -> Path:
    return DATA_DIR / "zarrFiles" / f"{project}_segmentation.zarr"


def spatial_dir(tma: str) -> Path:
    """`<run>/outs/binned_outputs/square_002um/spatial` for the correct run."""
    return TMAS[tma]["run_dir"] / "outs/binned_outputs" / BIN_DIR / "spatial"


def load_scalefactors(tma: str) -> dict:
    with open(spatial_dir(tma) / "scalefactors_json.json") as f:
        return json.load(f)


def hires_image_path(tma: str) -> Path:
    return spatial_dir(tma) / "tissue_hires_image.png"


def core_name(tma: str, mouse: str) -> str:
    """Unique core / element name. Mice repeat across serial sections
    (F07833 & F07834 hold the same 4 mice), so the TMA id is part of the name."""
    return f"{tma}_{mouse}"


def check_inputs(verbose: bool = True) -> bool:
    """Make sure the external drive is mounted and every input exists."""
    paths = [ADATA_ORIGINAL, GEOMETRY_GPKG]
    for t in TMAS:
        paths += [spatial_dir(t) / "scalefactors_json.json", hires_image_path(t)]
    missing = [p for p in paths if not p.exists()]
    if verbose:
        print("All inputs found." if not missing else "MISSING:\n  " + "\n  ".join(map(str, missing)))
    return not missing
