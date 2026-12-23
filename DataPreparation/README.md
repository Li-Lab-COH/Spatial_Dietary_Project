# DataPreparation

Turns the legacy segmented dataset (`data/segmentedData_original/combined_adata.h5ad`) into one SpatialData zarr
per project (**MycCaP** and **SKO**), with the same layout as the CAR_T project, and runs the QC evaluation.

**Env:** `spatial_cpu_py311` (miniforge: spatialdata 0.6.1, zarr 3, the same as the CAR_T store).
**Run from this folder**, with the `Li_Lab_2TB` drive mounted.

| # | Notebook | Reads | Writes |
|---|---|---|---|
| – | `dp_config.py` | – | paths, TMA → Space Ranger run registry, `PROJECTS`, `EXCLUDED_TMAS` (imported by every notebook) |
| 01 | `01_inventory_and_validation.ipynb` | original h5ad, gpkg, barcode mappings, hires PNGs | inventory tables and figures in `docs/reports/2026-12-22_segmented_dataset_inventory/` |
| 02 | `02_add_scalefactors_to_uns.ipynb` | original h5ad | `data/segmentedData_prepared/combined_adata_prepared.h5ad` (all 6 TMAs; `uns['spatial'][TMA]['scalefactors']`, `obsm['spatial']`, `obsm['spatial_um']`, QC columns) |
| 03 | `03_build_spatialdata_zarr.ipynb` | prepared h5ad, gpkg, hires PNGs | `data/zarrFiles/{PROJECT}_segmentation.zarr`; run once with `PROJECT = "MycCaP"` and once with `"SKO"` |
| 04 | `04_qc_evaluation.ipynb` | prepared h5ad, Space Ranger `metrics_summary.csv` | QC tables and figures in `docs/reports/.../qc/` |

## Projects (decided 2026-12-22)

| Project | TMAs | Notes |
|---|---|---|
| MycCaP | F07834, F07835, F07836 | balanced: one mouse per condition (RT, CRRT, KDRT, LFRT) per slide |
| SKO (single knockout, PTEN+/-) | F07837, F07838 | RT, CRRT, LGIRT |
| *excluded* | F07833 | serial section of F07834 (same block, same 4 mice) |

The prepared h5ad keeps all six TMAs as the master copy; the project split happens in notebook 03. The QC report
recommends excluding core **F07835_7_CRRT** (median 5 UMIs, 33 % mito). It is still in the MycCaP zarr until that is
decided.

## Gotchas

- **F07835 / F07836 use the `_swapped` Space Ranger reruns**
  (`dietary_project/data/rose_li_vishd_reruns_2025-04-25/*_swapped`). The original `SpacerangerOut`
  runs are ~5,600 px off for those two TMAs. `dp_config.TMAS` already points to the right runs.
- Segmentation used the **2 µm bins** (`square_002um`).
- Coordinates (`cx`, `cy`, polygons) are in **full-res pixels** of the H&E image registered in that run.
  Convert to hires with `tissue_hires_scalef` and to microns with `microns_per_pixel`.
- Do not use `data_by_TMA/<TMA>/<TMA>_gdf.gpkg`: `SegmentationPipeline.py` wrote those with x/y swapped.
  The `_rebinned` and `labeled_files/` versions (and the concatenated gpkg) are correct.
- `% mito` is NaN for nuclei with 0 UMIs; drop NaNs before plotting or thresholding it.
