# DataPreparation

Turns the legacy segmented dataset (`data/segmentedData_original/combined_adata.h5ad`) into a
SpatialData zarr with the same layout as the CAR_T project.

**Env:** `spatial_cpu_py311` (miniforge: spatialdata 0.6.1, zarr 3, the same as the CAR_T store).
**Run from this folder**, with the `Li_Lab_2TB` drive mounted.

| # | Notebook | Reads | Writes |
|---|---|---|---|
| – | `dp_config.py` | – | paths + TMA → Space Ranger run registry (imported by every notebook) |
| 01 | `01_inventory_and_validation.ipynb` | original h5ad, gpkg, barcode mappings, hires PNGs | tables + figures in `docs/reports/2026-12-22_segmented_dataset_inventory/` |
| 02 | `02_add_scalefactors_to_uns.ipynb` | original h5ad | `data/segmentedData_prepared/combined_adata_prepared.h5ad` (`uns['spatial'][TMA]['scalefactors']`, `obsm['spatial']`, `obsm['spatial_um']`) |
| 03 | `03_build_spatialdata_zarr.ipynb` | prepared h5ad, gpkg, hires PNGs | `data/zarrFiles/fasting_segmentation.zarr` |

Notebooks 02 and 03 both have a `SUBSET_TMAS` parameter. Set it to `["F07838"]` (the smallest TMA) for a
quick test, and point `OUT_*` somewhere disposable. A one-TMA test of 02 → 03 was run on 2026-12-22.
It passed, produced a ~200 MB zarr, and every table row matched exactly one polygon.

## Gotchas

- **F07835 / F07836 use the `_swapped` Space Ranger reruns**
  (`dietary_project/data/rose_li_vishd_reruns_2025-04-25/*_swapped`). The original `SpacerangerOut`
  runs are ~5,600 px off for those two TMAs. `dp_config.TMAS` already points to the right runs.
- Segmentation used the **2 µm bins** (`square_002um`).
- Coordinates (`cx`, `cy`, polygons) are in **full-res pixels** of the H&E image registered in that run.
  Convert to hires with `tissue_hires_scalef` and to microns with `microns_per_pixel`.
- Do not use `data_by_TMA/<TMA>/<TMA>_gdf.gpkg`: `SegmentationPipeline.py` wrote those with x/y swapped.
  The `_rebinned` and `labeled_files/` versions (and the concatenated gpkg) are correct.
