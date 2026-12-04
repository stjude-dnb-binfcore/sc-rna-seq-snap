# Biological output validation

After a successful **Daedalus downstream** Sprocket run, the launcher can run
`scripts/daedalus_validate_outputs.R` when `workflow_profile.run_biological_validation`
is `true` (same opt-in rule as other `run_*` flags; the template
`project_parameters.Config.yaml` sets it to `true`).

When enabled, `launch-daedalus-sprocket.sh` emails **`CONTACT_EMAIL`** on validation
start, pass (`[daedalus] biological validation: completed`), or failure. The downstream
“completed” email is skipped if validation fails (Sprocket still succeeded).

## What it checks

| Check | When | Purpose |
|-------|------|---------|
| Metadata vs Cell Ranger | Always (if validation enabled) | `project_metadata.tsv` `ID` values match sample dirs under `data_dir` |
| Cell Ranger cell counts | Always | Non-zero estimated cells per sample |
| Upstream deliverable | `run_upstream` | `seurat_obj_merged_filtered.rds` exists; filtered cell count vs Cell Ranger totals |
| Integrative deliverable | `run_integrative` | `seurat_obj_integrated_<integration_method>.rds` exists; ncol vs upstream |
| Cluster deliverable | `run_cluster` | `seurat_obj_clusters_all.rds` under `01_cluster_cell_calling_<resolution_clustering_module>/`; cluster count at **`resolution_list_find_markers`** (metadata column); **warning if fewer than 2 clusters** |
| Cell types deliverable | `run_cell_types` | Seurat RDS at `cell-types-annotation/results/<annotations_dir_rshiny_app>/<annotations_filename_rshiny_app>` (same keys as the R Shiny app) |

Warnings (e.g. aggressive filtering) do not fail the run unless you pass `--strict`.

## Validation-only (same launcher as the full pipeline)

After outputs exist, set `run_upstream` … `run_project_updates` to **`false`**, keep
**`run_biological_validation: true`**, and turn **`true`** only on `run_*` flags for modules
you want checked.

```bash
module load R                    # dry-run
bash launch-daedalus-downstream.sh

module load R singularity        # submit from project root (sprocket not required for validation-only YAML)
bsub < scripts/submit-daedalus-launcher.lsf
```

The launcher auto-detects validation-only from YAML (no extra flags). Validation runs in its
own LSF job sized from `biological_validation_*` in `inputs/generated_downstream.json`.

Optional: `bash launch-daedalus-downstream.sh --validation-only` skips Sprocket even when other
`run_*` toggles are still `true` in YAML.

## Manual run

```bash
module load R   # or apptainer on your cluster
cd ./sc-rna-seq-snap-daedalus

bash scripts/daedalus-apptainer-rscript.sh --daedalus-root . -- \
  scripts/daedalus_validate_outputs.R \
  --daedalus-root . \
  --json out/validation/biological_validation.json
```

### Config file

The script reads **`inputs/project_parameters.generated.yaml`** when that file exists;
otherwise it falls back to **`project_parameters.Config.yaml`**. Module-specific checks
(see table above) run only when the matching **`workflow_profile.run_*`** flag is
`true` (for example `run_upstream`, `run_integrative`, `run_cluster`, `run_cell_types`).
If you edit toggles in the master Config, refresh the generated overlay before
validating so it matches what Sprocket would use:

```bash
bash launch-daedalus-downstream.sh    # dry-run: no --submit; refreshes generated YAML/inputs
```

### Seurat and where to run

Plain **`Rscript` on a login node** without Seurat still runs metadata / Cell Ranger
checks and file-existence checks, but **skips** steps that load Seurat objects (filtered
and integrated **`ncol`**, cluster metadata, cross-step cell counts).

When **Seurat** or **SeuratObject** is installed, the script **loads** upstream,
integrative, cluster, and cell-type RDS files.

### LSF resources (automatic)

With `workflow_profile.run_biological_validation: true`, `scripts/estimate-daedalus-downstream-resources.R`
scales **`biological_validation_cpu`** / **`biological_validation_memory_gb`** from sample
and cell counts (same baseline as other modules: 8 × 50k cells). After Sprocket finishes,
`launch-daedalus-sprocket.sh` submits **`scripts/submit-biological-validation-lsf.sh`**
so validation does not run inside the lightweight launcher job.

Manual run on an interactive node: use at least the estimated
`biological_validation_memory_gb` from `inputs/generated_downstream.json` (`resource_estimate`).

## Disable

```yaml
workflow_profile:
  run_biological_validation: false
```
