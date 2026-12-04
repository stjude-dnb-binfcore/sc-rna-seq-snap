# Daedalus downstream launcher

`launch-daedalus-downstream.sh` runs enabled downstream analyses from completed Cell Ranger outputs. It submits jobs through **Sprocket** using the static workflow at `workflows/daedalus_from_cellranger.wdl` (fixed in this repository—not regenerated on each launch).

Turn modules on or off with `run_*` toggles under **`workflow_profile`** in `project_parameters.Config.yaml`. Each launch copies those toggles into `inputs/sprocket_inputs.json` and writes scaled resources to `inputs/project_parameters.generated.yaml`. See [What the launcher does](#what-the-launcher-does) and [Files you edit manually](#files-you-edit-manually).

LSF CPU and memory for Sprocket runs are chosen inside the WDL workflow (not by Sprocket itself). Pre-launch estimates in `inputs/generated_downstream.json` are for visibility and config overlay only—details in [Appendix: resource estimation](#appendix-resource-estimation-r-script-vs-wdl).

---

## Prerequisites

Before launching downstream:

1. **Cell Ranger** is complete under `analyses/cellranger-analysis/results/02_cellranger_count/<parameters>/<sample>/outs`, **or** set `workflow_profile.run_cellranger: true` so `--submit` runs alignment first (static LSF scripts; not resource-scaled).
2. **Sample metadata** exists at `data/project_metadata/project_metadata.tsv`.
3. Metadata `ID` values exactly match the Cell Ranger sample directory names.
4. **Apptainer/Singularity image** is configured at `resource_profile.container_image` in `project_parameters.Config.yaml` (default: `<root_dir>/rstudio_4.4.0_seurat_4.4.0_latest.sif`).
5. You are on a St. Jude HPC node with **Sprocket**, **R**, and **Apptainer/Singularity** available. Singularity is installed by default on cluster nodes; load the module if your session does not have it.

---

## How to run

Run all commands from the **project root** (parent of this `scripts/` folder).

```bash
module load sprocket R
cd /path/to/sc-rna-seq-snap-daedalus   # repo or deployed copy
```

### Step 1 — Dry run (validate; no LSF submit)

With no flags, the launcher refreshes generated YAML/inputs, checks the WDL, and validates Sprocket inputs—it does **not** submit jobs.

If `workflow_profile.run_cellranger: true` and alignments are **not** on disk yet, dry-run still plans downstream resources from metadata (baseline cells/sample) and **skips** `sprocket validate` until outputs exist. Use `--submit` to run Cell Ranger, then estimate resources and launch Sprocket after alignment completes.

```bash
bash launch-daedalus-downstream.sh
```

Proceed to a submit path only after dry-run succeeds (and `sprocket validate` passes when Cell Ranger outputs exist).

### Step 2 — Submit the launcher on LSF (**recommended for very long runs**)

Give the **launcher + Sprocket driver** their own LSF job so they are not tied to a login-node session. Edit `#BSUB` lines in `scripts/submit-daedalus-launcher.lsf` for queue, walltime, or memory if needed.

```bash
bsub scripts/submit-daedalus-launcher.lsf
```

Optional `bsub` overrides without editing the file, e.g. `-q long -W 120:00` or `-P myaccount` before the script path.

Prefer **`bash scripts/submit-daedalus-launcher.sh`** when HPCF ignores `#BSUB` memory and defaults to 2.5 GB (reads `launcher_memory_gb` from `inputs/generated_downstream.json`).

### Validation only (existing outputs, no Sprocket)

Use this when module results are already on disk and you only want **biological output checks** (`daedalus_validate_outputs.R`)—for example after a finished downstream run, or to re-check deliverables without re-running Sprocket.

1. In `project_parameters.Config.yaml`, set `workflow_profile.run_biological_validation: true`.
2. **Dry-run** (refresh estimates; no LSF): `module load R` then `bash launch-daedalus-downstream.sh` (the launcher auto-detects validation-only from YAML) or `bash launch-daedalus-downstream.sh --validation-only`.
3. **Submit on LSF** with memory/CPU scaled from `biological_validation_*` in `inputs/generated_downstream.json`:

```bash
module load R 
bash scripts/submit-daedalus-validation-only.sh
bash scripts/submit-daedalus-validation-only.sh --refresh-estimate   # dry-run estimator first
```

Logs: `daedalus-validation-only.log` / `.err` in the project root. The wrapper runs `launch-daedalus-downstream.sh --validation-only --submit`; heavy validation runs in a separate job via `submit-biological-validation-lsf.sh` (same as post-Sprocket validation). Details: `workflows/BIOLOGICAL_VALIDATION.md`.

You can also use `bsub scripts/submit-daedalus-launcher.lsf` when YAML is validation-only only; `submit-daedalus-validation-only.sh` is a convenience wrapper with validation-sized `#BSUB` requests.

### Option 1 — tmux or screen (interactive HPC)

Use a **named session** so the launcher keeps running after you detach. Run [Step 1](#step-1--dry-run-validate-no-lsf-submit) once (outside tmux or inside); you do **not** need to dry-run before every submit if inputs are already valid.

```bash
tmux new -s daedalus
```

Inside the tmux pane:

```bash
cd /path/to/sc-rna-seq-snap-daedalus
module load sprocket R
bash launch-daedalus-downstream.sh --submit
```

Detach: **Ctrl+b**, then **d**. Reattach: `tmux attach -t daedalus`.

You should see `[daedalus] Daedalus downstream: submitted` in the scrollback. Per-module emails follow while **`sprocket run` is still running** (see [Email notifications](#email-notifications)).

### Option 2 — nohup (background log file)

Same as tmux for surviving logout, but easier to lose track of the launcher PID. Prefer tmux or [Step 2](#step-2--submit-the-launcher-on-lsf-recommended-for-very-long-runs) unless you already use nohup routinely.

```bash
nohup bash launch-daedalus-downstream.sh --submit > daedalus-launch.log 2>&1 &
echo "Launcher PID: $!"
tail -f daedalus-launch.log
```

Do **not** treat this as fire-and-forget: if the launcher PID disappears while `bjobs` still shows `daedalus*` module jobs, the run is **orphaned** (see [Troubleshooting](#troubleshooting)).

### How orchestration works (read this once)

| Layer | Where it runs | How long it must stay up |
|-------|----------------|---------------------------|
| **Sprocket driver** | Node where you start the launcher (login node, tmux, or LSF job from Step 2) | **Entire** downstream run—often many hours |
| **Each module** (upstream, cluster, …) | **LSF compute** nodes | Until that module’s job finishes |

Sprocket submits each module to LSF and waits for the workflow graph to finish. If the **driver** exits early (login-node limits, OOM, killed shell, lost session), LSF jobs can still **succeed** while the pipeline **never schedules the next module**, module/workflow **emails stop**, and resource collection may not run. That is an **environment + launch** issue, not failed R analysis.

**`tmux` / `nohup`** only protect you from **logging out** of SSH. They do **not** guarantee the login node will keep `sprocket run` alive for a full day. For long runs, prefer **[Step 2 (LSF)](#step-2--submit-the-launcher-on-lsf-recommended-for-very-long-runs)** or **Option 1 (tmux)** for visibility.

### Monitoring (any submit path)

| What | How |
|------|-----|
| LSF module jobs | `bjobs -u "$USER" -J 'daedalus*'` |
| LSF launcher job (Step 2) | `bjobs -J daedalus-launcher`; `tail -f daedalus-launch.log` |
| Sprocket driver | `pgrep -u "$USER" -af sprocket`; tmux pane or `daedalus-launch.log` |
| Run progress on disk | `out/runs/daedalus_from_cellranger/` — new folders under `calls/` per module |
| Email | `CONTACT_EMAIL` in YAML; see [Email notifications](#email-notifications) |
| Task stderr (example) | `tail -f out/runs/daedalus_from_cellranger/<run_id>/calls/<task>/attempts/0/stderr` |

Every submission disables Sprocket call caching because shared directories are passed as `String` paths, so changes to their contents are not represented in the cache key.

---

## Email notifications

Set **`CONTACT_EMAIL`** in `project_parameters.Config.yaml` before launch.

When you use `--submit`, `launch-daedalus-sprocket.sh` starts **`monitor-daedalus-task-emails.sh`** in the background and sends workflow-level mail via **`daedalus-notify-email.sh`**. Per-module start/complete messages are sent while the **Sprocket driver process is still running** and polling the run directory. LSF job mail for individual tasks is wired through Sprocket/BSUB settings in `inputs/sprocket.generated.toml` where applicable.

**Emails stop or never arrive if:**

- The Sprocket driver exited early (login node, OOM, orphaned nohup run)—see [How orchestration works](#how-orchestration-works-read-this-once).
- `mailx` / `mail` is unavailable on the node where notifications are sent.
- `CONTACT_EMAIL` is missing (the launcher falls back to a placeholder and warns).

For tmux-only runs, missing emails usually mean the driver died, not that analysis failed. Confirm with `pgrep -u "$USER" -af sprocket` and disk progress under `out/runs/daedalus_from_cellranger/`.

---

## Module dependencies

The WDL uses `after` clauses to enforce module order. See [`workflows/MODULE_DEPENDENCIES.md`](../workflows/MODULE_DEPENDENCIES.md) for the full diagram including FastQC, Cell Ranger, and **project-updates**.

```text
summary → upstream → integrative (opt) → cluster → contamination (opt)
       → cell_types → rshiny → project_updates (opt)
       cell_types ─┬→ clone (opt)   } parallel; nothing downstream waits on these
                   └→ de_go (opt)   }
```

When a data-producing prerequisite is disabled, its expected result files must already exist on disk.

For **standard project runs**, choose modules with `workflow_profile` in `project_parameters.Config.yaml`; editing WDL is not required. Workflow structure changes are **maintainer-level**—see [Appendix: architecture](#appendix-architecture-daedalus-wdl-sprocket) and `workflows/MODULE_DEPENDENCIES.md`.

---

## What the launcher does

Each run performs these steps in order:

| Step | Script or command | Output |
|------|-------------------|--------|
| 1. Estimate resources | `scripts/estimate-daedalus-downstream-resources.R` | `<root_dir>/inputs/project_parameters.generated.yaml`, `inputs/generated_downstream.json`, `inputs/sprocket_inputs.json` |
| 2. Render Sprocket config | `scripts/render-sprocket-config.sh` | `inputs/sprocket.generated.toml` |
| 3. Check WDL | `sprocket check workflows/daedalus_from_cellranger.wdl` | — |
| 4. Validate inputs | `sprocket validate workflows/daedalus_from_cellranger.wdl @inputs/sprocket_inputs.json --config inputs/sprocket.generated.toml` | — |
| 5. Submit (if not dry-run) | `sprocket run ... --output-dir <daedalus-root>/out --no-call-cache` (set explicitly in `launch-daedalus-sprocket.sh`) | LSF jobs under `<daedalus-root>/out/` |
| 6. Collect resource usage (after `--submit` only) | `scripts/collect-resource-usage.sh --daedalus-root . --latest --json` | `out/resource_usage/` |

The pre-launch estimator counts samples, reads Cell Ranger `metrics_summary.csv`, applies tiered CPU/memory and `future_globals_*` (baseline 8 samples × 50k cells, plus 20% LSF memory headroom), and copies `workflow_profile` toggles into Sprocket inputs. **WDL/Sprocket LSF requests** are applied at workflow runtime by `estimate_downstream_resources`—see [Appendix: resource estimation](#appendix-resource-estimation-r-script-vs-wdl).

---

## YAML config: which file is used?

| How you launch | Launcher | Config file used |
|----------------|----------|------------------|
| **WDL / Sprocket** | `bash launch-daedalus-downstream.sh --submit` or `bash scripts/launch-daedalus-sprocket.sh` | `<root_dir>/inputs/project_parameters.generated.yaml` |
| **Full LSF chain** | `bash launch_full_pipeline.sh` | `project_parameters.Config.yaml` |
| **Interactive / per-module LSF** | Run `analyses/<module>/run-*.sh` or `Rscript run-*.R` directly | `project_parameters.Config.yaml` |

- **WDL/Sprocket** sets `DAEDALUS_CONFIG_FILE` in the WDL tasks to the generated overlay (scaled resources + paths refreshed at launch).
- **All other run modes** load the master template `project_parameters.Config.yaml`.
- **FastQC and Cell Ranger** can be turned on with `workflow_profile.run_fastqc` / `run_cellranger`. They use static LSF scripts and read the master YAML directly. Standalone Cell Ranger: `cd analyses/cellranger-analysis && bsub < submit-multiple-jobs.sh`.

Module scripts load config through `scripts/daedalus_read_config.R` and `scripts/daedalus-read-config.sh` ([Appendix: config helpers](#appendix-config-helpers-r-and-bash)).

---

## Files you edit manually

### `project_parameters.Config.yaml` (master template — **edit this**)

The launcher **does not overwrite** this file; it writes a generated overlay instead.

| Section | What to set |
|---------|-------------|
| Project paths | `root_dir`, `data_dir`, `metadata_dir` — use absolute paths for your project. |
| `workflow_profile` | Turn modules on/off (`run_fastqc`, `run_cellranger`, `run_upstream`, `run_integrative`, `run_cluster`, etc.). |
| `resource_profile.container_image` | Full path to the Seurat Apptainer `.sif` if not at the default under `<root_dir>`. |
| `CONTACT_EMAIL` | Address for workflow and module notifications. |
| Biology / QC | Upstream filters, integration, clustering, annotation, etc. — see inline YAML comments. |

---

## Files you should not edit

Regenerated on each launch:

| File | Reason |
|------|--------|
| `<root_dir>/inputs/project_parameters.generated.yaml` | Runtime config overlay (master + scaled resources) |
| `inputs/generated_downstream.json` | Resource estimate snapshot |
| `inputs/sprocket_inputs.json` | Flat inputs for `sprocket validate` / `sprocket run` |
| `inputs/sprocket.generated.toml` | Runtime Sprocket configuration |

---

## Scripts in this folder

| Script | Purpose |
|--------|---------|
| `launch-daedalus-sprocket.sh` | Main orchestrator (estimate → render config → check → validate → run → resource report) |
| `launch-daedalus-preprocessing-lsf.sh` | Optional FastQC and Cell Ranger via static LSF (`run_fastqc` / `run_cellranger`) |
| `submit-daedalus-launcher.lsf` | LSF wrapper for long runs — [Step 2](#step-2--submit-the-launcher-on-lsf-recommended-for-very-long-runs) |
| `submit-daedalus-launcher.sh` | Same as `.lsf` but passes `-M` / `rusage[mem=…]` in MB from `launcher_memory_gb` (when HPCF ignores `#BSUB` memory) |
| `submit-daedalus-validation-only.sh` | LSF wrapper for [validation only](#validation-only-existing-outputs-no-sprocket)—no Sprocket; submits `launch-daedalus-downstream.sh --validation-only --submit` with `biological_validation_*` sizing |
| `submit-biological-validation-lsf.sh` | Scaled LSF job that runs `daedalus_validate_outputs.R` (used after Sprocket or from the validation-only launcher path) |
| `estimate-daedalus-downstream-resources.R` | Cell Ranger metrics → pre-launch YAML/JSON |
| `render-sprocket-config.sh` | Writes `inputs/sprocket.generated.toml` |
| `monitor-daedalus-task-emails.sh` | Per-module start/complete emails while Sprocket runs |
| `daedalus-notify-email.sh` | Sends workflow/module email (login node) |
| `daedalus_read_config.R` / `daedalus-read-config.sh` | YAML loading for R and bash modules |
| `daedalus-apptainer-rscript.sh` | Run R inside the project Apptainer image |
| `daedalus_parallel_plan.R` | Parallel worker planning for R modules |
| `collect-resource-usage.sh` | Post-run LSF report (requested vs actual) |
| `extract-resource-usage.sh` | Convenience wrapper: `--latest --json` → `out/resource_usage/` |
| `test-downstream-layout.sh` | Sanity-check expected WDL/inputs files |
| `daedalus_validate_outputs.R` | Post-run biological checks; see `workflows/BIOLOGICAL_VALIDATION.md` |

Root launcher (one level up): `launch-daedalus-downstream.sh`

---

## Resource usage (requested vs actual)

After each Sprocket run, the launcher calls `scripts/collect-resource-usage.sh` to compare **requested** LSF resources (from task `inputs.json`) with **actual** usage from LSF.

```text
out/resource_usage/resource_usage_<run_id>.csv
out/resource_usage/resource_usage_<run_id>.json
```

Key columns: `requested_cpu`, `requested_memory_gb`, `actual_max_memory_gb`, `memory_utilization_pct`, `cpu_time_sec`, `wall_time_sec`, `cpu_avg_efficiency_pct`.

```bash
bash scripts/extract-resource-usage.sh
bash scripts/extract-resource-usage.sh --export-dir /path/to/destination
bash scripts/collect-resource-usage.sh --daedalus-root . --workflow daedalus_from_cellranger --run-id <run_id> --json
```

Pre-run estimate snapshots (not LSF-observed usage for WDL runs): `inputs/generated_downstream.json` (`resource_estimate`) and `inputs/sprocket_inputs.json` (paths/toggles/containers only—**no per-module CPU/memory**).

---

## Downstream modules

| Module | YAML toggle | WDL task |
|--------|-------------|----------|
| Upstream QC / Seurat | `run_upstream` | `run_upstream` |
| Integrative (Harmony, etc.) | `run_integrative` | `run_integrative` |
| Cluster / markers | `run_cluster` | `run_cluster` |
| Contamination removal | `run_contamination_removal` | `run_contamination_removal` |
| Cell-type annotation | `run_cell_types` | `run_cell_types` |
| Clone phylogeny | `run_clone_phylogeny` | `run_clone_phylogeny` |
| DE / GO | `run_de_go` | `run_de_go` |
| R Shiny app | `run_rshiny` | `run_rshiny` |
| Project report / summary | `run_project_updates` | `run_project_updates` |

Enabled modules run in dependency order; skipped modules do not block later steps unless downstream steps need their outputs on disk.

After a Sprocket run, workflow outputs include `*_results` paths pointing at each module’s primary artifact folder (usually `analyses/<module>/results`; project updates HTML under `analyses/project-updates/reports`). These strings are informational only—tasks always use `project_root` as `daedalus_root`.

---

## Troubleshooting

| Issue | Fix |
|-------|-----|
| `sprocket not found` | `module load sprocket` on an HPC node |
| `singularity: command not found` inside task | `module load singularity` before launch. Tasks must not call `singularity exec` manually—Sprocket wraps commands via `runtime.container`. |
| Missing Cell Ranger metrics | Complete Cell Ranger or run `Rscript scripts/estimate-daedalus-downstream-resources.R --daedalus-root . --output inputs/generated_downstream.json --estimated-cells-per-sample <count>` |
| Container pull fails / `repository name must be lowercase` | Local `.sif` paths use `file://` in `sprocket_inputs.json` (auto-added). Re-run the launcher to regenerate inputs. |
| Wrong modules running | Edit `workflow_profile` in `project_parameters.Config.yaml`, then re-launch |
| Next module never starts; run stuck in `out/sprocket.db` as `running` | **Sprocket driver died.** `pgrep -u "$USER" -af sprocket`. Resume with Sprocket recover or updated toggles; use [Step 2](#step-2--submit-the-launcher-on-lsf-recommended-for-very-long-runs) next time. |
| Missing or partial email notifications | See [Email notifications](#email-notifications) |
| LSF job killed (`TERM_MEMLIMIT`) | See [Appendix: LSF memory limit](#appendix-lsf-memory-limit-term_memlimit) |

```bash
bjobs -u $USER
```

---

## Legacy path (not recommended)

`launch_full_pipeline.sh` uses static LSF bash scripts under `analyses/*/lsf-script.txt` and reads **`project_parameters.Config.yaml`** only (not the generated overlay). For dynamic scaling and optional modules via WDL, use **`launch-daedalus-downstream.sh`** instead.

---

## Appendix: architecture (Daedalus, WDL, Sprocket)

For the Sprocket/WDL downstream path, LSF CPU/memory flow from `estimate_downstream_resources` in `tasks/pre_cellranger.wdl` → wired in `daedalus_from_cellranger.wdl` → each task’s `requirements { cpu, memory }` (Sprocket turns those into `bsub`). Full dependency diagram: [`workflows/MODULE_DEPENDENCIES.md`](../workflows/MODULE_DEPENDENCIES.md).

- Each module has hard-coded tier formulas in `compute_resources()` (R) and matching inline R in the WDL task—not derived from module R code at runtime.
- Scale inputs: sample count (metadata / Cell Ranger layout) and cells per sample from `metrics_summary.csv` (“Estimated Number of Cells”), or `--estimated-cells-per-sample` / YAML if metrics are missing. That yields `sample_scale` and `cell_scale` (baseline 8 × 50k cells) and tiered CPU/memory (e.g. upstream memory `30 + 10×(cell_scale−1)`, then ×1.2 LSF headroom). `future_globals_*` / `FUTURE_GLOBALS_MAXSIZE_GIB` come from the YAML and apply to some modules.
- `workflow_profile.run_*` in `project_parameters.Config.yaml` controls which WDL steps run (`if (run_upstream)` etc.).
- Pre-launch `estimate-daedalus-downstream-resources.R` writes estimates to generated YAML/JSON but does **not** set LSF requests for WDL runs.

| Piece | Role |
|-------|------|
| **Daedalus** | Pipeline + YAML + `analyses/` + scaling rules |
| **WDL** | Step order (DAG), dependencies, and LSF request inputs: CPU, memory, container image, sometimes `future_globals_gib` |
| **Sprocket** | Schedules WDL on LSF/Apptainer; does not choose resources itself |

Workflow structure lives in `workflows/daedalus_from_cellranger.wdl` and `tasks/post_cellranger_required.wdl` / `tasks/post_cellranger_optional.wdl`.

---

## Appendix: resource estimation (R script vs WDL)

Resource sizing is computed in **two places** with the same tiering rules (8 samples × 50k cells baseline, 20% memory headroom):

| When | Where | Outputs | Used for |
|------|--------|---------|----------|
| **Before** `sprocket run` | `scripts/estimate-daedalus-downstream-resources.R` | `inputs/generated_downstream.json` (`resource_estimate` snapshot), `inputs/project_parameters.generated.yaml`, `inputs/sprocket_inputs.json` | Pre-flight logs, config overlay for R modules (`DAEDALUS_CONFIG_FILE`), Sprocket validate inputs. **`sprocket_inputs.json` does not include per-module CPU/memory.** |
| **During** the workflow | WDL task `estimate_downstream_resources` in `tasks/pre_cellranger.wdl` (called from `workflows/daedalus_from_cellranger.wdl` after per-sample metrics are parsed) | JSON consumed inside the workflow | **LSF requests** for each downstream module (`requirements.cpu` / `memory`) and `FUTURE_GLOBALS_MAXSIZE_GIB` passed into module commands. |

**If the two estimates ever disagree**, the **WDL task** values govern what Sprocket submits. The pre-launch JSON is a snapshot for visibility and resource-usage reporting, not the submission source of truth.

They can diverge if metrics or inputs change between the pre-launch R step and the workflow run, or if the duplicated formulas in R and WDL are updated out of sync.

**Interactive / per-module runs** (no Sprocket workflow) do not run `estimate_downstream_resources`; use `project_parameters.Config.yaml` and the generated overlay from the R script only.

Editing **`compute_resources()`** in `estimate-daedalus-downstream-resources.R` updates pre-launch JSON/YAML and helps **interactive** runs. It does **not** change LSF memory for **WDL/Sprocket** submissions unless you make the same change in the inline R inside **`estimate_downstream_resources`** in `tasks/pre_cellranger.wdl` (keep both copies in sync).

Pre-launch memory headroom example: upstream base **30 GB** → **36 GB** on LSF via `apply_lsf_memory_headroom()` / `ceiling(30 × 1.2)` in the R script and `* 1.2` in the WDL task.

---

## Appendix: LSF memory limit (`TERM_MEMLIMIT`)

LSF killed the job because **resident memory exceeded the requested limit** for that Sprocket task.

**20% headroom is already included** in both estimators (R: `apply_lsf_memory_headroom()` / `LSF_MEMORY_HEADROOM`; WDL: `* 1.2` on each `*_memory_gb` in `estimate_downstream_resources`). **Re-launching with no other changes does not add more headroom**—it only refreshes inputs and re-runs the same formulas. Re-launch *can* raise the tier if Cell Ranger metrics were missing before (so `cell_scale` was too low) or sample/cell counts changed.

**WDL / Sprocket runs:** LSF **CPU and memory requests** come from the workflow task `estimate_downstream_resources`, not from `sprocket_inputs.json` or `generated_downstream.json`. To request more memory:

1. Identify the failing module from LSF/Sprocket logs.
2. Raise that module’s **base GB** (before the ×1.2 factor) in **`tasks/pre_cellranger.wdl`**, inside the inline R in `estimate_downstream_resources`—e.g. increase `30L` in `upstream_memory_gb = ... (30L + 10L * (cell_scale - 1L)) * 1.2`.
3. Mirror the same base values in **`compute_resources()`** in `scripts/estimate-daedalus-downstream-resources.R`.

| Module | Field to adjust | Default base GB (before ×1.2 headroom) |
|--------|-----------------|----------------------------------------|
| Upstream | `upstream_memory_gb` | `30 + 10 × (cell_scale − 1)` |
| Integrative | `integrative_memory_gb` | `96 + 24 × (cell_scale − 1)` |
| Cluster | `cluster_memory_gb` | `48 + 16 × (cell_scale − 1)` |
| Contamination | `contamination_memory_gb` | `96 + 24 × (cell_scale − 1)` |
| Cell types | `cell_types_memory_gb` | `64 + 16 × (cell_scale − 1)` |
| Clone phylogeny | `clone_phylogeny_memory_gb` | fixed `30` |
| DE / GO | `de_go_memory_gb` | `32 + 8 × (cell_scale − 1)` |
| R Shiny | `rshiny_memory_gb` | fixed `30` |
| Project updates | `project_updates_memory_gb` | fixed `4` |
| Biological validation (post-Sprocket) | `biological_validation_memory_gb` | `24 + 16 × (cell_scale − 1)` |
| Launcher (Sprocket driver only) | `launcher_memory_gb` | fixed `8` |

Post-run biological validation uses **`generated_downstream.json`** and `submit-biological-validation-lsf.sh`, not the launcher job’s memory slot.

To increase headroom globally, change **`LSF_MEMORY_HEADROOM`** in the R script and the **`1.2`** multiplier in the WDL task (both places).

Compare requested vs observed usage: `bash scripts/collect-resource-usage.sh --daedalus-root . --latest --json`. If the failure is R **`future`** global limits rather than LSF RSS, adjust the matching `*_future_globals_gib` fields in the same two locations.

**Interactive / per-module LSF** (no WDL): editing **`compute_resources()`** (or re-running the estimator with `--update-yaml`) is the supported path; optional fallback is reducing parallel workers inside that module’s R code.

---

## Appendix: config helpers (R and bash)

| File | Use |
|------|-----|
| `scripts/daedalus_read_config.R` | `daedalus_load_project_config()`, `daedalus_read_master_config()`, `daedalus_is_wdl_run()` |
| `scripts/daedalus-read-config.sh` | `daedalus_yaml_get`, `daedalus_yaml_list`, `daedalus_log_config_file` |

**R module entry scripts** (upstream onwards):

```r
daedalus_root <- normalizePath("../..", winslash = "/")
source(file.path(daedalus_root, "scripts", "daedalus_read_config.R"))
yaml <- daedalus_load_project_config(daedalus_root)   # prints: Using config: <path>
```

**Bash module scripts** (e.g. clone-phylogeny):

```bash
DAEDALUS_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${DAEDALUS_ROOT}/scripts/daedalus-read-config.sh"
daedalus_log_config_file
root_dir="$(daedalus_yaml_get root_dir)"
```