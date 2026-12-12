# ECODA Paper Revision Updates — Master Execution Plan & Full Forensic Findings

- **Date:** 2026-12-04
- **Repository:** `/Users/christianhalter/Desktop/ECODA_paper`
- **Active HPC Host:** Bamboo (`$HOME = /home/users/h/halterc`; repo `$HOME/ECODA_paper`; scratch `$HOME/scratch/ECODA_paper`; NAS `/srv/smednas515.unige.ch/carmona_smb/Projects/ECODA_paper`)
- **Authoritative Working Manuscript (Updated 2026-12-07):** `/Users/christianhalter/Library/CloudStorage/Dropbox/ECODA/2nd_submission/Halter_etal_bioRxiv_ReviewCommons_revised_0712.docx` (supersedes `Halter_etal_bioRxiv_ReviewCommons_revised_20261204.docx`; preserves all Santiago Carmona & Christian Halter edits, all 23 comments, ST1–ST5 table layouts, and updated `Figure 6`/`SF16`, with all 8 updated figures and 10 tracked-change text/caption/methods updates merged under `Christian Halter` on `2026-12-07T22:05:00Z`; pre-merge backup at `scratch/Halter_etal_bioRxiv_ReviewCommons_revised_0712_pre_merge.docx`). Historical baseline: `Halter_etal_bioRxiv_ReviewCommons_revised_20261203.docx` (untouched).
- **Provenance:** Consolidates all six read-only forensic & planning audits completed on 2026-12-04 (`zenodo_sizes_research.md`, `kidney_kpmp_research.md`, `gongsharma_research.md`, `manuscript_figs_research.md`, `batch_plots_research.md`, `stephenson_research.md`) and all user-approved design decisions (Q1–Q13 + ANOSIM > 0.15 inclusion threshold).

---

## 1. Executive Overview & User-Approved Design Decisions

This revision round addresses eight tightly scoped publication updates across batch-effect plots, internal diagnostics, manuscript tracked changes, canonical figure synchronization, Kidney KPMP forensic investigation & UMAP generation, Zenodo deposition sizing, and a 4-stratum Gong & Sharma sensitivity appendix figure.

### 1.1 Summary of All User-Approved Design Decisions (Q1–Q13 + Threshold Update)

| Decision | Topic | Approved Specification |
|---|---|---|
| **Threshold** | **Cohort Inclusion Criterion (`ANOSIM > 0.15`)** | Update the minimal biological separation threshold from `ANOSIM > 0.2` (draft note in `P088–P089`) to **`ANOSIM > 0.15`** (at least one method achieves biological `ANOSIM > 0.15`). Under `> 0.15`, **100% of the 11 benchmark cohorts** (lowest max-method ANOSIM: `Wu = 0.280`, `Smillie = 0.282`, `Lee = 0.302`) and **100% of the 6 retained multi-batch cohorts** (`Stephenson = 0.158`, `Breast_cancer = 0.235`, `Lupus_PBMC = 0.350`, `Kidney_KPMP_full = 0.354`, `Covid19_PBMC = 0.392`, `Joanito = 0.662`) pass cleanly, while both excluded batch cohorts fail cleanly (**`Alzheimer = 0.143`** [`MrVI`], **`Lung = 0.060`** [`Pseudobulk`]). |
| **Q1** | **Remove `Harmony + CT-drop` from Batch Figures** | Remove `ECODA_Leiden: Harmony + CT-drop` (`ECODA_Harmony_Leiden_CLR_sigdiff_ctdrop_2`) from `Figure 5` (Panel A: **16 → 15 rows**; Panel B: **8 → 7 methods**), all 5 companion metric arrow plots, all 6 publication BatchMDS figures (`SF26–SF31`: **8 → 7 rows**, height `19.5 → 17.2`), and all 6 internal scored BatchMDS figures (`21.5 → 19.0`). Exact ranks `1..15` in `Figure 5A` are 100% preserved; update quoted means in manuscript `P059` and remove `Harmony + CT-drop` mentions in `P059`, `P081`, `P146`. |
| **Q2** | **Keep `SF32` Orange Curve & Zero `limma` for ECODA** | **KEEP** the orange `ECODA_Leiden (Harmony): |ΔCLR| ≥ 0..4` sweep curve in `SF32` (`Supp_fig_32_ECODA_batch_mitigation_ANOSIM.pdf`) as empirical justification for excluding `Harmony + CT-drop` from `Figure 5` and BatchMDS. Enforce **ZERO `limma` for ECODA** anywhere in batch-effect analysis (only `CT-drop |ΔCLR| ≥ 2` for `ECODA_authors` and `Harmony` for `ECODA_Leiden`). |
| **Q3** | **New Lung Batch-Effect Supplementary Figure (`SF36`)** | Create `plots/Supp_fig_36_BatchMDS_Lung_excluded.pdf` (`3 × 3` patchwork, `13.5 × 12.5`): Slots 1–7 = batch-corrected biology-colored MDS for the 7 methods (`ECODA_authors` `CT-drop |ΔCLR| ≥ 2` [`bio ANOSIM = +0.0467`, NO limma], `ECODA_Leiden: Harmony`, `Pseudobulk`, `GloScope`, `MrVI`, `PILOT`, `QOT` — no uncorrected, no batch panels); Slot 8 = biological ANOSIM barplot in `Figure 5B` order & hex palette, `ylim = c(-0.08, 0.20)`, dashed reference lines at `y = 0` and **`y = 0.15`**; Slot 9 = shared biological legend + cohort subtitle (`Lung atlas, n = 80, 6 batches`). Cite first in Methods (`P089` / `P146`) → **`SF36`** (zero renumbering of `SF1–SF35`). |
| **Q4** | **Internal ANOSIM Overview Plot (Unnumbered)** | Create `plots/internal_diagnostics/overview_anosim_benchmark_vs_batch_corrected.pdf` (2 facets: `Benchmark (n = 11)` vs `Batch-effect corrected (n = 8: 6 retained + Alzheimer & Lung excluded)`). Uses strict `majority_only` `Lupus_PBMC`, `ECODA_authors` `CT-drop` for all 8 batch cohorts (no limma, no `Harmony + CT-drop`, excluding `Shuffled_baseline` from summary stats), boxplot + jittered method dots + mean ± SD + highlighted max + horizontal dashed line at **`ANOSIM = 0.15`**. |
| **Q5–Q6** | **Stephenson Internal IFN Plots (Unnumbered)** | Generate 5 unnumbered diagnostic PDFs under `plots/internal_diagnostics/` using the canonical **53-sample** benchmark cohort (`43 Covid`, `10 Healthy`, `415,482` cells, excluding `MH8919226` & `MH8919227`) from SHA256-verified `data/derived/stephenson_ucell_cells_20261026/cells.feather` (in-memory `_IFN`/`_resting` split, never mutating metadata): (1–2) LR (`initial_clustering`, 18 CTs) & HR (`full_clustering`, 49 CTs) per-sample mean `IFN_UCell` grouped boxplots with `0.05` & `0.10` dashed lines; (3–5) 2×2 MDS grids (`LR`/`HR` × `Mean IFN` / `Split CLR`) at **`t = 0.05` (all CTs)**, **`t = 0.10` (all CTs)**, and **`t = 0.10` (myeloid/DC-only)**. |
| **Q7–Q8** | **Manuscript `.docx` Revision & Tracked Changes** | Save a new dated manuscript `/Users/christianhalter/Library/CloudStorage/Dropbox/ECODA/2nd_submission/Halter_etal_bioRxiv_ReviewCommons_revised_20261204.docx` (never overwrite `..._20261203.docx`). Apply all edits as OOXML tracked changes (`<w:ins>` / `<w:del>`) under `w:author="Christian Halter"`. Fix broken `_Ref230001005` refs (`P058`, `P146`), polish `P088–P089` (`ANOSIM > 0.15` + `SF36`), update `P059`/`P081`/`P146` for 15-row `Figure 5`, append `SF36` (and `SF37` upon Track 5 completion), and refresh embedded 300-dpi PNGs (`Figure 5`, `SF26–SF31`, `SF36`). |
| **Q9–Q10** | **Canonical `plots/` Naming & Dropbox `Figures_PDF/` Sync** | Emit clean canonical filenames (`Figure_2..7.pdf`, `Supp_fig_1..37_*.pdf`) in `plots/` root and synchronize Dropbox `Figures_PDF/` (removing retired `Figure_5_batcheffect_Joanito_PCA.pdf` and `Supp_fig_22_batcheffect_multistudy.pdf`). **`Figure_1__composed.pdf` stays untouched in Dropbox and is NOT copied to `plots/Figure_1.pdf`.** |
| **Q11** | **Kidney KPMP Forensic Root Cause & DRY UMAP** | Document the full-cohort GTF reference-filtering mismatch (`3,591` `cell_B`-only genes / `745` universal) in Section B below. Extend `src/notebooks/run_singlecell_batch_geometry.py` cleanly via `ecoda_singlecell_batch_cohort_v3`, run a 2-row durable-gate Bamboo job (`unc_raw`, `cor_harmony`, `64G`), and render `plots/singlecell_batch_geometry_20261110_v2/Kidney_KPMP_full_UMAP.pdf` (+ `PCA.pdf`). |
| **Q12** | **Gong & Sharma 3 Additional Subsets (`datasets.json` & Stage 5)** | Explicitly approved adding `Gongsharma_cmv_old_males`, `Gongsharma_cmv_young_females`, and `Gongsharma_cmv_old_females` to `datasets.json` with `use_for_benchmark: false`, `use_for_supplementary_benchmark: true`, `use_for_batch_effect: false`. Apply identical 5,000-cell/sample cap (`seed=42`), full Stage 3 (keep Leiden + Harmony), and Stage 5 default-only 12 `Supp_fig_17/19` methods in ONE wave via 4-col `REQUESTED_SCOPE_MODE` (adding `mofa:hvg2000_factors15` & `scitd:hvg2000_factors5`) + `--gpu-policy any`. Render appendix figure as **`SF37`** (`Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.pdf`). |
| **Q13** | **Skip Stage 4 for Gong & Sharma 3 Subsets & Zero-Polling Durable HPC** | **Explicitly skip Stage 4 (HiTME/scATOMIC)** for the 3 supplementary Gong & Sharma subsets (feed Stage 3 H5ADs directly into Stage 5 `--input-artifacts`, saving ~81 CPU-h and ~83 GiB disk with zero pipeline breakage). **Zero-polling durable HPC execution is mandatory:** every Bamboo run launches in persistent `tmux` via `durable-hpc-gate-ecoda` with ONE unbounded background waiter (`run_command`, `WaitMsBeforeAsync: 500`), followed by ONE terminal `inspect` + `ecoda_run_audit.sh`. |

---

## 2. Complete Execution Plan (Tracks 0–5)

### Track 0 — HPC Prep Commit, Bamboo Gong & Sharma 3 Subsets, & Kidney KPMP DRY UMAP (`hpc-prep-launcher`)
1. **Local code & config edits (focused, backward-compatible):**
   - `datasets.json`: Add `Gongsharma_cmv_old_males`, `Gongsharma_cmv_young_females`, `Gongsharma_cmv_old_females` (`use_for_benchmark: false`, `use_for_supplementary_benchmark: true`, `use_for_batch_effect: false`).
   - `src/3_scrnaseq_preprocessing/1.1.1_preprocess.py`, `src/utils/py/cohort_selection.py`, `src/utils/py/derivative_artifacts.py`: 1-line opt-in guards for explicit named selection of `use_for_supplementary_benchmark: true` (default 11-cohort production unchanged).
   - `src/2_dataset_specific_preprocessing/1.1.1_subset_gongsharma.py` & `1_submit_hpc.sh`: Generalize `--ds_name` (`seed = 42`, max 5,000 cells/sample).
   - `src/utils/py/benchmark_request_scope.py` & `src/5_run_benchmark_methods/1.1.1_run_benchmark_methods_r.R`: Add 4-column single-combo tokens `mofa:hvg2000_factors15` and `scitd:hvg2000_factors5` so all 12 `Supp_fig_17/19` methods execute in ONE Stage 5 wave without `hvg2000` pseudobulk cache overlap.
   - `src/notebooks/run_singlecell_batch_geometry.py` & `tests/test_singlecell_batch_geometry.py`: Add `Kidney_KPMP_full` (`283,290`, `80`) to `COHORT_SIZE` and add `ecoda_singlecell_batch_cohort_v3` schema support while preserving legacy `v2` tests.
   - `tests/test_supplementary_benchmark_scope.py`: New focused regression test verifying 11-cohort production invariants, supplementary opt-in, and 4-col `mofa`/`scitd` tokens.
2. **Focused regression suite (`pixi run -e default`):** Run `test_cohort_selection.py`, `test_singlecell_batch_geometry.py`, `test_supplementary_benchmark_scope.py`, `test_saved_cluster_reuse.R`, `test_cell_depth_screen.R`, `test_benchmark_pca_render.R`.
3. **Commit, push, Bamboo pull, & immutable commit-keyed source snapshot.**
4. **Parallel Durable-Gate HPC Execution on Bamboo (zero polling):**
   - **Gate 0A — Kidney KPMP DRY UMAP (~10 min, 2 rows `unc_raw` & `cor_harmony`, `64G`, 8 CPUs):** Control JSON `ecoda_singlecell_batch_cohort_v3` with verified BeeGFS stats → `_ecoda_runs/stage5_singlecell_kidney_kpmp_20261204_v1`. On reactive completion: terminal `inspect` → mirror only the 2 small `display.feather` + `metrics.json` locally → render `plots/singlecell_batch_geometry_20261110_v2/Kidney_KPMP_full_UMAP.pdf` (+ `PCA.pdf`) → visual check via `pdftoppm` + `read_file`.
   - **Gate 0B — Gong & Sharma Download (~20–45 min, 3 tasks, 2 CPUs, `4G`, 2h):** Download the 3 missing SoundLife `.h5ad` files (`109.22 GiB`) to scratch, verify exact `content-length` bytes & `\x89HDF` header, rsync to NAS `GongSharma_2024_PrePrintTBD/output/` with `--chmod=ugo+rwX`.
   - **Gate 0C — Stage 1+2 Cap (~10 min):** Stage all 3 pairs to scratch and apply 5,000-cell/sample cap (`seed = 42`).
   - **Gate 0D — Stage 3 Full Canonical Preprocessing (~45 min parallel, `--mem 256G --max-mem 500G`):** Keep Leiden + Harmony for exact parity with `Gongsharma_cmv_young_males`.
   - **Stage 4:** **SKIPPED** per user Q13.
   - **Gate 0E — Stage 5 Default-Only Benchmark (~7–8.5 h critical path `PILOT-GM-VAE`):** `--derivative-release gongsharma_4subsets_v1`, `--input-artifacts` bound to Stage 3 H5ADs, 4-col `--selection-file` for exact 12 `Supp_fig_17/19` methods only, `--gpu-policy any`, `scitd` & `pseudobulk` starting at `--mem 256G --max-mem 500G`, `BENCHMARK_CPU_TIME_LIMIT=18:00:00`.

### Track 1 — Permanent Master Plan & Full Forensic Findings (`plan-writer`)
- Write and verify `/Users/christianhalter/Desktop/ECODA_paper/.agents/plans/20261204-paper-revision-updates-plan.md` (this document) consolidating all design decisions, execution tracks, and Sections A–D.

### Track 2 — Batch-Effect Plots, Lung `SF36` (3×3), & Internal ANOSIM Overview (`batch-plots-exec`)
1. Copy ONLY the 154 KB authoritative 80-sample `Lung_batch_effect_uncorrected_final_composition.rds` + `Lung_sample_metadata.feather` + `.md5` sidecars from Bamboo (`stage5_remaining97_unc32_publication_20261110_v1`) to `data/derived/lung_ctdrop_20261204/` and verify MD5.
2. Update `src/notebooks/build_batch_6cohort_figures_20261126.R`: remove `Harmony + CT-drop` from `Figure 5A` (15 rows), `Figure 5B` arrows (7 methods), 5 companion metric arrow PDFs, 6 pub BatchMDS (`SF26–SF31`, 7 rows, height `17.2`), and 6 internal scored BatchMDS (`19.0`); confirm zero ECODA `limma` rows; **keep** orange curve in `SF32`; emit canonical filenames directly in `plots/` + 300-dpi PNGs in `plots/internal_diagnostics/docx_media/`. Verify 0 `Harmony + CT-drop` hits via `pdftotext`. Update `notebooks/batch_effect_analysis_corrected.rmd` lines 216–223.
3. Create & run `src/notebooks/build_lung_batch_supp_fig.R` → `plots/Supp_fig_36_BatchMDS_Lung_excluded.pdf` (+ 300-dpi PNG).
4. Create & run `src/notebooks/build_internal_anosim_overview.R` → `plots/internal_diagnostics/overview_anosim_benchmark_vs_batch_corrected.pdf`.
5. Visually inspect all key PDFs via `pdftoppm` + `read_file`.

### Track 3 — Stephenson Internal IFN Plots (`stephenson-plots-exec`)
1. Create & run `src/notebooks/build_stephenson_internal_ifn_plots.R` loading SHA256-verified `data/derived/stephenson_ucell_cells_20261026/cells.feather`, filtering to canonical 53 samples (`415,482` cells, asserted against `access_v2`), deriving `_IFN`/`_resting` in memory.
2. Generate and visually inspect all 5 unnumbered PDFs under `plots/internal_diagnostics/`:
   - `Stephenson_IFN_UCell_boxplot_author_LR.pdf`
   - `Stephenson_IFN_UCell_boxplot_author_HR.pdf`
   - `Stephenson_IFN_MDS_2x2_thresh0.05.pdf`
   - `Stephenson_IFN_MDS_2x2_thresh0.10_allCTs.pdf`
   - `Stephenson_IFN_MDS_2x2_thresh0.10_myeloidOnly.pdf`

### Track 4 — Manuscript `.docx` Revision & Canonical Figure Sync (`manuscript-sync-exec`)
1. Clone `Halter_etal_bioRxiv_ReviewCommons_revised_20261203.docx` → `Halter_etal_bioRxiv_ReviewCommons_revised_20261204.docx`.
2. Apply OOXML tracked changes (`w:author="Christian Halter"`) for: `P058`/`P146` broken `_Ref230001005` repair, `P059`/`P081`/`P146` 15-row `Figure 5` & `Harmony + CT-drop` removal, `P088–P089` polished inclusion criteria (`ANOSIM > 0.15` + `SF36` citation), `SF36` Lung figure & caption appended after `SF35`, and refreshed 300-dpi embedded PNGs (`Figure 5`, `SF26–SF31`, `SF36`).
3. Canonicalize `plots/` root filenames per Section D crosswalk (do NOT copy `Figure_1__composed.pdf` to `plots/Figure_1.pdf`) and sync Dropbox `Figures_PDF/` (retaining `Figure_1__composed.pdf` untouched; removing retired `Figure_5_batcheffect_Joanito_PCA.pdf` and `Supp_fig_22_batcheffect_multistudy.pdf`).
4. Validate OOXML schema, `SEQ`/`REF` field integrity, and rendered pages.

### Track 5 — Gong & Sharma 4-Subset Appendix Figure (`SF37`) & Final Integration
1. After Gate 0E (`Stage 5`) completes and passes terminal `inspect` + `ecoda_run_audit.sh`, transfer ONLY the compact checksum-verified Stage 5 outputs (`< 6 MB` total) for the 3 new subsets locally.
2. Create & run `src/notebooks/build_gongsharma_4subsets_supp_fig.R` → `plots/Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.pdf` (+ 300-dpi PNG), visually inspect via `pdftoppm` + `read_file`, sync to Dropbox `Figures_PDF/`, and append `SF37` (tracked changes) to `..._20261204.docx`.

### 2.1 Verification & Live Execution Checklist
- [x] Read-only research audits (6 scratch reports) & user decisions Q1–Q13 locked
- [ ] **Track 0:** Local HPC prep commit + 6 focused regression tests pass + push + Bamboo snapshot
- [ ] **Track 0A:** Kidney KPMP DRY UMAP Bamboo gate → terminal inspect → `Kidney_KPMP_full_UMAP.pdf` visually verified
- [ ] **Track 0B–0E:** Gong & Sharma Download → Stage 1+2 Cap → Stage 3 → (Skip Stage 4) → Stage 5 terminal inspect & audit
- [x] **Track 1:** Master plan & forensic findings written to `.agents/plans/20261204-paper-revision-updates-plan.md`
- [ ] **Track 2:** `Figure 5` (15 rows), `SF26–SF31` (7 rows), `SF32` (orange curve kept), `SF36` Lung (3×3), & `overview_anosim_benchmark_vs_batch_corrected.pdf` generated, `pdftotext`-checked (0 `Harmony + CT-drop` hits), & visually verified
- [ ] **Track 3:** All 5 Stephenson internal IFN PDFs generated & visually verified
- [ ] **Track 4:** `Halter_etal_bioRxiv_ReviewCommons_revised_20261204.docx` updated with tracked changes, OOXML-validated, & canonical `plots/` + Dropbox `Figures_PDF/` synced (`Figure_1__composed.pdf` untouched)
- [ ] **Track 5:** `SF37` Gong & Sharma 4-subset appendix figure generated, visually verified, synced to Dropbox, & added to `.docx`

---

## Section A — Processed File Sizes & Official Zenodo Limits

- **Verified:** 2026-12-04 on Bamboo (`$HOME = /home/users/h/halterc`; scratch `/home/users/h/halterc/scratch/ECODA_paper`; NAS `/srv/smednas515.unige.ch/carmona_smb/Projects/ECODA_paper`).
- **Key Findings:**
  1. **All 23 authoritative processed H5ADs (16 unique cohorts; 17th cohort `Yan` has `ecoda_data.rds = 33.7 KB`):** **`212,465,264,357 B`** (**`212.465 GB`** decimal / **`197.874 GiB`** binary). Every file is non-symlink (`sym=no`), MD5-verified, and byte-identical on both Bamboo scratch and NAS.
  2. **Individual file limit:** **ZERO** files exceed Zenodo's 50 GB (`50,000,000,000 B`) default limit (largest: `Gongsharma_cmv_young_males` at **`23.282 GB`** / `21.683 GiB`). Excluding `Alzheimer` saved **`358.068 GB`** (`178.565 GB` unc + `179.503 GB` cor); excluding `Lung` saved **`9.717 GB`**.
  3. **Decimal GB vs Binary GiB trap:** Zenodo enforces quotas in **decimal GB** (`200 GB = 200,000,000,000 B`). Although `212.465 GB = 197.874 GiB`, it **exceeds** the 200 GB single-record cap by **`12.465 GB`** — all 23 uncompressed H5ADs cannot fit in 1 record.
  4. **Superseded top-level `output/` warning:** Top-level `$SCRATCH/<Dataset>/output/` and `$NAS/<Dataset>/output/` still retain superseded Aug–Oct 2026 pre-confounding-subset H5ADs for `Bassez`, `Stephenson`, and all 6 batch cohorts (totaling `212.817 GB` for batch alone vs `108.878 GB` authoritative — a **`103.939 GB`** bloat). Always upload from the verified release paths in Tables A.1–A.3 below.
  5. **Stage 5 results / pseudobulks / RDS bundles:** **`< 1 GB` total** across all benchmark & batch results, but contain 24,000+ small files → **must be packaged in `.zip` or `.tar.gz` archives** to respect Zenodo's **100 files per record** cap.

### Table A.1 — Final 11 Benchmark Processed H5ADs (`benchmark_analysis` view)

| # | Dataset (`datasets.json`) | Output Filename | Authoritative Location (Scratch & NAS mirrored) | Exact Bytes | Decimal GB | Binary GiB | Verified MD5 (`.md5` sidecar) | Symlink? | Scratch = NAS? |
|---:|---|---|---|---:|---:|---:|---|---|---|
| 1 | `Adams` | `AdamsT_2020_32832599_benchmark_analysis_ECODAprocessed.h5ad` | `Adams/output/` (2026-09-02) | `15,806,246,797` | `15.806` | `14.721` | `70099bdc044296f5e1341d8ddef5cb84` | No | Yes (exact) |
| 2 | `Bassez` | `BassezA_2021_33958794whole_benchmark_analysis_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage2_bassez_hr_20261108_v1/datasets/Bassez/output/` (2026-11-09, repaired HR) | `3,301,360,648` | `3.301` | `3.075` | `678656c738597471d884f88e345e6970` | No | Yes (exact) |
| 3 | `Gongsharma_cmv_young_males` | `Gongsharma_cmv_young_males_benchmark_analysis_ECODAprocessed.h5ad` | `Gongsharma_cmv_young_males/output/` (2026-09-02) | `23,281,664,099` | `23.282` | `21.683` | `a4c9be5d80235dd00f0bd962e83830e8` | No | Yes (exact) |
| 4 | `Kfoury` | `Kfoury_2021_34719426_benchmark_analysis_ECODAprocessed.h5ad` | `Kfoury/output/` (2026-09-02) | `2,263,988,468` | `2.264` | `2.109` | `a926c302b75b7f905606dceddadeaed5` | No | Yes (exact) |
| 5 | `Kim` | `KimN_2020_32385277whole_benchmark_analysis_ECODAprocessed.h5ad` | `Kim/output/` (2026-09-02) | `7,744,757,256` | `7.745` | `7.213` | `0d3061f5c31380ec65c6d2109c7c7a5d` | No | Yes (exact) |
| 6 | `Lee` | `LeeA_2021_34836966p_tumor_seurat_benchmark_analysis_ECODAprocessed.h5ad` | `Lee/output/` (2026-09-02) | `4,021,222,552` | `4.021` | `3.745` | `ccdbd1c437fa6d8cf887874492ab11b6` | No | Yes (exact) |
| 7 | `Pelka` | `PelkaK_2022_34450029whole_benchmark_analysis_ECODAprocessed.h5ad` | `Pelka/output/` (2026-09-02) | `18,636,721,109` | `18.637` | `17.357` | `f3f2fc8fff93d32a805ccef15d67041b` | No | Yes (exact) |
| 8 | `Smillie` | `SmillieC_2019_31348891_benchmark_analysis_ECODAprocessed.h5ad` | `Smillie/output/` (2026-09-02) | `4,272,964,698` | `4.273` | `3.980` | `e9803167811d054819f6c83392c29804` | No | Yes (exact) |
| 9 | `Stephenson` | `StephensonE_2021_33879890_preprocessed_benchmark_analysis_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage4_stephenson_annotation_20261109_v1/datasets/Stephenson/output/` (2026-11-09, 53-sample annotated) | `13,357,978,168` | `13.358` | `12.441` | `7d92fb6e0d3d7dd5c3500212fd951493` | No | Yes (exact) |
| 10 | `Wu` | `WuS_2021_34493872_benchmark_analysis_ECODAprocessed.h5ad` | `Wu/output/` (2026-09-02) | `4,243,140,274` | `4.243` | `3.952` | `88a79b4e56571db8adc5e96ee92c3b65` | No | Yes (exact) |
| 11 | `Zhang` | `ZhangY_2022_34653365_benchmark_analysis_ECODAprocessed.h5ad` | `Zhang/output/` (2026-09-02) | `6,657,128,030` | `6.657` | `6.200` | `7c0854d54bbfdc6b8eb971def8aa7f84` | No | Yes (exact) |
| | **Benchmark Subtotal (11 files)** | | | **`103,587,172,099`** | **`103.587`** | **`96.473`** | | **0 symlinks** | **11/11 match** |

*(Scratch mirror paths for `Bassez` and `Stephenson` replace `NAS/releases/20261108-confounding-subsets-v1/<run_id>/datasets/...` with `SCRATCH/_ecoda_runs/<run_id>/artifacts/datasets/...`.)*

### Table A.2 — Final 6 Batch-Effect Uncorrected Processed H5ADs (`batch_effect_uncorrected`)

| # | Dataset (`datasets.json`) | Output Filename | Authoritative Location (NAS release; mirrored in `SCRATCH/_ecoda_runs/.../artifacts/`) | Exact Bytes | Decimal GB | Binary GiB | Verified MD5 (`.md5` sidecar) | Symlink? | Scratch = NAS? |
|---:|---|---|---|---:|---:|---:|---|---|---|
| 1 | `Breast_cancer` | `BreastCncr_processed_batch_effect_analysis_uncorrected_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Breast_cancer/output/` (2026-11-09) | `4,112,323,255` | `4.112` | `3.830` | `5b08e29d1f5b1bd9a7e46e04fef3ce7f` | No | Yes (exact) |
| 2 | `Covid19_PBMC` | `Covid19_Ren2021_batch_effect_analysis_uncorrected_final_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Covid19_PBMC/output/` (2026-11-09) | `6,535,736,116` | `6.536` | `6.087` | `fcd390f8d46087669d554965e146a6c7` | No | Yes (exact) |
| 3 | `Joanito` | `JoaI_2022_35773407_Nofilt_whole_batch_effect_analysis_uncorrected_final_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Joanito/output/` (2026-11-09) | `13,085,214,682` | `13.085` | `12.187` | `74a84d812e024c0ae466629000d7e194` | No | Yes (exact) |
| 4 | `Kidney_KPMP_full` | `Kidney_KPMP_full_batch_effect_analysis_uncorrected_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Kidney_KPMP_full/output/` (2026-11-09) | `8,196,886,933` | `8.197` | `7.634` | `36444ce31ab172e0df355eb9af9b0be5` | No | Yes (exact) |
| 5 | `Lupus_PBMC` | `Lupus_Perez2022_batch_effect_analysis_uncorrected_ECODAprocessed.h5ad` | `releases/20261121-lupus-strict-v2/stage3_lupus_strict_20261121_v2/datasets/Lupus_PBMC/output/` (2026-11-21, strict `majority_only`) | `4,345,798,575` | `4.346` | `4.047` | `e10d61f033a09032b2b31ffdeb29b1b6` | No | Yes (exact) |
| 6 | `Stephenson` | `StephensonE_2021_33879890_preprocessed_batch_effect_analysis_uncorrected_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Stephenson/output/` (2026-11-09) | `17,494,305,396` | `17.494` | `16.293` | `b7e65aa8a9473900d966e84a77714fb7` | No | Yes (exact) |
| | **Batch Uncorrected Subtotal (6 files)** | | | **`53,770,264,957`** | **`53.770`** | **`50.077`** | | **0 symlinks** | **6/6 match** |

### Table A.3 — Final 6 Batch-Effect Corrected Processed H5ADs (`batch_effect_corrected`)

| # | Dataset (`datasets.json`) | Output Filename | Authoritative Location (NAS release; mirrored in `SCRATCH/_ecoda_runs/.../artifacts/`) | Exact Bytes | Decimal GB | Binary GiB | Verified MD5 (`.md5` sidecar) | Symlink? | Scratch = NAS? |
|---:|---|---|---|---:|---:|---:|---|---|---|
| 1 | `Breast_cancer` | `BreastCncr_processed_batch_effect_analysis_corrected_assay_dissociation_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Breast_cancer/output/` (2026-11-09) | `4,195,012,999` | `4.195` | `3.907` | `ace473009bce4d61aefa70acc2f44938` | No | Yes (exact) |
| 2 | `Covid19_PBMC` | `Covid19_Ren2021_batch_effect_analysis_corrected_final_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Covid19_PBMC/output/` (2026-11-09) | `6,720,939,260` | `6.721` | `6.259` | `30491bb345424a1e0f627096a9835761` | No | Yes (exact) |
| 3 | `Joanito` | `JoaI_2022_35773407_Nofilt_whole_batch_effect_analysis_corrected_final_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Joanito/output/` (2026-11-09) | `13,269,863,074` | `13.270` | `12.359` | `81293c230eff77615bca97ad6220c1d4` | No | Yes (exact) |
| 4 | `Kidney_KPMP_full` | `Kidney_KPMP_full_batch_effect_analysis_corrected_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Kidney_KPMP_full/output/` (2026-11-09) | `8,401,786,725` | `8.402` | `7.825` | `40dc516f8e401686c069cd6fb4f829b9` | No | Yes (exact) |
| 5 | `Lupus_PBMC` | `Lupus_Perez2022_batch_effect_analysis_corrected_ECODAprocessed.h5ad` | `releases/20261121-lupus-strict-v2/stage3_lupus_strict_20261121_v2/datasets/Lupus_PBMC/output/` (2026-11-21, strict `majority_only`) | `4,627,041,983` | `4.627` | `4.309` | `8fc265128af35ac572b81154df8f0757` | No | Yes (exact) |
| 6 | `Stephenson` | `StephensonE_2021_33879890_preprocessed_batch_effect_analysis_corrected_ECODAprocessed.h5ad` | `releases/20261108-confounding-subsets-v1/stage3_confounds_20261108_v3/datasets/Stephenson/output/` (2026-11-09) | `17,893,183,260` | `17.893` | `16.664` | `e697cdcf2bd859d4673ee7e8e9b148e3` | No | Yes (exact) |
| | **Batch Corrected Subtotal (6 files)** | | | **`55,107,827,301`** | **`55.108`** | **`51.323`** | | **0 symlinks** | **6/6 match** |

### Table A.4 — Exact Size Totals, Non-H5AD Artifacts, & Superseded/Excluded Warnings

| Subset / Artifact Category | Files | Exact Bytes | Decimal GB | Binary GiB | Notes |
|---|---:|---:|---:|---:|---|
| **Benchmark processed H5ADs (11 cohorts)** | 11 | `103,587,172,099` | `103.587 GB` | `96.473 GiB` | Max file `Gongsharma` (`23.282 GB`, 46.6% of 50 GB) |
| **Batch uncorrected H5ADs (6 cohorts)** | 6 | `53,770,264,957` | `53.770 GB` | `50.077 GiB` | Max file `Stephenson` unc (`17.494 GB`) |
| **Batch corrected H5ADs (6 cohorts)** | 6 | `55,107,827,301` | `55.108 GB` | `51.323 GiB` | Max file `Stephenson` cor (`17.893 GB`) |
| **Batch combined (unc + cor, 6 cohorts)** | 12 | `108,878,092,258` | `108.878 GB` | `101.401 GiB` | Per-cohort pairs: Stephenson `35.387 GB` (3-view `48.745 GB`), Joanito `26.355 GB`, Kidney `16.599 GB`, Covid19 `13.257 GB`, Lupus `8.973 GB`, Breast `8.307 GB` |
| **Benchmark + Batch uncorrected** | 17 | `157,357,437,056` | `157.357 GB` | `146.551 GiB` | Fits in 1 record under self-service quota |
| **ALL 23 final processed H5ADs** | **23** | **`212,465,264,357`** | **`212.465 GB`** | **`197.874 GiB`** | Exceeds 200 GB single-record cap by `12.465 GB` |
| **Stage 5 results, pseudobulks, RDS, derived backups** | >24k | `~656 MB` (`< 1 GB`) | `< 1.0 GB` | `< 1.0 GiB` | `NAS/benchmark/` 225.0 MB, `NAS/batch_effect/` 87.2 MB, P6 derivatives backup 255.6 MB (24,626 files → **MUST zip/tar**), Nov 9–21 releases 88.2 MB, `Yan/ecoda_data.rds` 33.7 KB (`samples/*.rds` 4.294 GB) |
| **Staged raw third-party source inputs (16 cohorts)** | — | `120,494,607,848` | `120.495 GB` | `112.219 GiB` | Public GEO/CELLxGENE inputs — cite original accessions rather than re-uploading |
| **Excluded cohorts (DO NOT upload)** | 4 | `367,785,033,632` | `367.785 GB` | `342.526 GiB` | `Alzheimer` `358.068 GB` (`178.565` unc + `179.503` cor); `Lung` `9.717 GB` (`4.769` unc + `4.948` cor) |

**Superseded top-level `output/` warning:** Do NOT upload from `SCRATCH/<Dataset>/output/` or `NAS/<Dataset>/output/` for `Bassez` (2026-09-01 pre-HR-repair `3.301 GB`), `Stephenson` benchmark (55-sample `13.502 GB` or unannotated `13.333 GB`), intermediate Nov 9 `Lupus_PBMC` (`5.516`/`5.860 GB`), or any of the 6 batch cohorts' top-level Aug–Oct copies (`212.817 GB` total).

### Table A.5 — Official Zenodo Limits & Policies (Verified 2026-12-04)

| Policy / Limit | Official Value | Official Source URL |
|---|---|---|
| **Default max size / record** | **50 GB** (`50,000,000,000 B`, decimal GB) | https://help.zenodo.org/docs/deposit/manage-files/ ; https://help.zenodo.org/docs/deposit/manage-quota/ ; https://support.zenodo.org/help/en-gb/1-upload-deposit/80-what-are-the-size-limitations-of-zenodo |
| **Max single-file size** | **50 GB** standard (up to **200 GB** under expanded record quota) via web UI or **Bucket `PUT` REST API** (`links.bucket`). Legacy `/files` endpoint is capped at **100 MB/file**. | https://developers.zenodo.org/ ; https://help.zenodo.org/docs/deposit/manage-files/ |
| **Max files / record** | **100 files** (unchanged even at 200 GB quota). Archive multi-file directories into `.zip` (stripping `.DS_Store`, `__MACOSX`, `Thumbs.db`). | https://support.zenodo.org/help/en-gb/1-upload-deposit/80-what-are-the-size-limitations-of-zenodo ; https://support.zenodo.org/help/en-gb/1-upload-deposit/74-can-i-upload-folders-directories |
| **Self-service quota increase** | **+150 GB** account-level allowance self-allocatable across draft records via **Manage storage** (single record expandable from `50 GB` up to **`200 GB`**; no support ticket required). | https://help.zenodo.org/docs/deposit/manage-quota/ |
| **Manual quota cap & Fair Usage** | Published one-time cap **200 GB/record** (higher case-by-case via `https://zenodo.org/support`). Splitting one dataset into many records to bypass 50 GB is NOT fair usage; distinct logical cohorts linked via **Zenodo Communities** + **Related identifiers** (`isPartOf`, `isSupplementTo`) are explicitly supported. | https://about.zenodo.org/policies/ ; https://help.zenodo.org/docs/communities/about-communities/ ; https://support.zenodo.org/help/en-gb/1-upload-deposit/68-should-i-upload-data-and-software-in-one-or-two-records |

### Table A.6 — Zenodo Deposition Packing Plans (All 23 Processed H5ADs = `212.465 GB`)

| Packing Strategy | Records | Extra Quota Used (of 150 GB Pool) | Exact Layout |
|---|---:|---:|---|
| **Option A1 (Recommended — Self-Service Quota)** | **2 H5AD** (+ 1 `<1 GB` Results) | **`113 GB`** (`37 GB` left) | **Rec 1 (Benchmark, 11 files):** `103.587 GB` (`+54 GB`). **Rec 2 (Batch unc+cor, 12 files):** `108.878 GB` (`+59 GB`). **Rec 3 (Results/Pseudobulks/`Yan` zipped):** `<1 GB`. Group in 1 ECODA Zenodo Community. |
| **Option A2 (Self-Service, Split Unc/Cor)** | **3 H5AD** (+ 1 Results) | **`64 GB`** (`86 GB` left) | **Rec 1 (Bench):** `103.587 GB` (`+54 GB`). **Rec 2 (Batch Unc):** `53.770 GB` (`+4 GB`). **Rec 3 (Batch Cor):** `55.108 GB` (`+6 GB`). |
| **Option B1 (Standard 50 GB, Tight Bin-Pack)** | **5** | `0 GB` | Cross-category FFD: `49.663` / `48.745` / `48.882` / `49.544` / `15.630 GB` *(not recommended for usability/fair-usage optics)*. |
| **Option B2 (Standard 50 GB, Category-Separated)** | **6** | `0 GB` | **3 Benchmark:** `49.663` (`Gongsharma+Pelka+Kim`), `48.359` (`Adams+Stephenson+Zhang+Smillie+Wu+Lee`), `5.565` (`Bassez+Kfoury`). **3 Batch (pair-preserving):** `43.695` (`Stephenson+Breast`), `42.954` (`Joanito+Kidney`), `22.230` (`Covid19+Lupus`). |
| **Option B3 (Standard 50 GB, Split Bench/Unc/Cor)** | **7** | `0 GB` | 3 Benchmark + 2 Batch Uncorrected + 2 Batch Corrected. |
| **Option B4 (Standard 50 GB, 1 per Unique Cohort)** | **16** | `0 GB` | 1 record per unique cohort (largest: `Stephenson` 3-view = `48.745 GB < 50 GB`). Cleanest Fair Usage posture if staying under 50 GB/record (link via ECODA Community). |

---

## Section B — Kidney KPMP (`Kidney_KPMP_full`) Full-Cohort Forensic Root-Cause Report

- **Provenance:** 100% full-cohort read-only audit on Bamboo (`n = 80` retained specimens, `N = 283,290` cells, `32,959` Stage 3 genes; plus `88` specimens / `304,652` cells / `33,140` genes in raw CZ CELLxGENE source `4cd166f1-ef51-4137-869d-0a3688bc2bc8.h5ad`, Lake et al., *Nature* 2023). Zero subsampling.
- **Verified Authoritative Artifacts:**
  - Stage 3 Uncorrected H5AD (`8,196,886,933 B`, MD5 `36444ce31ab172e0df355eb9af9b0be5`) & Corrected H5AD (`8,401,786,725 B`, MD5 `40dc516f8e401686c069cd6fb4f829b9`) under `stage3_confounds_20261108_v3`.
  - Stage 5 Uncorrected PB (`MD5 50574438a2cfff06a31945574e4ee7c2`, Dim1 `87.49%` / Dim2 `2.74%`), Corrected PB (`MD5 89d5e393f7ee6039297f17648efcec69`, Dim1 `26.34%` / Dim2 `14.21%`, `~1 + batch_key_1`, rank 2, residual df 78), and Corrected Harmony Leiden (`MD5 676bb5011e593ea23729c32dba1c2809`, Dim1 `52.57%` / Dim2 `15.23%`).

### B.1 Definitive Root Cause & Literature Proof (Lake et al., *Nature* 2023)
The stark two-cluster split inside `suspension_type == "cell"` (**28 `cell_A`** vs **17 `cell_B`** specimens) is **NOT biological** and **NOT created by ECODA**. It is an **upstream GTF reference-filtering mismatch baked into the downloaded CZ CELLxGENE AnnData object**:
1. **3,591 strictly `cell_B`-only genes (`A=0, B>0, N=0`):** Across all `283,290` retained cells (`3,650` across all `304,652` raw source cells), **3,591 genes** have non-zero UMI in `cell_B` (`17` specimens, `45,446` cells) and **EXACTLY ZERO UMI across every single one of the `58,196` `cell_A` cells (`28/28`) AND all `179,648` `nucleus` cells (`35/35`)**.
2. **745 universal `cell_B`-only genes (`17/17` `cell_B`, `0/28` `cell_A`, `0/35` `nucleus`):** **100.00%** (`1,734/1,734`) of genes with `det_A == 0 & det_B >= 10/17` also have `det_N == 0/35`. Biotype breakdown of the 745 universal genes: `lncRNA` (268), `transcribed_unprocessed_pseudogene` (193), `processed_pseudogene` (93), `TEC` (77), `transcribed_processed_pseudogene` (57), `transcribed_unitary_pseudogene` (28), `protein_coding` (9: incl. `GPX1`, `TUG1`, `GBA3`), `unprocessed_pseudogene` (6: incl. `MTATP6P1`, `MTND1P23`), `Mt_rRNA` (2: `MT-RNR2` = 11.03M UMI in 45,445/45,446 `cell_B` cells vs 0; `MT-RNR1` = 2.47M UMI vs 0), `Mt_tRNA` (2), `snRNA` (3), `snoRNA` (3), `misc_RNA` (3), `scaRNA` (1) — the exact biotypes stripped by standard 10x `cellranger mkgtf`.
3. **Paired-donor proof against biology:** Five patients (`29-10008`, `29-10012`, `31-10000`, `32-10034`, `33-10005`) contributed **both** a `cell_B` and a `nucleus` biopsy: in every paired donor, `cell_B` has `315k–1.12M` `MT-RNR2` UMIs and all 745 genes, whereas the paired `nucleus` library from the **exact same patient** has **0 UMIs** for all 745 genes.
4. **Lake et al. *Nature* 2023 (`doi:10.1038/s41586-023-05769-3`, GEO `GSE183279`) Supplementary Table 1 Column AF proof:** Column AF explicitly flags `PREMIERE8`, `PREMIERE15–17`, `PREMIERE27`, `PREMIERE28`, and `PREMIERE30–38` as *"originally analyzed using Hg19 genome database. But for the CellXGene instance, the sample was re-run using GRch38.3.0."* That note hits **13 / 17 `cell_B` specimens** and **0 / 28 `cell_A` specimens (`p < 10^-8`)**; the remaining 4 `cell_B` disease libraries (`PREMIERE6`, `12`, `20`, `25`) carry the identical 745-gene unfiltered-GTF signature. Lake et al.'s own atlas did not show the artifact because `scCv3` (`query`) was projected onto `snCv3` (`reference`) via anchor transfer (ignoring genes with zero variance in `snCv3`) — which is also why **`ECODA_authors` (`subclass.l3`) is completely immune to the split**.

### Table B.1 — Group Summary & Complete Sample Membership (All 80 Retained Specimens)

| Group | n | Cells | `cor_MDS1` | `unc_MDS2` | `hl_MDS2` | `MT-RNR2` UMI |
|---|---:|---:|---|---|---|---|
| **`cell_A` (neg MDS1)** | **28** | **58,196** | `[-38.20, -15.30]` | `[-28.02, -8.88]` | `[-9.11, -1.58]` | **`0`** (all 28) |
| **`cell_B` (pos MDS1)** | **17** | **45,446** | `[+29.26, +52.17]` | `[+16.49, +35.65]` | `[+6.20, +11.96]` | **`183,002–1,352,142`** |
| **`nucleus` (center)** | **35** | **179,648** | `[-6.88, +6.17]` | `[-8.79, +5.53]` | `[-5.50, +5.50]` | **`0`** (all 35) |

**All 28 `cell_A` specimens (`*` = also has paired `nucleus` specimen):**
1. `S_1908_009740` (`30-10018`, AKI, M, 3,634, `PREMIERE1`, corMDS1 -38.20)
2. `S_1908_010024` (`32-10074`, AKI, M, 4,690, `PREMIERE7`, -37.12)
3. `S_2002_007748` (`30-10125`, AKI, M, 3,239, `PREMIERE4`, -35.20)
4. `S_1904_008134` (`34-10050`, AKI, F, 4,333, `PREMIERE10`, -35.00)
5. `S_1908_009787` (`30-10123`, AKI, M, 988, `PREMIERE3`, -34.02)
6. `S_1910_000095` (`29-10011`, CKD/DKD, F, 2,667, `PREMIERE19`, -32.17)
7. `S_2001_019418` (`31-10042`, CKD/DKD, F, 1,104, `PREMIERE26`, -32.16)
8. `S_1908_000945` (`31-10001*`, CKD/DKD, M, 960, `PREMIERE23`, -30.48)
9. `S_1908_010071` (`32-10003*`, AKI, M, 2,666, `PREMIERE5`, -29.61)
10. `S_1910_000189` (`31-10035*`, CKD/DKD, F, 2,153, `PREMIERE24`, -29.30)
11. `S_1908_000757` (`27-10039`, CKD/DKD, F, 4,053, `PREMIERE13`, -27.02)
12. `S_1908_009646` (`30-10034*`, AKI, F, 1,145, `PREMIERE2`, -26.47)
13. `S_1910_000142` (`31-10013*`, CKD/H-CKD, M, 2,396, `PREMIERE29`, -26.23)
14. `S_2001_000142` (`29-10016`, CKD/DKD, F, 3,936, `PREMIERE22`, -26.06)
15. `S_1904_007298` (`34-10184`, AKI, F, 2,617, `PREMIERE11`, -25.02)
16. `S_2001_000095` (`29-10010*`, CKD/DKD, M, 4,121, `PREMIERE18`, -25.01)
17. `S_2001_000048` (`29-10013*`, CKD/DKD, F, 2,834, `PREMIERE21`, -23.04)
18–28. `Sample1157_EO2` (-20.98), `Sample1157_EO3` (-20.82), `Sample1158_EO2` (-20.49), `Sample1153_EO3` (-20.01), `Sample1153_EO1` (-18.62), `Sample1157_EO1` (-18.54), `Sample1162_EO2` (-18.00), `Sample1162_EO1` (-17.12), `Sample1153_EO2` (-16.66), `Sample1158_EO1` (-16.21), `Sample1158_EO3` (-15.30) (all `Ref`, `PREMIERE39–49`).

**All 17 `cell_B` specimens (`*` = paired `nucleus` donor; `†` = Lake et al. Supp Table 1 Col AF `hg19→GRCh38.3.0` flag):**
1. `S_1908_010118` (`32-10034*`, AKI, M, 1,426, `PREMIERE6`, `MT-RNR2` 540,432, corMDS1 +29.26)
2. `S_1909_007154` (`29-10012*`, CKD, F, 5,463, `PREMIERE20`, 1,115,296, +32.72)
3. `S_1908_009836`† (`33-10005*`, AKI, M, 6,110, `PREMIERE8`, 609,111, +33.78)
4. `S_2001_005409` (`31-10040`, CKD, F, 4,173, `PREMIERE25`, 1,341,910, +33.80)
5. `S_1905_017555`† (`29-10006`, CKD, F, 9,027, `PREMIERE15–17`, 1,352,142, +36.31)
6. `S_1910_000048`† (`29-10008*`, CKD, F, 1,724, `PREMIERE27`, 315,304, +36.46)
7. `S_1903_005471` (`34-10187`, AKI, M, 2,996, `PREMIERE12`, 945,244, +36.54)
8. `S_1908_000898`† (`31-10000*`, CKD, M, 4,953, `PREMIERE28`, 533,372, +36.71)
9–17. `PRE038`† (+43.92), `PRE98sc`† (+46.72), `PRE018_1`† (+47.30), `PRE055_1`† (+47.49), `PRE062_1`† (+48.18), `PRE027`† (+50.71), `PRE19_05`† (+50.95), `PRE019_4`† (+51.85), `PRE19_025`† (+52.17) (all `Ref`, `PREMIERE30–38`, `MT-RNR2` 183k–593k).

*(All 35 `nucleus` specimens: `S_1908_010172_R1`, `COV_02_0094_N1`, `S_1908_009890_R1`, `S_1908_000905_R1`, `K1800353_3`, `S_1908_010125_R1`, `S_1909_007161_R1`, `S_1908_009653_R1`, `COV_02_0096_N1`, `S_1908_010077_R1`, `S_1910_000196_R1`, `S_1908_009843_R1`, `S_1908_000952_R1`, `S_2001_000102_R1`, `K1800280_6`, `g10550-1N`, `g18-312-2-M2`, `S_1910_000149_R1`, `g09751-1N`, `KRP460C_1`, `K1900174_2`, `S_1910_000055_R1`, `K1800305_4`, `S_2001_000055_R1`, `S_1908_000858_R1`, `K1800364_1`, `KRP461C_1`, `K1800430_3_R3`, `g18-142-3-M2`, `KRP462C_1`, `g18-162-2-M2`, `g446_B3`, `K1900387_1_R1`, `K1900175_1_R1`, `K1900019_1_R3`.)*

### B.2 72-Column Metadata Audit & Full-Transcriptome 8-Way Census
- **All 72 `obs` columns audited:** `suspension_type` (all 45 `"cell"`), `assay` (`10x 3' v3`), `tissue` (`kidney`), `sample_tissue_type` (`Biopsy`), `region.l1`/`l2` (`NA`), `id` (`query`), `condition.l1`/`l2`, `sex`, `development_stage`, `ethnicity`, `diabetes`, `hypertension`, `BMI`, `eGFR`, `n_cells`, median UMI, median genes/cell, `percent.mt` (`24.0%` vs `25.7%`), and `subclass.l1` proportions all overlap broadly. **ONLY total genes detected/sample separates them:** `cell_A` median **`17,327.5`** `[15,291–19,632]` vs `cell_B` median **`20,115.0`** `[17,915–22,450]` (`+2,788` extra genes).

| `(sum_A>0, sum_B>0, sum_N>0)` | Genes (/32,959) | Cor PB Top 2k | Unc PB Top 2k | % Cor PB `loading_MDS1^2` | Interpretation |
|---|---:|---:|---:|---:|---|
| **`A=0, B=1, N=0` (STRICTLY `cell_B`-only)** | **3,591** | **354** | **54** | **83.73%** | **Unfiltered-GTF features absent in `cell_A` & `nucleus`** |
| `A=1, B=0, N=1` (`cell_A` + `nucleus`, `B=0`) | 642 | 12 | 14 | 0.66% | Readthrough / filtered-GTF-only (`CDK3`, `RBAK-RBAKDN`, `LINC02210-CRHR1`) |
| `A=1, B=1, N=1` (All 3 groups) | 20,705 | 1,594 | 1,737 | 15.47% | Shared (top neg drivers GTF-overlap-suppressed in `cell_B`) |
| `A=1, B=1, N=0` (`cell`-only) | 656 | 11 | 117 | 0.14% | MT protein-coding (`MT-CO1`, `MT-ND4`) & cytoplasmic |
| `A=0, B=0, N=1` (`nucleus`-only) + `A=0, B=1, N=1` + `A=1, B=0, N=0` | 7,365 | 29 | 78 | 0.00% | Intronic/nuclear & rare transcripts |

### Table B.2 — Top 20 Positive (`cell_B`-Only) & Top 12 Negative (GTF-Overlap-Suppressed) MDS1 Drivers

**Top 20 Positive MDS1 Drivers (ALL 20 are `0/28` `cell_A`, `0/35` `nucleus`, `17/17` `cell_B`; `SD(A) = 0.0000`):**
1. `MT-RNR2` (`Mt_rRNA`, +49.38, 4.79%, 11.03M UMI, COR 1.55 / 17.06 / 7.41)
2. `MT-RNR1` (`Mt_rRNA`, +42.67, 3.58%, 2.47M, COR 1.91 / 15.27 / 6.95)
3. `SNHG29` (`lncRNA`, +30.18, 1.79%, 186k)
4. `MTATP6P1` (`unproc_pg`, +28.94, 1.65%, 137k)
5. `GPX1` (`protein_coding`, +26.92, 1.42%, 99k)
6. `DANCR` (`lncRNA`, +23.62, 1.10%, 40k)
7. `CHASERR` (`lncRNA`, +22.02, 0.95%, 30k)
8. `SNHG6` (`lncRNA`, +20.88, 0.86%, 23k)
9. `OIP5-AS1` (`lncRNA`, +19.52, 0.75%, 18k)
10. `GAS5` (`lncRNA`, +19.18, 0.72%, 18k)
11. `MST1L` (`transcr_unproc_pg`, +19.00, 0.71%, 17k)
12. `ENSG00000213963` (`lncRNA`, +18.80, 0.70%, 19k)
13. `BCYRN1` (`lncRNA`, +18.55, 0.68%, 15k)
14. `SNHG16` (`lncRNA`, +18.21, 0.65%, 13k)
15. `SNHG14` (`lncRNA`, +18.09, 0.64%, 14k)
16. `TUG1` (`protein_coding`, +18.07, 0.64%, 14k)
17. `ENSG00000279289` (`TEC`, +17.80, 0.62%, 14k)
18. `SNHG5` (`lncRNA`, +17.65, 0.61%, 11k)
19. `MT1L` (`transcr_unproc_pg`, +17.27, 0.59%, 10k)
20. `PANTR1` (`lncRNA`, +17.24, 0.58%, 12k)
*(Rank dominance: Top 35 = **100%** `cell_B`-only; Top 100 = **98%**; all 354 sit inside Top 500 = **83.73%** of `sum(loading_MDS1^2)`.)*

**Top 12 Negative MDS1 Drivers (10–2,100× suppressed or zero in `cell_B` due to overlapping unfiltered-GTF features):**
`TEN1` (-13.84, `6,299 / 3 / 7,698` UMI, `TEN1-CDK3` readthrough; `CDK3` = `1,539 / 0 / 6,948`), `SLC9A3` (-13.63, `21,259 / 299 / 60,764`), `SPNS1` (-10.81, `6,946 / 138 / 13,810`), `THTPA` (-10.57, `3,810 / 37 / 2,612`), `NCF1` (-9.94, `4,571 / 90 / 3,005`, `NCF1B/C`), `A1BG` (-9.82, `5,212 / 113 / 1,960`, `A1BG-AS1`), `PILRB` (-9.75, `9,091 / 440 / 56,162`), `EIF4A1` (-9.43, `19,391 / 1,222 / 12,364`, `SNORA48/SNORD10`), `GTF2I` (-8.55, `52,443 / 6,534 / 247,634`, `GTF2IP1`), `GBA` (-8.46, `5,837 / 419 / 11,920`, `GBAP1`), plus `RBAK-RBAKDN` (`1,499 / 0 / 44,033`) and `LINC02210-CRHR1` (`170 / 0 / 15,397`).

### B.3 Exact Mathematical Mechanism, Counterfactual, Harmony Duplication & DRY UMAP Spec
1. **`limma::removeBatchEffect` algebraic invariance + 3-band sandwich + 6.6× HVG amplification:**
   - `DESeq2::vst(blind=FALSE, ~1)` maps all zeros in `cell_A` and `nucleus` to `c_0 = 4.1135` (`SD = 0`), while `cell_B` sits at `μ_B` (e.g., `MT-RNR2 = 19.62`, `Δ = 15.51`).
   - `limma` fits one binary shift `β̂ = (17/45)Δ` (`+5.86`), shifting `cell_A → 1.55`, `nucleus → 7.41` (exact weighted barycenter between `cell_A` and `cell_B`!), and `cell_B → 17.06`. The within-`"cell"` gap `17.06 − 1.55 = 15.51` is **100% invariant**, creating the symmetric 3-band sandwich (`ANOSIM = 0.00, Sil = 0.00` while `Mod = 0.86, LISI = 0.82`).
   - Post-`limma` HVG ranking (`rowVars`) removes normal `cell`-vs-`nucleus` variance while leaving bimodal `cell_B`-only variance intact, surging `cell_B`-only genes **6.6-fold** from **54/2,000 → 354/2,000**.
   - **Counterfactual (in-memory on 2,000-gene corrected matrix):** Dropping only the 354 `cell_B`-only genes collapses `Centroid Dist(A, B)` from **`68.45 → 22.16`** (**89.5% of squared distance removed**) and within-cell **`Silhouette(A vs B)` from `0.3296 → 0.0391`** (keeping only 1,594 shared genes: `21.33`, `90.3%`, `Sil = 0.0354`).
2. **Single-cell Harmony (`ECODA_Leiden: Harmony`) lineage duplication:** Stage 3 corrected `top2000` HVGs still contain **36 strictly `cell_B`-only genes** (`MT-RNR1/2`, `MTND1P23`, `SNHG29`, `GPX1`, `DANCR`, `BCYRN1`, `MT1L`, `GBA3`, `MST1L/P2`, `MTATP6P1`). With only 2-level `batch_key = "suspension_type"`, `harmonypy` cannot merge `cell_A` and `cell_B` within `"cell"`, so `leiden_res_2` duplicates every major renal epithelial lineage: **PT** (C30 `9,103/186` & C28 `5,127/107` vs C34 `25/5,266` & C29 `2/3,647`), **TAL** (C16 `6,435/31` & C33 `1,534/28` vs C46 `0/7,225` & C36 `11/3,549`), **CNT/DCT** (C39 `6,405/95` vs C54 `3/3,032`), **PC** (C40 `4,335/53` vs C59 `27/3,948`), **IC** (C56 `3,381/38` vs C63 `19/3,110` & C57 `15/2,761`).
3. **DRY UMAP Extension (`src/notebooks/run_singlecell_batch_geometry.py`):** `Kidney_KPMP_full` (`283,290` cells, `80` samples) is already verified in `.gate/stage3_noop_controls_20261109_v1/batch_views.json` (`RECEIPT_SHA = c8e1d9b5b0a4b485ecdb228c706c6f8a3de65f0861fc57b148de68cd39bb05b4`), with exact matching `obsm`/`obsp`/`obs`/`uns` keys and BeeGFS `stat` values (`unc`: `st_ino=11507416215115403212, st_size=8196886933, st_mtime_ns=1794182144000000000`; `cor`: `st_ino=5854203361005452596, st_size=8401786725, st_mtime_ns=1794182265000000000`). Extending `COHORT_SIZE` + `ecoda_singlecell_batch_cohort_v3` runs a 2-row `64G` Bamboo job (~10 min) and renders `Kidney_KPMP_full_UMAP.pdf` + `Kidney_KPMP_full_PCA.pdf` identically to `Lupus_PBMC_UMAP.pdf`.

---

## Section C — Gong & Sharma 3 Additional Subsets Feasibility, Sizing, Runtime & Schema Spec

- **Verdict:** **FEASIBLE** — **~8.5–10 hours total wall-clock** on Bamboo (Stage 4 skipped per Q13; all 3 subsets parallel; 302 TB BeeGFS scratch free, 89 TB NAS free).

### Table C.1 — All 8 Raw SoundLife `.h5ad` Files & 3 Verified Public Download URLs (`109.22 GiB`)

NAS directory: `/srv/smednas515.unige.ch/carmona_smb/DataCollections/Standardized_SingleCell_Datasets/GongSharma_2024_PrePrintTBD/output/`
*(Warning: Do NOT use legacy pre-downsampled `Gongsharma_all.h5ad` or `Gongsharma_cmv_females.h5ad` on NAS.)*

| Subset | SoundLife File | NAS Status | Exact Bytes | GiB | Verified Source URL (HTTP 200 + `\x89HDF`) |
|---|---|---|---:|---:|---|
| Young / Male | `SoundLife_YoungAdult_Male_CMVneg.h5ad` | Present (+ capped) | `29,623,351,516` | 27.59 | *(on NAS & scratch)* |
| Young / Male | `SoundLife_YoungAdult_Male_CMVpos.h5ad` | Present (+ capped) | `12,810,275,994` | 11.93 | *(on NAS & scratch)* |
| **Old / Male** | `SoundLife_OlderAdult_Male_CMVneg.h5ad` | **DOWNLOAD** | **`30,228,392,181`** | **28.15** | `https://allenimmunology.org/public/publication/download/d40dbd84-2a59-40c0-bd16-0d650d79eb8c/filesets/50431700-c0aa-4483-b4be-2e7b78ac8de6/SoundLife_OlderAdult_Male_CMVneg.h5ad` |
| Old / Male | `SoundLife_OlderAdult_Male_CMVpos.h5ad` | Present | `22,334,000,000` | 20.80 | *(on NAS)* |
| **Young / Female** | `SoundLife_YoungAdult_Female_CMVneg.h5ad` | **DOWNLOAD** | **`43,701,487,296`** | **40.70** | `https://allenimmunology.org/public/publication/download/d40dbd84-2a59-40c0-bd16-0d650d79eb8c/filesets/50431700-c0aa-4483-b4be-2e7b78ac8de6/SoundLife_YoungAdult_Female_CMVneg.h5ad` |
| Young / Female | `SoundLife_YoungAdult_Female_CMVpos.h5ad` | Present | `12,702,000,000` | 11.83 | *(on NAS)* |
| Old / Female | `SoundLife_OlderAdult_Female_CMVneg.h5ad` | Present | `22,377,000,000` | 20.84 | *(on NAS)* |
| **Old / Female** | `SoundLife_OlderAdult_Female_CMVpos.h5ad` | **DOWNLOAD** | **`43,348,261,499`** | **40.37** | `https://allenimmunology.org/public/publication/download/d40dbd84-2a59-40c0-bd16-0d650d79eb8c/filesets/50431700-c0aa-4483-b4be-2e7b78ac8de6/SoundLife_OlderAdult_Female_CMVpos.h5ad` |
| **Download Total (3 files)** | — | — | **`117,278,140,976`** | **`109.22`** | — |

### Table C.2 — Exact Per-Stratum & Per-Subset Counts (Raw vs Post-5,000-Cell Cap; 0 Samples < 500 Cells)

| Stratum / Subset (`datasets.json` Key) | Samples (CMV− / CMV+) | Subjects | Raw Cells | Post-5,000-Cap Cells | Scale vs Young/Male | Min–Max Raw Cells/Sample |
|---|---:|---:|---:|---:|---:|---|
| `BR1` Male CMV− / CMV+ | 107 / 73 | 12 / 9 | 1,712,244 / 1,206,761 | 531,291 / 365,000 | — | 1,291–33,900 / 11,311–30,849 |
| **`Gongsharma_cmv_young_males` *(existing)*** | **180** (107/73) | **21** | **2,919,005** | **896,291** | **1.00×** | 0 samples < 500 |
| `BR2` Male CMV− / CMV+ | 116 / 80 | 12 / 8 | 1,752,799 / 1,322,061 | 564,234 / 400,000 | — | 1,018–25,299 / 6,153–25,891 |
| **`Gongsharma_cmv_old_males` *(new)*** | **196** (116/80) | **20** | **~3,074,860** | **~964,234** | **1.08×** | 0 samples < 500 |
| `BR1` Female CMV− / CMV+ | 162 / 76 | 18 / 10 | 2,617,369 / 1,234,234 | 806,305 / 376,005 | — | 1,305–22,817 / 1,005–22,523 |
| **`Gongsharma_cmv_young_females` *(new)*** | **238** (162/76) | **28** | **~3,851,603** | **~1,182,310** | **1.32×** | 0 samples < 500 |
| `BR2` Female CMV− / CMV+ | 91 / 163 | 10 / 17 | 1,350,748 / 2,596,795 | 450,203 / 811,109 | — | 1,140–22,328 / 1,134–27,895 |
| **`Gongsharma_cmv_old_females` *(new)*** | **254** (91/163) | **27** | **~3,947,543** | **~1,261,312** | **1.41×** | 0 samples < 500 |
| **Total (All 4 Subsets / 3 New)** | **868 / 688** | **96 / 75** | **~13.79M / ~10.87M** | **~4.30M / ~3.41M** | **3.80× work** | **0 dropped** |

### Table C.3 — Bamboo Wall-Clock, Peak RAM & GPU VRAM Projections (All 3 New Subsets Parallel)

| Pipeline Step | `old/male` | `young/female` | `old/female` | Peak RAM / VRAM | Parallel Wall-Clock |
|---|---:|---:|---:|---|---|
| Download (3 missing files, 109.2 GiB) | ~10–15m | ~15–25m | ~15–25m | `4G` CPU | **~20–45 min** |
| Stage 1 + Stage 2 Cap (`seed=42`, 5,000/sample) | ~2m | ~3m | ~3m | `128G` CPU | **~5–10 min** |
| **Stage 3 (Full: Leiden + Harmony — DO NOT SKIP)** | ~31m | ~38m | ~42m | **`256G`** (`--max-mem 500G`) | **~45 min** |
| **Stage 4 (HiTME + scATOMIC)** | *SKIPPED (Q13)* | *SKIPPED (Q13)* | *SKIPPED (Q13)* | *Saves ~81 CPU-h & ~83 GiB* | **0 min** |
| Stage 5: `composition` (`ECODA_authors_HR`, `HR_NULL`, `GloProp`) | ~1m | ~1m | ~1m | `~18 GB` (`128G`) | ~2 min |
| Stage 5: `pseudobulk` (`hvg2000`) | ~2m | ~3m | ~3m | `~125 GB` (**start `256G`**) | ~5 min |
| Stage 5: `mofa` (`hvg2000_factors15`) | ~1m | ~1m | ~1.5m | `~90 GB` (`128G`) | ~2 min |
| Stage 5: `scitd` (`hvg2000_factors5`) | ~2m | ~2.5m | ~3m | `~111–160 GB` (**start `256G`, max `500G`**) | ~5 min |
| Stage 5: `pilot` (`hvg2000_highres`) / `qot` (`hvg2000_highres`) | ~1m / ~22m | ~1m / ~31m | ~1m / ~36m | `~34 GB` (`128G`) | ~36 min |
| Stage 5: `gloscope` (`hvg2000_pcadims30`) | ~1h 35m | ~2h 18m | ~2h 37m | `~90 GB` (`128G`) | ~2h 40m |
| Stage 5: `scpoli` / `mrvi` (`--gpu-policy any`, all 28 GPUs) | ~1–2h | ~1.3–2.6h | ~1.4–2.9h | `~75 GB` host / **`< 0.5 GiB` VRAM** | ~2–3h |
| **Stage 5: `pilotgm` (`hvg2000_highres`, CPU critical path)** | ~5.3h | ~6.5h | **~7.0–8.5h** | `~37 GB` (`128G`, `18:00:00` limit) | **~7.0–8.5h** |
| **Total End-to-End (Stage 4 Skipped)** | — | — | — | Max `256–500G` | **~8.5–10 hours** |

### C.4 `datasets.json` Schema (`use_for_supplementary_benchmark`) & `SF37` Appendix Figure Spec
- **Why Option A (`use_for_benchmark: false`, `use_for_supplementary_benchmark: true`, non-underscore keys):** Leading underscores (`_Gongsharma_*`) are rejected by `COMPONENT` regex in `derivative_artifacts.py:20` and leak into `project_analysis_release.sh` (`_debug$` filter), while `use_for_benchmark: true` breaks hard-asserted `== 11` checks across production notebooks and tests.
- **Stage 3 vs Stage 4 rationale:** Full Stage 3 takes only ~45 min and guarantees exact parity with `Gongsharma_cmv_young_males`. Stage 4 is 100% skippable with zero validator/pipeline breakage in 4-col `REQUESTED_SCOPE_MODE` because none of the 12 `Supp_fig_17/19` methods use HiTME/scATOMIC.
- **Single-wave Stage 5 fix:** Adding 4-col single-combo tokens `mofa:hvg2000_factors15` and `scitd:hvg2000_factors5` resolves the `benchmark_request_scope.py:71-77` `hvg2000` cache-overlap error and cuts `scitd` RAM from `~185–260 GB` to `~111–160 GB`.
- **`SF37` (`Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.pdf`) spec:** Standalone script `src/notebooks/build_gongsharma_4subsets_supp_fig.R` cloning `Supp_fig_17/19` (`3 × 2` patchwork, `14 × 9`, 5 unscaled metrics × 12 main methods: `ECODA_authors`, `Shuffled_baseline`, `Pseudobulk`, `MOFA`, `scITD`, `MrVI`, `scPoli`, `PILOT`, `GloScope`, `GloProp`, `QOT`, `PILOT-GM-VAE`). Reuses reviewed `Gongsharma_cmv_young_males` from active release + `< 6 MB` checksum-verified Stage 5 outputs for the 3 new subsets. **Statistical note:** Omit `stat_compare_means()` because `n = 4` paired strata cannot reach `p < 0.05` (minimum two-sided paired Wilcoxon `p = 0.125` exact / `0.1003` asymptotic); note this explicitly in the caption.

---

## Section D — Complete 44-Row Manuscript & Figure Filename Crosswalk (+ Supplementary Data 1)

*(Updated from `manuscript_figs_research.md` §6 with new **`SF36`** Lung excluded and **`SF37`** Gong & Sharma 4-subset sensitivity. **Policy note:** `Figure_1__composed.pdf` stays untouched in Dropbox `Figures_PDF/` and is NOT copied to `plots/Figure_1.pdf`. Retired Dropbox files to remove: `Figure_5_batcheffect_Joanito_PCA.pdf`, `Supp_fig_22_batcheffect_multistudy.pdf`.)*

| # | `.docx` Label (`Para`) | Previous / Source File in `plots/` | Generating Script / Notebook | Previous Dropbox `Figures_PDF/` | Canonical Filename (`plots/` Root & Dropbox) | Status / Notes |
|---:|---|---|---|---|---|---|
| 1 | **Figure 1** (`P024`) | *(Keep in Dropbox; do NOT copy to `plots/Figure_1.pdf`)* | Manual Affinity Designer (`plots/archive/Figure_1__composed.af`) | `Figure_1__composed.pdf` (`2026-03-27`) | **`Figure_1__composed.pdf`** *(Dropbox only)* | Unchanged; stays untouched in Dropbox. |
| 2 | **Figure 2** (`P036`) | `Figure_2.pdf` (`2026-11-26`) | `notebooks/benchmark_analysis.rmd:3025` | `Figure_2_.pdf` (Mar, stale) | `Figure_2.pdf` | Sync to Dropbox; remove `Figure_2_.pdf`. |
| 3 | **Figure 3** (`P046`) | `Figure_3.pdf` (`2026-11-26`) | `notebooks/benchmark_analysis.rmd:1583` + `regenerate_figure3_leiden5.R` | `Figure_3_.pdf` (Mar, stale) | `Figure_3.pdf` | Sync to Dropbox; remove `Figure_3_.pdf`. |
| 4 | **Figure 4** (`P054`) | `Figure_4.pdf` (`2026-11-27`) | `notebooks/benchmark_analysis.rmd:2483` + `regenerate_figure_4.R` | `Figure_4_.pdf` (Mar, stale) | `Figure_4.pdf` | Sync to Dropbox; remove `Figure_4_.pdf`. |
| 5 | **Figure 5** (`P061`) | `Figure_5.pdf` (`2026-12-04`, **15-row**) | `src/notebooks/build_batch_6cohort_figures_20261126.R` | `Figure_5_batcheffect_Joanito_PCA.pdf` (obsolete) | `Figure_5.pdf` | Regenerated (Track 2, no `Harmony + CT-drop`); remove old Joanito Fig 5. |
| 6 | **Figure 6** (`P070`) | `ecoda_application_cancer_clustering/20261108-v1/breast_cross_cohort_pca_and_stratification.pdf` | `src/notebooks/ecoda_application_cancer_clustering.R:389` | Missing | `Figure_6.pdf` | Copy to `plots/` root & Dropbox. |
| 7 | **Figure 7** (`P072`) | `ecoda_application_cancer_clustering/20261108-v1/bassez_hitme_shared_heatmap.pdf` | `src/notebooks/ecoda_application_cancer_clustering.R:398` | Missing | `Figure_7.pdf` | Copy to `plots/` root & Dropbox. |
| 8 | **Supp Fig 1** (`P256`) | `Supp_fig_1.pdf` (`2026-11-26`) | `notebooks/benchmark_analysis.rmd:3623` | `Supp_fig_1_metrics_correlation.pdf` (stale) | `Supp_fig_1_metrics_consistency.pdf` | Canonicalize & sync. |
| 9 | **Supp Fig 2** (`P258`) | `Supp_fig_X2.pdf` (`2026-11-26`) | `notebooks/benchmark_analysis.rmd:3629` | Missing (collision) | `Supp_fig_2_modularity_knn_sensitivity.pdf` | Resolves `Supp_fig_2` vs `X2` collision. |
| 10 | **Supp Fig 3** (`P262`) | `Supp_fig_2_methodparameter_screening.pdf` | `notebooks/benchmark_analysis.rmd:1977` | `Supp_fig_2_*` (stale, off by -1) | `Supp_fig_3_methodparameter_screening.pdf` | Canonicalize & sync. |
| 11 | **Supp Fig 4** (`P265`) | `Supp_fig_3_benchmark_mds_Adams.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_3_*` (stale, off by -1) | `Supp_fig_4_benchmark_mds_Adams.pdf` | Canonicalize & sync. |
| 12 | **Supp Fig 5** (`P268`) | `Supp_fig_4_benchmark_mds_Bassez.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_4_*` (stale, off by -1) | `Supp_fig_5_benchmark_mds_Bassez.pdf` | Canonicalize & sync. |
| 13 | **Supp Fig 6** (`P271`) | `Supp_fig_5_benchmark_mds_Gongsharma_cmv_young_males.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_5_*` (stale, off by -1) | `Supp_fig_6_benchmark_mds_Gongsharma_cmv_young_males.pdf` | Canonicalize & sync. |
| 14 | **Supp Fig 7** (`P275`) | `Supp_fig_6_benchmark_mds_Kfoury.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_6_*` (stale, off by -1) | `Supp_fig_7_benchmark_mds_Kfoury.pdf` | Canonicalize & sync. |
| 15 | **Supp Fig 8** (`P278`) | `Supp_fig_7_benchmark_mds_Kim.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_7_*` (stale, off by -1) | `Supp_fig_8_benchmark_mds_Kim.pdf` | Canonicalize & sync. |
| 16 | **Supp Fig 9** (`P281`) | `Supp_fig_8_benchmark_mds_Lee.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_8_*` (stale, off by -1) | `Supp_fig_9_benchmark_mds_Lee.pdf` | Canonicalize & sync. |
| 17 | **Supp Fig 10** (`P285`) | `Supp_fig_9_benchmark_mds_Pelka.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_9_*` (stale, off by -1) | `Supp_fig_10_benchmark_mds_Pelka.pdf` | Canonicalize & sync. |
| 18 | **Supp Fig 11** (`P288`) | `Supp_fig_10_benchmark_mds_Smillie.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_10_*` (stale, off by -1) | `Supp_fig_11_benchmark_mds_Smillie.pdf` | Canonicalize & sync. |
| 19 | **Supp Fig 12** (`P291`) | `Supp_fig_11_benchmark_mds_Stephenson.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_11_*` (stale, off by -1) | `Supp_fig_12_benchmark_mds_Stephenson.pdf` | Canonicalize & sync. |
| 20 | **Supp Fig 13** (`P294`) | `Supp_fig_12_benchmark_mds_Wu.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_12_*` (stale, off by -1) | `Supp_fig_13_benchmark_mds_Wu.pdf` | Canonicalize & sync. |
| 21 | **Supp Fig 14** (`P297`) | `Supp_fig_13_benchmark_mds_Zhang.pdf` | `notebooks/benchmark_analysis.rmd:785` | `Supp_fig_13_*` (stale, off by -1) | `Supp_fig_14_benchmark_mds_Zhang.pdf` | Canonicalize & sync. |
| 22 | **Supp Fig 15** (`P300`) | `Supp_fig_14.pdf` (`2026-11-26`) | `src/notebooks/regenerate_supp_fig_14_classic_profile.R` | `Supp_fig_14_benchmark_exec_times.pdf` (stale) | `Supp_fig_15_runtime_and_memory.pdf` | Canonicalize & sync. |
| 23 | **Supp Fig 16** (`P303`) | `Supp_fig_15_benchmark_extended.pdf` | `notebooks/benchmark_analysis.rmd:3123` | `Supp_fig_15_*` (stale, off by -1) | `Supp_fig_16_benchmark_extended.pdf` | Canonicalize & sync. |
| 24 | **Supp Fig 17** (`P306`) | `Supp_fig_16AB_trans_zero_anosim.pdf` | `recompute_supp_fig_16A/B_*.R` | `Supp_fig_16AB_*` (stale, off by -1) | `Supp_fig_17_trans_zero_anosim.pdf` | Canonicalize & sync. |
| 25 | **Supp Fig 18** (`P302`) | `Supp_fig_18_Stephenson_IFN_cell_states.pdf` | `src/notebooks/build_supp_fig_18_stephenson_ifn_states.R` | Synced (2026-12-07) | `Supp_fig_18_Stephenson_IFN_cell_states.pdf` | Replaced CD14+ pseudobulk (archived under `plots/archive_old_numbering/`); Row 1 MrVI vs ECODA_LR vs ECODA_LR_IFN (`IFN_UCell > 0.05`) + Row 2 IFN_UCell boxplot. |
| 26 | **Supp Fig 19** (`P311`) | `Supp_fig_17_benchmark_unscaled_metrics_perdataset.pdf` | `notebooks/benchmark_analysis.rmd:429` | `Supp_fig_17_*` (stale, off by -2) | `Supp_fig_19_benchmark_unscaled_metrics_perdataset.pdf` | Canonicalize & sync. |
| 27 | **Supp Fig 20** (`P315`) | `Supp_fig_18_annotationmethods_barplot_mod_ari.pdf` | `notebooks/benchmark_analysis.rmd:1405` | `Supp_fig_18_*` (stale, off by -2) | `Supp_fig_20_annotationmethods_mod_ari_sil_lisi.pdf` | Canonicalize & sync (all 4 metrics). |
| 28 | **Supp Fig 21** (`P318`) | `Supp_fig_19_Bassez_Lee_Stephenson.pdf` | `notebooks/benchmark_analysis.rmd:1797` | `Supp_fig_19_*` (stale, off by -2) | `Supp_fig_21_annotation_auto_vs_leiden_mds.pdf` | Canonicalize & sync. |
| 29 | **Supp Fig 22** (`P320`) | `Supp_fig_TMP_Adams_marker_dotplot_leiden5.pdf` | `src/notebooks/build_adams_marker_dotplot_leiden5.R` | Missing | `Supp_fig_22_Adams_marker_dotplot_leiden5.pdf` | Canonicalize & sync; replaces retired `CombinedPBMC`. |
| 30 | **Supp Fig 23** (`P322`) | `Supp_fig_X_ECODA_authors_HR_cell_subsetting.pdf` | `notebooks/benchmark_analysis.rmd:4357` | Missing | `Supp_fig_23_cell_downsampling.pdf` | Canonicalize & sync. |
| 31 | **Supp Fig 24** (`P325`) | `Supp_fig_20_HVCs_per_dataset.pdf` | `notebooks/benchmark_analysis.rmd:2531` | `Supp_fig_21_*` (stale, off by -3) | `Supp_fig_24_HVCs_per_dataset.pdf` | Canonicalize & sync. |
| 32 | **Supp Fig 25** (`P328`) | `Supp_fig_21_featureselectionHVC_barplot_mod_ari_sil_lisi.pdf` | `notebooks/benchmark_analysis.rmd:2353` | `Supp_fig_20_*` (stale, off by -4) | `Supp_fig_25_HVC_mod_ari_sil_lisi.pdf` | Canonicalize & sync. |
| 33 | **Supp Fig 26** (`P334`) | `Supp_fig_TMP_BatchMDS_Breast_cancer.pdf` | `src/notebooks/build_batch_6cohort_figures_20261126.R` | Missing | `Supp_fig_26_BatchMDS_Breast_cancer.pdf` | Regenerated (Track 2, 7 rows). |
| 34 | **Supp Fig 27** (`P336`) | `Supp_fig_TMP_BatchMDS_Covid19_PBMC.pdf` | `src/notebooks/build_batch_6cohort_figures_20261126.R` | Missing | `Supp_fig_27_BatchMDS_Covid19_PBMC.pdf` | Regenerated (Track 2, 7 rows). |
| 35 | **Supp Fig 28** (`P338`) | `Supp_fig_TMP_BatchMDS_Joanito.pdf` | `src/notebooks/build_batch_6cohort_figures_20261126.R` | Missing | `Supp_fig_28_BatchMDS_Joanito.pdf` | Regenerated (Track 2, 7 rows). |
| 36 | **Supp Fig 29** (`P340`) | `Supp_fig_TMP_BatchMDS_Kidney_KPMP_full.pdf` | `src/notebooks/build_batch_6cohort_figures_20261126.R` | Missing | `Supp_fig_29_BatchMDS_Kidney_KPMP_full.pdf` | Regenerated (Track 2, 7 rows; root cause in Sec B). |
| 37 | **Supp Fig 30** (`P342`) | `Supp_fig_TMP_BatchMDS_Lupus_PBMC.pdf` | `src/notebooks/build_batch_6cohort_figures_20261126.R` | Missing | `Supp_fig_30_BatchMDS_Lupus_PBMC.pdf` | Regenerated (Track 2, 7 rows). |
| 38 | **Supp Fig 31** (`P344`) | `Supp_fig_TMP_BatchMDS_Stephenson.pdf` | `src/notebooks/build_batch_6cohort_figures_20261126.R` | Missing | `Supp_fig_31_BatchMDS_Stephenson.pdf` | Regenerated (Track 2, 7 rows). |
| 39 | **Supp Fig 32** (`P347`) | `Supp_fig_TMP_ECODA_becm_comp_ANOSIM.pdf` | `src/notebooks/build_batch_6cohort_figures_20261126.R` | Missing | `Supp_fig_32_ECODA_batch_mitigation_ANOSIM.pdf` | Regenerated (Track 2, orange curve KEPT). |
| 40 | **Supp Fig 33** (`P351`) | `ecoda_application_cancer_clustering/20261108-v1/appendix_yan_zhang_hr_heatmaps.pdf` | `src/notebooks/ecoda_application_cancer_clustering.R:404` | Missing | `Supp_fig_33_cancer_Yan_Zhang_heatmaps.pdf` | Copy to `plots/` root & Dropbox. |
| 41 | **Supp Fig 34** (`P353`) | `ecoda_application_cancer_clustering/20261108-v1/cross_cohort_all_datasets_pc1_pc2_clustered_correlation_matrix_heatmap.pdf` | `src/notebooks/ecoda_application_cancer_clustering.R:407` | Missing | `Supp_fig_34_cancer_cross_cohort_PC_correlation.pdf` | Copy to `plots/` root & Dropbox. |
| 42 | **Supp Fig 35** (`P355`) | `ecoda_application_cancer_clustering/20261108-v1/pelka_hitme_shared_heatmap.pdf` | `src/notebooks/ecoda_application_cancer_clustering.R:398` | Missing | `Supp_fig_35_cancer_Pelka_CRC_heatmap.pdf` | Copy to `plots/` root & Dropbox. |
| 43 | **Supp Fig 36 *(NEW)*** | *(New — Track 2)* | `src/notebooks/build_lung_batch_supp_fig.R` | Missing | `Supp_fig_36_BatchMDS_Lung_excluded.pdf` | New 3×3 Lung exclusion figure (`ANOSIM > 0.15` line); cited in Methods `P089`/`P146`. |
| 44 | **Supp Fig 37 *(NEW)*** | `Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.pdf` | `src/notebooks/build_gongsharma_4subsets_supp_fig.R` | Synced (2026-12-08) | `Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.pdf` | Completed 4-subset Gong & Sharma unscaled metrics appendix figure (modeled on `SF19`); synced to Dropbox & embedded in `0712.docx`. |
| — | **Supp Data 1** (`P253`) | `Supp_Table_Adams_AuthorsHR_vs_LeidenRes5.xlsx` | `src/notebooks/build_adams_leiden5_xlsx.R:78` | Missing | `Supp_Table_Adams_AuthorsHR_vs_LeidenRes5.xlsx` | Keep exact filename cited in `P253`; sync to Dropbox. |

---

## Track 2 Addendum — Kidney KPMP Symmetric GTF Harmonization (`2026-12-07`, COMPLETED)
- **Root cause & fix:** Upstream GTF mismatch in CZ CELLxGENE `Kidney_KPMP_full.h5ad` (`17` `cell_B` vs `28` `cell_A` + `35` `nucleus`) harmonized via Pipeline 2 Option A symmetric filter (`src/2_dataset_specific_preprocessing/1.8.1_filter_kidney_kpmp_gtf.py`, commits `707524f3`, `1de31ed1`, zero label leakage): removed `4,294 / 33,140` genes (`3,652` `cell_B_only` + `642` `cell_B_absent`; `28,846` retained in Stage 2; `28,726` after Stage 3 `min_cells=3`; full list at `data/derived/kidney_kpmp_gtf_20261207/stage2/kidney_kpmp_gtf_removed_genes.csv`).
- **Completed & approved Bamboo gates:** Gate 1 (`ecoda_stage2_kidney_gtf_20261207_v1`), Gate 2 (`ecoda_stage3_kidney_gtf_20261207_v1`, `ECODA_RUN_AUDIT_OK`), Gate 3a (`ecoda_stage5_kidney_gtf_unc_20261207_v2`, `ECODA_RUN_AUDIT_OK`), Gate 3b (`ecoda_stage5_kidney_gtf_cor_20261207_v3`, `ECODA_RUN_AUDIT_OK`), Gate 4 (`ecoda_stage5_singlecell_kidney_gtf_20261207_v1`, `--validate` OK); NAS release `releases/20261207-kidney-gtf-v1/` synced with `--chmod=ugo+rwX`.
- **Key metric changes (Kidney KPMP corrected):** `MrVI` bio ANOSIM `0.354 -> 0.418`, `Pseudobulk (limma)` bio ANOSIM `0.169 -> 0.307` (batch Modularity `0.86 -> 0.144`, 3-band sandwich eliminated), `ECODA_Leiden (Harmony)` bio ANOSIM `0.053 -> 0.105` (disjoint `cell_A`/`cell_B` split eliminated), `ECODA_authors (CT-drop)` `0.207` (unchanged).
- **Refreshed 15-row Figure 5A means:** `MrVI (X)` `0.761`, `ECODA_authors (X, CT-drop)` `0.727`, `ECODA_authors (unc)` `0.699`, `ECODA_Leiden (X, Harmony)` `0.685`, `GloScope (X, Harmony)` `0.673`, `ECODA_Leiden (unc)` `0.594`, `GloScope (unc)` `0.582`, `Pseudobulk (X, limma)` `0.550`, `MrVI (unc)` `0.547`, `Pseudobulk (unc)` `0.480`, `QOT (X)` `0.430`, `QOT (unc)` `0.405`, `PILOT (X)` `0.265`, `PILOT (unc)` `0.265`, `Shuffled_baseline` `0.098`.
- **Refreshed figures & manuscript:** `Figure_5.pdf`, `Supp_fig_29_BatchMDS_Kidney_KPMP_full.pdf`, `Supp_fig_32_ECODA_batch_mitigation_ANOSIM.pdf`, `plots/singlecell_batch_geometry_20261110_v2/Kidney_KPMP_full_{UMAP,PCA}.pdf`, `plots/internal_diagnostics/overview_anosim_benchmark_vs_batch_corrected.pdf`, `.docx` tracked changes (`P059`, `P146`, `P340`, `ST4/T03`, media PNGs), and Dropbox `Figures_PDF/` MD5-verified sync.

---

## Track 5 Addendum — Gong & Sharma 4-Subset Sensitivity (`SF37`, `2026-12-08`, COMPLETED)
- **Stage 1–5 Bamboo execution (39/39 artifacts MD5-verified, 0 failures):**
  - `stage2_gongsharma_3subsets_20261206_v1` (`old_males`: 964,167; `young_females`: 1,182,310; `old_females`: 1,261,269 cells) and `stage3_gongsharma_3subsets_20261206_v1` (`ECODA_RUN_AUDIT_OK`, 89.86 GB synced to NAS; Stage 4 skipped per Q13).
  - Stage 5: 37/39 artifacts in `stage5_gongsharma_3subsets_20261206_v2` + 2/39 `pilotgm` recovery artifacts (`young_females`, `old_females`) in `stage5_gongsharma_pilotgm_2subsets_20261207_v3` (`ECODA_RUN_AUDIT_OK`, synced to NAS `releases/gongsharma_4subsets_pilotgm_recovery_v3/`).
  - Compact local mirror (`data/derived/gongsharma_4subsets_20261208/{results,embeddings}/`, 24 `.rds` + 15 `.feather` + 39 `.md5` sidecars): 39/39 MD5 verified locally (`ok=39, fail=0`).
- **Scoring & `SF37` build (`src/notebooks/build_gongsharma_4subsets_supp_fig.R`):**
  - Reused reviewed `Gongsharma_cmv_young_males` (`GongSharma`, n = 180) scores from `data/derived/benchmark_reporting_20261110_v2/core_scores.csv`; scored `old_males` (n = 196), `young_females` (n = 238), and `old_females` (n = 254) identically via `calc_sep_score()` across all 12 `benchmark_main_method_keys` × 5 `evaluation_metrics()` (`240` rows saved to `data/derived/gongsharma_4subsets_20261208/gongsharma_4subsets_scores.csv`; `scITD` exception logged: 0 dropped in `old_males`, 40 dropped in `young_females`, 20 dropped in `old_females`).
  - **Mean unscaled scores across all 4 strata (ANOSIM / Modularity / ARI / Silhouette / sLISI):**
    - `ECODA_authors`: `0.6089 / 0.8929 / 0.5394 / 0.1656 / 0.8812` (#1 ANOSIM in every stratum: YM `0.6953`, OM `0.4600`, YF `0.7849`, OF `0.4954`; #1 sLISI)
    - `GloProp`: `0.5091 / 0.9089 / 0.5667 / 0.2041 / 0.8631` (#1 Modularity, ARI, Silhouette; #2 ANOSIM, sLISI)
    - Next highest ANOSIM: `scPoli` (`0.2761`), `GloScope` (`0.2195`), `scITD` (`0.1852`), `QOT` (`0.1680`), `PILOT` (`0.1626`), `MOFA` (`0.1591`), `PILOT-GM-VAE` (`0.1447`), `Pseudobulk` (`0.1445`), `MrVI` (`0.0450`), `Shuffled_baseline` (`0.0158`).
- **Outputs, Dropbox & Manuscript (`Halter_etal_bioRxiv_ReviewCommons_revised_0712.docx`):**
  - Rendered & visually verified `plots/Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.pdf` (`14 × 9`, 3×2 grid modeled on `SF19`, omitting `stat_compare_means` at `n = 4`) and 300 dpi PNG `plots/internal_diagnostics/docx_media/Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.png`.
  - Synced PDF to `/Users/christianhalter/Library/CloudStorage/Dropbox/ECODA/2nd_submission/Figures_PDF/Supp_fig_37_Gongsharma_4subsets_unscaled_metrics.pdf` (MD5 `527562329102cc99c79e5af4f84062e4` verified; `Figure_1__composed.pdf` preserved).
  - Updated `Halter_etal_bioRxiv_ReviewCommons_revised_0712.docx` with Word Tracked Changes (`Christian Halter`, `2026-12-08T07:00:00Z`): added `SF37` citation (`REF _Ref230002038 \h`) in Methods `P147` (preserving strict `SF36 -> SF37` sequential order with zero renumbering of `SF1–SF36`) and appended `Supplementary Figure 37` (embedded 14:9 PNG + dynamic `SEQ Supplementary_Figure \* ARABIC` caption with `_Ref230002038`) immediately after `SF36`. Validated OOXML ZIP CRC (`testzip() == None`), XML/rels parse (28 files), 0 untracked diffs vs pre-SF37 backup, and visually inspected LibreOffice-rendered PDF pages.


---

## Track 3 Addendum — Kidney KPMP (`Kidney_KPMP_full`) Improved Harmony (`theta4_lamb0.5`, `2026-12-08`, STAGED FOR DROPBOX APPROVAL)
- **Code & commit:** Added `HARMONY_PARAM_OVERRIDES[("Kidney_KPMP_full", "batch_effect_corrected")]` (`theta=4.0, sigma=0.1, lamb=0.5, nclust=100, epsilon_harmony=1e-4, max_iter_harmony=15, random_state=0`, stored in `uns["harmony_params"]`; `uns["batch_contract"]` and `datasets.json` untouched; zero biological labels) in `src/3_scrnaseq_preprocessing/1.1.1_preprocess.py` + `tests/test_harmony_param_overrides.py` (commit `eb71950b50589880560f8058e16acae341ab4555`, 4/4 local preprocessing tests pass).
- **Bamboo durable gates (all `COMPLETED`, audited, reviewer-approved, NAS-synced with `--chmod=ugo+rwX` to `releases/20261208-kidney-harmony-v1/`):**
  - Gate 1 (Stage 3): `ecoda_stage3_kidney_harmony_20261208_v1` (jobs `4988179–4988181`, `ECODA_RUN_AUDIT_OK`, `283,290 × 28,726`, `80` samples; cor MD5 `580c9330102a82a276c1cad2a10322c6`, unc MD5 `7caf73583e644eed02bbbae525701386`).
  - Gate 2a (Stage 5 cor): `ecoda_stage5_kidney_harmony_cor_20261208_v1` (18/18 jobs `4988261–4988304`, `ECODA_RUN_AUDIT_OK`).
  - Gate 2b (DRY Single-Cell UMAP): `ecoda_stage5_singlecell_kidney_harmony_20261208_v2` (jobs `4988262–4988264`, `--validate` OK; 50D iLISI `0.0086 -> 0.1813`, cLISI `0.9909 -> 0.9917`).
- **Key metric changes (Kidney KPMP corrected, default Harmony → `theta4_lamb0.5`):**
  - `ECODA_Leiden (Harmony)`: bio ANOSIM `0.1053 -> 0.4018`, batch ANOSIM `0.9851 -> 0.4265`, bio ARI `0.1102 -> 0.3919` (#1 ARI of all 7 methods), batch ARI `1.0000 -> 0.0157`.
  - `GloScope (Harmony)`: bio ANOSIM `0.1015 -> 0.3294`, batch ANOSIM `0.9491 -> 0.1879`.
  - `QOT (Harmony)`: bio ANOSIM `0.1187 -> 0.2678`, batch ANOSIM `0.9671 -> 0.1441`.
  - `PILOT (Harmony)`: bio ANOSIM `0.1206 -> 0.1508`, batch ANOSIM `0.3386 -> 0.1332`.
  - Non-Harmony methods (`MrVI` `0.4177`, `Pseudobulk` `0.3075`, `ECODA_authors CT-drop` `0.2069`) unchanged.
- **Refreshed 15-row Figure 5A means:** `MrVI (X)` `0.759` (#1), `ECODA_Leiden (X, Harmony)` `0.742` (**#4→#2**), `ECODA_authors (X, CT-drop)` `0.726` (#3), `GloScope (X, Harmony)` `0.706` (**#5→#4**), `ECODA_authors (unc)` `0.699` (#5), `ECODA_Leiden (unc)` `0.593`, `GloScope (unc)` `0.581`, `Pseudobulk (X, limma)` `0.548`, `MrVI (unc)` `0.547`, `Pseudobulk (unc)` `0.479`, `QOT (X)` `0.460`, `QOT (unc)` `0.405`, `PILOT (X)` `0.275`, `PILOT (unc)` `0.265`, `Shuffled_baseline` `0.098`.
- **Local figures & staging:** Regenerated & visually verified `Figure_5.pdf`, `Supp_fig_29_BatchMDS_Kidney_KPMP_full.pdf`, `Supp_fig_32_ECODA_batch_mitigation_ANOSIM.pdf`, `overview_anosim_benchmark_vs_batch_corrected.pdf`, `Kidney_KPMP_full_{UMAP,PCA}.pdf`; staged 300 dpi PNGs in `data/derived/kidney_kpmp_harmony_20261208/docx_media/` and manuscript edits in `data/derived/kidney_kpmp_harmony_20261208/manuscript_update_staging.md`. **Hard stop honored:** Dropbox `.docx` and `Figures_PDF/` untouched pending explicit user confirmation.
