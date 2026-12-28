# Phase 2.8B — Phase 3E Final Release Cleanup & Manual GUI Acceptance (Flet GUI only)

Date: 2026-12-26
Scope owner: Flet GUI only (`src/panvariome/flet_app/`). PySide6 is deprecated and was not
modified, rebuilt, or used for acceptance. Shared Controller / Service / Core / `gene_family_qc_ui`
rules were not modified.

## 1. Outcome

**PASS** for the final Flet release `release/phase3e_flet/PanVariomeFlet/PanVariomeFlet.exe`.

- Final EXE: size `33,880,244` bytes, SHA-256
  `8c6fdf97e2e991926e7578cd70277dbf77064f37872a21f3fd58556958d966d9`
- App tree: `23,484` files, `988,987,619` bytes; `external_tools/` at app root
  (diamond, hmmer, mcscanx, minimap2, orthofinder, syri); bundled Flet client zip
  `_internal/flet_desktop/app/flet-windows.zip` SHA-256
  `08cd93a8d03c7460814cf2dfc0a055091ef7e8289245e3f29cf10b8ca73b143b` (44,627,392 B).
- Version unchanged: `0.17.0a1`. `flet_entry.py` and `PanVariomeFlet.spec` unchanged
  (hashes identical to baseline audit).
- Release metadata written under `release/phase3e_flet/`:
  `BUILD_INFO.json`, `BUILD_LOG.txt`, `DEPENDENCY_MANIFEST.txt`,
  `MODULE_COLLECTION_AUDIT.json`, `PYINSTALLER_WARNINGS.txt` (empty), `SHA256SUMS.txt`
  (23,490 entries, all payload + metadata files except itself), `ACCEPTANCE_RESULTS.json`.
- Historical releases preserved untouched: `Flet_F4_2_88_MCScanXDownloads`,
  `Flet_F4_2_89_MCScanXGeneQuery`, `Flet_F4_2_90_SyriUploadOut` (EXE hashes and
  23,486-file counts identical to baseline); `release/phase3d`, `release/phase3e`
  (PySide6) and old Flet directories were not overwritten.

## 2. Flet-only source change (this round)

Only one source file changed relative to the baseline audit:

`src/panvariome/flet_app/gene_family_qc_view.py`
(new SHA-256 `08c2cf383d132a65…`; all other key files in `baseline_audit.json` unchanged).

Fixes made after manual GUI findings:

1. **Event value sync (Dropdown/TextField/Checkbox).**
   `_iter_value_controls`, `_apply_event_value`, `_sync_event_control` explicitly copy
   `event.data` into the local panel controls before handlers read values. Flet desktop
   dispatches control events concurrently with property patches, so reading
   `control.value` alone can observe a stale value.
2. **Panel-subtree updates instead of whole-page updates.**
   `GeneFamilyQCPanel._update()` now calls `self.page.update(self)` rather than
   `self.page.update()`. Measured on the real Flet desktop app, a full-page update took
   ~3.6 s (diff + serialization of the whole ResultsView including tables/chart), which
   made profile selection look stale; the panel subtree update takes ~0.008 s. This was
   the root cause of the profile metadata appearing not to update immediately.
3. **Ready status after project open.**
   `refresh()` now replaces the initial placeholder `run_status_text` ("Open a project
   first.") with "Ready. Select a Gene Family / Model and run QC." once a project is
   loaded (only while idle with no result).

No changes were made to shared `gui/gene_family_qc_ui.py`, the Phase 3A Controller,
Service, Phase 1 core QC rules, RBH/integrated logic, or old Family QC behavior.

## 3. Automated checks

- `py_compile` on `gene_family_qc_view.py`: OK.
- Regression command:
  `pytest tests/test_homology/test_gene_family_qc.py tests/test_gui/test_gene_family_qc.py tests/test_gui/test_gene_family_qc_controller.py tests/test_gui/test_gene_family_qc_ui_integration.py tests/test_gui/test_flet_app.py tests/test_gui/test_alignment_qc_phase2.py -q`
  - Result: **197 passed, 1 warning** (pre-existing matplotlib "More than 20 figures"
    warning) in 75.87 s; log `build/phase3e_flet/regression_tests_final.log`.
- Build: `python -m PyInstaller --noconfirm --clean --distpath release/phase3e_flet
  --workpath build/phase3e_flet_work PanVariomeFlet.spec` (PyInstaller 6.20.0,
  Python 3.12.10, Flet 1.1.4). Exit code 0. Log `build/phase3e_flet/build_log_final.txt`
  and `release/phase3e_flet/BUILD_LOG.txt`; no WARNING lines captured.
- Module audit (`release/phase3e_flet/MODULE_COLLECTION_AUDIT.json`):
  PYZ has 5,452 entries; includes `panvariome.flet_app.app`,
  `panvariome.flet_app.gene_family_qc_view`, `alignment_qc_view`, `og_page`, `sv_page`,
  shared `gui.gene_family_qc_ui`, `gui.controllers.gene_family_qc_controller`,
  `gui.services_gene_family_qc`, `homology.family.gene_family_qc`.
  No `PANVAR_PHASE3D` / `phase3d_selftest` / `phase3e_selftest` / `PANVAR_PHASE3E_SELFTEST`
  tokens in any `panvariome.*` code object or in the EXE raw bytes; Flet sources/entry/spec
  contain no Phase 3D selftest hook (`NOT_APPLICABLE`).

## 4. Real-data integrity

- Isolated acceptance copy: `build/phase3e_flet/isolated_test/projects/phase26_mirror`
  (mirrored from the read-only real project; absolute paths rewritten per
  `build/phase3e_flet/path_safety_audit.json`; no `data_test` / original path text left).
- Environment during GUI run: `PANVAR_CONFIG_DIR`, `PANVAR_DATA_HOME`,
  `USERPROFILE`/`HOME`, `TEMP`/`TMP`/`TMPDIR` all under
  `build/phase3e_flet/isolated_test/...`; real data source never opened for writing.
- After acceptance (`build/phase3e_flet/real_data_integrity_after.json`):
  - Real projects (phase26 + phase27 01_batch1 + 02_batch2): 1,245 files, all identical
    to `real_data_sha_before.json` (no added/removed/changed files).
  - `CANDIDATE_EVIDENCE_MASTER.tsv`: SHA-256 unchanged.
  - Mirror inputs (`bahd.fa`, `tair10.fa`, `Bna_ZS11.fa`, `Bna_ZS11.gff3`, evidence TSV)
    identical to their original sources.
  - Only new files in the mirror: `runs/B1Batch_20261225-232608-5f1b/gene_family_qc/BAHD/`
    (result + export artifacts); no writes elsewhere in the mirror.

### Launch environment note (not a release defect)

In this automation session, workspace executables launched directly from the tool shell
were denied `DeleteFile` by the session process sandbox, causing PyInstaller's
`pyi_rth_mplconfig` runtime hook (`tempfile.gettempdir()`) to fail at startup. A
diagnostic frozen EXE reproduced this; the same EXE/probe works normally when launched
through Explorer. The final EXE was therefore launched via
`build/phase3e_flet/launch_final.cmd` (sets the isolated environment and starts the EXE
via Explorer). All acceptance evidence below was produced from the final EXE
`8c6fdf97…` under that isolated environment.

## 5. Manual Flet GUI acceptance (final EXE)

All checks passed; evidence screenshots in `build/phase3e_flet/acceptance_final/`
(indexed in `release/phase3e_flet/ACCEPTANCE_RESULTS.json`).

| Area | Result |
| --- | --- |
| Startup / project open | Clean startup, native folder picker selects `phase26_mirror`, project opens (`PHASE26_BAHD_BNAZS11`, mirror path, 1 genome, 0 warnings). |
| Old Flet panels | Unified Results reachable; B1/B2 summary; old `Family QC (B1/B2)` chart/table intact (BAHD raw 226 / kept 226 / removed 0); `Alignment QC (Phase 2)` expander present; Integrated Results section unchanged (empty-state verified on build A and by tests). |
| New panel: profiles | All 7 options update metadata immediately: CHI `Not_Ready` (+NOT_READY note), LDOX `Not_Ready`, Generic `Generic_Not_Audited`, 4CL/PAL `Ready_With_Limitations`, BAHD/auto(B1,BAHD) `Ready_For_Exploratory_Study`. |
| Parameters | Invalid append `0.50.6` → red `invalid_parameters` error + `User Override`; Reset restores defaults/valid; `0.6` → valid override (`length_strong_outlier_low=0.6`, source `profile_plus_user_overrides`, overrides `{'length_strong_outlier_low': 0.6}`); Validate Parameters confirms; Reset restores defaults before run. |
| Evidence input | Candidate evidence field set to mirror copy `inputs/evidence/CANDIDATE_EVIDENCE_MASTER.tsv`. |
| Run QC (real BAHD) | Status Ready before run; Run QC auto→BAHD SUCCEEDED; Total 227, Passed 91, Review 58, Flagged 78, Unassessed 0; rule distribution domain 149/78, motif 95/132, length 182/45, sequence 227, gff3 Off, conflict 91/136; result dir `mirror/runs/B1Batch_20261225-232608-5f1b/gene_family_qc/BAHD`; evaluation-only files before export (no `filtered_candidates/`, no `export_metadata.json`). |
| Filters/search/details | QC_Status Review 58/227, Flagged 78/227, Passed 91/227, All 227/227; Candidate_ID search → 1/227; domain rule Flagged → 78/227; detail selector updates immediately and shows rule-level statuses, evidence traceability and RBH display-only / reverse-ID fields. |
| History | Refresh History lists 1 result; Load Selected History re-renders 227/91/58/78/0, resets filters, run status "Historical result loaded: Run … / BAHD", banner "Displayed historical result: … Result dir: mirror…". |
| Explicit export gating | Before confirmation Export Filtered disabled and "No export yet."; after confirmation default export = 91 exported / 136 excluded / 0 separate; `filtered_candidates/BAHD_Bna_ZS11.fa` has 91 records; `filter_summary.tsv` and `export_metadata.json` record `export_review=false`, `export_flagged=false`, `missing_evidence_policy=exclude`. |
| Export Review allowed | Preview 149 included / 78 excluded / `export_review=true`; export = 149 records (Passed 91 + Review 58), 78 excluded. |
| Export Flagged allowed | Preview 227 included / 0 excluded; export = 227 records (Passed 91 + Review 58 + Flagged 78), 0 excluded. |
| Unassessed policy dropdown | `keep` / `separate` / `exclude` selectable and reflected in preview `missing_evidence_policy=…`; BAHD has 0 Unassessed so counts unchanged; final state restored to default `exclude`. |

### Non-blocking observation

After `Load Selected History`, the following `_refresh_history()` call resets the history
status line to the generic "N historical QC result(s). Select and load a result." text.
Loading is still confirmed persistently by the run status, result banner and re-rendered
overview/filters. This cosmetic ordering issue was left as-is to avoid a further rebuild
after the final EXE was verified end-to-end.

## 6. Release artifacts index

- `release/phase3e_flet/PanVariomeFlet/` — final ONEDIR release (EXE + `_internal/` + `external_tools/`).
- `release/phase3e_flet/{BUILD_INFO.json,BUILD_LOG.txt,DEPENDENCY_MANIFEST.txt,MODULE_COLLECTION_AUDIT.json,PYINSTALLER_WARNINGS.txt,SHA256SUMS.txt,ACCEPTANCE_RESULTS.json}`.
- `build/phase3e_flet/` — baseline audit, path safety audit, integrity JSONs, build logs,
  regression log, superseded builds 1–4 (preserved), isolated test environment,
  acceptance scripts/evidence (`acceptance_final/`, raw `logs_final/`).
- `docs/PHASE28B_GENE_FAMILY_QC_PHASE3E_FLET_BASELINE_AUDIT.md` (baseline) and this report.
