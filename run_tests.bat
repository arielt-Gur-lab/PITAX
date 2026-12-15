@echo off
setlocal
cd /d "%~dp0"

set "PITAX_VERSION="
set /p PITAX_VERSION=<VERSION.txt
if not defined PITAX_VERSION set "PITAX_VERSION=unknown"

set "RDIR="
for /d %%D in ("C:\Program Files\R\R-*") do set "RDIR=%%D"

if not defined RDIR (
    echo R installation was not found under C:\Program Files\R\
    pause
    exit /b 1
)

echo Using R from:
echo %RDIR%
echo.

echo [preflight] Parse all R sources
"%RDIR%\bin\Rscript.exe" "tests\preflight\parse_all_r_sources.R"
if errorlevel 1 goto :failed

echo.
echo [1/22] Taxonomy logic smoke tests
"%RDIR%\bin\Rscript.exe" "tests\unit\taxonomy_logic_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2/22] QC ambiguous-peak smoke tests
"%RDIR%\bin\Rscript.exe" "tests\unit\qc_peak_flags_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2b/22] N-rich trim-window regression tests
"%RDIR%\bin\Rscript.exe" "tests\unit\qc_n_trim_window_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2c/22] N-call evidence and peak-separation tests
"%RDIR%\bin\Rscript.exe" "tests\unit\n_call_evidence_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2d/22] Saved-project re-trim (50 reads; no re-upload)
"%RDIR%\bin\Rscript.exe" "tests\unit\saved_project_retrim_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2d2/22] Site-decision / Mott / PCON integrity
"%RDIR%\bin\Rscript.exe" "tests\unit\site_decision_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2d2a/22] SangerQC 0.5.0 site decision (sqc050)
"%RDIR%\bin\Rscript.exe" "tests\unit\site_decision_sqc050_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2d2b/22] Morphology-aware site decision v2
"%RDIR%\bin\Rscript.exe" "tests\unit\site_decision_morphology_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2d2c/22] Validation-position morphology regression (packaged fixtures)
"%RDIR%\bin\Rscript.exe" "tests\unit\site_decision_validation_regression_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2d3/22] Quick Review queue (Skip stays N; no wrap)
"%RDIR%\bin\Rscript.exe" "tests\unit\quick_review_queue_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2d3b/22] Quick Review screen states + re-trim eligibility
"%RDIR%\bin\Rscript.exe" "tests\unit\quick_review_screen_state_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2d4/22] Validation harnesses (skip without local AB1/truth)
"%RDIR%\bin\Rscript.exe" "tests\validation\sangerqc_compare_harness.R"
if errorlevel 1 goto :failed
"%RDIR%\bin\Rscript.exe" "tests\validation\manual_chromatogram_accuracy_harness.R"
if errorlevel 1 goto :failed
"%RDIR%\bin\Rscript.exe" "tests\validation\site_decision_diagnostics_harness.R"
if errorlevel 1 goto :failed

echo.
echo [3/22] Manual curation / undo-redo smoke tests
"%RDIR%\bin\Rscript.exe" "tests\unit\manual_curation_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2e/22] Manual IUPAC M/V ambiguity and focused QC plot
"%RDIR%\bin\Rscript.exe" "tests\unit\iupac_guided_review_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2e2/22] IUPAC preserve across sanitize / RC / export path
"%RDIR%\bin\Rscript.exe" "tests\unit\iupac_sequence_preserve_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2e3/22] Peak Position Offset + morphology diagnostics
"%RDIR%\bin\Rscript.exe" "tests\unit\peak_position_diagnostics_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [2f/22] 50-read incremental consensus update
"%RDIR%\bin\Rscript.exe" "tests\unit\incremental_consensus_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [3p/22] Session-only performance diagnostics
"%RDIR%\bin\Rscript.exe" "tests\unit\performance_probe_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [3p2/22] On-demand QC plots + collapsed Trim/QC panels
"%RDIR%\bin\Rscript.exe" "tests\unit\qc_plot_ondemand_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [3q/22] Guided Focus / Full Y-scale display
"%RDIR%\bin\Rscript.exe" "tests\unit\guided_focus_yscale_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [3aa/22] Compact guided review (no routine scrolling)
"%RDIR%\bin\Rscript.exe" "tests\contracts\peak_review_compact_modal_contract_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [3a/22] Reopen guided peak review on repeated row clicks
"%RDIR%\bin\Rscript.exe" "tests\contracts\peak_review_reopen_contract_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [3b/22] Guided peak-review queue smoke tests
"%RDIR%\bin\Rscript.exe" "tests\unit\peak_review_queue_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [4/22] Stage 1 AB1 evidence helper tests
"%RDIR%\bin\Rscript.exe" "tests\unit\ab1_evidence_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [5/22] Workflow order and QC naming smoke tests
"%RDIR%\bin\Rscript.exe" "tests\contracts\workflow_order_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [6/22] Stage 2 architecture and migration tests
"%RDIR%\bin\Rscript.exe" "tests\unit\stage2_architecture_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [7/22] Stage 2 closed-gate Shiny integration tests
"%RDIR%\bin\Rscript.exe" "tests\contracts\stage2_app_contract_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [8/22] Stage 3 consensus algorithm tests
"%RDIR%\bin\Rscript.exe" "tests\unit\stage3_consensus_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [9/22] Stage 3 controlled AB1 pair tests
"%RDIR%\bin\Rscript.exe" "tests\integration\stage3_ab1_fixture_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [10/22] Stage 3 Shiny integration and startup tests
"%RDIR%\bin\Rscript.exe" "tests\integration\stage3_app_contract_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [11/22] Stage 4 multi-locus profile tests
"%RDIR%\bin\Rscript.exe" "tests\unit\stage4_multilocus_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [12/22] Stage 4 Shiny integration contract
"%RDIR%\bin\Rscript.exe" "tests\contracts\stage4_app_contract_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [13/22] Global DataTables alignment regression contract
"%RDIR%\bin\Rscript.exe" "tests\contracts\datatables_alignment_contract_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [14/22] Organized project structure contract
"%RDIR%\bin\Rscript.exe" "tests\contracts\project_structure_contract_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [15/22] Alpha 10 assay and schema 6 foundation tests
"%RDIR%\bin\Rscript.exe" "tests\unit\alpha10_assay_schema_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [16/22] Reflection follow-up correctness tests
"%RDIR%\bin\Rscript.exe" "tests\unit\reflection_followup_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [17/22] BLAST RTOE auto-poll unit tests
"%RDIR%\bin\Rscript.exe" "tests\unit\blast_polling_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [17b/22] BLAST compact batch status tests
"%RDIR%\bin\Rscript.exe" "tests\unit\blast_batch_summary_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [18/22] Trim/QC empty-state and amplicon overview tests
"%RDIR%\bin\Rscript.exe" "tests\unit\qc_empty_state_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [19/22] Share Project snapshot tests
"%RDIR%\bin\Rscript.exe" "tests\unit\share_project_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [20/22] Shared export engine behavior tests
"%RDIR%\bin\Rscript.exe" "tests\unit\export_engine_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [21/22] Project locus and assignment batch behavior tests
"%RDIR%\bin\Rscript.exe" "tests\unit\locus_assignment_edits_smoke.R"
if errorlevel 1 goto :failed

echo.
echo [22/22] Locus editor and assignment server integration tests
"%RDIR%\bin\Rscript.exe" "tests\integration\locus_assignment_server_smoke.R"
if errorlevel 1 goto :failed

echo.
echo All PITAX v%PITAX_VERSION% tests passed.
pause
exit /b 0

:failed
echo.
echo One or more tests FAILED.
pause
exit /b 1

