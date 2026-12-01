# =============================================================================
# run_pipeline.ps1  -  full rerun, unattended (Windows): re-measure every batch,
# then R scripts 01-07 (extraction/measurement_repeatability.R is run separately)
#
# Run from anywhere (it moves to the repo root itself):
#   powershell -ExecutionPolicy Bypass -File run_pipeline.ps1 -Master "C:\path\to\ImageJ_Analysis\MASTER"
#
# Options:
#   -Master        the MASTER folder (batch_registry.csv, exclusions.csv); must match config.R
#   -SkipMeasure   skip run_measure_all.py (R only, e.g. after editing exclusions)
#   -NoOverlay     re-measure without overlay PNGs (faster)
#
# Stops at the first step that fails. Everything printed goes to the screen and
# to logs\pipeline_<date-time>.log in the repo.
# Do the interactive steps first: capture.ijm and review.py for any new batch.
# =============================================================================
param([string]$Master, [switch]$SkipMeasure, [switch]$NoOverlay)

$Repo   = $PSScriptRoot
if (-not $SkipMeasure -and -not $Master) { Write-Host "Give -Master <MASTER folder> (or -SkipMeasure)."; exit 1 }
$RSteps = "01_build_dataset.R", "02_predictor_structure.R", "03_trait_regressions.R",
          "04_pca_and_regression.R", "05_latitude_gradient.R", "06_permanova_analysis.R",
          "07_permanova_figures.R"

Set-Location $Repo
New-Item -ItemType Directory -Force -Path "$Repo\logs" | Out-Null
$Log = "$Repo\logs\pipeline_$(Get-Date -Format yyyy-MM-dd_HHmm).log"

function Say($msg) { $msg | Tee-Object -FilePath $Log -Append | Write-Host }

# find Rscript (PATH first, then the newest R under Program Files)
$Rscript = (Get-Command Rscript.exe -ErrorAction SilentlyContinue).Source
if (-not $Rscript) {
  $Rscript = Get-ChildItem "C:\Program Files\R\R-*\bin\Rscript.exe" -ErrorAction SilentlyContinue |
             Sort-Object FullName -Descending | Select-Object -First 1 -ExpandProperty FullName
}
if (-not $Rscript) { Say "Rscript.exe not found: install R or add it to PATH."; exit 1 }

# run one step; stream its output (stdout + stderr) to screen and log; stop on failure
function Step($name, $exe, [string[]]$argv) {
  $t0 = Get-Date
  Say "`n===== $name  (started $(Get-Date -Format HH:mm)) ====="
  & $exe @argv 2>&1 | ForEach-Object { "$_" } | Tee-Object -FilePath $Log -Append | Write-Host
  $code = $LASTEXITCODE
  if ($code -ne 0) { Say "`n*** FAILED: $name (exit $code). Log: $Log"; exit $code }
  Say ("----- $name done in {0:N0} min" -f ((Get-Date) - $t0).TotalMinutes)
}

$start = Get-Date
Say "Pipeline started $(Get-Date -Format 'yyyy-MM-dd HH:mm')  |  R: $Rscript"
if (-not $SkipMeasure) {
  $argv = @("-u", "extraction\run_measure_all.py", $Master)
  if (-not $NoOverlay) { $argv += "--overlay" }
  Step "run_measure_all.py" "python" $argv
}
foreach ($s in $RSteps) { Step $s $Rscript @("analysis\$s") }

Say ("`nALL DONE in {0:N1} h. Log: $Log" -f ((Get-Date) - $start).TotalHours)
