# bench/run_timing.ps1 -- reproduce the timings reported in Section 3.6.
#
# For each side (C++ port / Fortran 2016 reference) the harness
#   1. copies the deck into raw/<tag>/<side>/p.mop,
#   2. runs one warm-up,
#   3. runs <Runs> timed repeats,
#   4. copies every p.out to raw/<tag>/<side>/p_run<N>.out and records the
#      COMPUTATION TIME printed by the code plus the wall-clock time,
#   5. prints the median.
#
# The reported number in the paper is the median of COMPUTATION TIME, i.e. the
# value each code prints itself, so process start-up is excluded on both sides.
#
# Example:
#   .\run_timing.ps1 -DeckPath ..\benchmarks\c80h162_pm7_1scf.mop -Tag c80h162
#
param(
  [Parameter(Mandatory=$true)][string]$DeckPath,
  [Parameter(Mandatory=$true)][string]$Tag,
  [string]$ExeCpp = '..\x64\Release\mopac.exe',
  [string]$ExeFtn = $env:MOPAC_FTN_EXE,
  [int]$Runs = 5,
  [switch]$NoFtn,
  [int]$Omp = 1,
  [int]$Dspar = 0
)
$ErrorActionPreference = 'Continue'
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$DeckPath = (Resolve-Path $DeckPath).Path
if (-not (Test-Path $ExeCpp)) { throw "C++ executable not found: $ExeCpp" }
$ExeCpp = (Resolve-Path $ExeCpp).Path
if (-not $NoFtn) {
  if (-not $ExeFtn) { throw "Set -ExeFtn or MOPAC_FTN_EXE to the rebuild of the MOPAC2016 reference." }
  if (-not (Test-Path $ExeFtn)) { throw "Fortran executable not found: $ExeFtn" }
  $ExeFtn = (Resolve-Path $ExeFtn).Path
}

# Environment fixed for every number in the paper.
$env:MKL_CBWR        = 'COMPATIBLE'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = "$Omp"
foreach ($g in 'MOPAC_DSPAR','MOPAC_DSPAR_SCF','MOPAC_DSPAR_NB','MOPAC_GAB',
               'MOPAC_FULL_DIAG','MOPAC_USE_JACOBI','MOPAC_FAST') {
  Remove-Item "env:$g" -ErrorAction SilentlyContinue
}
# Optional deterministic (FBDR) reduction: -Dspar <NB> enables MOPAC_DSPAR with that
# bucket count. The numbers do not depend on it; only the timings do.
if ($Dspar -gt 0) {
  $env:MOPAC_DSPAR    = '1'
  $env:MOPAC_DSPAR_NB = "$Dspar"
}

function Get-ComputeSeconds([string]$out) {
  $line = (Select-String -Path $out -Pattern 'COMPUTATION TIME' | Select-Object -Last 1).Line
  if (-not $line) { $line = (Select-String -Path $out -Pattern 'WALL-CLOCK TIME' | Select-Object -Last 1).Line }
  if ($line -match '([0-9]+\.[0-9]+)') { return [double]$Matches[1] }
  return $null
}

$sides = @(@{ n='cpp'; e=$ExeCpp })
if (-not $NoFtn) { $sides += @{ n='ftn'; e=$ExeFtn } }

foreach ($side in $sides) {
  $dir = Join-Path $here (Join-Path 'raw' (Join-Path $Tag $side.n))
  New-Item -ItemType Directory -Force -Path $dir | Out-Null
  Get-ChildItem $dir -File -ErrorAction SilentlyContinue | Remove-Item -Force
  Copy-Item $DeckPath (Join-Path $dir 'p.mop') -Force
  $records = @()
  for ($i = 0; $i -le $Runs; $i++) {
    Push-Location $dir
    $sw = [Diagnostics.Stopwatch]::StartNew()
    & $side.e p.mop 2> "stderr_run$i.txt" 1> "stdout_run$i.txt"
    $sw.Stop()
    Pop-Location
    $out = Join-Path $dir 'p.out'
    $heat = ((Select-String -Path $out -Pattern 'FINAL HEAT OF FORMATION' | Select-Object -First 1).Line -replace '\s+',' ').Trim()
    $comp = Get-ComputeSeconds $out
    $warn = (Select-String -Path (Join-Path $dir "stderr_run$i.txt") -Pattern 'WARNING: .*coordination' | Measure-Object).Count
    if ($i -eq 0) {
      Copy-Item $out (Join-Path $dir 'p_warmup.out') -Force
      "warm-up   wall=$([math]::Round($sw.Elapsed.TotalSeconds,3))s  comp=${comp}s | $heat | coordwarn=$warn"
    } else {
      Copy-Item $out (Join-Path $dir "p_run$i.out") -Force
      $records += [pscustomobject]@{ run=$i; wall=[math]::Round($sw.Elapsed.TotalSeconds,3); comp=$comp; heat=$heat }
      "run $i     wall=$([math]::Round($sw.Elapsed.TotalSeconds,3))s  comp=${comp}s | $heat | coordwarn=$warn"
    }
  }
  $records | Export-Csv -Path (Join-Path $dir 'timing.csv') -NoTypeInformation -Encoding utf8
  $comps = $records.comp | Where-Object { $_ -ne $null } | Sort-Object
  $walls = $records.wall | Sort-Object
  $medC = $comps[[int][math]::Floor($comps.Count/2)]
  $medW = $walls[[int][math]::Floor($walls.Count/2)]
  "MEDIAN($($side.n)) comp=${medC}s wall=${medW}s  (n=$($comps.Count))"
}
