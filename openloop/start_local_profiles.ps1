param(
    [string]$MatlabExe = 'D:/Matlab/bin/matlab.exe',
    [string]$RunDir = '',
    [ValidateRange(1,4)][int]$MaxConcurrent = 4,
    [ValidateSet('NTNP','NTLP','HTNP','HTLP')][string[]]$CaseIds = @('NTNP','NTLP','HTNP','HTLP')
)
# Full 1200-s production profiles only. Existing verified cases are reused.
$ErrorActionPreference = 'Stop'
$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
if (-not (Test-Path -LiteralPath $MatlabExe -PathType Leaf)) { throw "MATLAB not found: $MatlabExe" }
if (-not $RunDir) {
    $runName = 'openloop_' + (Get-Date -Format 'yyyyMMdd_HHmmss') + '_' + [guid]::NewGuid().ToString('N').Substring(0,8)
    $RunDir = Join-Path $projectRoot ('openloop_runs/' + $runName)
}
$null = New-Item -ItemType Directory -Path $RunDir -Force
$RunDir = (Resolve-Path -LiteralPath $RunDir).Path
$logDir = Join-Path $RunDir 'logs'
$null = New-Item -ItemType Directory -Path $logDir -Force
$escapedRoot = $projectRoot.Replace("'", "''")
$escapedRun = $RunDir.Replace("'", "''")
$launches = @()
$failed = @()
Write-Host "Experiment: $RunDir"
foreach ($caseId in $CaseIds) {
    while (@($launches | Where-Object { -not $_.Process.HasExited }).Count -ge $MaxConcurrent) {
        Start-Sleep -Seconds 2
    }
    $log = Join-Path $logDir ($caseId + '_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff') + '.log')
    $code = "cd('$escapedRoot'); outputs=export_aviation_openloop_profiles_v1(struct('run_dir','$escapedRun','case_ids',{{'$caseId'}})); disp(outputs);"
    $arg = '-singleCompThread -batch "' + $code + '" -logfile "' + $log + '"'
    $process = Start-Process -FilePath $MatlabExe -ArgumentList $arg -WorkingDirectory $projectRoot -WindowStyle Hidden -PassThru
    $launches += [pscustomobject]@{ Case = $caseId; Process = $process; Log = $log }
    Write-Host "Started $caseId PID=$($process.Id), log=$log"
}
foreach ($entry in $launches) {
    $entry.Process.WaitForExit()
    if ($entry.Process.ExitCode -ne 0) { $failed += $entry.Case }
    Write-Host "$($entry.Case) exit=$($entry.Process.ExitCode), log=$($entry.Log)"
}
if ($failed.Count) { throw "Failed cases: $($failed -join ', '). Retry using the same -RunDir after checking logs." }
Write-Host "All selected profiles exported: $RunDir"
