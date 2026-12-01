# Start existing MaizeGene services on loopback. This script never stops services.
[CmdletBinding()]
param([ValidateRange(5, 300)][int]$ReadinessTimeoutSeconds = 90)

$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent $PSScriptRoot
$rankingsRoot = 'D:\frontend_local_backend_delivery_v1'
$mainPython = Join-Path $projectRoot '.venv\Scripts\python.exe'
$rankingsPython = Join-Path $rankingsRoot '.venv\Scripts\python.exe'
$rankingsDatabase = Join-Path $rankingsRoot 'prediction_rankings_compact_v1.sqlite'
$neo4jContainer = 'maize-neo4j-homology-20261201'
$neo4jVolume = 'maize_neo4j_homology_validation_20261201'
$neo4jUri = 'bolt://127.0.0.1:18688'
$logsRoot = Join-Path $env:LOCALAPPDATA 'MaizeGene\logs'
$runId = Get-Date -Format 'yyyyMMdd-HHmmss-ffff'
$runLogs = Join-Path $logsRoot $runId

function Get-PortListeners($Port) {
    Get-NetTCPConnection -State Listen | Where-Object LocalPort -eq $Port
}

function Get-UvicornListener($Port, $Python, $App) {
    $listeners = @(Get-PortListeners $Port)
    if ($listeners.Count -eq 0) { return }
    if ($listeners.Count -ne 1 -or $listeners[0].LocalAddress -ne '127.0.0.1') {
        $bindings = $listeners | ForEach-Object { "$($_.LocalAddress) (PID $($_.OwningProcess))" }
        throw "Port $Port has unexpected listeners: $($bindings -join ', ')."
    }
    $workerId = $listeners[0].OwningProcess
    $worker = Get-CimInstance Win32_Process -Filter "ProcessId=$workerId"
    $pattern = '\s-m\s+uvicorn\s+' + [regex]::Escape($App) + "\s+--host\s+127\.0\.0\.1\s+--port\s+$Port\s*$"
    if ($worker -and $worker.CommandLine -match $pattern) {
        # A Windows venv launcher may spawn a system Python worker.
        if ($worker.ExecutablePath -eq $Python) { return $workerId }
        $parent = Get-CimInstance Win32_Process -Filter "ProcessId=$($worker.ParentProcessId)"
        if ($parent -and $parent.ExecutablePath -eq $Python -and $parent.CommandLine -match $pattern) {
            return $workerId
        }
    }
    throw "Port $Port is occupied by PID $workerId. Expected $Python running $App. No process was stopped."
}

function Wait-HttpHealth($Port, $Process) {
    $deadline = [DateTime]::UtcNow.AddSeconds($ReadinessTimeoutSeconds)
    $lastError = 'No HTTP response'
    do {
        if ($Process -and $Process.HasExited) {
            throw "Uvicorn on port $Port exited with code $($Process.ExitCode)."
        }
        try {
            return Invoke-RestMethod "http://127.0.0.1:$Port/health" -TimeoutSec 3
        } catch {
            $lastError = $_.Exception.Message
            Start-Sleep -Milliseconds 500
        }
    } while ([DateTime]::UtcNow -lt $deadline)
    throw "Port $Port health check timed out. Last error: $lastError"
}

function Assert-MainReady($Process) {
    $health = Wait-HttpHealth 8000 $Process
    $workerId = Get-UvicornListener 8000 $mainPython 'backend.main:app'
    if (-not $workerId -or $health.status -ne 'ok' -or $health.neo4j -ne 'connected') {
        throw 'FastAPI on port 8000 did not report a connected Neo4j database.'
    }
    $paths = (Invoke-RestMethod 'http://127.0.0.1:8000/openapi.json' -TimeoutSec 5).paths
    foreach ($route in '/api/v1/genes/{gene_id}/pan', '/api/v1/genes/{gene_id}/orthologs') {
        $operation = $paths.PSObject.Properties[$route]
        if (-not $operation -or -not $operation.Value.get) {
            throw "FastAPI PID $workerId is missing GET $route. Use the approved cutover procedure before retrying."
        }
    }
    $connection = Get-NetTCPConnection -OwningProcess $workerId -RemoteAddress '127.0.0.1' -RemotePort 18688 -State Established -ErrorAction SilentlyContinue
    if (-not $connection) {
        throw "FastAPI PID $workerId does not have an active Bolt connection to $neo4jUri."
    }
    return $workerId
}

function Assert-RankingsReady($Process) {
    $health = Wait-HttpHealth 18081 $Process
    $workerId = Get-UvicornListener 18081 $rankingsPython 'rankings_app:app'
    $versions = Invoke-RestMethod 'http://127.0.0.1:18081/api/v1/rankings/versions' -TimeoutSec 5
    if (-not $workerId -or $health.status -ne 'ok' -or -not $health.database_present) {
        throw 'Rankings on port 18081 did not report a healthy SQLite database.'
    }
    if ($versions.active_release -cne 'sd_721_20261130_v1') {
        throw "Rankings active_release must be sd_721_20261130_v1. Received '$($versions.active_release)'."
    }
    return $workerId
}

function Start-Uvicorn($Name, $Python, $Root, $App, $Port) {
    if (@(Get-PortListeners $Port).Count -gt 0) {
        throw "Port $Port became occupied before $Name could start. Retry after checking its owner."
    }
    New-Item -ItemType Directory -Path $runLogs -Force | Out-Null
    $stdout = Join-Path $runLogs "$Name.stdout.log"
    $stderr = Join-Path $runLogs "$Name.stderr.log"
    Write-Host "$Name logs: $stdout and $stderr"
    Start-Process -FilePath $Python -WorkingDirectory $Root -WindowStyle Hidden -PassThru `
        -ArgumentList '-m', 'uvicorn', $App, '--host', '127.0.0.1', '--port', "$Port" `
        -RedirectStandardOutput $stdout -RedirectStandardError $stderr
}

function Wait-Neo4jBolt {
    $probe = @'
import os
from pathlib import Path
import sys
import time

from dotenv import load_dotenv
from neo4j import GraphDatabase, READ_ACCESS
from neo4j.exceptions import Neo4jError, ServiceUnavailable, SessionExpired, TransientError

root, uri, timeout = sys.argv[1:]
load_dotenv(Path(root) / ".env", override=False)
username, _, password = os.getenv("NEO4J_AUTH", "").partition("/")
username = os.getenv("NEO4J_USER", username or "neo4j")
password = os.getenv("NEO4J_PASSWORD", password)
database = os.getenv("NEO4J_DATABASE", "neo4j")
if not username or not password:
    print("Missing Neo4j credentials. Check .env or process environment.")
    sys.exit(1)

deadline = time.monotonic() + int(timeout)
with GraphDatabase.driver(uri, auth=(username, password), connection_timeout=2,
                          connection_acquisition_timeout=3) as driver:
    while True:
        try:
            with driver.session(database=database, default_access_mode=READ_ACCESS) as session:
                session.run("RETURN 1 AS ok").single(strict=True)
            print(f"Authenticated Bolt query succeeded on {uri} (database: {database}).")
            break
        except (ServiceUnavailable, SessionExpired, TransientError) as error:
            if time.monotonic() >= deadline:
                print(f"Bolt readiness timed out on {uri}: {type(error).__name__}.")
                sys.exit(1)
            time.sleep(0.5)
        except Neo4jError as error:
            print(f"Bolt query failed on {uri}: {error.code} (database: {database}).")
            sys.exit(1)
'@
    $probe | & $mainPython - $projectRoot $neo4jUri "$ReadinessTimeoutSeconds"
    if ($LASTEXITCODE -ne 0) { throw 'Neo4j Bolt readiness check failed.' }
}

$mutex = [Threading.Mutex]::new($false, 'Local\MaizeGeneStartLocal')
$ownsLock = $false
try {
    try { $ownsLock = $mutex.WaitOne(0) }
    catch [Threading.AbandonedMutexException] { $ownsLock = $true }
    if (-not $ownsLock) { throw 'Another MaizeGene startup is in progress.' }

    foreach ($file in $mainPython, $rankingsPython, $rankingsDatabase) {
        if (-not (Test-Path -LiteralPath $file -PathType Leaf)) { throw "Required file missing: $file" }
    }
    $mainId = Get-UvicornListener 8000 $mainPython 'backend.main:app'
    $rankingsId = Get-UvicornListener 18081 $rankingsPython 'rankings_app:app'
    if ($mainId) { $mainId = Assert-MainReady $null }
    if ($rankingsId) { $rankingsId = Assert-RankingsReady $null }

    $dockerCommand = Get-Command 'docker.exe' -CommandType Application -ErrorAction SilentlyContinue
    $dockerCli = if ($dockerCommand) { $dockerCommand.Source } else {
        Join-Path $env:LOCALAPPDATA 'Programs\DockerDesktop\resources\bin\docker.exe'
    }
    if (-not (Test-Path -LiteralPath $dockerCli -PathType Leaf)) { throw 'Docker CLI not found. Start Docker Desktop and check its installation.' }
    $json = & $dockerCli inspect --type container --format '{{json .}}' $neo4jContainer
    if ($LASTEXITCODE -ne 0) { throw "Cannot inspect $neo4jContainer. Check Docker Desktop and the existing container." }
    $container = $json | ConvertFrom-Json
    $data = @($container.Mounts | Where-Object Destination -eq '/data')
    if ($data.Count -ne 1 -or $data[0].Type -ne 'volume' -or $data[0].Name -ne $neo4jVolume) {
        throw "Container $neo4jContainer does not use $neo4jVolume for /data."
    }
    foreach ($binding in @(@{ Internal = '7687/tcp'; Port = '18688' }, @{ Internal = '7474/tcp'; Port = '18475' })) {
        $property = $container.HostConfig.PortBindings.PSObject.Properties[$binding.Internal]
        if (-not $property -or @($property.Value).Count -ne 1 -or
            $property.Value[0].HostIp -ne '127.0.0.1' -or $property.Value[0].HostPort -ne $binding.Port) {
            throw "Container $neo4jContainer must bind $($binding.Internal) only to 127.0.0.1:$($binding.Port)."
        }
    }
    $volumeUsers = & $dockerCli ps --filter "volume=$neo4jVolume" --format '{{.Names}}'
    if ($LASTEXITCODE -ne 0 -or ($volumeUsers | Where-Object { $_ -ne $neo4jContainer })) {
        throw "Cannot confirm that $neo4jContainer has exclusive access to $neo4jVolume."
    }
    $neo4jResult = 'reused'
    if ($container.State.Status -ne 'running') {
        if ($container.State.Status -notin 'created', 'exited') {
            throw "Unexpected Neo4j container state: $($container.State.Status)."
        }
        foreach ($port in 18475, 18688) {
            $listeners = @(Get-PortListeners $port)
            if ($listeners.Count) {
                throw "Port $port is occupied by PID(s) $($listeners.OwningProcess -join ', ')."
            }
        }
        & $dockerCli start $container.Id | Out-Null
        if ($LASTEXITCODE -ne 0) { throw "Docker failed to start $neo4jContainer." }
        $neo4jResult = 'started'
    }
    Wait-Neo4jBolt
    Write-Host "Neo4j $($neo4jResult): $neo4jUri and http://127.0.0.1:18475 ($neo4jContainer, image $($container.Image))"

    $mainResult = 'reused'
    if (-not $mainId) {
        $previousUri = $env:NEO4J_URI
        try {
            $env:NEO4J_URI = $neo4jUri
            $mainProcess = Start-Uvicorn 'main' $mainPython $projectRoot 'backend.main:app' 8000
        } finally {
            $env:NEO4J_URI = $previousUri
        }
        $mainId = Assert-MainReady $mainProcess
        $mainResult = 'started'
    }
    Write-Host "FastAPI $($mainResult) (PID ${mainId}): http://127.0.0.1:8000/site/ | http://127.0.0.1:8000/docs"

    $rankingsResult = 'reused'
    if (-not $rankingsId) {
        $rankingsProcess = Start-Uvicorn 'rankings' $rankingsPython $rankingsRoot 'rankings_app:app' 18081
        $rankingsId = Assert-RankingsReady $rankingsProcess
        $rankingsResult = 'started'
    }
    Write-Host "Rankings $($rankingsResult) (PID ${rankingsId}): http://127.0.0.1:18081/docs"
} catch {
    if (Test-Path -LiteralPath $runLogs) { Write-Host "Uvicorn logs for this run: $runLogs" }
    Write-Host "Previously started processes retain their original logs. Launcher log root: $logsRoot"
    if ($dockerCli) { Write-Host "Neo4j log command: & '$dockerCli' logs --tail 100 $neo4jContainer" }
    throw
} finally {
    if ($ownsLock) { $mutex.ReleaseMutex() }
    $mutex.Dispose()
}
