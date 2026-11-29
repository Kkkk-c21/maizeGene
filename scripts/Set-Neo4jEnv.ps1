# Set the initial database password locally; never pass it on the command line.
[CmdletBinding()]
param()

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent $PSScriptRoot
$envPath = Join-Path $projectRoot '.env'
if (Test-Path -LiteralPath $envPath) {
    throw 'Project .env already exists. It was not changed.'
}
$existingData = @(Get-ChildItem -LiteralPath (Join-Path $projectRoot 'neo4j\data') -Force)
if ($existingData.Count -ne 0) {
    throw 'Database data directory is not empty. Initial credentials must not be reset this way.'
}
& git -C $projectRoot check-ignore -q -- .env
if ($LASTEXITCODE -ne 0) {
    throw 'Project .env is not ignored by Git; no credentials were written.'
}

$first = Read-Host 'Choose a unique Neo4j password (16+ characters, input hidden)' -AsSecureString
$second = Read-Host 'Repeat the password (input hidden)' -AsSecureString
$firstPtr = [IntPtr]::Zero
$secondPtr = [IntPtr]::Zero
$stream = $null
$bytes = $null
try {
    $firstPtr = [Runtime.InteropServices.Marshal]::SecureStringToBSTR($first)
    $secondPtr = [Runtime.InteropServices.Marshal]::SecureStringToBSTR($second)
    $password = [Runtime.InteropServices.Marshal]::PtrToStringBSTR($firstPtr)
    $confirmation = [Runtime.InteropServices.Marshal]::PtrToStringBSTR($secondPtr)
    if ($password -cne $confirmation) { throw 'Passwords do not match; no credentials were written.' }
    if ($password.Length -lt 16 -or $password -match '[\s\x00-\x1f\x7f]' -or $password.Contains("'")) {
        throw 'Use at least 16 characters, with no whitespace, control characters, or single quote.'
    }
    # Literal single quotes prevent Compose from interpolating $ or # in the password.
    $content = "NEO4J_AUTH='neo4j/$password'" + [Environment]::NewLine
    $bytes = (New-Object System.Text.UTF8Encoding($false)).GetBytes($content)
    # CreateNew refuses to overwrite an .env created by another process.
    $stream = [IO.File]::Open($envPath, [IO.FileMode]::CreateNew, [IO.FileAccess]::Write, [IO.FileShare]::None)
    $stream.Write($bytes, 0, $bytes.Length)
    $stream.Dispose()
    $stream = $null
    Write-Host 'Saved project .env. Password was not displayed. Neo4j has not been started.'
} finally {
    if ($null -ne $stream) { $stream.Dispose() }
    if ($firstPtr -ne [IntPtr]::Zero) { [Runtime.InteropServices.Marshal]::ZeroFreeBSTR($firstPtr) }
    if ($secondPtr -ne [IntPtr]::Zero) { [Runtime.InteropServices.Marshal]::ZeroFreeBSTR($secondPtr) }
    if ($null -ne $bytes) { [Array]::Clear($bytes, 0, $bytes.Length) }
    $password = $null
    $confirmation = $null
    $content = $null
    $first.Dispose()
    $second.Dispose()
}
