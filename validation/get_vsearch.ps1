# Acquire the pinned official Windows oracle in ignored scratch storage.
[CmdletBinding()]
param(
    [string]$Destination = ''
)
$ErrorActionPreference = 'Stop'
if ([string]::IsNullOrWhiteSpace($Destination)) {
    $Destination = Join-Path $PSScriptRoot '../.tmp/vsearch-oracle'
}
$pemVersion = '2.32.0'
$pemName = "vsearch-$pemVersion-win-x86_64"
$pemExpectedArchive = '50ead8474607a325c9021bae890f10d0fa296489d5c266a4dc621e23b98637cf'
$pemExpectedBinary = '309190c6299a027e9e66366ca24aaa3fa27ef81cc235c8023271c7e8448bc65d'
New-Item -ItemType Directory -Path $Destination -Force | Out-Null
$pemDestination = (Resolve-Path -LiteralPath $Destination).Path
$pemArchive = Join-Path $pemDestination "$pemName.zip"
if (!(Test-Path -LiteralPath $pemArchive)) {
    Invoke-WebRequest -UseBasicParsing -Uri "https://github.com/torognes/vsearch/releases/download/v$pemVersion/$pemName.zip" -OutFile $pemArchive
}
if ((Get-FileHash -LiteralPath $pemArchive -Algorithm SHA256).Hash.ToLowerInvariant() -ne $pemExpectedArchive) {
    throw 'Archive SHA-256 mismatch; refusing extraction.'
}
Expand-Archive -LiteralPath $pemArchive -DestinationPath $pemDestination -Force
$pemBinary = Join-Path $pemDestination "$pemName/bin/vsearch.exe"
if ((Get-FileHash -LiteralPath $pemBinary -Algorithm SHA256).Hash.ToLowerInvariant() -ne $pemExpectedBinary) {
    throw 'Executable SHA-256 mismatch.'
}
Write-Output $pemBinary
