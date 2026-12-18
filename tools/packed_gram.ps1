param([int]$Order,[int]$Threads)
$ErrorActionPreference = 'Stop'
Add-Type -Path (Join-Path $PSScriptRoot PackedGram.cs)
[PackedGram]::Run($Order, $Threads)
