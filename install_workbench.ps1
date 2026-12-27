# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
<#
RotorDyn Studio: install or remove the RotorDyn workbench in a FreeCAD 1.1.4 portable folder.

  powershell -ExecutionPolicy Bypass -File install_workbench.ps1 -FreeCAD <FreeCAD folder> [-Mode junction|copy]
  powershell -ExecutionPolicy Bypass -File install_workbench.ps1 -FreeCAD <FreeCAD folder> -Uninstall

<FreeCAD folder> is the folder that holds bin\freecad.exe (e.g. ...\FreeCAD_1.1.4-Windows-x86_64-py311).

-Mode junction (default): <FreeCAD>\Mod\RotorDyn becomes a directory junction to the RotorDyn folder of this
  package; the package folder must stay where it is.  Both folders must be on local NTFS drives.
-Mode copy: the RotorDyn folder is copied to <FreeCAD>\Mod\RotorDyn and the package path is written to
  Mod\RotorDyn\RDSTUDIO_ROOT.txt (the workbench then finds the program bin\rotordyn.exe and the examples).
-Uninstall: a junction is removed as a link (the package files are not touched); a copied folder is
  moved out of Mod to <FreeCAD>\RotorDyn_uninstalled_<time> (nothing is deleted; remove that folder by hand).

Nothing else is changed: no environment variable, no registry entry, no FreeCAD user setting.
#>
param(
    [Parameter(Mandatory = $true)][string]$FreeCAD,
    [ValidateSet("junction", "copy")][string]$Mode = "junction",
    [switch]$Uninstall
)
$ErrorActionPreference = "Stop"
# full path (~ is the home folder): Windows PowerShell finds no relative path in a folder with [ ] in its name, and
# started in such a folder it takes its own folder as the location
function Get-FullPath([string]$p) {
    $here = (Get-Location -PSProvider FileSystem).ProviderPath
    if ($here -eq $PSHOME) { $here = [Environment]::CurrentDirectory }
    Push-Location -LiteralPath $here
    try { return $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($p) } finally { Pop-Location }
}

$pkg = Split-Path -Parent $MyInvocation.MyCommand.Path
$src = Join-Path $pkg "RotorDyn"
$fc = Get-FullPath $FreeCAD
if (-not (Test-Path -LiteralPath (Join-Path $fc "bin\freecad.exe"))) {
    throw "bin\freecad.exe not found under $fc (give the FreeCAD folder that holds bin\)"
}
$modDir = Join-Path $fc "Mod"
$dst = Join-Path $modDir "RotorDyn"

function Test-Junction([string]$p) {
    $it = Get-Item -LiteralPath $p -Force
    return [bool]($it.Attributes -band [IO.FileAttributes]::ReparsePoint)
}

if ($Uninstall) {
    if (-not (Test-Path -LiteralPath $dst)) { Write-Output "Nothing installed at $dst"; exit 0 }
    if (Test-Junction $dst) {
        [IO.Directory]::Delete($dst)                                   # the link only, not the files behind it
        if (Test-Path -LiteralPath $dst) { throw "junction $dst could not be removed" }
        Write-Output "Removed junction $dst (package files untouched)"
    } else {
        $stamp = Get-Date -Format "yyyyMMdd_HHmmss"
        $bak = Join-Path $fc ("RotorDyn_uninstalled_" + $stamp)
        Move-Item -LiteralPath $dst -Destination $bak
        Write-Output "Moved the copied workbench out of Mod: $bak (delete it by hand when no longer needed)"
    }
    exit 0
}

if (-not (Test-Path -LiteralPath (Join-Path $src "InitGui.py"))) {
    throw "RotorDyn\InitGui.py not found next to this script"
}
[IO.Directory]::CreateDirectory($modDir) | Out-Null
if (Test-Path -LiteralPath $dst) {
    $kind = if (Test-Junction $dst) { "junction to " + (Get-Item -LiteralPath $dst -Force).Target } else { "folder" }
    throw "$dst exists already ($kind). Run with -Uninstall first."
}
if ($Mode -eq "junction") {
    # Windows PowerShell 5.1 reads [ ] in the target as wildcards, later versions take the target as it is
    $to = if ($PSVersionTable.PSVersion.Major -le 5) { [WildcardPattern]::Escape($src) } else { $src }
    New-Item -ItemType Junction -Path $dst -Target $to | Out-Null
    Write-Output "Junction $dst -> $src"
} else {
    Copy-Item -LiteralPath $src -Destination $dst -Recurse
    Set-Content -LiteralPath (Join-Path $dst "RDSTUDIO_ROOT.txt") -Value $pkg -Encoding UTF8
    Write-Output "Copied $src -> $dst (package folder recorded in RDSTUDIO_ROOT.txt)"
}
$exe = Join-Path $pkg "bin\rotordyn.exe"
if (Test-Path -LiteralPath $exe) {
    $version = & $exe --version
    if ($LASTEXITCODE -ne 0) { throw "$exe does not run (exit code $LASTEXITCODE)" }
    Write-Output ("Program: " + $exe + " (" + $version[0] + ")")
} else {
    Write-Output "No program ${exe}: build it with cpp\build.sh, or name it in the solver settings of the workbench"
}
Write-Output "Start $fc\bin\freecad.exe and choose the RotorDyn workbench."
