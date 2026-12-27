# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
<#
RotorDyn Studio: install FreeCAD 1.1.4 portable from its release archive and the RotorDyn workbench into it, or
remove both again.

  powershell -ExecutionPolicy Bypass -File install_all.ps1 -Archive <7z file> [-Target <folder>] [-Mode copy|junction]
             [-CcxThreads N]
  powershell -ExecutionPolicy Bypass -File install_all.ps1 [-Target <folder>] -Uninstall [-RemoveFreeCAD]

-Archive   the archive FreeCAD_1.1.4-Windows-x86_64-py311.7z of the official release. A package with a folder
           freecad\ holds it: there the option is not needed.
-Target    folder that receives FreeCAD_1.1.4-Windows-x86_64-py311\ (default: the folder that holds this package
           folder, i.e. FreeCAD is put beside the package).
-Mode      copy (default: the workbench is copied into <FreeCAD>\Mod\RotorDyn, the package path is recorded in
           Mod\RotorDyn\RDSTUDIO_ROOT.txt) or junction (Mod\RotorDyn links to the RotorDyn folder of this package).
-CcxThreads N   only if given: sets FreeCAD's CalculiX thread preference (Mod/Fem/Ccx/AnalysisNumCPUs) in the
           FreeCAD user settings of the current Windows user (%APPDATA%\FreeCAD); nothing else is written there.
-Reuse     use an existing <Target>\FreeCAD_1.1.4-Windows-x86_64-py311 (no extraction; its bin\freecad.exe must exist).
-Uninstall removes the workbench (install_workbench.ps1 -Uninstall); with -RemoveFreeCAD also the FreeCAD folder,
           but only one that this script extracted (marker file RDSTUDIO_EXTRACTED.txt) and that holds no junction
           or symbolic link after the workbench is removed.

Steps of an install: (1) SHA-256 of the archive against the value published with the FreeCAD 1.1.4 release and, if there
is one, against the file <archive>-SHA256.txt; (2) free space on the target drive (2.5 GB needed); (3) extraction with
the tar.exe of Windows (bsdtar, reads 7z) into <Target>; (4) workbench install; (5) a check that the workbench in
FreeCAD finds the program rotordyn.exe and that the program runs. No registry entry, environment variable or PATH entry
is created; FreeCAD is not registered with Windows (no start-menu entry, no file association). Remove everything with
-Uninstall -RemoveFreeCAD, or delete the two folders by hand after removing a junction with "cmd /c rmdir".
#>
param(
    [string]$Target = "",
    [string]$Archive = "",
    [ValidateSet("copy", "junction")][string]$Mode = "copy",
    [int]$CcxThreads = 0,
    [switch]$Reuse,
    [switch]$Uninstall,
    [switch]$RemoveFreeCAD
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
$fcName = "FreeCAD_1.1.4-Windows-x86_64-py311"
$sha256Release = "4828741fc91ee37fafcdb97a1abacb18b04ba451ac4372d9ff7a7349b36f4d6d"
$sizeRelease = 418088341
if ($Target -eq "") { $Target = Split-Path -Parent $pkg }
if ($Archive -eq "") { $Archive = Join-Path $pkg ("freecad\" + $fcName + ".7z") }
$Target = Get-FullPath $Target
$Archive = Get-FullPath $Archive
$fc = Join-Path $Target $fcName
$marker = Join-Path $fc "RDSTUDIO_EXTRACTED.txt"
$wbScript = Join-Path $pkg "install_workbench.ps1"

if ($Uninstall) {
    if (Test-Path -LiteralPath (Join-Path $fc "bin\freecad.exe")) {
        & powershell -NoProfile -ExecutionPolicy Bypass -File $wbScript -FreeCAD $fc -Uninstall
        if ($LASTEXITCODE -ne 0) { throw "the workbench could not be removed" }
    } else {
        Write-Output "No FreeCAD at $fc"
    }
    if ($RemoveFreeCAD -and (Test-Path -LiteralPath $fc)) {
        if (-not (Test-Path -LiteralPath $marker)) {
            throw "$fc was not extracted by install_all.ps1 (no RDSTUDIO_EXTRACTED.txt): not removed"
        }
        $links = Get-ChildItem -LiteralPath $fc -Recurse -Force -Attributes ReparsePoint -ErrorAction SilentlyContinue
        if ($links) {
            throw "$fc holds junctions or links ($($links[0].FullName)); remove them with 'cmd /c rmdir' first"
        }
        $rest = Get-ChildItem -LiteralPath $fc -Directory -Filter "RotorDyn_uninstalled_*" -ErrorAction SilentlyContinue
        Remove-Item -LiteralPath $fc -Recurse -Force
        Write-Output "Removed $fc$(if ($rest) { ' (with the moved workbench copy ' + $rest[0].Name + ')' })"
    }
    exit 0
}

# ---------------------------------------------------------------- FreeCAD
if ((Test-Path -LiteralPath $fc) -and -not $Reuse) {
    throw "$fc exists already: use -Reuse to install the workbench into it, or another -Target"
}
if (-not (Test-Path -LiteralPath $fc)) {
    if (-not (Test-Path -LiteralPath $Archive)) { throw "FreeCAD archive not found: $Archive (give -Archive)" }
    $len = (Get-Item -LiteralPath $Archive).Length
    Write-Output "Checking SHA-256 of $Archive ($len bytes) ..."
    $h = (Get-FileHash -LiteralPath $Archive -Algorithm SHA256).Hash.ToLower()
    $shaFile = $Archive + "-SHA256.txt"
    if (Test-Path -LiteralPath $shaFile) {
        $listed = ((Get-Content -LiteralPath $shaFile -TotalCount 1) -split "\s+")[0].ToLower()
        if ($h -ne $listed) { throw "SHA-256 $h differs from $shaFile ($listed): archive damaged, not extracted" }
    }
    if ($h -ne $sha256Release -or $len -ne $sizeRelease) {
        throw ("the archive is not the file of the FreeCAD 1.1.4 release (SHA-256 $h, $len bytes; " +
            "expected $sha256Release, $sizeRelease bytes)")
    }
    Write-Output "SHA-256 OK: $h ($fcName.7z of the FreeCAD 1.1.4 release)"
    [IO.Directory]::CreateDirectory($Target) | Out-Null
    # tar.exe opens no path with letters outside the code page of Windows: it runs in the target folder, and an archive
    # with such a path is copied there first
    $file = $Archive
    $page = [Text.Encoding]::Default
    $copied = $page.GetString($page.GetBytes($file)) -ne $file
    $need = if ($copied) { 3.0 } else { 2.5 }
    $drive = (Get-Item -LiteralPath $Target).PSDrive
    if ($drive -and $drive.Free -lt $need * 1GB) {
        throw ("only {0:N1} GB free on {1}: ({2:N1} GB needed)" -f ($drive.Free / 1GB), $drive.Name, $need)
    }
    $tar = Join-Path $env:SystemRoot "System32\tar.exe"
    if (-not (Test-Path $tar)) {
        throw "tar.exe of Windows not found ($tar); extract the archive with 7-Zip and use -Reuse"
    }
    Write-Output "Extracting to $Target with $tar (approximately 1 to 3 min, 2.2 GB) ..."
    $t0 = Get-Date
    $copy = Join-Path $Target "freecad_archive.7z"
    Push-Location -LiteralPath $Target
    try {
        if ($copied) {
            [IO.File]::Copy($file, $copy)
            $file = "freecad_archive.7z"
        }
        & $tar -xf $file
        $tarCode = $LASTEXITCODE
    } finally {
        Pop-Location
        if ($copied) { [IO.File]::Delete($copy) }
    }
    if ($tarCode -ne 0) { throw "tar.exe failed with exit code $tarCode" }
    if (-not (Test-Path -LiteralPath (Join-Path $fc "bin\freecad.exe"))) {
        throw "extraction incomplete: there is no $fc\bin\freecad.exe"
    }
    Set-Content -LiteralPath $marker -Encoding UTF8 -Value ("extracted by RotorDyn Studio install_all.ps1 on " +
        (Get-Date -Format "yyyy-MM-dd HH:mm:ss") + " from " + $Archive + " (SHA-256 " + $h + ")")
    Write-Output ("Extracted in {0:N0} s: {1}" -f ((Get-Date) - $t0).TotalSeconds, $fc)
} else {
    if (-not (Test-Path -LiteralPath (Join-Path $fc "bin\freecad.exe"))) { throw "$fc has no bin\freecad.exe" }
    Write-Output "Using the existing FreeCAD folder $fc"
}

# ---------------------------------------------------------------- workbench
& powershell -NoProfile -ExecutionPolicy Bypass -File $wbScript -FreeCAD $fc -Mode $Mode
if ($LASTEXITCODE -ne 0) { throw "the workbench could not be installed" }

# ---------------------------------------------------------------- optional CalculiX thread preference
if ($CcxThreads -gt 0) {
    $group = "App.ParamGet('User parameter:BaseApp/Preferences/Mod/Fem/Ccx')"
    $code = "import FreeCAD as App; p = $group; p.SetInt('AnalysisNumCPUs', $CcxThreads); App.saveParameter(); " +
        "print('AnalysisNumCPUs', p.GetInt('AnalysisNumCPUs'))"
    & (Join-Path $fc "bin\freecadcmd.exe") -c $code
    if ($LASTEXITCODE -ne 0) { throw "the CalculiX thread preference could not be set" }
    Write-Output "CalculiX threads set to $CcxThreads (FreeCAD user settings of $env:USERNAME)"
}

# ---------------------------------------------------------------- check
$py = Join-Path $fc "bin\python.exe"
# Python gives the path of the program in base64: the encoding of its output depends on the settings of the computer
$code = "import base64, sys; sys.dont_write_bytecode = True; sys.path.insert(0, sys.argv[1]); " +
    "from rdgui import locations as L; p = L.rotordyn_exe() or ''; " +
    "print(base64.b64encode(p.encode('utf-16-le')).decode())"
$line = "" + (& $py -c $code (Join-Path $fc "Mod\RotorDyn") | Select-Object -Last 1)
if ($LASTEXITCODE -ne 0) { throw "the Python of FreeCAD does not read the workbench" }
$exe = [Text.Encoding]::Unicode.GetString([Convert]::FromBase64String($line))
if ($exe -eq "") { throw "the workbench does not find the program rotordyn.exe (expected in $pkg\bin)" }
$version = & $exe --version
if ($LASTEXITCODE -ne 0) { throw "$exe does not run (exit code $LASTEXITCODE)" }
Write-Output ("The workbench uses " + $exe + " (" + $version[0] + ")")
Write-Output ""
Write-Output "Start:  & `"$fc\bin\freecad.exe`"   (workbench 'RotorDyn')"
Write-Output "Tests:  & `"$py`" `"$pkg\tests\run_package_tests.py`""
$script = $MyInvocation.MyCommand.Path
Write-Output ("Remove: powershell -ExecutionPolicy Bypass -File `"$script`" -Target `"$Target`" " +
    "-Uninstall -RemoveFreeCAD")
