param(
    [switch]$KeepBuild
)

# Build the Windows x64 GUI and worker from this source directory.
# The release ZIP contains the runtime, user guide, license files, and build versions.
$ErrorActionPreference = "Stop"
Set-StrictMode -Version Latest

$ProjectRoot = (Resolve-Path $PSScriptRoot).Path
$VenvDir = Join-Path $ProjectRoot ".venv-windows"
$VenvPython = Join-Path $VenvDir "Scripts\python.exe"
$Spec = Join-Path $ProjectRoot "windows\genearbiter_windows.spec"
$DistDir = Join-Path $ProjectRoot "dist"
$BuildDir = Join-Path $ProjectRoot "build"
$ReleaseDir = Join-Path $ProjectRoot "release"
$Archive = Join-Path $ReleaseDir "GeneArbiter-Windows-x64-0.4.1.zip"
$Checksum = "$Archive.sha256"

if (-not (Test-Path $VenvPython)) {
    if (Get-Command py -ErrorAction SilentlyContinue) {
        & py -3 -m venv $VenvDir
    } elseif (Get-Command python -ErrorAction SilentlyContinue) {
        & python -m venv $VenvDir
    } else {
        throw "Python 3.10+ was not found. Install 64-bit Python, then rerun this script."
    }
}
if (-not (Test-Path $VenvPython)) {
    throw "Virtual-environment Python was not created: $VenvPython"
}

& $VenvPython -c "import sys, sysconfig; print(sys.version); raise SystemExit(0 if sys.version_info >= (3, 10) and sysconfig.get_platform() == 'win-amd64' else 1)"
if ($LASTEXITCODE -ne 0) {
    throw "GeneArbiter requires Windows x64 Python 3.10 or newer. Recreate .venv-windows with a compatible interpreter."
}

& $VenvPython -m pip install --upgrade pip setuptools wheel
if ($LASTEXITCODE -ne 0) {
    throw "Build tool installation failed with exit code $LASTEXITCODE"
}
& $VenvPython -m pip install -r (Join-Path $ProjectRoot "requirements-build.txt")
if ($LASTEXITCODE -ne 0) {
    throw "Build dependency installation failed with exit code $LASTEXITCODE"
}
& $VenvPython -m pip install -e $ProjectRoot
if ($LASTEXITCODE -ne 0) {
    throw "GeneArbiter installation failed with exit code $LASTEXITCODE"
}

Push-Location $ProjectRoot
try {
    & $VenvPython -m unittest discover -s tests -p "test_*.py" -v
    if ($LASTEXITCODE -ne 0) {
        throw "GUI unit tests failed with exit code $LASTEXITCODE"
    }
    & $VenvPython -m compileall -q genearbiter genearbiter_gui
    if ($LASTEXITCODE -ne 0) {
        throw "Python compilation failed with exit code $LASTEXITCODE"
    }
    if (-not $KeepBuild) {
        if (Test-Path $BuildDir) {
            Remove-Item -Recurse -Force $BuildDir
        }
        if (Test-Path $DistDir) {
            Remove-Item -Recurse -Force $DistDir
        }
    }
    & $VenvPython -m PyInstaller --noconfirm --clean --distpath $DistDir --workpath $BuildDir $Spec
    if ($LASTEXITCODE -ne 0) {
        throw "PyInstaller build failed with exit code $LASTEXITCODE"
    }
    $BundleDir = Join-Path $DistDir "GeneArbiter"
    # The QWidget interface does not use Qt Virtual Keyboard.
    foreach ($RelativePath in @(
        "_internal\PySide6\Qt6VirtualKeyboard.dll",
        "_internal\PySide6\plugins\platforminputcontexts\qtvirtualkeyboardplugin.dll"
    )) {
        $BundledPlugin = Join-Path $BundleDir $RelativePath
        if (Test-Path -LiteralPath $BundledPlugin) {
            Remove-Item -LiteralPath $BundledPlugin -Force
        }
    }
    & (Join-Path $ProjectRoot "smoke_test_windows.ps1")
    Copy-Item (Join-Path $ProjectRoot "WINDOWS_USER_GUIDE.md") (Join-Path $BundleDir "README.md") -Force
    foreach ($Name in @("LICENSE", "THIRD_PARTY_NOTICES.md", "LGPL-3.0.txt", "GPL-3.0.txt")) {
        Copy-Item (Join-Path $ProjectRoot $Name) (Join-Path $BundleDir $Name) -Force
    }
    $PythonVersion = (& $VenvPython -c "import platform; print(platform.python_version())").Trim()
    $PackageVersions = & $VenvPython -m pip list --format=freeze
    @(
        "GeneArbiter GUI==0.4.1"
        "Python==$PythonVersion"
        $PackageVersions
    ) | Where-Object {
        $_ -notmatch "^-e " -and $_ -notmatch "@ file:"
    } | Set-Content -Encoding utf8 (Join-Path $BundleDir "build_environment.txt")
    New-Item -ItemType Directory -Force -Path $ReleaseDir | Out-Null
    if (Test-Path $Archive) {
        Remove-Item -Force $Archive
    }
    if (Test-Path $Checksum) {
        Remove-Item -Force $Checksum
    }
    Compress-Archive -Path $BundleDir -DestinationPath $Archive -CompressionLevel Optimal
    $Hash = (Get-FileHash -Algorithm SHA256 $Archive).Hash.ToLowerInvariant()
    "$Hash  $([System.IO.Path]::GetFileName($Archive))" | Set-Content -Encoding ascii $Checksum
    Write-Host ""
    Write-Host "Build complete: $Archive"
    Write-Host "Checksum: $Checksum"
} finally {
    Pop-Location
}
