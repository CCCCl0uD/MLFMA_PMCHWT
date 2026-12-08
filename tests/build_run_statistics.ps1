$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
$out = Join-Path $root 'output\run_statistics'
$vswhere = "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe"
if (-not (Test-Path -LiteralPath $vswhere)) { throw 'Visual Studio Installer was not found.' }
$vs = & $vswhere -latest -products '*' -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath
if (-not $vs) { throw 'MSVC C++ tools were not found.' }
$vcvars = Join-Path $vs 'VC\Auxiliary\Build\vcvars64.bat'
foreach ($path in @($root, $vcvars)) {
    if (-not (Test-Path -LiteralPath $path)) { throw "Required path does not exist: $path" }
    if ($path -match '["%\r\n]') { throw 'Compiler paths cannot contain quotes, percent signs or line breaks.' }
}
New-Item -ItemType Directory -Force -Path $out | Out-Null
Push-Location $root
try {
    foreach ($variant in @('serial', 'openmp')) {
        $extra = if ($variant -eq 'openmp') { '/openmp' } else { '' }
        $exe = "output\run_statistics\validation_$variant.exe"
        $obj = "output\run_statistics\validation_$variant.obj"
        & cmd /d /c "`"$vcvars`" >nul && cl /nologo /std:c++17 /EHsc /O2 /W4 /utf-8 $extra tests\run_statistics_validation.cpp /Fe:$exe /Fo:$obj"
        if ($LASTEXITCODE -ne 0) { throw "Compilation failed: $variant" }
        Write-Output "$variant : compiled and linked; executable was not run."
    }
}
finally { Pop-Location }
