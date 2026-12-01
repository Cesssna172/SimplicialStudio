param([string]$BuildDirectory = 'build')
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
$arguments = @('-S', '.', '-B', $BuildDirectory, '-DCMAKE_BUILD_TYPE=Release')
if (Get-Command g++ -ErrorAction SilentlyContinue) {
    $arguments += @('-G', 'Ninja', "-DCMAKE_CXX_COMPILER=$((Get-Command g++).Source.Replace('\','/'))")
}
& cmake @arguments
if ($LASTEXITCODE -ne 0) { throw 'CMake configuration failed' }
& cmake --build $BuildDirectory --config Release --parallel
if ($LASTEXITCODE -ne 0) { throw 'Build failed' }
& ctest --test-dir $BuildDirectory --build-config Release --output-on-failure
if ($LASTEXITCODE -ne 0) { throw 'Tests failed' }
Write-Host "Ready: $BuildDirectory/SimplicialStudio.exe (or $BuildDirectory/Release/SimplicialStudio.exe)"
