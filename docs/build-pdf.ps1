$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
$compilePath = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '../tmp/pdfs'))
$outputPath = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '../output/pdf'))
New-Item -ItemType Directory -Force -Path $compilePath, $outputPath | Out-Null
foreach ($pass in 1..2) {
    & xelatex '--interaction=nonstopmode' '--halt-on-error' '--no-shell-escape' "--output-directory=$compilePath" 'mathematics.tex'
    if ($LASTEXITCODE -ne 0) { throw "XeLaTeX failed on pass $pass. See $compilePath/mathematics.log" }
}
Copy-Item -LiteralPath (Join-Path $compilePath 'mathematics.pdf') -Destination (Join-Path $outputPath 'SimplicialStudio-Mathematics.pdf') -Force
Write-Host "PDF: $outputPath/SimplicialStudio-Mathematics.pdf"
