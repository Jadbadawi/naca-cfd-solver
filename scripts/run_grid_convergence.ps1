$ErrorActionPreference = "Stop"

Write-Host ""
Write-Host "============================================"
Write-Host "NACA 0012 GRID CONVERGENCE STUDY"
Write-Host "============================================"
Write-Host ""

# ------------------------------------------------------------
# Compile the non-orthogonal solver
# ------------------------------------------------------------

Write-Host "Compiling solver..."

g++ -std=c++17 -O2 `
    naca_simple_nonorth.cpp `
    -o naca_nonorth.exe

if ($LASTEXITCODE -ne 0) {
    throw "Solver compilation failed."
}

# ------------------------------------------------------------
# Check meshes exist
# ------------------------------------------------------------

$requiredMeshes = @(
    "ogrid_coarse.csv",
    "ogrid_medium.csv",
    "ogrid_fine.csv"
)

foreach ($mesh in $requiredMeshes) {

    if (-not (Test-Path $mesh)) {
        throw "Missing mesh: $mesh"
    }
}

# ------------------------------------------------------------
# Backup current validated mesh
# ------------------------------------------------------------

$backupMesh = "ogrid_v2_before_grid_convergence.csv"

Copy-Item `
    ".\ogrid_v2.csv" `
    ".\$backupMesh" `
    -Force

# ------------------------------------------------------------
# Function for extracting values from solver output
# ------------------------------------------------------------

function Get-ResultValue {

    param(
        [string]$Text,
        [string]$Label
    )

    $escaped = [regex]::Escape($Label)

    $pattern =
        "(?m)^" +
        $escaped +
        "\s*=\s*([-+0-9.eE]+)"

    $match =
        [regex]::Match(
            $Text,
            $pattern
        )

    if (-not $match.Success) {
        return [double]::NaN
    }

    return [double]::Parse(
        $match.Groups[1].Value,
        [System.Globalization.CultureInfo]::InvariantCulture
    )
}

# ------------------------------------------------------------
# Grid cases
# ------------------------------------------------------------

$cases = @(
    @{
        Name = "coarse"
        Mesh = "ogrid_coarse.csv"
        Nodes = "100x40"
    },

    @{
        Name = "medium"
        Mesh = "ogrid_medium.csv"
        Nodes = "150x60"
    },

    @{
        Name = "fine"
        Mesh = "ogrid_fine.csv"
        Nodes = "200x80"
    }
)

$summary = @()

try {

    foreach ($case in $cases) {

        Write-Host ""
        Write-Host "============================================"
        Write-Host "Running $($case.Name) mesh: $($case.Nodes)"
        Write-Host "============================================"
        Write-Host ""

        # Solver always expects ogrid_v2.csv
        Copy-Item `
            ".\$($case.Mesh)" `
            ".\ogrid_v2.csv" `
            -Force

        $stopwatch =
            [System.Diagnostics.Stopwatch]::StartNew()

        # Run solver and save terminal output
        $runLines = & ".\naca_nonorth.exe" 2>&1 |
            Tee-Object `
                -FilePath ".\run_$($case.Name).txt"

        $stopwatch.Stop()

        if ($LASTEXITCODE -ne 0) {
            throw "Solver failed for $($case.Name) mesh."
        }

        $text =
            $runLines |
            Out-String

        # --------------------------------------------------------
        # Preserve result CSV files
        # --------------------------------------------------------

        Copy-Item `
            ".\naca_simple_nonorth_solution.csv" `
            ".\naca_solution_$($case.Name).csv" `
            -Force

        Copy-Item `
            ".\naca_wall_cp_nonorth.csv" `
            ".\naca_wall_cp_$($case.Name).csv" `
            -Force

        # --------------------------------------------------------
        # Extract aerodynamic coefficients
        # --------------------------------------------------------

        $ClP =
            Get-ResultValue `
                $text `
                "Cl_p"

        $CdP =
            Get-ResultValue `
                $text `
                "Cd_p"

        $ClV =
            Get-ResultValue `
                $text `
                "Cl_v"

        $CdV =
            Get-ResultValue `
                $text `
                "Cd_v"

        $Cl =
            Get-ResultValue `
                $text `
                "Cl"

        $Cd =
            Get-ResultValue `
                $text `
                "Cd"

        $MaxMass =
            Get-ResultValue `
                $text `
                "Maximum mass residual"

        # --------------------------------------------------------
        # Add result to summary
        # --------------------------------------------------------

        $summary += [PSCustomObject]@{

            Mesh = $case.Name
            Nodes = $case.Nodes

            Cl_p = $ClP
            Cd_p = $CdP

            Cl_v = $ClV
            Cd_v = $CdV

            Cl = $Cl
            Cd = $Cd

            MaxMassResidual = $MaxMass

            RuntimeSeconds =
                [math]::Round(
                    $stopwatch.Elapsed.TotalSeconds,
                    1
                )
        }

        Write-Host ""
        Write-Host "$($case.Name) completed."
        Write-Host "Runtime: $([math]::Round($stopwatch.Elapsed.TotalMinutes,2)) minutes"
    }
}

finally {

    # ------------------------------------------------------------
    # Restore original mesh even if something fails
    # ------------------------------------------------------------

    if (Test-Path ".\$backupMesh") {

        Copy-Item `
            ".\$backupMesh" `
            ".\ogrid_v2.csv" `
            -Force
    }
}

# ------------------------------------------------------------
# Save convergence results
# ------------------------------------------------------------

$summary |
    Export-Csv `
        ".\grid_convergence_summary.csv" `
        -NoTypeInformation

Write-Host ""
Write-Host "============================================"
Write-Host "GRID CONVERGENCE RESULTS"
Write-Host "============================================"
Write-Host ""

$summary |
    Format-Table `
        Mesh,
        Nodes,
        Cl,
        Cd,
        Cl_p,
        Cd_p,
        Cl_v,
        Cd_v,
        MaxMassResidual,
        RuntimeSeconds `
        -AutoSize

Write-Host ""
Write-Host "Generated:"
Write-Host "  grid_convergence_summary.csv"
Write-Host "  run_coarse.txt"
Write-Host "  run_medium.txt"
Write-Host "  run_fine.txt"
Write-Host "  naca_solution_coarse.csv"
Write-Host "  naca_solution_medium.csv"
Write-Host "  naca_solution_fine.csv"
Write-Host "  naca_wall_cp_coarse.csv"
Write-Host "  naca_wall_cp_medium.csv"
Write-Host "  naca_wall_cp_fine.csv"
Write-Host ""
Write-Host "Original ogrid_v2.csv restored."
Write-Host "============================================"