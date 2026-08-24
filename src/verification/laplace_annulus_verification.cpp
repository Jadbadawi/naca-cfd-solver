#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>

// ================================================================
// CELL DATA
// ================================================================

struct Cell
{
    double r;

    double phi;
    double phiExact;
    double error;

    double volume;

    double aW;
    double aE;
    double aP;
    double b;
};

// ================================================================
// SOLUTION REPORT FOR ONE GRID
// ================================================================

struct Result
{
    int N;

    double h;

    int iterations;
    double finalChange;

    double L2;
    double Linfinity;

    double innerFlux;
    double outerFlux;
    double relativeFluxImbalance;

    std::vector<Cell> cells;
};

// ================================================================
// EXACT ANALYTICAL SOLUTION
//
// phi(r) = ln(R/r) / ln(R/a)
// ================================================================

double analyticalPhi(
    double r,
    double innerRadius,
    double outerRadius)
{
    return
        std::log(outerRadius / r)
        /
        std::log(
            outerRadius / innerRadius
        );
}

// ================================================================
// SOLVE ONE ANNULUS GRID
// ================================================================

Result solveAnnulus(
    int N,
    double innerRadius,
    double outerRadius,
    double phiInner,
    double phiOuter)
{
    Result result;

    result.N = N;

    // Uniform radial cell width
    const double dr =
        (outerRadius - innerRadius)
        /
        static_cast<double>(N);

    result.h = dr;

    std::vector<Cell> cells(N);

    // ============================================================
    // BUILD FINITE-VOLUME EQUATIONS
    // ============================================================

    for (int i = 0; i < N; ++i)
    {
        // --------------------------------------------------------
        // Cell geometry
        // --------------------------------------------------------

        double rw =
            innerRadius
            +
            static_cast<double>(i)
            * dr;

        double re =
            innerRadius
            +
            static_cast<double>(i + 1)
            * dr;

        double rP =
            0.5 * (rw + re);

        cells[i].r =
            rP;

        // Area/volume per unit angle
        cells[i].volume =
            0.5 *
            (
                re * re
                -
                rw * rw
            );

        // Initial guess:
        // simple linear variation
        cells[i].phi =
            1.0
            -
            (
                rP - innerRadius
            )
            /
            (
                outerRadius - innerRadius
            );

        cells[i].aW = 0.0;
        cells[i].aE = 0.0;
        cells[i].aP = 0.0;
        cells[i].b  = 0.0;

        // ========================================================
        // WEST FACE
        // ========================================================

        if (i > 0)
        {
            // Distance between cell centres = dr
            double conductanceWest =
                rw / dr;

            cells[i].aW =
                conductanceWest;

            cells[i].aP +=
                conductanceWest;
        }
        else
        {
            // Inner Dirichlet boundary is half a cell away
            double boundaryDistance =
                0.5 * dr;

            double conductanceWest =
                rw / boundaryDistance;

            cells[i].aP +=
                conductanceWest;

            cells[i].b +=
                conductanceWest
                *
                phiInner;
        }

        // ========================================================
        // EAST FACE
        // ========================================================

        if (i < N - 1)
        {
            double conductanceEast =
                re / dr;

            cells[i].aE =
                conductanceEast;

            cells[i].aP +=
                conductanceEast;
        }
        else
        {
            // Outer Dirichlet boundary is half a cell away
            double boundaryDistance =
                0.5 * dr;

            double conductanceEast =
                re / boundaryDistance;

            cells[i].aP +=
                conductanceEast;

            cells[i].b +=
                conductanceEast
                *
                phiOuter;
        }
    }

    // ============================================================
    // GAUSS-SEIDEL + SUCCESSIVE OVER-RELAXATION
    // ============================================================

    const int maxIterations =
        200000;

    const double tolerance =
        1e-12;

    const double omega =
        1.7;

    int convergedIteration =
        maxIterations;

    double finalChange =
        0.0;

    for (
        int iteration = 1;
        iteration <= maxIterations;
        ++iteration)
    {
        double maximumChange =
            0.0;

        for (int i = 0; i < N; ++i)
        {
            double rhs =
                cells[i].b;

            // West neighbour
            if (i > 0)
            {
                rhs +=
                    cells[i].aW
                    *
                    cells[i - 1].phi;
            }

            // East neighbour
            if (i < N - 1)
            {
                rhs +=
                    cells[i].aE
                    *
                    cells[i + 1].phi;
            }

            double phiGaussSeidel =
                rhs
                /
                cells[i].aP;

            double oldPhi =
                cells[i].phi;

            // Successive over-relaxation
            cells[i].phi =
                oldPhi
                +
                omega
                *
                (
                    phiGaussSeidel
                    -
                    oldPhi
                );

            maximumChange =
                std::max(
                    maximumChange,
                    std::abs(
                        cells[i].phi
                        -
                        oldPhi
                    )
                );
        }

        finalChange =
            maximumChange;

        if (maximumChange < tolerance)
        {
            convergedIteration =
                iteration;

            break;
        }
    }

    // ============================================================
    // ERROR AGAINST EXACT SOLUTION
    // ============================================================

    double weightedSquaredError =
        0.0;

    double totalVolume =
        0.0;

    double maxError =
        0.0;

    for (int i = 0; i < N; ++i)
    {
        cells[i].phiExact =
            analyticalPhi(
                cells[i].r,
                innerRadius,
                outerRadius
            );

        cells[i].error =
            cells[i].phi
            -
            cells[i].phiExact;

        weightedSquaredError +=
            cells[i].error
            *
            cells[i].error
            *
            cells[i].volume;

        totalVolume +=
            cells[i].volume;

        maxError =
            std::max(
                maxError,
                std::abs(
                    cells[i].error
                )
            );
    }

    double L2 =
        std::sqrt(
            weightedSquaredError
            /
            totalVolume
        );

    // ============================================================
    // CONSERVATION CHECK
    // ============================================================

    // Inner boundary flux
    double innerConductance =
        innerRadius
        /
        (0.5 * dr);

    double innerFlux =
        innerConductance
        *
        (
            phiInner
            -
            cells[0].phi
        );

    // Outer boundary flux
    double outerConductance =
        outerRadius
        /
        (0.5 * dr);

    double outerFlux =
        outerConductance
        *
        (
            phiOuter
            -
            cells[N - 1].phi
        );

    double netFlux =
        innerFlux
        +
        outerFlux;

    double referenceFlux =
        std::max(
            std::abs(innerFlux),
            std::abs(outerFlux)
        );

    double relativeFluxImbalance =
        std::abs(netFlux)
        /
        std::max(
            referenceFlux,
            1e-30
        );

    // ============================================================
    // STORE RESULT
    // ============================================================

    result.iterations =
        convergedIteration;

    result.finalChange =
        finalChange;

    result.L2 =
        L2;

    result.Linfinity =
        maxError;

    result.innerFlux =
        innerFlux;

    result.outerFlux =
        outerFlux;

    result.relativeFluxImbalance =
        relativeFluxImbalance;

    result.cells =
        cells;

    return result;
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    // ------------------------------------------------------------
    // Annulus geometry
    // ------------------------------------------------------------

    const double innerRadius =
        1.0;

    const double outerRadius =
        10.0;

    // Boundary conditions
    const double phiInner =
        1.0;

    const double phiOuter =
        0.0;

    // Mesh refinement sequence
    std::vector<int> gridSizes =
    {
        25,
        50,
        100,
        200
    };

    std::vector<Result> results;

    // ============================================================
    // SOLVE ALL GRIDS
    // ============================================================

    for (int N : gridSizes)
    {
        std::cout
            << "Solving N = "
            << N
            << "...\n";

        Result result =
            solveAnnulus(
                N,
                innerRadius,
                outerRadius,
                phiInner,
                phiOuter
            );

        results.push_back(
            result
        );
    }

    // ============================================================
    // PRINT CONVERGENCE TABLE
    // ============================================================

    std::cout
        << "\n============================================================\n";

    std::cout
        << "LAPLACE ANNULUS FINITE-VOLUME VERIFICATION\n";

    std::cout
        << "============================================================\n\n";

    std::cout
        << std::setw(8)
        << "N"

        << std::setw(15)
        << "h"

        << std::setw(18)
        << "L2 error"

        << std::setw(18)
        << "Max error"

        << std::setw(12)
        << "Order"

        << "\n";

    std::cout
        << "------------------------------------------------------------\n";

    for (
        std::size_t k = 0;
        k < results.size();
        ++k)
    {
        double order =
            0.0;

        if (k > 0)
        {
            order =
                std::log(
                    results[k - 1].L2
                    /
                    results[k].L2
                )
                /
                std::log(
                    results[k - 1].h
                    /
                    results[k].h
                );
        }

        std::cout
            << std::setw(8)
            << results[k].N

            << std::setw(15)
            << std::scientific
            << results[k].h

            << std::setw(18)
            << results[k].L2

            << std::setw(18)
            << results[k].Linfinity;

        if (k == 0)
        {
            std::cout
                << std::setw(12)
                << "-";
        }
        else
        {
            std::cout
                << std::setw(12)
                << std::fixed
                << std::setprecision(3)
                << order;
        }

        std::cout << "\n";
    }

    // ============================================================
    // CONSERVATION REPORT
    // ============================================================

    std::cout
        << "\nConservation:\n";

    for (const Result& result : results)
    {
        std::cout
            << "N = "
            << result.N

            << "   inner flux = "
            << result.innerFlux

            << "   outer flux = "
            << result.outerFlux

            << "   relative imbalance = "
            << result.relativeFluxImbalance

            << "\n";
    }

    // ============================================================
    // EXPORT CONVERGENCE DATA
    // ============================================================

    std::ofstream convergenceFile(
        "annulus_convergence.csv"
    );

    convergenceFile
        << "N,h,L2_error,max_error,"
        << "observed_order,"
        << "iterations,"
        << "relative_flux_imbalance\n";

    convergenceFile
        << std::setprecision(14);

    for (
        std::size_t k = 0;
        k < results.size();
        ++k)
    {
        double order =
            0.0;

        if (k > 0)
        {
            order =
                std::log(
                    results[k - 1].L2
                    /
                    results[k].L2
                )
                /
                std::log(
                    results[k - 1].h
                    /
                    results[k].h
                );
        }

        convergenceFile
            << results[k].N
            << ","
            << results[k].h
            << ","
            << results[k].L2
            << ","
            << results[k].Linfinity
            << ",";

        if (k == 0)
        {
            convergenceFile
                << ",";
        }
        else
        {
            convergenceFile
                << order
                << ",";
        }

        convergenceFile
            << results[k].iterations
            << ","
            << results[k].relativeFluxImbalance
            << "\n";
    }

    convergenceFile.close();

    // ============================================================
    // EXPORT FINEST-GRID PROFILE
    // ============================================================

    const Result& finest =
        results.back();

    std::ofstream profileFile(
        "annulus_profile.csv"
    );

    profileFile
        << "r,"
        << "phi_numerical,"
        << "phi_exact,"
        << "error\n";

    profileFile
        << std::setprecision(14);

    for (
        const Cell& cell :
        finest.cells)
    {
        profileFile
            << cell.r
            << ","
            << cell.phi
            << ","
            << cell.phiExact
            << ","
            << cell.error
            << "\n";
    }

    profileFile.close();

    std::cout
        << "\nGenerated:\n"
        << "  annulus_convergence.csv\n"
        << "  annulus_profile.csv\n";

    std::cout
        << "============================================================\n";

    return 0;
}