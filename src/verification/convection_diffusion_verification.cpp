#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <string>

// ================================================================
// NUMERICAL SCHEMES
// ================================================================

enum class Scheme
{
    CENTRAL,
    UPWIND
};

std::string schemeName(Scheme scheme)
{
    if (scheme == Scheme::CENTRAL)
    {
        return "Central";
    }

    return "Upwind";
}

// ================================================================
// CELL DATA
// ================================================================

struct Cell
{
    double x;

    double phi;
    double phiExact;
    double error;

    double aW;
    double aE;
    double aP;
    double b;
};

// ================================================================
// RESULT FROM ONE SIMULATION
// ================================================================

struct Result
{
    Scheme scheme;

    int N;

    double dx;
    double cellPeclet;

    double L2;
    double maxError;

    int iterations;
    double finalChange;

    std::vector<Cell> cells;
};

// ================================================================
// ANALYTICAL SOLUTION
//
// Steady 1D convection-diffusion:
//
// d/dx(rho*u*phi)
// =
// d/dx(Gamma*dphi/dx)
//
// Constant rho, u and Gamma.
// ================================================================

double analyticalPhi(
    double x,
    double L,
    double globalPeclet,
    double phiLeft,
    double phiRight)
{
    // Pure diffusion limit
    if (std::abs(globalPeclet) < 1e-12)
    {
        return
            phiLeft
            +
            (phiRight - phiLeft)
            *
            (x / L);
    }

    double numerator =
        std::exp(
            globalPeclet * x / L
        )
        - 1.0;

    double denominator =
        std::exp(globalPeclet)
        - 1.0;

    return
        phiLeft
        +
        (phiRight - phiLeft)
        *
        numerator
        /
        denominator;
}

// ================================================================
// SOLVE ONE CONVECTION-DIFFUSION CASE
//
// This first implementation assumes:
// u > 0
//
// so flow goes:
// LEFT -> RIGHT
// ================================================================

Result solveCase(
    int N,
    Scheme scheme,
    double L,
    double rho,
    double u,
    double Gamma,
    double phiLeft,
    double phiRight)
{
    Result result;

    result.scheme =
        scheme;

    result.N =
        N;

    // ------------------------------------------------------------
    // GRID
    // ------------------------------------------------------------

    const double dx =
        L /
        static_cast<double>(N);

    result.dx =
        dx;

    // ------------------------------------------------------------
    // CONVECTION AND DIFFUSION STRENGTHS
    // ------------------------------------------------------------

    // Convective mass flux
    //
    // Area = 1 in this 1D test
    const double F =
        rho * u;

    // Diffusive conductance
    const double D =
        Gamma / dx;

    // Cell Peclet number
    result.cellPeclet =
        F / D;

    const double globalPeclet =
        rho * u * L /
        Gamma;

    std::vector<Cell> cells(N);

    // ============================================================
    // BUILD FINITE-VOLUME EQUATIONS
    // ============================================================

    for (int i = 0; i < N; ++i)
    {
        Cell cell;

        // Cell centre
        cell.x =
            (
                static_cast<double>(i)
                +
                0.5
            )
            *
            dx;

        // Linear initial guess
        cell.phi =
            phiLeft
            +
            (
                phiRight
                -
                phiLeft
            )
            *
            (
                cell.x / L
            );

        cell.phiExact =
            0.0;

        cell.error =
            0.0;

        cell.aW =
            0.0;

        cell.aE =
            0.0;

        cell.aP =
            0.0;

        cell.b =
            0.0;

        // ========================================================
        // CENTRAL DIFFERENCING
        // ========================================================

        if (scheme == Scheme::CENTRAL)
        {
            // ----------------------------------------------------
            // LEFT BOUNDARY CELL
            // ----------------------------------------------------

            if (i == 0)
            {
                // West boundary is only dx/2 away.
                //
                // The resulting finite-volume equation is:
                //
                // aP phiP = aE phiE + b

                cell.aE =
                    D
                    -
                    0.5 * F;

                cell.aP =
                    3.0 * D
                    +
                    0.5 * F;

                cell.b =
                    (
                        2.0 * D
                        +
                        F
                    )
                    *
                    phiLeft;
            }

            // ----------------------------------------------------
            // RIGHT BOUNDARY CELL
            // ----------------------------------------------------

            else if (i == N - 1)
            {
                cell.aW =
                    D
                    +
                    0.5 * F;

                cell.aP =
                    3.0 * D
                    -
                    0.5 * F;

                cell.b =
                    (
                        2.0 * D
                        -
                        F
                    )
                    *
                    phiRight;
            }

            // ----------------------------------------------------
            // INTERIOR CELL
            // ----------------------------------------------------

            else
            {
                cell.aW =
                    D
                    +
                    0.5 * F;

                cell.aE =
                    D
                    -
                    0.5 * F;

                cell.aP =
                    cell.aW
                    +
                    cell.aE;
            }
        }

        // ========================================================
        // FIRST-ORDER UPWIND
        // ========================================================

        else
        {
            // ----------------------------------------------------
            // LEFT BOUNDARY CELL
            // ----------------------------------------------------

            if (i == 0)
            {
                cell.aE =
                    D;

                cell.aP =
                    3.0 * D
                    +
                    F;

                cell.b =
                    (
                        2.0 * D
                        +
                        F
                    )
                    *
                    phiLeft;
            }

            // ----------------------------------------------------
            // RIGHT BOUNDARY CELL
            // ----------------------------------------------------

            else if (i == N - 1)
            {
                cell.aW =
                    D
                    +
                    F;

                cell.aP =
                    3.0 * D
                    +
                    F;

                cell.b =
                    2.0 * D
                    *
                    phiRight;
            }

            // ----------------------------------------------------
            // INTERIOR CELL
            // ----------------------------------------------------

            else
            {
                cell.aW =
                    D
                    +
                    F;

                cell.aE =
                    D;

                cell.aP =
                    cell.aW
                    +
                    cell.aE;
            }
        }

        cells[i] =
            cell;
    }

    // ============================================================
    // GAUSS-SEIDEL + SOR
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
    // ERROR AGAINST ANALYTICAL SOLUTION
    // ============================================================

    double squaredErrorSum =
        0.0;

    double maximumError =
        0.0;

    for (int i = 0; i < N; ++i)
    {
        cells[i].phiExact =
            analyticalPhi(
                cells[i].x,
                L,
                globalPeclet,
                phiLeft,
                phiRight
            );

        cells[i].error =
            cells[i].phi
            -
            cells[i].phiExact;

        squaredErrorSum +=
            cells[i].error
            *
            cells[i].error;

        maximumError =
            std::max(
                maximumError,
                std::abs(
                    cells[i].error
                )
            );
    }

    double L2 =
        std::sqrt(
            squaredErrorSum
            /
            static_cast<double>(N)
        );

    // ============================================================
    // STORE RESULTS
    // ============================================================

    result.L2 =
        L2;

    result.maxError =
        maximumError;

    result.iterations =
        convergedIteration;

    result.finalChange =
        finalChange;

    result.cells =
        cells;

    return result;
}

// ================================================================
// CALCULATE OBSERVED ORDER
// ================================================================

double observedOrder(
    const Result& coarse,
    const Result& fine)
{
    return
        std::log(
            coarse.L2 /
            fine.L2
        )
        /
        std::log(
            coarse.dx /
            fine.dx
        );
}

// ================================================================
// PRINT CONVERGENCE TABLE
// ================================================================

void printTable(
    const std::vector<Result>& results,
    const std::string& title)
{
    std::cout
        << "\n============================================================\n";

    std::cout
        << title
        << "\n";

    std::cout
        << "============================================================\n\n";

    std::cout
        << std::setw(8)
        << "N"

        << std::setw(15)
        << "dx"

        << std::setw(15)
        << "Pe_cell"

        << std::setw(18)
        << "L2 error"

        << std::setw(18)
        << "Max error"

        << std::setw(12)
        << "Order"

        << "\n";

    std::cout
        << "------------------------------------------------------------"
        << "----------------\n";

    for (
        std::size_t k = 0;
        k < results.size();
        ++k)
    {
        std::cout
            << std::setw(8)
            << results[k].N

            << std::setw(15)
            << std::scientific
            << results[k].dx

            << std::setw(15)
            << results[k].cellPeclet

            << std::setw(18)
            << results[k].L2

            << std::setw(18)
            << results[k].maxError;

        if (k == 0)
        {
            std::cout
                << std::setw(12)
                << "-";
        }
        else
        {
            double order =
                observedOrder(
                    results[k - 1],
                    results[k]
                );

            std::cout
                << std::setw(12)
                << std::fixed
                << std::setprecision(3)
                << order;
        }

        std::cout
            << "\n";
    }
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    // ------------------------------------------------------------
    // PHYSICAL PARAMETERS
    // ------------------------------------------------------------

    const double L =
        1.0;

    const double rho =
        1.0;

    // Positive velocity:
    // LEFT -> RIGHT
    const double u =
        1.0;

    // We deliberately choose a global Peclet number of 10
    const double globalPeclet =
        10.0;

    // Pe = rho*u*L/Gamma
    //
    // therefore:
    //
    // Gamma = rho*u*L/Pe
    const double Gamma =
        rho
        *
        u
        *
        L
        /
        globalPeclet;

    // Boundary conditions
    const double phiLeft =
        1.0;

    const double phiRight =
        0.0;

    // ------------------------------------------------------------
    // GRID REFINEMENT SEQUENCE
    // ------------------------------------------------------------

    std::vector<int> gridSizes =
    {
        10,
        20,
        40,
        80,
        160
    };

    std::vector<Result>
        centralResults;

    std::vector<Result>
        upwindResults;

    // ============================================================
    // RUN BOTH SCHEMES
    // ============================================================

    for (int N : gridSizes)
    {
        std::cout
            << "Solving N = "
            << N
            << "...\n";

        centralResults.push_back(
            solveCase(
                N,
                Scheme::CENTRAL,
                L,
                rho,
                u,
                Gamma,
                phiLeft,
                phiRight
            )
        );

        upwindResults.push_back(
            solveCase(
                N,
                Scheme::UPWIND,
                L,
                rho,
                u,
                Gamma,
                phiLeft,
                phiRight
            )
        );
    }

    // ============================================================
    // REPORT
    // ============================================================

    std::cout
        << "\nGLOBAL PECLET NUMBER = "
        << globalPeclet
        << "\n";

    std::cout
        << "rho   = "
        << rho
        << "\n";

    std::cout
        << "u     = "
        << u
        << "\n";

    std::cout
        << "Gamma = "
        << Gamma
        << "\n";

    printTable(
        centralResults,
        "CENTRAL DIFFERENCING"
    );

    printTable(
        upwindResults,
        "FIRST-ORDER UPWIND"
    );

    // ============================================================
    // EXPORT CONVERGENCE DATA
    // ============================================================

    std::ofstream convergenceFile(
        "convection_diffusion_convergence.csv"
    );

    convergenceFile
        << "scheme,"
        << "N,"
        << "dx,"
        << "cell_Pe,"
        << "L2_error,"
        << "max_error,"
        << "observed_order,"
        << "iterations\n";

    convergenceFile
        << std::setprecision(14);

    // Central
    for (
        std::size_t k = 0;
        k < centralResults.size();
        ++k)
    {
        double order =
            0.0;

        if (k > 0)
        {
            order =
                observedOrder(
                    centralResults[k - 1],
                    centralResults[k]
                );
        }

        convergenceFile
            << "Central,"
            << centralResults[k].N
            << ","
            << centralResults[k].dx
            << ","
            << centralResults[k].cellPeclet
            << ","
            << centralResults[k].L2
            << ","
            << centralResults[k].maxError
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
            << centralResults[k].iterations
            << "\n";
    }

    // Upwind
    for (
        std::size_t k = 0;
        k < upwindResults.size();
        ++k)
    {
        double order =
            0.0;

        if (k > 0)
        {
            order =
                observedOrder(
                    upwindResults[k - 1],
                    upwindResults[k]
                );
        }

        convergenceFile
            << "Upwind,"
            << upwindResults[k].N
            << ","
            << upwindResults[k].dx
            << ","
            << upwindResults[k].cellPeclet
            << ","
            << upwindResults[k].L2
            << ","
            << upwindResults[k].maxError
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
            << upwindResults[k].iterations
            << "\n";
    }

    convergenceFile.close();

    // ============================================================
    // EXPORT FINEST-GRID PROFILE
    // ============================================================

    const Result& centralFine =
        centralResults.back();

    const Result& upwindFine =
        upwindResults.back();

    std::ofstream profileFile(
        "convection_diffusion_profile.csv"
    );

    profileFile
        << "x,"
        << "phi_exact,"
        << "phi_central,"
        << "phi_upwind,"
        << "central_error,"
        << "upwind_error\n";

    profileFile
        << std::setprecision(14);

    for (
        int i = 0;
        i < centralFine.N;
        ++i)
    {
        profileFile
            << centralFine.cells[i].x
            << ","
            << centralFine.cells[i].phiExact
            << ","
            << centralFine.cells[i].phi
            << ","
            << upwindFine.cells[i].phi
            << ","
            << centralFine.cells[i].error
            << ","
            << upwindFine.cells[i].error
            << "\n";
    }

    profileFile.close();

    // ============================================================
    // FINAL MESSAGE
    // ============================================================

    std::cout
        << "\nGenerated:\n"
        << "  convection_diffusion_convergence.csv\n"
        << "  convection_diffusion_profile.csv\n";

    std::cout
        << "\nExpected behaviour:\n"
        << "  Central differencing -> order ~ 2\n"
        << "  First-order upwind   -> order ~ 1\n";

    return 0;
}