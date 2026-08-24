#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>

using Field = std::vector<std::vector<double>>;

// ================================================================
// BOUNDARY CONDITIONS
// ================================================================

void applyBoundaryConditions(
    Field& u,
    Field& v,
    int Nx,
    int Ny)
{
    // Left/right walls:
    // no penetration
    for (int j = 0; j < Ny; ++j)
    {
        u[0][j] = 0.0;
        u[Nx][j] = 0.0;
    }

    // Bottom/top:
    // no penetration
    for (int i = 0; i < Nx; ++i)
    {
        v[i][0] = 0.0;
        v[i][Ny] = 0.0;
    }
}

// ================================================================
// u-MOMENTUM PREDICTOR
// ================================================================

void solveUMomentum(
    Field& u,
    const Field& v,
    const Field& p,
    Field& aPu,
    Field& dU,
    int Nx,
    int Ny,
    double dx,
    double dy,
    double rho,
    double mu,
    double lidVelocity,
    double alphaU,
    int sweeps)
{
    for (int sweep = 0; sweep < sweeps; ++sweep)
    {
        for (int i = 1; i < Nx; ++i)
        {
            for (int j = 0; j < Ny; ++j)
            {
                // ------------------------------------------------
                // Convective mass fluxes
                // ------------------------------------------------

                double Fe =
                    rho *
                    0.5 * (u[i][j] + u[i + 1][j]) *
                    dy;

                double Fw =
                    rho *
                    0.5 * (u[i - 1][j] + u[i][j]) *
                    dy;

                double Fn =
                    rho *
                    0.5 * (v[i - 1][j + 1] +
                           v[i][j + 1]) *
                    dx;

                double Fs =
                    rho *
                    0.5 * (v[i - 1][j] +
                           v[i][j]) *
                    dx;

                // ------------------------------------------------
                // Diffusive conductances
                // ------------------------------------------------

                double De = mu * dy / dx;
                double Dw = De;

                double Dn = mu * dx / dy;
                double Ds = Dn;

                // ------------------------------------------------
                // First-order upwind
                // ------------------------------------------------

                double aE =
                    De + std::max(-Fe, 0.0);

                double aW =
                    Dw + std::max(Fw, 0.0);

                double aN = 0.0;
                double aS = 0.0;

                double b = 0.0;

                double aP0 =
                    aE + aW;

                // ------------------------------------------------
                // Bottom wall
                // ------------------------------------------------

                if (j > 0)
                {
                    aS =
                        Ds + std::max(Fs, 0.0);

                    aP0 += aS;
                }
                else
                {
                    double Dwall =
                        mu * dx / (0.5 * dy);

                    aP0 += Dwall;
                }

                // ------------------------------------------------
                // Moving lid
                // ------------------------------------------------

                if (j < Ny - 1)
                {
                    aN =
                        Dn + std::max(-Fn, 0.0);

                    aP0 += aN;
                }
                else
                {
                    double Dwall =
                        mu * dx / (0.5 * dy);

                    aP0 += Dwall;

                    b +=
                        Dwall *
                        lidVelocity;
                }

                // Account for current mass imbalance
                aP0 +=
                    Fe - Fw +
                    Fn - Fs;

                aP0 =
                    std::max(
                        aP0,
                        1e-12
                    );

                // ------------------------------------------------
                // Pressure force
                // ------------------------------------------------

                b +=
                    (
                        p[i - 1][j] -
                        p[i][j]
                    )
                    *
                    dy;

                // ------------------------------------------------
                // Under-relaxation
                // ------------------------------------------------

                double oldU =
                    u[i][j];

                double aP =
                    aP0 /
                    alphaU;

                b +=
                    (
                        (1.0 - alphaU) /
                        alphaU
                    )
                    *
                    aP0 *
                    oldU;

                // Needed later for pressure correction
                aPu[i][j] =
                    aP;

                dU[i][j] =
                    dy /
                    aP;

                // ------------------------------------------------
                // Assemble
                // ------------------------------------------------

                double rhs =
                    b
                    +
                    aE * u[i + 1][j]
                    +
                    aW * u[i - 1][j];

                if (j < Ny - 1)
                {
                    rhs +=
                        aN *
                        u[i][j + 1];
                }

                if (j > 0)
                {
                    rhs +=
                        aS *
                        u[i][j - 1];
                }

                u[i][j] =
                    rhs /
                    aP;
            }
        }

        for (int j = 0; j < Ny; ++j)
        {
            u[0][j] = 0.0;
            u[Nx][j] = 0.0;
        }
    }
}

// ================================================================
// v-MOMENTUM PREDICTOR
// ================================================================

void solveVMomentum(
    const Field& u,
    Field& v,
    const Field& p,
    Field& aPv,
    Field& dV,
    int Nx,
    int Ny,
    double dx,
    double dy,
    double rho,
    double mu,
    double alphaV,
    int sweeps)
{
    for (int sweep = 0; sweep < sweeps; ++sweep)
    {
        for (int i = 0; i < Nx; ++i)
        {
            for (int j = 1; j < Ny; ++j)
            {
                // ------------------------------------------------
                // Convective fluxes
                // ------------------------------------------------

                double Fe =
                    rho *
                    0.5 *
                    (
                        u[i + 1][j - 1] +
                        u[i + 1][j]
                    )
                    *
                    dy;

                double Fw =
                    rho *
                    0.5 *
                    (
                        u[i][j - 1] +
                        u[i][j]
                    )
                    *
                    dy;

                double Fn =
                    rho *
                    0.5 *
                    (
                        v[i][j] +
                        v[i][j + 1]
                    )
                    *
                    dx;

                double Fs =
                    rho *
                    0.5 *
                    (
                        v[i][j - 1] +
                        v[i][j]
                    )
                    *
                    dx;

                // ------------------------------------------------
                // Diffusion
                // ------------------------------------------------

                double De =
                    mu * dy / dx;

                double Dw =
                    De;

                double Dn =
                    mu * dx / dy;

                double Ds =
                    Dn;

                double aE = 0.0;
                double aW = 0.0;

                double aN =
                    Dn + std::max(-Fn, 0.0);

                double aS =
                    Ds + std::max(Fs, 0.0);

                double b = 0.0;

                double aP0 =
                    aN + aS;

                // ------------------------------------------------
                // Left wall
                // ------------------------------------------------

                if (i > 0)
                {
                    aW =
                        Dw +
                        std::max(Fw, 0.0);

                    aP0 += aW;
                }
                else
                {
                    double Dwall =
                        mu *
                        dy /
                        (0.5 * dx);

                    aP0 +=
                        Dwall;
                }

                // ------------------------------------------------
                // Right wall
                // ------------------------------------------------

                if (i < Nx - 1)
                {
                    aE =
                        De +
                        std::max(-Fe, 0.0);

                    aP0 +=
                        aE;
                }
                else
                {
                    double Dwall =
                        mu *
                        dy /
                        (0.5 * dx);

                    aP0 +=
                        Dwall;
                }

                aP0 +=
                    Fe - Fw +
                    Fn - Fs;

                aP0 =
                    std::max(
                        aP0,
                        1e-12
                    );

                // ------------------------------------------------
                // Pressure force
                // ------------------------------------------------

                b +=
                    (
                        p[i][j - 1] -
                        p[i][j]
                    )
                    *
                    dx;

                // ------------------------------------------------
                // Under-relaxation
                // ------------------------------------------------

                double oldV =
                    v[i][j];

                double aP =
                    aP0 /
                    alphaV;

                b +=
                    (
                        (1.0 - alphaV) /
                        alphaV
                    )
                    *
                    aP0 *
                    oldV;

                aPv[i][j] =
                    aP;

                dV[i][j] =
                    dx /
                    aP;

                // ------------------------------------------------
                // Assemble
                // ------------------------------------------------

                double rhs =
                    b;

                if (i < Nx - 1)
                {
                    rhs +=
                        aE *
                        v[i + 1][j];
                }

                if (i > 0)
                {
                    rhs +=
                        aW *
                        v[i - 1][j];
                }

                rhs +=
                    aN *
                    v[i][j + 1];

                rhs +=
                    aS *
                    v[i][j - 1];

                v[i][j] =
                    rhs /
                    aP;
            }
        }

        for (int i = 0; i < Nx; ++i)
        {
            v[i][0] = 0.0;
            v[i][Ny] = 0.0;
        }
    }
}

// ================================================================
// BUILD PRESSURE-CORRECTION EQUATION
// ================================================================

void buildPressureCorrection(
    const Field& u,
    const Field& v,
    const Field& dU,
    const Field& dV,
    Field& aEp,
    Field& aWp,
    Field& aNp,
    Field& aSp,
    Field& aPp,
    Field& bp,
    int Nx,
    int Ny,
    double dx,
    double dy,
    double rho)
{
    for (int i = 0; i < Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            double ae =
                (i < Nx - 1)
                ? rho * dy * dU[i + 1][j]
                : 0.0;

            double aw =
                (i > 0)
                ? rho * dy * dU[i][j]
                : 0.0;

            double an =
                (j < Ny - 1)
                ? rho * dx * dV[i][j + 1]
                : 0.0;

            double as =
                (j > 0)
                ? rho * dx * dV[i][j]
                : 0.0;

            // Current provisional mass fluxes
            double me =
                rho *
                u[i + 1][j] *
                dy;

            double mw =
                rho *
                u[i][j] *
                dy;

            double mn =
                rho *
                v[i][j + 1] *
                dx;

            double ms =
                rho *
                v[i][j] *
                dx;

            double imbalance =
                me - mw +
                mn - ms;

            aEp[i][j] = ae;
            aWp[i][j] = aw;
            aNp[i][j] = an;
            aSp[i][j] = as;

            aPp[i][j] =
                ae + aw + an + as;

            // Pressure correction must remove imbalance
            bp[i][j] =
                -imbalance;
        }
    }

    // Pressure is only defined up to an arbitrary constant.
    // Fix p' at one reference cell.
    aEp[0][0] = 0.0;
    aWp[0][0] = 0.0;
    aNp[0][0] = 0.0;
    aSp[0][0] = 0.0;

    aPp[0][0] = 1.0;
    bp[0][0] = 0.0;
}

// ================================================================
// SOLVE PRESSURE CORRECTION
// ================================================================

void solvePressureCorrection(
    Field& pPrime,
    const Field& aEp,
    const Field& aWp,
    const Field& aNp,
    const Field& aSp,
    const Field& aPp,
    const Field& bp,
    int Nx,
    int Ny)
{
    const int maxIterations =
        500;

    const double tolerance =
        1e-10;

    const double omega =
        1.7;

    for (int i = 0; i < Nx; ++i)
    {
        std::fill(
            pPrime[i].begin(),
            pPrime[i].end(),
            0.0
        );
    }

    for (
        int iteration = 0;
        iteration < maxIterations;
        ++iteration)
    {
        double maximumChange =
            0.0;

        for (int i = 0; i < Nx; ++i)
        {
            for (int j = 0; j < Ny; ++j)
            {
                if (i == 0 && j == 0)
                {
                    pPrime[i][j] = 0.0;
                    continue;
                }

                double rhs =
                    bp[i][j];

                if (i < Nx - 1)
                {
                    rhs +=
                        aEp[i][j] *
                        pPrime[i + 1][j];
                }

                if (i > 0)
                {
                    rhs +=
                        aWp[i][j] *
                        pPrime[i - 1][j];
                }

                if (j < Ny - 1)
                {
                    rhs +=
                        aNp[i][j] *
                        pPrime[i][j + 1];
                }

                if (j > 0)
                {
                    rhs +=
                        aSp[i][j] *
                        pPrime[i][j - 1];
                }

                double phiGS =
                    rhs /
                    std::max(
                        aPp[i][j],
                        1e-30
                    );

                double oldValue =
                    pPrime[i][j];

                pPrime[i][j] =
                    oldValue +
                    omega *
                    (
                        phiGS -
                        oldValue
                    );

                maximumChange =
                    std::max(
                        maximumChange,
                        std::abs(
                            pPrime[i][j] -
                            oldValue
                        )
                    );
            }
        }

        if (maximumChange < tolerance)
        {
            break;
        }
    }
}

// ================================================================
// CORRECT p, u AND v
// ================================================================

void correctFields(
    Field& u,
    Field& v,
    Field& p,
    const Field& pPrime,
    const Field& dU,
    const Field& dV,
    int Nx,
    int Ny,
    double alphaP)
{
    // Pressure correction
    for (int i = 0; i < Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            p[i][j] +=
                alphaP *
                pPrime[i][j];
        }
    }

    // u correction
    for (int i = 1; i < Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            u[i][j] +=
                dU[i][j] *
                (
                    pPrime[i - 1][j] -
                    pPrime[i][j]
                );
        }
    }

    // v correction
    for (int i = 0; i < Nx; ++i)
    {
        for (int j = 1; j < Ny; ++j)
        {
            v[i][j] +=
                dV[i][j] *
                (
                    pPrime[i][j - 1] -
                    pPrime[i][j]
                );
        }
    }

    applyBoundaryConditions(
        u,
        v,
        Nx,
        Ny
    );
}

// ================================================================
// MASS-CONSERVATION RESIDUAL
// ================================================================

void calculateMassResidual(
    const Field& u,
    const Field& v,
    int Nx,
    int Ny,
    double dx,
    double dy,
    double rho,
    double& maximumResidual,
    double& totalResidual)
{
    maximumResidual = 0.0;
    totalResidual = 0.0;

    for (int i = 0; i < Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            double residual =
                rho *
                (
                    u[i + 1][j] -
                    u[i][j]
                )
                *
                dy
                +
                rho *
                (
                    v[i][j + 1] -
                    v[i][j]
                )
                *
                dx;

            maximumResidual =
                std::max(
                    maximumResidual,
                    std::abs(residual)
                );

            totalResidual +=
                std::abs(residual);
        }
    }
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    // ============================================================
    // DOMAIN + PHYSICS
    // ============================================================

    const double Lx = 1.0;
    const double Ly = 1.0;

    const int Nx = 100;
    const int Ny = 100;

    const double dx =
        Lx / Nx;

    const double dy =
        Ly / Ny;

    const double rho =
        1.0;

    const double lidVelocity =
        1.0;

    const double ReynoldsNumber =
        100.0;

    const double mu =
        rho *
        lidVelocity *
        Lx /
        ReynoldsNumber;

    // SIMPLE under-relaxation factors
    const double alphaU =
        0.7;

    const double alphaV =
        0.7;

    const double alphaP =
        0.3;

    // A few inner momentum sweeps per SIMPLE iteration
    const int momentumSweeps =
        3;

    const int maxSimpleIterations =
        10000;

    const double massTolerance =
        1e-8;

    // ============================================================
    // FIELDS
    // ============================================================

    Field p(
        Nx,
        std::vector<double>(
            Ny,
            0.0
        )
    );

    Field u(
        Nx + 1,
        std::vector<double>(
            Ny,
            0.0
        )
    );

    Field v(
        Nx,
        std::vector<double>(
            Ny + 1,
            0.0
        )
    );

    Field aPu(
        Nx + 1,
        std::vector<double>(
            Ny,
            0.0
        )
    );

    Field dU =
        aPu;

    Field aPv(
        Nx,
        std::vector<double>(
            Ny + 1,
            0.0
        )
    );

    Field dV =
        aPv;

    // Pressure correction
    Field pPrime(
        Nx,
        std::vector<double>(
            Ny,
            0.0
        )
    );

    Field aEp =
        p;

    Field aWp =
        p;

    Field aNp =
        p;

    Field aSp =
        p;

    Field aPp =
        p;

    Field bp =
        p;

    applyBoundaryConditions(
        u,
        v,
        Nx,
        Ny
    );

    // ============================================================
    // SIMPLE LOOP
    // ============================================================

    int convergedIteration =
        maxSimpleIterations;

    double maximumMassResidual =
        0.0;

    double totalMassResidual =
        0.0;

    std::cout
        << "\nRunning SIMPLE solver...\n\n";

    for (
        int iteration = 1;
        iteration <= maxSimpleIterations;
        ++iteration)
    {
        // --------------------------------------------------------
        // 1. u-momentum
        // --------------------------------------------------------

        solveUMomentum(
            u,
            v,
            p,
            aPu,
            dU,
            Nx,
            Ny,
            dx,
            dy,
            rho,
            mu,
            lidVelocity,
            alphaU,
            momentumSweeps
        );

        // --------------------------------------------------------
        // 2. v-momentum
        // --------------------------------------------------------

        solveVMomentum(
            u,
            v,
            p,
            aPv,
            dV,
            Nx,
            Ny,
            dx,
            dy,
            rho,
            mu,
            alphaV,
            momentumSweeps
        );

        // --------------------------------------------------------
        // 3. Pressure correction
        // --------------------------------------------------------

        buildPressureCorrection(
            u,
            v,
            dU,
            dV,
            aEp,
            aWp,
            aNp,
            aSp,
            aPp,
            bp,
            Nx,
            Ny,
            dx,
            dy,
            rho
        );

        solvePressureCorrection(
            pPrime,
            aEp,
            aWp,
            aNp,
            aSp,
            aPp,
            bp,
            Nx,
            Ny
        );

        // --------------------------------------------------------
        // 4. Correct p, u and v
        // --------------------------------------------------------

        correctFields(
            u,
            v,
            p,
            pPrime,
            dU,
            dV,
            Nx,
            Ny,
            alphaP
        );

        // --------------------------------------------------------
        // 5. Continuity residual
        // --------------------------------------------------------

        calculateMassResidual(
            u,
            v,
            Nx,
            Ny,
            dx,
            dy,
            rho,
            maximumMassResidual,
            totalMassResidual
        );

        if (
            iteration == 1 ||
            iteration % 100 == 0
        )
        {
            std::cout
                << "Iteration "
                << iteration
                << "   max mass residual = "
                << maximumMassResidual
                << "   total = "
                << totalMassResidual
                << "\n";
        }

        if (
            maximumMassResidual <
            massTolerance
        )
        {
            convergedIteration =
                iteration;

            break;
        }

        // Remove arbitrary pressure offset
        double pressureReference =
            p[0][0];

        for (int i = 0; i < Nx; ++i)
        {
            for (int j = 0; j < Ny; ++j)
            {
                p[i][j] -=
                    pressureReference;
            }
        }
    }

    // ============================================================
    // VELOCITY RANGES
    // ============================================================

    double minimumU =
        1e30;

    double maximumU =
        -1e30;

    double minimumV =
        1e30;

    double maximumV =
        -1e30;

    for (const auto& column : u)
    {
        for (double value : column)
        {
            minimumU =
                std::min(
                    minimumU,
                    value
                );

            maximumU =
                std::max(
                    maximumU,
                    value
                );
        }
    }

    for (const auto& column : v)
    {
        for (double value : column)
        {
            minimumV =
                std::min(
                    minimumV,
                    value
                );

            maximumV =
                std::max(
                    maximumV,
                    value
                );
        }
    }

    // ============================================================
    // EXPORT CELL-CENTRED SOLUTION
    // ============================================================

    std::ofstream solutionFile(
        "cavity_solution.csv"
    );

    solutionFile
        << "i,j,x,y,u,v,p,velocity_magnitude\n";

    solutionFile
        << std::setprecision(14);

    for (int i = 0; i < Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            double x =
                (i + 0.5) *
                dx;

            double y =
                (j + 0.5) *
                dy;

            // Interpolate staggered velocities
            // to pressure-cell centre
            double uCentre =
                0.5 *
                (
                    u[i][j] +
                    u[i + 1][j]
                );

            double vCentre =
                0.5 *
                (
                    v[i][j] +
                    v[i][j + 1]
                );

            double velocityMagnitude =
                std::sqrt(
                    uCentre * uCentre +
                    vCentre * vCentre
                );

            solutionFile
                << i << ","
                << j << ","
                << x << ","
                << y << ","
                << uCentre << ","
                << vCentre << ","
                << p[i][j] << ","
                << velocityMagnitude
                << "\n";
        }
    }

    solutionFile.close();

    // ============================================================
    // FINAL REPORT
    // ============================================================

    std::cout
        << "\n============================================\n";

    std::cout
        << "LID-DRIVEN CAVITY SIMPLE SOLVER\n";

    std::cout
        << "STAGE 3: FULL PRESSURE-VELOCITY COUPLING\n";

    std::cout
        << "============================================\n\n";

    std::cout
        << "Grid: "
        << Nx
        << " x "
        << Ny
        << "\n";

    std::cout
        << "Reynolds number: "
        << ReynoldsNumber
        << "\n\n";

    std::cout
        << "Converged SIMPLE iteration: "
        << convergedIteration
        << "\n";

    std::cout
        << "Maximum mass residual: "
        << maximumMassResidual
        << "\n";

    std::cout
        << "Total mass residual: "
        << totalMassResidual
        << "\n\n";

    std::cout
        << "u range: "
        << minimumU
        << " to "
        << maximumU
        << "\n";

    std::cout
        << "v range: "
        << minimumV
        << " to "
        << maximumV
        << "\n\n";

    std::cout
        << "Generated:\n"
        << "  cavity_solution.csv\n";

    std::cout
        << "============================================\n";

    return 0;
}