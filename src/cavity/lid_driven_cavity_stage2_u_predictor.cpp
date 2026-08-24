#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>

// ================================================================
// MAIN
// ================================================================

int main()
{
    // ============================================================
    // 1. PHYSICAL DOMAIN
    // ============================================================

    const double Lx = 1.0;
    const double Ly = 1.0;

    const int Nx = 50;
    const int Ny = 50;

    const double dx =
        Lx / static_cast<double>(Nx);

    const double dy =
        Ly / static_cast<double>(Ny);

    // ============================================================
    // 2. FLUID PROPERTIES
    // ============================================================

    const double rho = 1.0;

    const double lidVelocity = 1.0;

    const double ReynoldsNumber = 100.0;

    const double mu =
        rho *
        lidVelocity *
        Lx /
        ReynoldsNumber;

    // ============================================================
    // 3. SIMPLE / MOMENTUM PARAMETERS
    // ============================================================

    // Momentum under-relaxation
    const double alphaU = 0.7;

    // Iterations used only for this provisional
    // u-momentum solve.
    const int maxMomentumIterations = 20000;

    const double momentumTolerance = 1e-10;

    // ============================================================
    // 4. STAGGERED VARIABLES
    // ============================================================

    // Pressure:
    // cell centres
    // Nx x Ny
    std::vector<std::vector<double>> p(
        Nx,
        std::vector<double>(
            Ny,
            0.0
        )
    );

    // Horizontal velocity u:
    // vertical faces
    // (Nx + 1) x Ny
    std::vector<std::vector<double>> u(
        Nx + 1,
        std::vector<double>(
            Ny,
            0.0
        )
    );

    // Vertical velocity v:
    // horizontal faces
    // Nx x (Ny + 1)
    std::vector<std::vector<double>> v(
        Nx,
        std::vector<double>(
            Ny + 1,
            0.0
        )
    );

    // ============================================================
    // 5. u-MOMENTUM COEFFICIENT STORAGE
    // ============================================================

    // Only interior u nodes:
    // i = 1 ... Nx-1
    //
    // but we allocate the full u-sized arrays
    // for convenient indexing.

    std::vector<std::vector<double>> aPu(
        Nx + 1,
        std::vector<double>(
            Ny,
            0.0
        )
    );

    // d_u will later appear in:
    //
    // u' = d_u (p'_W - p'_E)
    std::vector<std::vector<double>> dU(
        Nx + 1,
        std::vector<double>(
            Ny,
            0.0
        )
    );

    // ============================================================
    // 6. DIRECT WALL CONDITIONS
    // ============================================================

    // Left/right walls:
    // no penetration
    for (int j = 0; j < Ny; ++j)
    {
        u[0][j] = 0.0;
        u[Nx][j] = 0.0;
    }

    // Bottom/top walls:
    // no penetration for v
    for (int i = 0; i < Nx; ++i)
    {
        v[i][0] = 0.0;
        v[i][Ny] = 0.0;
    }

    // ============================================================
    // 7. u-MOMENTUM SOLVER
    // ============================================================

    int convergedIteration =
        maxMomentumIterations;

    double finalMaximumChange =
        0.0;

    std::cout
        << "\nSolving provisional u-momentum equation...\n";

    for (
        int iteration = 1;
        iteration <= maxMomentumIterations;
        ++iteration)
    {
        double maximumChange = 0.0;

        // --------------------------------------------------------
        // Solve interior u locations
        //
        // i = 1 ... Nx-1
        // j = 0 ... Ny-1
        // --------------------------------------------------------

        for (int i = 1; i < Nx; ++i)
        {
            for (int j = 0; j < Ny; ++j)
            {
                // =================================================
                // 7A. FACE MASS FLUXES
                // =================================================

                // -------------------------------------------------
                // EAST face of the u-control volume
                // -------------------------------------------------

                double uEastFace =
                    0.5 *
                    (
                        u[i][j]
                        +
                        u[i + 1][j]
                    );

                double Fe =
                    rho *
                    uEastFace *
                    dy;

                // -------------------------------------------------
                // WEST
                // -------------------------------------------------

                double uWestFace =
                    0.5 *
                    (
                        u[i - 1][j]
                        +
                        u[i][j]
                    );

                double Fw =
                    rho *
                    uWestFace *
                    dy;

                // -------------------------------------------------
                // NORTH
                //
                // v is staggered half a cell horizontally
                // relative to u, so average the two neighbouring
                // v values.
                // -------------------------------------------------

                double vNorthFace =
                    0.5 *
                    (
                        v[i - 1][j + 1]
                        +
                        v[i][j + 1]
                    );

                double Fn =
                    rho *
                    vNorthFace *
                    dx;

                // -------------------------------------------------
                // SOUTH
                // -------------------------------------------------

                double vSouthFace =
                    0.5 *
                    (
                        v[i - 1][j]
                        +
                        v[i][j]
                    );

                double Fs =
                    rho *
                    vSouthFace *
                    dx;

                // =================================================
                // 7B. DIFFUSIVE CONDUCTANCES
                // =================================================

                const double De =
                    mu *
                    dy /
                    dx;

                const double Dw =
                    mu *
                    dy /
                    dx;

                const double Dn =
                    mu *
                    dx /
                    dy;

                const double Ds =
                    mu *
                    dx /
                    dy;

                // =================================================
                // 7C. FIRST-ORDER UPWIND COEFFICIENTS
                // =================================================

                double aE =
                    De
                    +
                    std::max(
                        -Fe,
                        0.0
                    );

                double aW =
                    Dw
                    +
                    std::max(
                        Fw,
                        0.0
                    );

                double aN = 0.0;
                double aS = 0.0;

                // RHS source contributions
                double b = 0.0;

                // =================================================
                // 7D. SOUTH / BOTTOM WALL
                // =================================================

                if (j > 0)
                {
                    aS =
                        Ds
                        +
                        std::max(
                            Fs,
                            0.0
                        );
                }
                else
                {
                    // Wall is only dy/2 from u node.
                    //
                    // Bottom wall:
                    // u_wall = 0

                    double DsouthWall =
                        mu *
                        dx /
                        (0.5 * dy);

                    // Add boundary coefficient to aP below.
                    //
                    // Source is:
                    // Dwall * uWall
                    //
                    // but uWall = 0.
                    aS = 0.0;

                    b +=
                        DsouthWall *
                        0.0;
                }

                // =================================================
                // 7E. NORTH / MOVING LID
                // =================================================

                if (j < Ny - 1)
                {
                    aN =
                        Dn
                        +
                        std::max(
                            -Fn,
                            0.0
                        );
                }
                else
                {
                    // Top wall is dy/2 away.
                    //
                    // u_wall = lidVelocity

                    double DnorthWall =
                        mu *
                        dx /
                        (0.5 * dy);

                    aN = 0.0;

                    b +=
                        DnorthWall *
                        lidVelocity;
                }

                // =================================================
                // 7F. CENTRAL COEFFICIENT
                // =================================================

                double aP =
                    aE +
                    aW +
                    aN +
                    aS;

                // Add the diffusion contribution from the
                // horizontal wall when applicable.

                if (j == 0)
                {
                    double DsouthWall =
                        mu *
                        dx /
                        (0.5 * dy);

                    aP +=
                        DsouthWall;
                }

                if (j == Ny - 1)
                {
                    double DnorthWall =
                        mu *
                        dx /
                        (0.5 * dy);

                    aP +=
                        DnorthWall;
                }

                // =================================================
                // 7G. PRESSURE FORCE
                // =================================================

                // u[i][j] lies between:
                //
                // p[i-1][j] = west pressure
                // p[i][j]   = east pressure

                double pressureSource =
                    (
                        p[i - 1][j]
                        -
                        p[i][j]
                    )
                    *
                    dy;

                b +=
                    pressureSource;

                // =================================================
                // 7H. MOMENTUM UNDER-RELAXATION
                // =================================================

                double oldU =
                    u[i][j];

                double aPRelaxed =
                    aP /
                    alphaU;

                // Standard FVM under-relaxation source
                double relaxationSource =
                    (
                        1.0 -
                        alphaU
                    )
                    /
                    alphaU
                    *
                    aP
                    *
                    oldU;

                b +=
                    relaxationSource;

                // Store for future SIMPLE pressure correction
                aPu[i][j] =
                    aPRelaxed;

                dU[i][j] =
                    dy /
                    aPRelaxed;

                // =================================================
                // 7I. ASSEMBLE RHS
                // =================================================

                double rhs =
                    b;

                // East neighbour
                rhs +=
                    aE *
                    u[i + 1][j];

                // West neighbour
                rhs +=
                    aW *
                    u[i - 1][j];

                // North neighbour only if it exists
                if (j < Ny - 1)
                {
                    rhs +=
                        aN *
                        u[i][j + 1];
                }

                // South neighbour
                if (j > 0)
                {
                    rhs +=
                        aS *
                        u[i][j - 1];
                }

                // =================================================
                // 7J. SOLVE FOR NEW u*
                // =================================================

                double newU =
                    rhs /
                    aPRelaxed;

                u[i][j] =
                    newU;

                maximumChange =
                    std::max(
                        maximumChange,
                        std::abs(
                            newU -
                            oldU
                        )
                    );
            }
        }

        // Re-enforce wall-normal u conditions
        for (int j = 0; j < Ny; ++j)
        {
            u[0][j] = 0.0;
            u[Nx][j] = 0.0;
        }

        finalMaximumChange =
            maximumChange;

        if (iteration % 500 == 0)
        {
            std::cout
                << "Iteration "
                << iteration
                << "   max u change = "
                << maximumChange
                << "\n";
        }

        if (
            maximumChange <
            momentumTolerance
        )
        {
            convergedIteration =
                iteration;

            break;
        }
    }

    // ============================================================
    // 8. CHECK LOCAL CONTINUITY
    // ============================================================

    double maximumMassImbalance =
        0.0;

    double sumAbsoluteMassImbalance =
        0.0;

    for (int i = 0; i < Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            // Pressure cell faces:
            //
            // west  u[i][j]
            // east  u[i+1][j]
            // south v[i][j]
            // north v[i][j+1]

            double mEast =
                rho *
                u[i + 1][j] *
                dy;

            double mWest =
                rho *
                u[i][j] *
                dy;

            double mNorth =
                rho *
                v[i][j + 1] *
                dx;

            double mSouth =
                rho *
                v[i][j] *
                dx;

            double imbalance =
                mEast
                -
                mWest
                +
                mNorth
                -
                mSouth;

            maximumMassImbalance =
                std::max(
                    maximumMassImbalance,
                    std::abs(
                        imbalance
                    )
                );

            sumAbsoluteMassImbalance +=
                std::abs(
                    imbalance
                );
        }
    }

    // ============================================================
    // 9. FIND VELOCITY RANGE
    // ============================================================

    double minimumU =
        u[0][0];

    double maximumU =
        u[0][0];

    for (int i = 0; i <= Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            minimumU =
                std::min(
                    minimumU,
                    u[i][j]
                );

            maximumU =
                std::max(
                    maximumU,
                    u[i][j]
                );
        }
    }

    // ============================================================
    // 10. EXPORT u* FIELD
    // ============================================================

    std::ofstream uFile(
        "cavity_u_predictor.csv"
    );

    uFile
        << "i,j,x,y,u_star,aP_u,d_u\n";

    uFile
        << std::setprecision(14);

    for (int i = 0; i <= Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            double x =
                static_cast<double>(i)
                *
                dx;

            double y =
                (
                    static_cast<double>(j)
                    +
                    0.5
                )
                *
                dy;

            uFile
                << i
                << ","
                << j
                << ","
                << x
                << ","
                << y
                << ","
                << u[i][j]
                << ","
                << aPu[i][j]
                << ","
                << dU[i][j]
                << "\n";
        }
    }

    uFile.close();

    // ============================================================
    // 11. EXPORT MASS IMBALANCE
    // ============================================================

    std::ofstream massFile(
        "cavity_mass_imbalance.csv"
    );

    massFile
        << "i,j,x,y,mass_imbalance\n";

    massFile
        << std::setprecision(14);

    for (int i = 0; i < Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            double mEast =
                rho *
                u[i + 1][j] *
                dy;

            double mWest =
                rho *
                u[i][j] *
                dy;

            double mNorth =
                rho *
                v[i][j + 1] *
                dx;

            double mSouth =
                rho *
                v[i][j] *
                dx;

            double imbalance =
                mEast
                -
                mWest
                +
                mNorth
                -
                mSouth;

            double x =
                (
                    static_cast<double>(i)
                    +
                    0.5
                )
                *
                dx;

            double y =
                (
                    static_cast<double>(j)
                    +
                    0.5
                )
                *
                dy;

            massFile
                << i
                << ","
                << j
                << ","
                << x
                << ","
                << y
                << ","
                << imbalance
                << "\n";
        }
    }

    massFile.close();

    // ============================================================
    // 12. REPORT
    // ============================================================

    std::cout
        << "\n============================================\n";

    std::cout
        << "LID-DRIVEN CAVITY SIMPLE SOLVER\n";

    std::cout
        << "STAGE 2: u-MOMENTUM PREDICTOR\n";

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
        << "\n";

    std::cout
        << "mu: "
        << mu
        << "\n";

    std::cout
        << "alpha_u: "
        << alphaU
        << "\n\n";

    std::cout
        << "u-momentum converged iteration: "
        << convergedIteration
        << "\n";

    std::cout
        << "Final maximum u change: "
        << finalMaximumChange
        << "\n\n";

    std::cout
        << "Minimum provisional u*: "
        << minimumU
        << "\n";

    std::cout
        << "Maximum provisional u*: "
        << maximumU
        << "\n\n";

    std::cout
        << "Maximum local mass imbalance: "
        << maximumMassImbalance
        << "\n";

    std::cout
        << "Sum absolute mass imbalance: "
        << sumAbsoluteMassImbalance
        << "\n\n";

    std::cout
        << "Generated:\n";

    std::cout
        << "  cavity_u_predictor.csv\n";

    std::cout
        << "  cavity_mass_imbalance.csv\n";

    std::cout
        << "\nIMPORTANT:\n";

    std::cout
        << "u* is only a provisional momentum solution.\n";

    std::cout
        << "Continuity is NOT yet enforced.\n";

    std::cout
        << "The next stage is the v-momentum equation,\n";

    std::cout
        << "followed by the pressure-correction equation.\n";

    std::cout
        << "============================================\n";

    return 0;
}