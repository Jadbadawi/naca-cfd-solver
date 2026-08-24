#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <string>
#include <algorithm>
#include <limits>
#include <stdexcept>

struct Vec2
{
    double x = 0.0;
    double y = 0.0;
};

Vec2 operator+(const Vec2& a, const Vec2& b)
{
    return {a.x + b.x, a.y + b.y};
}

Vec2 operator-(const Vec2& a, const Vec2& b)
{
    return {a.x - b.x, a.y - b.y};
}

Vec2 operator*(double s, const Vec2& a)
{
    return {s * a.x, s * a.y};
}

Vec2 operator*(const Vec2& a, double s)
{
    return s * a;
}

Vec2 operator/(const Vec2& a, double s)
{
    return {a.x / s, a.y / s};
}

double dot(const Vec2& a, const Vec2& b)
{
    return a.x * b.x + a.y * b.y;
}

double magnitude(const Vec2& a)
{
    return std::sqrt(
        a.x * a.x +
        a.y * a.y
    );
}

Vec2 normalised(const Vec2& a)
{
    double m = magnitude(a);

    if (m < 1e-30)
    {
        return {0.0, 0.0};
    }

    return a / m;
}

// ================================================================
// NACA 0012 THICKNESS
// ================================================================

double nacaThickness(double x)
{
    const double t = 0.12;

    double xc =
        std::clamp(
            x,
            0.0,
            1.0
        );

    return
        5.0 *
        t *
        (
            0.2969 * std::sqrt(xc)
            - 0.1260 * xc
            - 0.3516 * xc * xc
            + 0.2843 * xc * xc * xc
            - 0.1036 * xc * xc * xc * xc
        );
}

// ================================================================
// SURFACE:
//
// TE -> upper -> LE -> lower -> TE
//
// The TE is stored only once because the grid is periodic.
// ================================================================

std::vector<Vec2> generateSurface(int circumferentialNodes)
{
    if (
        circumferentialNodes < 20 ||
        circumferentialNodes % 2 != 0
    )
    {
        throw std::runtime_error(
            "Circumferential node count must be even."
        );
    }

    const double pi =
        std::acos(-1.0);

    int half =
        circumferentialNodes / 2;

    std::vector<Vec2> surface;

    surface.reserve(
        circumferentialNodes
    );

    // ------------------------------------------------------------
    // Upper surface:
    // TE -> LE
    //
    // Includes both TE and LE.
    // ------------------------------------------------------------

    for (int k = 0; k <= half; ++k)
    {
        double theta =
            pi *
            static_cast<double>(k) /
            static_cast<double>(half);

        double x =
            0.5 *
            (
                1.0 +
                std::cos(theta)
            );

        double y =
            nacaThickness(x);

        surface.push_back(
            {x, y}
        );
    }

    // ------------------------------------------------------------
    // Lower:
    // LE -> TE
    //
    // Exclude LE and TE because they already exist.
    // ------------------------------------------------------------

    for (int k = 1; k < half; ++k)
    {
        double theta =
            pi *
            static_cast<double>(k) /
            static_cast<double>(half);

        double x =
            0.5 *
            (
                1.0 -
                std::cos(theta)
            );

        double y =
            -nacaThickness(x);

        surface.push_back(
            {x, y}
        );
    }

    if (
        static_cast<int>(
            surface.size()
        )
        != circumferentialNodes
    )
    {
        throw std::runtime_error(
            "Incorrect surface point count."
        );
    }

    return surface;
}

// ================================================================
// CUBIC BEZIER CURVE
// ================================================================

Vec2 cubicBezier(
    const Vec2& P0,
    const Vec2& P1,
    const Vec2& P2,
    const Vec2& P3,
    double q)
{
    double a =
        1.0 - q;

    return
        (a * a * a) * P0
        +
        (3.0 * a * a * q) * P1
        +
        (3.0 * a * q * q) * P2
        +
        (q * q * q) * P3;
}

// ================================================================
// QUADRILATERAL SIGNED AREA
// ================================================================

double signedCellArea(
    const Vec2& A,
    const Vec2& B,
    const Vec2& C,
    const Vec2& D)
{
    std::vector<Vec2> p =
    {
        A, B, C, D
    };

    double twiceArea =
        0.0;

    for (int k = 0; k < 4; ++k)
    {
        const Vec2& P =
            p[k];

        const Vec2& Q =
            p[(k + 1) % 4];

        twiceArea +=
            P.x * Q.y -
            Q.x * P.y;
    }

    return
        0.5 *
        twiceArea;
}

// ================================================================
// GENERATE ONE V2 O-GRID
// ================================================================

void generateGrid(
    int circumferentialNodes,
    int radialNodes,
    const std::string& filename)
{
    const double pi =
        std::acos(-1.0);

    const Vec2 farfieldCentre =
    {
        0.5,
        0.0
    };

    const double farfieldRadius =
        10.0;

    const double beta =
        3.0;

    const double wallControlFraction =
        0.04;

    const double farfieldControlFraction =
        0.16;

    const int smoothingIterations =
        120;

    const double smoothingRelaxation =
        0.20;

    // ============================================================
    // SURFACE
    // ============================================================

    std::vector<Vec2> surface =
        generateSurface(
            circumferentialNodes
        );

    // ============================================================
    // GRID STORAGE
    // ============================================================

    std::vector<std::vector<Vec2>> grid(
        circumferentialNodes,
        std::vector<Vec2>(
            radialNodes
        )
    );

    // ============================================================
    // INITIAL BEZIER GRID
    // ============================================================

    for (
        int i = 0;
        i < circumferentialNodes;
        ++i)
    {
        int previous =
            (
                i - 1 +
                circumferentialNodes
            )
            %
            circumferentialNodes;

        int next =
            (
                i + 1
            )
            %
            circumferentialNodes;

        Vec2 P0 =
            surface[i];

        // --------------------------------------------------------
        // Surface tangent + outward normal
        // --------------------------------------------------------

        Vec2 tangent =
            normalised(
                surface[next] -
                surface[previous]
            );

        Vec2 surfaceNormal =
        {
            tangent.y,
            -tangent.x
        };

        Vec2 radialDirection =
            P0 -
            farfieldCentre;

        if (
            dot(
                surfaceNormal,
                radialDirection
            ) < 0.0
        )
        {
            surfaceNormal.x *= -1.0;
            surfaceNormal.y *= -1.0;
        }

        surfaceNormal =
            normalised(
                surfaceNormal
            );

        // --------------------------------------------------------
        // Uniform angular far-field point
        // --------------------------------------------------------

        double theta =
            2.0 *
            pi *
            static_cast<double>(i) /
            static_cast<double>(
                circumferentialNodes
            );

        Vec2 outerNormal =
        {
            std::cos(theta),
            std::sin(theta)
        };

        Vec2 P3 =
            farfieldCentre +
            farfieldRadius *
            outerNormal;

        double totalDistance =
            magnitude(
                P3 -
                P0
            );

        Vec2 P1 =
            P0 +
            (
                wallControlFraction *
                totalDistance
            )
            *
            surfaceNormal;

        Vec2 P2 =
            P3 -
            (
                farfieldControlFraction *
                totalDistance
            )
            *
            outerNormal;

        // --------------------------------------------------------
        // Radial points
        // --------------------------------------------------------

        for (
            int j = 0;
            j < radialNodes;
            ++j)
        {
            double eta =
                static_cast<double>(j)
                /
                static_cast<double>(
                    radialNodes - 1
                );

            double q =
                (
                    std::exp(
                        beta * eta
                    )
                    -
                    1.0
                )
                /
                (
                    std::exp(beta)
                    -
                    1.0
                );

            grid[i][j] =
                cubicBezier(
                    P0,
                    P1,
                    P2,
                    P3,
                    q
                );
        }
    }

    // ============================================================
    // LAPLACIAN MESH SMOOTHING
    //
    // j=0 wall fixed
    // j=Nr-1 farfield fixed
    // circumferential direction periodic
    // ============================================================

    for (
        int iteration = 0;
        iteration < smoothingIterations;
        ++iteration)
    {
        auto newGrid =
            grid;

        for (
            int i = 0;
            i < circumferentialNodes;
            ++i)
        {
            int previous =
                (
                    i - 1 +
                    circumferentialNodes
                )
                %
                circumferentialNodes;

            int next =
                (
                    i + 1
                )
                %
                circumferentialNodes;

            for (
                int j = 1;
                j < radialNodes - 1;
                ++j)
            {
                Vec2 average =
                    0.25 *
                    (
                        grid[previous][j]
                        +
                        grid[next][j]
                        +
                        grid[i][j - 1]
                        +
                        grid[i][j + 1]
                    );

                newGrid[i][j] =
                    (
                        1.0 -
                        smoothingRelaxation
                    )
                    *
                    grid[i][j]
                    +
                    smoothingRelaxation *
                    average;
            }
        }

        grid =
            newGrid;
    }

    // ============================================================
    // QUALITY CHECK
    // ============================================================

    double minimumArea =
        std::numeric_limits<double>::max();

    double maximumArea =
        0.0;

    int invalidCells =
        0;

    int referenceSign =
        0;

    for (
        int i = 0;
        i < circumferentialNodes;
        ++i)
    {
        int next =
            (
                i + 1
            )
            %
            circumferentialNodes;

        for (
            int j = 0;
            j < radialNodes - 1;
            ++j)
        {
            double signedArea =
                signedCellArea(
                    grid[i][j],
                    grid[next][j],
                    grid[next][j + 1],
                    grid[i][j + 1]
                );

            double area =
                std::abs(
                    signedArea
                );

            minimumArea =
                std::min(
                    minimumArea,
                    area
                );

            maximumArea =
                std::max(
                    maximumArea,
                    area
                );

            if (
                area <
                1e-14
            )
            {
                ++invalidCells;
            }

            if (
                referenceSign == 0 &&
                area > 1e-14
            )
            {
                referenceSign =
                    signedArea > 0.0
                    ? 1
                    : -1;
            }

            if (
                referenceSign != 0 &&
                signedArea *
                referenceSign <
                0.0
            )
            {
                ++invalidCells;
            }
        }
    }

    // ============================================================
    // WRITE CSV
    // ============================================================

    std::ofstream file(
        filename
    );

    file
        << "i,j,x,y\n";

    file
        << std::setprecision(15);

    for (
        int i = 0;
        i < circumferentialNodes;
        ++i)
    {
        for (
            int j = 0;
            j < radialNodes;
            ++j)
        {
            file
                << i << ","
                << j << ","
                << grid[i][j].x << ","
                << grid[i][j].y
                << "\n";
        }
    }

    file.close();

    std::cout
        << "\nGenerated "
        << filename
        << "\n";

    std::cout
        << "  Nodes: "
        << circumferentialNodes
        << " x "
        << radialNodes
        << "\n";

    std::cout
        << "  Cells: "
        << circumferentialNodes
        *
        (
            radialNodes - 1
        )
        << "\n";

    std::cout
        << "  Minimum area: "
        << minimumArea
        << "\n";

    std::cout
        << "  Maximum area: "
        << maximumArea
        << "\n";

    std::cout
        << "  Invalid cells: "
        << invalidCells
        << "\n";
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    try
    {
        std::cout
            << "\n============================================\n"
            << "NACA 0012 GRID-CONVERGENCE MESH GENERATOR\n"
            << "============================================\n";

        generateGrid(
            100,
            40,
            "ogrid_coarse.csv"
        );

        generateGrid(
            150,
            60,
            "ogrid_medium.csv"
        );

        generateGrid(
            200,
            80,
            "ogrid_fine.csv"
        );

        std::cout
            << "\n============================================\n"
            << "All three meshes generated.\n"
            << "============================================\n";

        return 0;
    }

    catch (
        const std::exception& e
    )
    {
        std::cerr
            << "\nERROR: "
            << e.what()
            << "\n";

        return 1;
    }
}