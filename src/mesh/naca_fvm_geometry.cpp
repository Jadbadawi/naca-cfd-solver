#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <limits>
#include <stdexcept>

// ================================================================
// BASIC 2D VECTOR
// ================================================================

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

Vec2 operator/(const Vec2& a, double s)
{
    return {a.x / s, a.y / s};
}

double dot(const Vec2& a, const Vec2& b)
{
    return a.x * b.x + a.y * b.y;
}

double cross(const Vec2& a, const Vec2& b)
{
    return a.x * b.y - a.y * b.x;
}

double magnitude(const Vec2& a)
{
    return std::sqrt(
        a.x * a.x +
        a.y * a.y
    );
}

// ================================================================
// GRID NODE
// ================================================================

struct Node
{
    double x = 0.0;
    double y = 0.0;
};

// ================================================================
// FACE GEOMETRY
// ================================================================

struct Face
{
    Vec2 centre;

    // Outward face-area vector.
    //
    // In 2D its magnitude equals the face length.
    Vec2 S;

    double length = 0.0;
};

// ================================================================
// CELL GEOMETRY
// ================================================================

struct Cell
{
    int i = 0;
    int j = 0;

    int id = -1;

    Vec2 centre;

    double area = 0.0;

    Face inner;
    Face outer;
    Face previous;
    Face next;

    // Neighbour IDs
    int neighbourInner = -1;
    int neighbourOuter = -1;
    int neighbourPrevious = -1;
    int neighbourNext = -1;

    bool wallCell = false;
    bool farfieldCell = false;
};

// ================================================================
// FACE CONSTRUCTION
// ================================================================

Face makeFace(
    const Vec2& A,
    const Vec2& B,
    const Vec2& cellCentre)
{
    Face face;

    face.centre =
        {
            0.5 * (A.x + B.x),
            0.5 * (A.y + B.y)
        };

    Vec2 edge =
        B - A;

    // Candidate normal multiplied by edge length.
    //
    // Rotate edge clockwise:
    //
    // (dx,dy) -> (dy,-dx)
    face.S =
        {
            edge.y,
            -edge.x
        };

    // Make sure it points OUT of the cell.
    Vec2 centreToFace =
        face.centre -
        cellCentre;

    if (
        dot(
            face.S,
            centreToFace
        ) < 0.0
    )
    {
        face.S.x *= -1.0;
        face.S.y *= -1.0;
    }

    face.length =
        magnitude(face.S);

    return face;
}

// ================================================================
// QUADRILATERAL AREA + CENTROID
// ================================================================

void polygonAreaAndCentroid(
    const std::vector<Vec2>& vertices,
    double& area,
    Vec2& centre)
{
    double twiceSignedArea =
        0.0;

    double centroidXNumerator =
        0.0;

    double centroidYNumerator =
        0.0;

    const int n =
        static_cast<int>(
            vertices.size()
        );

    for (int k = 0; k < n; ++k)
    {
        const Vec2& A =
            vertices[k];

        const Vec2& B =
            vertices[(k + 1) % n];

        double c =
            cross(A, B);

        twiceSignedArea +=
            c;

        centroidXNumerator +=
            (A.x + B.x) * c;

        centroidYNumerator +=
            (A.y + B.y) * c;
    }

    if (
        std::abs(twiceSignedArea)
        < 1e-20
    )
    {
        // Degenerate fallback
        centre = {0.0, 0.0};

        for (const auto& p : vertices)
        {
            centre =
                centre + p;
        }

        centre =
            centre /
            static_cast<double>(n);

        area = 0.0;

        return;
    }

    centre.x =
        centroidXNumerator /
        (
            3.0 *
            twiceSignedArea
        );

    centre.y =
        centroidYNumerator /
        (
            3.0 *
            twiceSignedArea
        );

    area =
        0.5 *
        std::abs(
            twiceSignedArea
        );
}

// ================================================================
// READ EXISTING O-GRID CSV
//
// Expected format:
//
// i,j,x,y
// ================================================================

std::vector<std::vector<Node>>
readGrid(
    const std::string& filename,
    int& Ni,
    int& Nj)
{
    std::ifstream file(
        filename
    );

    if (!file)
    {
        throw std::runtime_error(
            "Could not open " +
            filename
        );
    }

    struct Record
    {
        int i;
        int j;

        double x;
        double y;
    };

    std::vector<Record> records;

    std::string line;

    // Skip header
    std::getline(
        file,
        line
    );

    int maxI = -1;
    int maxJ = -1;

    while (
        std::getline(
            file,
            line
        )
    )
    {
        if (line.empty())
        {
            continue;
        }

        std::stringstream ss(
            line
        );

        std::string token;

        std::vector<std::string>
            values;

        while (
            std::getline(
                ss,
                token,
                ','
            )
        )
        {
            values.push_back(
                token
            );
        }

        if (
            values.size() < 4
        )
        {
            continue;
        }

        Record r;

        r.i =
            std::stoi(
                values[0]
            );

        r.j =
            std::stoi(
                values[1]
            );

        r.x =
            std::stod(
                values[2]
            );

        r.y =
            std::stod(
                values[3]
            );

        records.push_back(
            r
        );

        maxI =
            std::max(
                maxI,
                r.i
            );

        maxJ =
            std::max(
                maxJ,
                r.j
            );
    }

    Ni =
        maxI + 1;

    Nj =
        maxJ + 1;

    std::vector<std::vector<Node>>
        grid(
            Ni,
            std::vector<Node>(
                Nj
            )
        );

    std::vector<std::vector<bool>>
        found(
            Ni,
            std::vector<bool>(
                Nj,
                false
            )
        );

    for (
        const auto& r :
        records
    )
    {
        grid[r.i][r.j] =
            {
                r.x,
                r.y
            };

        found[r.i][r.j] =
            true;
    }

    for (int i = 0; i < Ni; ++i)
    {
        for (int j = 0; j < Nj; ++j)
        {
            if (!found[i][j])
            {
                throw std::runtime_error(
                    "Missing grid node in CSV."
                );
            }
        }
    }

    return grid;
}

// ================================================================
// FLATTEN CELL INDEX
// ================================================================

int cellID(
    int i,
    int j,
    int radialCells)
{
    return
        i * radialCells +
        j;
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    try
    {
        // ========================================================
        // 1. READ YOUR EXISTING NACA O-GRID
        // ========================================================

        const std::string meshFile =
            "ogrid_v2.csv";

        int Ni = 0;
        int Nj = 0;

        auto grid =
            readGrid(
                meshFile,
                Ni,
                Nj
            );

        // Circumferential cells:
        //
        // because the grid wraps periodically,
        // there are Ni cells around the aerofoil.
        const int circumferentialCells =
            Ni;

        // Radial cells
        const int radialCells =
            Nj - 1;

        const int totalCells =
            circumferentialCells *
            radialCells;

        // ========================================================
        // 2. BUILD CELL GEOMETRY
        // ========================================================

        std::vector<Cell> cells;

        cells.reserve(
            totalCells
        );

        double minimumArea =
            std::numeric_limits<double>::max();

        double maximumArea =
            0.0;

        int collapsedCells =
            0;

        for (
            int i = 0;
            i < circumferentialCells;
            ++i
        )
        {
            // Periodic circumferential index
            const int iNext =
                (i + 1) %
                circumferentialCells;

            const int iPrevious =
                (
                    i
                    - 1
                    +
                    circumferentialCells
                )
                %
                circumferentialCells;

            for (
                int j = 0;
                j < radialCells;
                ++j
            )
            {
                Cell cell;

                cell.i = i;
                cell.j = j;

                cell.id =
                    cellID(
                        i,
                        j,
                        radialCells
                    );

                // ------------------------------------------------
                // CELL VERTICES
                //
                // A ---- B    inner side
                // |      |
                // D ---- C    outer side
                // ------------------------------------------------

                Vec2 A =
                    {
                        grid[i][j].x,
                        grid[i][j].y
                    };

                Vec2 B =
                    {
                        grid[iNext][j].x,
                        grid[iNext][j].y
                    };

                Vec2 C =
                    {
                        grid[iNext][j + 1].x,
                        grid[iNext][j + 1].y
                    };

                Vec2 D =
                    {
                        grid[i][j + 1].x,
                        grid[i][j + 1].y
                    };

                std::vector<Vec2>
                    vertices =
                    {
                        A,
                        B,
                        C,
                        D
                    };

                polygonAreaAndCentroid(
                    vertices,
                    cell.area,
                    cell.centre
                );

                minimumArea =
                    std::min(
                        minimumArea,
                        cell.area
                    );

                maximumArea =
                    std::max(
                        maximumArea,
                        cell.area
                    );

                if (
                    cell.area <
                    1e-14
                )
                {
                    ++collapsedCells;
                }

                // ------------------------------------------------
                // FACES
                // ------------------------------------------------

                cell.inner =
                    makeFace(
                        A,
                        B,
                        cell.centre
                    );

                cell.next =
                    makeFace(
                        B,
                        C,
                        cell.centre
                    );

                cell.outer =
                    makeFace(
                        C,
                        D,
                        cell.centre
                    );

                cell.previous =
                    makeFace(
                        D,
                        A,
                        cell.centre
                    );

                // ------------------------------------------------
                // NEIGHBOURS
                // ------------------------------------------------

                cell.neighbourPrevious =
                    cellID(
                        iPrevious,
                        j,
                        radialCells
                    );

                cell.neighbourNext =
                    cellID(
                        iNext,
                        j,
                        radialCells
                    );

                if (j > 0)
                {
                    cell.neighbourInner =
                        cellID(
                            i,
                            j - 1,
                            radialCells
                        );
                }
                else
                {
                    // Airfoil wall
                    cell.neighbourInner =
                        -1;

                    cell.wallCell =
                        true;
                }

                if (
                    j <
                    radialCells - 1
                )
                {
                    cell.neighbourOuter =
                        cellID(
                            i,
                            j + 1,
                            radialCells
                        );
                }
                else
                {
                    // Far-field boundary
                    cell.neighbourOuter =
                        -1;

                    cell.farfieldCell =
                        true;
                }

                cells.push_back(
                    cell
                );
            }
        }

        // ========================================================
        // 3. GENERAL FINITE-VOLUME GEOMETRY TESTS
        // ========================================================

        // --------------------------------------------------------
        // Test A:
        //
        // Sum of outward area vectors must be zero.
        // --------------------------------------------------------

        double maximumClosureError =
            0.0;

        // --------------------------------------------------------
        // Test B:
        //
        // Constant velocity field.
        //
        // This is NOT yet a physical aerofoil solution.
        //
        // We simply use it to verify:
        //
        // sum rho U.S = 0
        // --------------------------------------------------------

        const double rho =
            1.0;

        const double speed =
            1.0;

        const double alphaDegrees =
            10.0;

        const double pi =
            std::acos(-1.0);

        const double alpha =
            alphaDegrees *
            pi /
            180.0;

        Vec2 uniformVelocity =
            {
                speed * std::cos(alpha),
                speed * std::sin(alpha)
            };

        double maximumFluxImbalance =
            0.0;

        double maximumRelativeFluxImbalance =
            0.0;

        // --------------------------------------------------------
        // Test C:
        //
        // Linear pressure field:
        //
        // p = 1 + 2x - 3y
        //
        // therefore EXACTLY:
        //
        // grad(p) = (2,-3)
        // --------------------------------------------------------

        const Vec2 exactPressureGradient =
            {
                2.0,
                -3.0
            };

        double maximumGradientError =
            0.0;

        double sumSquaredGradientError =
            0.0;

        // ========================================================
        // OUTPUT
        // ========================================================

        std::ofstream output(
            "naca_fvm_geometry_test.csv"
        );

        output
            << "cell_id,"
            << "i,"
            << "j,"
            << "x,"
            << "y,"
            << "area,"
            << "closure_error,"
            << "uniform_flux_residual,"
            << "relative_flux_residual,"
            << "grad_px,"
            << "grad_py,"
            << "gradient_error,"
            << "wall_cell,"
            << "farfield_cell,"
            << "previous_neighbor,"
            << "next_neighbor,"
            << "inner_neighbor,"
            << "outer_neighbor\n";

        output
            << std::setprecision(15);

        for (
            const Cell& cell :
            cells
        )
        {
            // ====================================================
            // GEOMETRIC CLOSURE
            // ====================================================

            Vec2 sumS =
                cell.inner.S
                +
                cell.outer.S
                +
                cell.previous.S
                +
                cell.next.S;

            double closureError =
                magnitude(
                    sumS
                );

            maximumClosureError =
                std::max(
                    maximumClosureError,
                    closureError
                );

            // ====================================================
            // CONSTANT-VELOCITY FLUX TEST
            // ====================================================

            std::vector<Face> faces =
                {
                    cell.inner,
                    cell.outer,
                    cell.previous,
                    cell.next
                };

            double netFlux =
                0.0;

            double sumAbsoluteFlux =
                0.0;

            for (
                const Face& face :
                faces
            )
            {
                double F =
                    rho *
                    dot(
                        uniformVelocity,
                        face.S
                    );

                netFlux +=
                    F;

                sumAbsoluteFlux +=
                    std::abs(F);
            }

            double relativeFluxResidual =
                std::abs(netFlux)
                /
                std::max(
                    sumAbsoluteFlux,
                    1e-30
                );

            maximumFluxImbalance =
                std::max(
                    maximumFluxImbalance,
                    std::abs(netFlux)
                );

            maximumRelativeFluxImbalance =
                std::max(
                    maximumRelativeFluxImbalance,
                    relativeFluxResidual
                );

            // ====================================================
            // GREEN-GAUSS PRESSURE GRADIENT
            //
            // grad(p) =
            // (1/V) sum p_f S_f
            // ====================================================

            Vec2 pressureGradient =
                {0.0, 0.0};

            for (
                const Face& face :
                faces
            )
            {
                // Exact linear pressure evaluated
                // at face centre.
                double pressureAtFace =
                    1.0
                    +
                    2.0 *
                    face.centre.x
                    -
                    3.0 *
                    face.centre.y;

                pressureGradient.x +=
                    pressureAtFace *
                    face.S.x;

                pressureGradient.y +=
                    pressureAtFace *
                    face.S.y;
            }

            pressureGradient =
                pressureGradient /
                cell.area;

            Vec2 gradientDifference =
                pressureGradient
                -
                exactPressureGradient;

            double gradientError =
                magnitude(
                    gradientDifference
                );

            maximumGradientError =
                std::max(
                    maximumGradientError,
                    gradientError
                );

            sumSquaredGradientError +=
                gradientError *
                gradientError;

            // ====================================================
            // WRITE CELL RESULTS
            // ====================================================

            output
                << cell.id << ","
                << cell.i << ","
                << cell.j << ","
                << cell.centre.x << ","
                << cell.centre.y << ","
                << cell.area << ","
                << closureError << ","
                << netFlux << ","
                << relativeFluxResidual << ","
                << pressureGradient.x << ","
                << pressureGradient.y << ","
                << gradientError << ","
                << cell.wallCell << ","
                << cell.farfieldCell << ","
                << cell.neighbourPrevious << ","
                << cell.neighbourNext << ","
                << cell.neighbourInner << ","
                << cell.neighbourOuter
                << "\n";
        }

        output.close();

        double RMSGradientError =
            std::sqrt(
                sumSquaredGradientError /
                static_cast<double>(
                    cells.size()
                )
            );

        // ========================================================
        // REPORT
        // ========================================================

        std::cout
            << "\n============================================\n";

        std::cout
            << "NACA 0012 GENERAL FVM GEOMETRY\n";

        std::cout
            << "STAGE 1: FACE-BASED OPERATORS\n";

        std::cout
            << "============================================\n\n";

        std::cout
            << "Input mesh: "
            << meshFile
            << "\n\n";

        std::cout
            << "Circumferential nodes: "
            << Ni
            << "\n";

        std::cout
            << "Radial nodes: "
            << Nj
            << "\n";

        std::cout
            << "Total cells: "
            << totalCells
            << "\n\n";

        std::cout
            << "Minimum cell area: "
            << minimumArea
            << "\n";

        std::cout
            << "Maximum cell area: "
            << maximumArea
            << "\n";

        std::cout
            << "Collapsed cells: "
            << collapsedCells
            << "\n\n";

        std::cout
            << "GEOMETRIC CLOSURE TEST\n";

        std::cout
            << "Maximum |sum S_f|: "
            << maximumClosureError
            << "\n\n";

        std::cout
            << "UNIFORM FLOW CONSERVATION TEST\n";

        std::cout
            << "Test angle of attack: "
            << alphaDegrees
            << " degrees\n";

        std::cout
            << "Maximum absolute flux residual: "
            << maximumFluxImbalance
            << "\n";

        std::cout
            << "Maximum relative flux residual: "
            << maximumRelativeFluxImbalance
            << "\n\n";

        std::cout
            << "GREEN-GAUSS PRESSURE GRADIENT TEST\n";

        std::cout
            << "Exact gradient: ("
            << exactPressureGradient.x
            << ", "
            << exactPressureGradient.y
            << ")\n";

        std::cout
            << "Maximum gradient error: "
            << maximumGradientError
            << "\n";

        std::cout
            << "RMS gradient error: "
            << RMSGradientError
            << "\n\n";

        std::cout
            << "Generated:\n";

        std::cout
            << "  naca_fvm_geometry_test.csv\n";

        std::cout
            << "\n============================================\n";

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