#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <limits>

// ================================================================
// DATA STRUCTURES
// ================================================================

struct Point
{
    double x;
    double y;
};

struct FaceGeometry
{
    Point center;
    Point S;
    double length;
};

struct Cell
{
    Point center;

    double signedArea;
    double area;

    int i;
    int j;

    FaceGeometry north;
    FaceGeometry south;
    FaceGeometry east;
    FaceGeometry west;

    double aspectRatio;
    double maxNonOrthogonality;
    double closureError;

    // Laplace equation coefficients
    double aE;
    double aW;
    double aN;
    double aS;
    double aP;
    double b;

    // Scalar solution
    double phi;
};

// ================================================================
// VECTOR OPERATIONS
// ================================================================

Point addPoints(
    const Point& A,
    const Point& B)
{
    return {
        A.x + B.x,
        A.y + B.y
    };
}

Point subtractPoints(
    const Point& A,
    const Point& B)
{
    return {
        A.x - B.x,
        A.y - B.y
    };
}

Point multiplyPoint(
    const Point& A,
    double scalar)
{
    return {
        scalar * A.x,
        scalar * A.y
    };
}

double dotProduct(
    const Point& A,
    const Point& B)
{
    return
        A.x * B.x +
        A.y * B.y;
}

double magnitude(
    const Point& A)
{
    return std::sqrt(
        A.x * A.x +
        A.y * A.y
    );
}

Point normalize(
    const Point& A)
{
    double mag = magnitude(A);

    if (mag < 1e-30)
    {
        return {0.0, 0.0};
    }

    return {
        A.x / mag,
        A.y / mag
    };
}

// ================================================================
// NACA 0012 GEOMETRY
// ================================================================

double nacaThickness(
    double x,
    double chord,
    double thicknessRatio)
{
    double xc = x / chord;

    return 5.0 * thicknessRatio * chord *
    (
          0.2969 * std::sqrt(xc)
        - 0.1260 * xc
        - 0.3516 * std::pow(xc, 2)
        + 0.2843 * std::pow(xc, 3)
        - 0.1036 * std::pow(xc, 4)
    );
}

// ================================================================
// SURFACE NORMALS
// ================================================================

std::vector<Point>
calculateSurfaceNormals(
    const std::vector<Point>& surface,
    double xc,
    double yc)
{
    int n =
        static_cast<int>(
            surface.size()
        );

    std::vector<Point> normals(n);

    for (int i = 0; i < n; ++i)
    {
        int iPrevious =
            (i - 1 + n) % n;

        int iNext =
            (i + 1) % n;

        Point tangent =
            subtractPoints(
                surface[iNext],
                surface[iPrevious]
            );

        tangent =
            normalize(tangent);

        Point normal =
        {
            tangent.y,
            -tangent.x
        };

        Point radial =
        {
            surface[i].x - xc,
            surface[i].y - yc
        };

        if (
            dotProduct(
                normal,
                radial
            ) < 0.0
        )
        {
            normal.x *= -1.0;
            normal.y *= -1.0;
        }

        normals[i] =
            normalize(normal);
    }

    return normals;
}

// ================================================================
// CUBIC BEZIER
// ================================================================

Point cubicBezier(
    const Point& P0,
    const Point& P1,
    const Point& P2,
    const Point& P3,
    double q)
{
    double oneMinusQ =
        1.0 - q;

    double b0 =
        oneMinusQ *
        oneMinusQ *
        oneMinusQ;

    double b1 =
        3.0 *
        oneMinusQ *
        oneMinusQ *
        q;

    double b2 =
        3.0 *
        oneMinusQ *
        q *
        q;

    double b3 =
        q * q * q;

    Point result;

    result.x =
          b0 * P0.x
        + b1 * P1.x
        + b2 * P2.x
        + b3 * P3.x;

    result.y =
          b0 * P0.y
        + b1 * P1.y
        + b2 * P2.y
        + b3 * P3.y;

    return result;
}

// ================================================================
// O-GRID V2 GENERATOR
// ================================================================

std::vector<std::vector<Point>>
generateOGridV2(
    const std::vector<Point>& surface,
    int radialPoints,
    double farfieldRadius,
    double chord,
    double beta,
    double wallControlFraction,
    double farfieldControlFraction)
{
    const double PI =
        std::acos(-1.0);

    int ni =
        static_cast<int>(
            surface.size()
        );

    std::vector<std::vector<Point>> mesh(
        ni,
        std::vector<Point>(
            radialPoints
        )
    );

    double xc =
        0.5 * chord;

    double yc =
        0.0;

    std::vector<Point> surfaceNormals =
        calculateSurfaceNormals(
            surface,
            xc,
            yc
        );

    for (int i = 0; i < ni; ++i)
    {
        double theta =
            2.0 *
            PI *
            static_cast<double>(i) /
            static_cast<double>(ni);

        Point outerPoint =
        {
            xc +
            farfieldRadius *
            std::cos(theta),

            yc +
            farfieldRadius *
            std::sin(theta)
        };

        Point outerNormal =
        {
            std::cos(theta),
            std::sin(theta)
        };

        Point surfacePoint =
            surface[i];

        double distance =
            magnitude(
                subtractPoints(
                    outerPoint,
                    surfacePoint
                )
            );

        Point P0 =
            surfacePoint;

        Point P1 =
            addPoints(
                surfacePoint,
                multiplyPoint(
                    surfaceNormals[i],
                    wallControlFraction *
                    distance
                )
            );

        Point P2 =
            subtractPoints(
                outerPoint,
                multiplyPoint(
                    outerNormal,
                    farfieldControlFraction *
                    distance
                )
            );

        Point P3 =
            outerPoint;

        for (
            int j = 0;
            j < radialPoints;
            ++j)
        {
            double eta =
                static_cast<double>(j) /
                static_cast<double>(
                    radialPoints - 1
                );

            double q =
                (
                    std::exp(
                        beta * eta
                    )
                    - 1.0
                )
                /
                (
                    std::exp(beta)
                    - 1.0
                );

            mesh[i][j] =
                cubicBezier(
                    P0,
                    P1,
                    P2,
                    P3,
                    q
                );
        }
    }

    return mesh;
}

// ================================================================
// LAPLACIAN MESH SMOOTHING
// ================================================================

void smoothGrid(
    std::vector<std::vector<Point>>& mesh,
    int iterations,
    double relaxation)
{
    int ni =
        static_cast<int>(
            mesh.size()
        );

    int nj =
        static_cast<int>(
            mesh[0].size()
        );

    for (
        int iteration = 0;
        iteration < iterations;
        ++iteration)
    {
        std::vector<std::vector<Point>>
            oldMesh = mesh;

        for (int i = 0; i < ni; ++i)
        {
            int iPrevious =
                (i - 1 + ni) % ni;

            int iNext =
                (i + 1) % ni;

            for (
                int j = 1;
                j < nj - 1;
                ++j)
            {
                Point average;

                average.x =
                    0.25 *
                    (
                        oldMesh[iPrevious][j].x +
                        oldMesh[iNext][j].x +
                        oldMesh[i][j - 1].x +
                        oldMesh[i][j + 1].x
                    );

                average.y =
                    0.25 *
                    (
                        oldMesh[iPrevious][j].y +
                        oldMesh[iNext][j].y +
                        oldMesh[i][j - 1].y +
                        oldMesh[i][j + 1].y
                    );

                mesh[i][j].x =
                    (1.0 - relaxation) *
                    oldMesh[i][j].x +
                    relaxation *
                    average.x;

                mesh[i][j].y =
                    (1.0 - relaxation) *
                    oldMesh[i][j].y +
                    relaxation *
                    average.y;
            }
        }
    }
}

// ================================================================
// CELL GEOMETRY
// ================================================================

double signedQuadrilateralArea(
    const Point& A,
    const Point& B,
    const Point& C,
    const Point& D)
{
    return 0.5 *
    (
          A.x * B.y - B.x * A.y
        + B.x * C.y - C.x * B.y
        + C.x * D.y - D.x * C.y
        + D.x * A.y - A.x * D.y
    );
}

Point calculateCellCenter(
    const Point& A,
    const Point& B,
    const Point& C,
    const Point& D)
{
    return
    {
        0.25 *
        (
            A.x + B.x +
            C.x + D.x
        ),

        0.25 *
        (
            A.y + B.y +
            C.y + D.y
        )
    };
}

FaceGeometry calculateFaceGeometry(
    const Point& P1,
    const Point& P2,
    const Point& cellCenter)
{
    FaceGeometry face;

    face.center =
    {
        0.5 * (P1.x + P2.x),
        0.5 * (P1.y + P2.y)
    };

    double dx =
        P2.x - P1.x;

    double dy =
        P2.y - P1.y;

    face.length =
        std::sqrt(
            dx * dx +
            dy * dy
        );

    face.S =
    {
        dy,
        -dx
    };

    Point centreToFace =
        subtractPoints(
            face.center,
            cellCenter
        );

    if (
        dotProduct(
            face.S,
            centreToFace
        ) < 0.0
    )
    {
        face.S.x *= -1.0;
        face.S.y *= -1.0;
    }

    return face;
}

// ================================================================
// NON-ORTHOGONALITY
// ================================================================

double nonOrthogonalityDegrees(
    const Point& faceVector,
    const Point& centreVector)
{
    const double PI =
        std::acos(-1.0);

    double denominator =
        magnitude(faceVector) *
        magnitude(centreVector);

    if (denominator < 1e-30)
    {
        return 90.0;
    }

    double cosine =
        std::abs(
            dotProduct(
                faceVector,
                centreVector
            )
        )
        /
        denominator;

    cosine =
        std::clamp(
            cosine,
            0.0,
            1.0
        );

    return
        std::acos(cosine) *
        180.0 /
        PI;
}

// ================================================================
// PROJECTED DISTANCE FOR FVM
// ================================================================

double projectedDistance(
    const Point& displacement,
    const Point& faceVector)
{
    Point normal =
        normalize(faceVector);

    double distance =
        std::abs(
            dotProduct(
                displacement,
                normal
            )
        );

    return std::max(
        distance,
        1e-12
    );
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    const double PI =
        std::acos(-1.0);

    // ============================================================
    // NACA GEOMETRY
    // ============================================================

    const double chord =
        1.0;

    const double thicknessRatio =
        0.12;

    const int N =
        100;

    std::vector<Point> upper;
    std::vector<Point> lower;

    for (
        int i = 0;
        i <= N;
        ++i)
    {
        double theta =
            PI *
            static_cast<double>(i) /
            static_cast<double>(N);

        double x =
            0.5 *
            chord *
            (
                1.0 -
                std::cos(theta)
            );

        double yt =
            nacaThickness(
                x,
                chord,
                thicknessRatio
            );

        upper.push_back(
            {x, yt}
        );

        lower.push_back(
            {x, -yt}
        );
    }

    // ============================================================
    // ORDERED SURFACE
    // ============================================================

    std::vector<Point> surface;

    for (
        int i = N;
        i >= 0;
        --i)
    {
        surface.push_back(
            upper[i]
        );
    }

    for (
        int i = 1;
        i < N;
        ++i)
    {
        surface.push_back(
            lower[i]
        );
    }

    // ============================================================
    // O-GRID V2
    // ============================================================

    const int radialPoints =
        80;

    const double farfieldRadius =
        10.0 * chord;

    const double beta =
        3.0;

    const double wallControlFraction =
        0.04;

    const double farfieldControlFraction =
        0.16;

    std::vector<std::vector<Point>>
        mesh =
            generateOGridV2(
                surface,
                radialPoints,
                farfieldRadius,
                chord,
                beta,
                wallControlFraction,
                farfieldControlFraction
            );

    smoothGrid(
        mesh,
        120,
        0.20
    );

    // ============================================================
    // EXPORT GRID
    // ============================================================

    std::ofstream meshFile(
        "ogrid_v2.csv"
    );

    meshFile
        << "i,j,x,y\n";

    meshFile
        << std::setprecision(12);

    for (
        std::size_t i = 0;
        i < mesh.size();
        ++i)
    {
        for (
            std::size_t j = 0;
            j < mesh[i].size();
            ++j)
        {
            meshFile
                << i << ","
                << j << ","
                << mesh[i][j].x << ","
                << mesh[i][j].y
                << "\n";
        }
    }

    meshFile.close();

    // ============================================================
    // BUILD CELLS
    // ============================================================

    int ni =
        static_cast<int>(
            mesh.size()
        );

    int njCells =
        radialPoints - 1;

    std::vector<std::vector<Cell>>
        cells(
            ni,
            std::vector<Cell>(
                njCells
            )
        );

    for (
        int i = 0;
        i < ni;
        ++i)
    {
        int iNext =
            (i + 1) % ni;

        for (
            int j = 0;
            j < njCells;
            ++j)
        {
            const Point& A =
                mesh[i][j];

            const Point& B =
                mesh[iNext][j];

            const Point& C =
                mesh[iNext][j + 1];

            const Point& D =
                mesh[i][j + 1];

            Cell cell;

            cell.i = i;
            cell.j = j;

            cell.center =
                calculateCellCenter(
                    A, B, C, D
                );

            cell.signedArea =
                signedQuadrilateralArea(
                    A, B, C, D
                );

            cell.area =
                std::abs(
                    cell.signedArea
                );

            cell.south =
                calculateFaceGeometry(
                    A, B,
                    cell.center
                );

            cell.east =
                calculateFaceGeometry(
                    B, C,
                    cell.center
                );

            cell.north =
                calculateFaceGeometry(
                    C, D,
                    cell.center
                );

            cell.west =
                calculateFaceGeometry(
                    D, A,
                    cell.center
                );

            double minLength =
                std::min(
                    {
                        cell.south.length,
                        cell.east.length,
                        cell.north.length,
                        cell.west.length
                    }
                );

            double maxLength =
                std::max(
                    {
                        cell.south.length,
                        cell.east.length,
                        cell.north.length,
                        cell.west.length
                    }
                );

            cell.aspectRatio =
                maxLength /
                minLength;

            Point closure =
            {
                cell.north.S.x +
                cell.south.S.x +
                cell.east.S.x +
                cell.west.S.x,

                cell.north.S.y +
                cell.south.S.y +
                cell.east.S.y +
                cell.west.S.y
            };

            cell.closureError =
                magnitude(
                    closure
                );

            cell.maxNonOrthogonality =
                0.0;

            // Initial scalar estimate
            cell.phi =
                1.0 -
                (
                    static_cast<double>(j)
                    + 0.5
                )
                /
                static_cast<double>(
                    njCells
                );

            cell.aE =
                0.0;

            cell.aW =
                0.0;

            cell.aN =
                0.0;

            cell.aS =
                0.0;

            cell.aP =
                0.0;

            cell.b =
                0.0;

            cells[i][j] =
                cell;
        }
    }

    // ============================================================
    // CALCULATE QUALITY + LAPLACE COEFFICIENTS
    // ============================================================

    const double phiWall =
        1.0;

    const double phiFarfield =
        0.0;

    double maximumNonOrthogonality =
        0.0;

    for (
        int i = 0;
        i < ni;
        ++i)
    {
        int iNext =
            (i + 1) % ni;

        int iPrevious =
            (i - 1 + ni) % ni;

        for (
            int j = 0;
            j < njCells;
            ++j)
        {
            Cell& P =
                cells[i][j];

            // ----------------------------------------------------
            // EAST
            // ----------------------------------------------------

            Point dE =
                subtractPoints(
                    cells[iNext][j].center,
                    P.center
                );

            double distE =
                projectedDistance(
                    dE,
                    P.east.S
                );

            double gE =
                P.east.length /
                distE;

            P.aE =
                gE;

            // ----------------------------------------------------
            // WEST
            // ----------------------------------------------------

            Point dW =
                subtractPoints(
                    cells[iPrevious][j].center,
                    P.center
                );

            double distW =
                projectedDistance(
                    dW,
                    P.west.S
                );

            double gW =
                P.west.length /
                distW;

            P.aW =
                gW;

            // ----------------------------------------------------
            // NORTH
            // ----------------------------------------------------

            double gN = 0.0;

            if (
                j < njCells - 1
            )
            {
                Point dN =
                    subtractPoints(
                        cells[i][j + 1].center,
                        P.center
                    );

                double distN =
                    projectedDistance(
                        dN,
                        P.north.S
                    );

                gN =
                    P.north.length /
                    distN;

                P.aN =
                    gN;
            }
            else
            {
                Point dN =
                    subtractPoints(
                        P.north.center,
                        P.center
                    );

                double distN =
                    projectedDistance(
                        dN,
                        P.north.S
                    );

                gN =
                    P.north.length /
                    distN;

                P.aN =
                    0.0;

                P.b +=
                    gN *
                    phiFarfield;
            }

            // ----------------------------------------------------
            // SOUTH
            // ----------------------------------------------------

            double gS = 0.0;

            if (
                j > 0
            )
            {
                Point dS =
                    subtractPoints(
                        cells[i][j - 1].center,
                        P.center
                    );

                double distS =
                    projectedDistance(
                        dS,
                        P.south.S
                    );

                gS =
                    P.south.length /
                    distS;

                P.aS =
                    gS;
            }
            else
            {
                Point dS =
                    subtractPoints(
                        P.south.center,
                        P.center
                    );

                double distS =
                    projectedDistance(
                        dS,
                        P.south.S
                    );

                gS =
                    P.south.length /
                    distS;

                P.aS =
                    0.0;

                P.b +=
                    gS *
                    phiWall;
            }

            // ----------------------------------------------------
            // CENTRAL COEFFICIENT
            // ----------------------------------------------------

            P.aP =
                gE +
                gW +
                gN +
                gS;

            // ----------------------------------------------------
            // NON-ORTHOGONALITY
            // ----------------------------------------------------

            double angleE =
                nonOrthogonalityDegrees(
                    P.east.S,
                    dE
                );

            double angleW =
                nonOrthogonalityDegrees(
                    P.west.S,
                    dW
                );

            double angleN;

            if (
                j < njCells - 1
            )
            {
                Point dN =
                    subtractPoints(
                        cells[i][j + 1].center,
                        P.center
                    );

                angleN =
                    nonOrthogonalityDegrees(
                        P.north.S,
                        dN
                    );
            }
            else
            {
                Point dN =
                    subtractPoints(
                        P.north.center,
                        P.center
                    );

                angleN =
                    nonOrthogonalityDegrees(
                        P.north.S,
                        dN
                    );
            }

            double angleS;

            if (
                j > 0
            )
            {
                Point dS =
                    subtractPoints(
                        cells[i][j - 1].center,
                        P.center
                    );

                angleS =
                    nonOrthogonalityDegrees(
                        P.south.S,
                        dS
                    );
            }
            else
            {
                Point dS =
                    subtractPoints(
                        P.south.center,
                        P.center
                    );

                angleS =
                    nonOrthogonalityDegrees(
                        P.south.S,
                        dS
                    );
            }

            P.maxNonOrthogonality =
                std::max(
                    {
                        angleE,
                        angleW,
                        angleN,
                        angleS
                    }
                );

            maximumNonOrthogonality =
                std::max(
                    maximumNonOrthogonality,
                    P.maxNonOrthogonality
                );
        }
    }

    // ============================================================
    // SOLVE LAPLACE EQUATION
    //
    // Gauss-Seidel + SOR
    // ============================================================

    const int maxIterations =
        100000;

    const double tolerance =
        1e-10;

    const double sorOmega =
        1.4;

    int convergedIteration =
        maxIterations;

    double finalMaximumChange =
        0.0;

    std::cout
        << "\nSolving Laplace equation...\n";

    for (
        int iteration = 1;
        iteration <= maxIterations;
        ++iteration)
    {
        double maximumChange =
            0.0;

        for (
            int i = 0;
            i < ni;
            ++i)
        {
            int iNext =
                (i + 1) % ni;

            int iPrevious =
                (i - 1 + ni) % ni;

            for (
                int j = 0;
                j < njCells;
                ++j)
            {
                Cell& P =
                    cells[i][j];

                double rhs =
                    P.b;

                rhs +=
                    P.aE *
                    cells[iNext][j].phi;

                rhs +=
                    P.aW *
                    cells[iPrevious][j].phi;

                if (
                    j < njCells - 1
                )
                {
                    rhs +=
                        P.aN *
                        cells[i][j + 1].phi;
                }

                if (
                    j > 0
                )
                {
                    rhs +=
                        P.aS *
                        cells[i][j - 1].phi;
                }

                double phiGaussSeidel =
                    rhs /
                    P.aP;

                double oldPhi =
                    P.phi;

                // Successive over-relaxation
                P.phi =
                    oldPhi +
                    sorOmega *
                    (
                        phiGaussSeidel -
                        oldPhi
                    );

                maximumChange =
                    std::max(
                        maximumChange,
                        std::abs(
                            P.phi -
                            oldPhi
                        )
                    );
            }
        }

        if (
            iteration % 500 == 0
        )
        {
            std::cout
                << "Iteration "
                << iteration
                << "   max change = "
                << maximumChange
                << "\n";
        }

        if (
            maximumChange <
            tolerance
        )
        {
            convergedIteration =
                iteration;

            finalMaximumChange =
                maximumChange;

            break;
        }

        finalMaximumChange =
            maximumChange;
    }

    // ============================================================
    // CONSERVATION CHECK
    // ============================================================

    double wallFlux =
        0.0;

    double farfieldFlux =
        0.0;

    for (
        int i = 0;
        i < ni;
        ++i)
    {
        // --------------------------------------------------------
        // Wall
        // --------------------------------------------------------

        const Cell& wallCell =
            cells[i][0];

        Point dWall =
            subtractPoints(
                wallCell.south.center,
                wallCell.center
            );

        double wallDistance =
            projectedDistance(
                dWall,
                wallCell.south.S
            );

        double wallConductance =
            wallCell.south.length /
            wallDistance;

        wallFlux +=
            wallConductance *
            (
                phiWall -
                wallCell.phi
            );

        // --------------------------------------------------------
        // Far field
        // --------------------------------------------------------

        const Cell& outerCell =
            cells[i][njCells - 1];

        Point dOuter =
            subtractPoints(
                outerCell.north.center,
                outerCell.center
            );

        double outerDistance =
            projectedDistance(
                dOuter,
                outerCell.north.S
            );

        double outerConductance =
            outerCell.north.length /
            outerDistance;

        farfieldFlux +=
            outerConductance *
            (
                phiFarfield -
                outerCell.phi
            );
    }

    double totalFlux =
        wallFlux +
        farfieldFlux;

    double referenceFlux =
        std::max(
            std::abs(wallFlux),
            std::abs(farfieldFlux)
        );

    double relativeFluxImbalance =
        std::abs(totalFlux) /
        std::max(
            referenceFlux,
            1e-30
        );

    // ============================================================
    // EXPORT LAPLACE SOLUTION
    // ============================================================

    std::ofstream solutionFile(
        "laplace_solution.csv"
    );

    solutionFile
        << "i,j,"
        << "x,y,"
        << "phi,"
        << "area,"
        << "aspect_ratio,"
        << "nonorthogonality_deg\n";

    solutionFile
        << std::setprecision(14);

    for (
        int i = 0;
        i < ni;
        ++i)
    {
        for (
            int j = 0;
            j < njCells;
            ++j)
        {
            const Cell& P =
                cells[i][j];

            solutionFile
                << i << ","
                << j << ","
                << P.center.x << ","
                << P.center.y << ","
                << P.phi << ","
                << P.area << ","
                << P.aspectRatio << ","
                << P.maxNonOrthogonality
                << "\n";
        }
    }

    solutionFile.close();

    // ============================================================
    // FINAL REPORT
    // ============================================================

    std::cout
        << "\n========================================\n";

    std::cout
        << "FINITE-VOLUME LAPLACE SOLUTION\n";

    std::cout
        << "========================================\n";

    std::cout
        << "Cells: "
        << ni * njCells
        << "\n";

    std::cout
        << "Maximum mesh non-orthogonality: "
        << maximumNonOrthogonality
        << " degrees\n\n";

    std::cout
        << "Converged iteration: "
        << convergedIteration
        << "\n";

    std::cout
        << "Final maximum phi change: "
        << finalMaximumChange
        << "\n\n";

    std::cout
        << "Wall flux: "
        << wallFlux
        << "\n";

    std::cout
        << "Far-field flux: "
        << farfieldFlux
        << "\n";

    std::cout
        << "Net flux: "
        << totalFlux
        << "\n";

    std::cout
        << "Relative flux imbalance: "
        << relativeFluxImbalance
        << "\n\n";

    std::cout
        << "Generated:\n"
        << "  ogrid_v2.csv\n"
        << "  laplace_solution.csv\n";

    std::cout
        << "========================================\n";

    return 0;
}