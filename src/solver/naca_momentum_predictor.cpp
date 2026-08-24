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

using std::vector;
using std::string;

// ================================================================
// 2D VECTOR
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

Vec2 operator-(const Vec2& a)
{
    return {-a.x, -a.y};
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
// NODE
// ================================================================

struct Node
{
    double x = 0.0;
    double y = 0.0;
};

// ================================================================
// BOUNDARY TYPE
// ================================================================

enum class BoundaryType
{
    INTERIOR,
    WALL,
    FARFIELD
};

// ================================================================
// GLOBAL FACE
//
// S points outward from OWNER.
// ================================================================

struct Face
{
    int id = -1;

    int owner = -1;
    int neighbour = -1;

    Vec2 centre;
    Vec2 S;

    double length = 0.0;

    BoundaryType type =
        BoundaryType::INTERIOR;
};

// ================================================================
// CELL
// ================================================================

struct Cell
{
    int id = -1;
    int i = 0;
    int j = 0;

    Vec2 centre;

    double area = 0.0;

    // Flow variables
    double u = 0.0;
    double v = 0.0;
    double p = 0.0;

    // Momentum coefficients.
    // These will become useful in SIMPLE.
    double aPu = 0.0;
    double aPv = 0.0;

    vector<int> faceIDs;
};

// ================================================================
// POLYGON AREA AND CENTROID
// ================================================================

void polygonAreaAndCentroid(
    const vector<Vec2>& vertices,
    double& area,
    Vec2& centre)
{
    double twiceSignedArea = 0.0;

    double Cx = 0.0;
    double Cy = 0.0;

    int n =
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

        twiceSignedArea += c;

        Cx +=
            (A.x + B.x) * c;

        Cy +=
            (A.y + B.y) * c;
    }

    if (
        std::abs(twiceSignedArea)
        < 1e-20
    )
    {
        throw std::runtime_error(
            "Degenerate cell."
        );
    }

    centre.x =
        Cx /
        (3.0 * twiceSignedArea);

    centre.y =
        Cy /
        (3.0 * twiceSignedArea);

    area =
        0.5 *
        std::abs(
            twiceSignedArea
        );
}

// ================================================================
// CREATE FACE
// ================================================================

Face makeFace(
    int id,
    int owner,
    int neighbour,
    const Vec2& A,
    const Vec2& B,
    const Vec2& ownerCentre,
    BoundaryType type)
{
    Face face;

    face.id = id;

    face.owner = owner;
    face.neighbour = neighbour;

    face.type = type;

    face.centre =
    {
        0.5 * (A.x + B.x),
        0.5 * (A.y + B.y)
    };

    Vec2 edge =
        B - A;

    Vec2 S =
    {
        edge.y,
        -edge.x
    };

    Vec2 ownerToFace =
        face.centre -
        ownerCentre;

    if (
        dot(
            S,
            ownerToFace
        ) < 0.0
    )
    {
        S.x *= -1.0;
        S.y *= -1.0;
    }

    face.S =
        S;

    face.length =
        magnitude(S);

    return face;
}

// ================================================================
// READ O-GRID
// ================================================================

vector<vector<Node>> readGrid(
    const string& filename,
    int& Ni,
    int& Nj)
{
    std::ifstream file(filename);

    if (!file)
    {
        throw std::runtime_error(
            "Could not open " + filename
        );
    }

    struct Record
    {
        int i;
        int j;

        double x;
        double y;
    };

    vector<Record> records;

    string line;

    // Skip CSV header
    std::getline(file, line);

    int maxI = -1;
    int maxJ = -1;

    while (std::getline(file, line))
    {
        if (line.empty())
            continue;

        std::stringstream ss(line);

        string token;

        vector<string> values;

        while (
            std::getline(
                ss,
                token,
                ','
            )
        )
        {
            values.push_back(token);
        }

        if (values.size() < 4)
            continue;

        Record r;

        r.i =
            std::stoi(values[0]);

        r.j =
            std::stoi(values[1]);

        r.x =
            std::stod(values[2]);

        r.y =
            std::stod(values[3]);

        records.push_back(r);

        maxI =
            std::max(maxI, r.i);

        maxJ =
            std::max(maxJ, r.j);
    }

    Ni = maxI + 1;
    Nj = maxJ + 1;

    vector<vector<Node>> grid(
        Ni,
        vector<Node>(Nj)
    );

    vector<vector<bool>> found(
        Ni,
        vector<bool>(
            Nj,
            false
        )
    );

    for (const auto& r : records)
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
                    "Missing grid node."
                );
            }
        }
    }

    return grid;
}

// ================================================================
// CELL INDEX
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
// MESH CONTAINER
// ================================================================

struct Mesh
{
    int Ni = 0;
    int Nj = 0;

    int Nc = 0;
    int Nr = 0;

    vector<Cell> cells;
    vector<Face> faces;
};

// ================================================================
// BUILD NACA MESH
// ================================================================

Mesh buildMesh(
    const string& meshFile,
    double Uinf,
    double Vinf,
    double pInf)
{
    Mesh mesh;

    auto grid =
        readGrid(
            meshFile,
            mesh.Ni,
            mesh.Nj
        );

    mesh.Nc =
        mesh.Ni;

    mesh.Nr =
        mesh.Nj - 1;

    int totalCells =
        mesh.Nc *
        mesh.Nr;

    mesh.cells.resize(
        totalCells
    );

    // ------------------------------------------------------------
    // CELLS
    // ------------------------------------------------------------

    for (int i = 0; i < mesh.Nc; ++i)
    {
        int iNext =
            (i + 1) %
            mesh.Nc;

        for (int j = 0; j < mesh.Nr; ++j)
        {
            int id =
                cellID(
                    i,
                    j,
                    mesh.Nr
                );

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

            vector<Vec2> vertices =
            {
                A,
                B,
                C,
                D
            };

            Cell& cell =
                mesh.cells[id];

            cell.id = id;
            cell.i = i;
            cell.j = j;

            polygonAreaAndCentroid(
                vertices,
                cell.area,
                cell.centre
            );

            // Initial condition = freestream
            cell.u = Uinf;
            cell.v = Vinf;
            cell.p = pInf;
        }
    }

    // ------------------------------------------------------------
    // CIRCUMFERENTIAL INTERIOR FACES
    // ------------------------------------------------------------

    for (int i = 0; i < mesh.Nc; ++i)
    {
        int iNext =
            (i + 1) %
            mesh.Nc;

        for (int j = 0; j < mesh.Nr; ++j)
        {
            int owner =
                cellID(
                    i,
                    j,
                    mesh.Nr
                );

            int neighbour =
                cellID(
                    iNext,
                    j,
                    mesh.Nr
                );

            Vec2 A =
            {
                grid[iNext][j].x,
                grid[iNext][j].y
            };

            Vec2 B =
            {
                grid[iNext][j + 1].x,
                grid[iNext][j + 1].y
            };

            int faceID =
                static_cast<int>(
                    mesh.faces.size()
                );

            Face face =
                makeFace(
                    faceID,
                    owner,
                    neighbour,
                    A,
                    B,
                    mesh.cells[owner].centre,
                    BoundaryType::INTERIOR
                );

            mesh.faces.push_back(face);

            mesh.cells[owner].faceIDs.push_back(
                faceID
            );

            mesh.cells[neighbour].faceIDs.push_back(
                faceID
            );
        }
    }

    // ------------------------------------------------------------
    // RADIAL INTERIOR FACES
    // ------------------------------------------------------------

    for (int i = 0; i < mesh.Nc; ++i)
    {
        int iNext =
            (i + 1) %
            mesh.Nc;

        for (
            int j = 0;
            j < mesh.Nr - 1;
            ++j)
        {
            int owner =
                cellID(
                    i,
                    j,
                    mesh.Nr
                );

            int neighbour =
                cellID(
                    i,
                    j + 1,
                    mesh.Nr
                );

            Vec2 A =
            {
                grid[i][j + 1].x,
                grid[i][j + 1].y
            };

            Vec2 B =
            {
                grid[iNext][j + 1].x,
                grid[iNext][j + 1].y
            };

            int faceID =
                static_cast<int>(
                    mesh.faces.size()
                );

            Face face =
                makeFace(
                    faceID,
                    owner,
                    neighbour,
                    A,
                    B,
                    mesh.cells[owner].centre,
                    BoundaryType::INTERIOR
                );

            mesh.faces.push_back(face);

            mesh.cells[owner].faceIDs.push_back(
                faceID
            );

            mesh.cells[neighbour].faceIDs.push_back(
                faceID
            );
        }
    }

    // ------------------------------------------------------------
    // AIRFOIL WALL
    // ------------------------------------------------------------

    for (int i = 0; i < mesh.Nc; ++i)
    {
        int iNext =
            (i + 1) %
            mesh.Nc;

        int owner =
            cellID(
                i,
                0,
                mesh.Nr
            );

        Vec2 A =
        {
            grid[i][0].x,
            grid[i][0].y
        };

        Vec2 B =
        {
            grid[iNext][0].x,
            grid[iNext][0].y
        };

        int faceID =
            static_cast<int>(
                mesh.faces.size()
            );

        Face face =
            makeFace(
                faceID,
                owner,
                -1,
                A,
                B,
                mesh.cells[owner].centre,
                BoundaryType::WALL
            );

        mesh.faces.push_back(face);

        mesh.cells[owner].faceIDs.push_back(
            faceID
        );
    }

    // ------------------------------------------------------------
    // FARFIELD
    // ------------------------------------------------------------

    for (int i = 0; i < mesh.Nc; ++i)
    {
        int iNext =
            (i + 1) %
            mesh.Nc;

        int owner =
            cellID(
                i,
                mesh.Nr - 1,
                mesh.Nr
            );

        Vec2 A =
        {
            grid[i][mesh.Nj - 1].x,
            grid[i][mesh.Nj - 1].y
        };

        Vec2 B =
        {
            grid[iNext][mesh.Nj - 1].x,
            grid[iNext][mesh.Nj - 1].y
        };

        int faceID =
            static_cast<int>(
                mesh.faces.size()
            );

        Face face =
            makeFace(
                faceID,
                owner,
                -1,
                A,
                B,
                mesh.cells[owner].centre,
                BoundaryType::FARFIELD
            );

        mesh.faces.push_back(face);

        mesh.cells[owner].faceIDs.push_back(
            faceID
        );
    }

    return mesh;
}

// ================================================================
// LOCAL OUTWARD AREA VECTOR
//
// The stored face vector points outward from OWNER.
// If P is the neighbour, reverse it.
// ================================================================

Vec2 localAreaVector(
    const Face& face,
    int cellID)
{
    if (face.owner == cellID)
    {
        return face.S;
    }

    if (face.neighbour == cellID)
    {
        return -face.S;
    }

    throw std::runtime_error(
        "Cell is not connected to requested face."
    );
}

// ================================================================
// GET OTHER CELL ACROSS AN INTERIOR FACE
// ================================================================

int otherCell(
    const Face& face,
    int cellID)
{
    if (face.owner == cellID)
        return face.neighbour;

    if (face.neighbour == cellID)
        return face.owner;

    return -1;
}

// ================================================================
// DIFFUSION CONDUCTANCE
//
// Interior:
//
// D = mu |S|^2 / (d_PN . S)
//
// Boundary:
//
// d = vector from cell centre to face centre
// ================================================================

double diffusionConductance(
    const Mesh& mesh,
    const Face& face,
    int cellID,
    double mu)
{
    const Cell& P =
        mesh.cells[cellID];

    Vec2 S =
        localAreaVector(
            face,
            cellID
        );

    Vec2 d;

    if (
        face.type ==
        BoundaryType::INTERIOR
    )
    {
        int neighbourID =
            otherCell(
                face,
                cellID
            );

        d =
            mesh.cells[neighbourID].centre
            -
            P.centre;
    }
    else
    {
        d =
            face.centre
            -
            P.centre;
    }

    double denominator =
        dot(
            d,
            S
        );

    if (denominator <= 1e-16)
    {
        throw std::runtime_error(
            "Non-positive projected face distance."
        );
    }

    return
        mu *
        dot(S, S)
        /
        denominator;
}

// ================================================================
// COMPUTE FACE MASS FLUXES
//
// Stored orientation = outward from owner.
// ================================================================

vector<double> computeFaceMassFluxes(
    const Mesh& mesh,
    double rho,
    double Uinf,
    double Vinf)
{
    vector<double> flux(
        mesh.faces.size(),
        0.0
    );

    for (const Face& face : mesh.faces)
    {
        Vec2 faceVelocity;

        if (
            face.type ==
            BoundaryType::INTERIOR
        )
        {
            const Cell& P =
                mesh.cells[face.owner];

            const Cell& N =
                mesh.cells[face.neighbour];

            faceVelocity =
            {
                0.5 * (P.u + N.u),
                0.5 * (P.v + N.v)
            };
        }

        else if (
            face.type ==
            BoundaryType::WALL
        )
        {
            // No penetration at stationary wall.
            faceVelocity =
            {
                0.0,
                0.0
            };
        }

        else
        {
            // Fixed farfield velocity.
            faceVelocity =
            {
                Uinf,
                Vinf
            };
        }

        flux[face.id] =
            rho *
            dot(
                faceVelocity,
                face.S
            );
    }

    return flux;
}

// ================================================================
// GREEN-GAUSS PRESSURE GRADIENT
// ================================================================

Vec2 pressureGradient(
    const Mesh& mesh,
    int cellID,
    double pFarfield)
{
    const Cell& P =
        mesh.cells[cellID];

    Vec2 sum =
    {
        0.0,
        0.0
    };

    for (int faceID : P.faceIDs)
    {
        const Face& face =
            mesh.faces[faceID];

        Vec2 S =
            localAreaVector(
                face,
                cellID
            );

        double pf = P.p;

        if (
            face.type ==
            BoundaryType::INTERIOR
        )
        {
            int neighbourID =
                otherCell(
                    face,
                    cellID
                );

            pf =
                0.5 *
                (
                    P.p +
                    mesh.cells[neighbourID].p
                );
        }

        else if (
            face.type ==
            BoundaryType::WALL
        )
        {
            // Zero normal pressure gradient for now.
            pf =
                P.p;
        }

        else
        {
            pf =
                pFarfield;
        }

        sum.x +=
            pf * S.x;

        sum.y +=
            pf * S.y;
    }

    return
        sum /
        P.area;
}

// ================================================================
// ONE MOMENTUM SWEEP
//
// solveU = true  -> x-momentum
// solveU = false -> y-momentum
// ================================================================

double momentumSweep(
    Mesh& mesh,
    const vector<double>& massFlux,
    double mu,
    double Uinf,
    double Vinf,
    double pFarfield,
    double alphaMomentum,
    bool solveU)
{
    double maximumChange =
        0.0;

    for (Cell& P : mesh.cells)
    {
        double aP0 =
            0.0;

        double neighbourSource =
            0.0;

        Vec2 gradP =
            pressureGradient(
                mesh,
                P.id,
                pFarfield
            );

        // --------------------------------------------------------
        // Pressure force
        //
        // -grad(p) * cell volume
        // --------------------------------------------------------

        double source =
            solveU
            ? -gradP.x * P.area
            : -gradP.y * P.area;

        // --------------------------------------------------------
        // LOOP OVER FOUR FACES
        // --------------------------------------------------------

        for (int faceID : P.faceIDs)
        {
            const Face& face =
                mesh.faces[faceID];

            // Local outward flux from P.
            double F =
                (
                    face.owner == P.id
                )
                ? massFlux[faceID]
                : -massFlux[faceID];

            double D =
                diffusionConductance(
                    mesh,
                    face,
                    P.id,
                    mu
                );

            // ====================================================
            // INTERIOR FACE
            // ====================================================

            if (
                face.type ==
                BoundaryType::INTERIOR
            )
            {
                int neighbourID =
                    otherCell(
                        face,
                        P.id
                    );

                const Cell& N =
                    mesh.cells[neighbourID];

                double neighbourValue =
                    solveU
                    ? N.u
                    : N.v;

                // First-order upwind:
                //
                // aN = D + max(-F,0)
                double aN =
                    D +
                    std::max(
                        -F,
                        0.0
                    );

                // Direct contribution to central coefficient:
                //
                // D + max(F,0)
                aP0 +=
                    D +
                    std::max(
                        F,
                        0.0
                    );

                neighbourSource +=
                    aN *
                    neighbourValue;
            }

            // ====================================================
            // WALL
            // ====================================================

            else if (
                face.type ==
                BoundaryType::WALL
            )
            {
                // Stationary no-slip wall:
                //
                // u_wall = 0
                // v_wall = 0

                const double boundaryValue =
                    0.0;

                // F = 0 because wall is impermeable.
                aP0 +=
                    D;

                source +=
                    D *
                    boundaryValue;
            }

            // ====================================================
            // FARFIELD
            // ====================================================

            else
            {
                double boundaryValue =
                    solveU
                    ? Uinf
                    : Vinf;

                // Upwind boundary treatment.
                //
                // If F > 0:
                // fluid leaves the domain, use P for convection.
                //
                // If F < 0:
                // fluid enters, use farfield value.

                aP0 +=
                    D +
                    std::max(
                        F,
                        0.0
                    );

                source +=
                    (
                        D +
                        std::max(
                            -F,
                            0.0
                        )
                    )
                    *
                    boundaryValue;
            }
        }

        if (aP0 <= 1e-20)
        {
            throw std::runtime_error(
                "Non-positive momentum diagonal."
            );
        }

        // --------------------------------------------------------
        // MOMENTUM UNDER-RELAXATION
        // --------------------------------------------------------

        double oldValue =
            solveU
            ? P.u
            : P.v;

        double aP =
            aP0 /
            alphaMomentum;

        double relaxationSource =
            (
                1.0 -
                alphaMomentum
            )
            /
            alphaMomentum
            *
            aP0 *
            oldValue;

        double rhs =
            neighbourSource
            +
            source
            +
            relaxationSource;

        double newValue =
            rhs /
            aP;

        if (solveU)
        {
            P.u =
                newValue;

            P.aPu =
                aP;
        }
        else
        {
            P.v =
                newValue;

            P.aPv =
                aP;
        }

        maximumChange =
            std::max(
                maximumChange,
                std::abs(
                    newValue -
                    oldValue
                )
            );
    }

    return maximumChange;
}

// ================================================================
// MASS RESIDUAL
// ================================================================

void calculateMassResidual(
    const Mesh& mesh,
    const vector<double>& massFlux,
    double& maximumResidual,
    double& totalAbsoluteResidual,
    vector<double>& cellResidual)
{
    cellResidual.assign(
        mesh.cells.size(),
        0.0
    );

    for (const Face& face : mesh.faces)
    {
        double F =
            massFlux[face.id];

        cellResidual[face.owner] +=
            F;

        if (
            face.neighbour >= 0
        )
        {
            cellResidual[face.neighbour] -=
                F;
        }
    }

    maximumResidual =
        0.0;

    totalAbsoluteResidual =
        0.0;

    for (double r : cellResidual)
    {
        maximumResidual =
            std::max(
                maximumResidual,
                std::abs(r)
            );

        totalAbsoluteResidual +=
            std::abs(r);
    }
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    try
    {
        // ========================================================
        // PARAMETERS
        // ========================================================

        const string meshFile =
            "ogrid_v2.csv";

        const double rho =
            1.0;

        const double chord =
            1.0;

        const double freestreamSpeed =
            1.0;

        const double alphaDegrees =
            10.0;

        const double pi =
            std::acos(-1.0);

        const double alpha =
            alphaDegrees *
            pi /
            180.0;

        const double Uinf =
            freestreamSpeed *
            std::cos(alpha);

        const double Vinf =
            freestreamSpeed *
            std::sin(alpha);

        const double ReynoldsNumber =
            100.0;

        const double mu =
            rho *
            freestreamSpeed *
            chord /
            ReynoldsNumber;

        const double pFarfield =
            0.0;

        // Momentum under-relaxation
        const double alphaMomentum =
            0.7;

        // Several Gauss-Seidel sweeps with frozen
        // convection fluxes per nonlinear iteration.
        const int innerSweeps =
            3;

        const int maxOuterIterations =
            3000;

        const double momentumTolerance =
            1e-9;

        // ========================================================
        // BUILD MESH + INITIAL FIELD
        // ========================================================

        Mesh mesh =
            buildMesh(
                meshFile,
                Uinf,
                Vinf,
                pFarfield
            );

        std::cout
            << "\nRunning NACA momentum predictor...\n\n";

        // ========================================================
        // NONLINEAR MOMENTUM ITERATIONS
        // ========================================================

        int convergedIteration =
            maxOuterIterations;

        double finalChange =
            0.0;

        for (
            int iteration = 1;
            iteration <= maxOuterIterations;
            ++iteration)
        {
            // Freeze convective mass flux during the
            // inner momentum sweeps.
            vector<double> massFlux =
                computeFaceMassFluxes(
                    mesh,
                    rho,
                    Uinf,
                    Vinf
                );

            double maximumChange =
                0.0;

            for (
                int sweep = 0;
                sweep < innerSweeps;
                ++sweep)
            {
                double changeU =
                    momentumSweep(
                        mesh,
                        massFlux,
                        mu,
                        Uinf,
                        Vinf,
                        pFarfield,
                        alphaMomentum,
                        true
                    );

                double changeV =
                    momentumSweep(
                        mesh,
                        massFlux,
                        mu,
                        Uinf,
                        Vinf,
                        pFarfield,
                        alphaMomentum,
                        false
                    );

                maximumChange =
                    std::max(
                        maximumChange,
                        std::max(
                            changeU,
                            changeV
                        )
                    );
            }

            finalChange =
                maximumChange;

            if (
                iteration == 1 ||
                iteration % 50 == 0
            )
            {
                std::cout
                    << "Iteration "
                    << iteration
                    << "   max velocity change = "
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

        // ========================================================
        // FINAL FACE FLUXES
        // ========================================================

        vector<double> finalMassFlux =
            computeFaceMassFluxes(
                mesh,
                rho,
                Uinf,
                Vinf
            );

        // ========================================================
        // CONTINUITY CHECK
        //
        // This SHOULD NOT yet be zero.
        // ========================================================

        double maximumMassResidual =
            0.0;

        double totalMassResidual =
            0.0;

        vector<double> cellMassResidual;

        calculateMassResidual(
            mesh,
            finalMassFlux,
            maximumMassResidual,
            totalMassResidual,
            cellMassResidual
        );

        // ========================================================
        // VELOCITY RANGES
        // ========================================================

        double minimumU =
            std::numeric_limits<double>::max();

        double maximumU =
            -std::numeric_limits<double>::max();

        double minimumV =
            std::numeric_limits<double>::max();

        double maximumV =
            -std::numeric_limits<double>::max();

        double minimumSpeed =
            std::numeric_limits<double>::max();

        double maximumSpeed =
            -std::numeric_limits<double>::max();

        for (const Cell& cell : mesh.cells)
        {
            minimumU =
                std::min(
                    minimumU,
                    cell.u
                );

            maximumU =
                std::max(
                    maximumU,
                    cell.u
                );

            minimumV =
                std::min(
                    minimumV,
                    cell.v
                );

            maximumV =
                std::max(
                    maximumV,
                    cell.v
                );

            double speed =
                std::sqrt(
                    cell.u * cell.u +
                    cell.v * cell.v
                );

            minimumSpeed =
                std::min(
                    minimumSpeed,
                    speed
                );

            maximumSpeed =
                std::max(
                    maximumSpeed,
                    speed
                );
        }

        // ========================================================
        // EXPORT CELL SOLUTION
        // ========================================================

        std::ofstream solutionFile(
            "naca_momentum_predictor.csv"
        );

        solutionFile
            << "cell_id,"
            << "i,"
            << "j,"
            << "x,"
            << "y,"
            << "area,"
            << "u_star,"
            << "v_star,"
            << "p,"
            << "speed,"
            << "aP_u,"
            << "aP_v,"
            << "mass_residual\n";

        solutionFile
            << std::setprecision(15);

        for (const Cell& cell : mesh.cells)
        {
            double speed =
                std::sqrt(
                    cell.u * cell.u +
                    cell.v * cell.v
                );

            solutionFile
                << cell.id << ","
                << cell.i << ","
                << cell.j << ","
                << cell.centre.x << ","
                << cell.centre.y << ","
                << cell.area << ","
                << cell.u << ","
                << cell.v << ","
                << cell.p << ","
                << speed << ","
                << cell.aPu << ","
                << cell.aPv << ","
                << cellMassResidual[cell.id]
                << "\n";
        }

        solutionFile.close();

        // ========================================================
        // EXPORT FACE FLUXES
        // ========================================================

        std::ofstream faceFile(
            "naca_predictor_face_fluxes.csv"
        );

        faceFile
            << "face_id,"
            << "owner,"
            << "neighbour,"
            << "x,"
            << "y,"
            << "Sx,"
            << "Sy,"
            << "mass_flux\n";

        faceFile
            << std::setprecision(15);

        for (const Face& face : mesh.faces)
        {
            faceFile
                << face.id << ","
                << face.owner << ","
                << face.neighbour << ","
                << face.centre.x << ","
                << face.centre.y << ","
                << face.S.x << ","
                << face.S.y << ","
                << finalMassFlux[face.id]
                << "\n";
        }

        faceFile.close();

        // ========================================================
        // REPORT
        // ========================================================

        std::cout
            << "\n============================================\n";

        std::cout
            << "NACA 0012 FLOW SOLVER\n";

        std::cout
            << "STAGE 3: MOMENTUM PREDICTOR\n";

        std::cout
            << "============================================\n\n";

        std::cout
            << "Cells: "
            << mesh.cells.size()
            << "\n";

        std::cout
            << "Faces: "
            << mesh.faces.size()
            << "\n\n";

        std::cout
            << "Reynolds number: "
            << ReynoldsNumber
            << "\n";

        std::cout
            << "Angle of attack: "
            << alphaDegrees
            << " degrees\n";

        std::cout
            << "mu: "
            << mu
            << "\n\n";

        std::cout
            << "Momentum converged iteration: "
            << convergedIteration
            << "\n";

        std::cout
            << "Final maximum velocity change: "
            << finalChange
            << "\n\n";

        std::cout
            << "u* range: "
            << minimumU
            << " to "
            << maximumU
            << "\n";

        std::cout
            << "v* range: "
            << minimumV
            << " to "
            << maximumV
            << "\n";

        std::cout
            << "Speed range: "
            << minimumSpeed
            << " to "
            << maximumSpeed
            << "\n\n";

        std::cout
            << "CONTINUITY BEFORE SIMPLE\n";

        std::cout
            << "Maximum cell mass residual: "
            << maximumMassResidual
            << "\n";

        std::cout
            << "Total absolute mass residual: "
            << totalMassResidual
            << "\n\n";

        std::cout
            << "Generated:\n";

        std::cout
            << "  naca_momentum_predictor.csv\n";

        std::cout
            << "  naca_predictor_face_fluxes.csv\n";

        std::cout
            << "\nIMPORTANT:\n";

        std::cout
            << "u* and v* satisfy the provisional momentum equations,\n";

        std::cout
            << "but continuity has NOT yet been enforced.\n";

        std::cout
            << "Next stage: Rhie-Chow + pressure correction + SIMPLE.\n";

        std::cout
            << "============================================\n";

        return 0;
    }

    catch (const std::exception& e)
    {
        std::cerr
            << "\nERROR: "
            << e.what()
            << "\n";

        return 1;
    }
}