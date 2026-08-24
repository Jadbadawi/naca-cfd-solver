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

Vec2 operator-(const Vec2& a)
{
    return {-a.x, -a.y};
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

double cross(const Vec2& a, const Vec2& b)
{
    return a.x * b.y - a.y * b.x;
}

double magnitude(const Vec2& a)
{
    return std::sqrt(dot(a, a));
}

bool isFiniteNumber(double x)
{
    return std::isfinite(x);
}

// ================================================================
// MESH TYPES
// ================================================================

struct Node
{
    double x = 0.0;
    double y = 0.0;
};

enum class BoundaryType
{
    INTERIOR,
    WALL,
    FARFIELD
};

struct Face
{
    int id = -1;

    int owner = -1;
    int neighbour = -1;

    Vec2 centre;

    // Outward from owner.
    Vec2 S;

    double length = 0.0;

    BoundaryType type =
        BoundaryType::INTERIOR;
};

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

    // Relaxed momentum diagonals
    double aPu = 1.0;
    double aPv = 1.0;

    // Velocity-pressure coupling coefficients
    //
    // dU = V/aPu
    // dV = V/aPv
    double dU = 0.0;
    double dV = 0.0;

    vector<int> faceIDs;
};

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
// POLYGON AREA + CENTROID
// ================================================================

void polygonAreaAndCentroid(
    const vector<Vec2>& vertices,
    double& area,
    Vec2& centre)
{
    double twiceSignedArea = 0.0;

    double Cx = 0.0;
    double Cy = 0.0;

    for (std::size_t k = 0;
         k < vertices.size();
         ++k)
    {
        const Vec2& A =
            vertices[k];

        const Vec2& B =
            vertices[
                (k + 1) %
                vertices.size()
            ];

        double c =
            cross(A, B);

        twiceSignedArea +=
            c;

        Cx +=
            (A.x + B.x) *
            c;

        Cy +=
            (A.y + B.y) *
            c;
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
        (
            3.0 *
            twiceSignedArea
        );

    centre.y =
        Cy /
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
// CREATE GLOBAL FACE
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

    face.id =
        id;

    face.owner =
        owner;

    face.neighbour =
        neighbour;

    face.type =
        type;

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

    if (
        dot(
            S,
            face.centre -
            ownerCentre
        ) < 0.0
    )
    {
        S =
            -S;
    }

    face.S =
        S;

    face.length =
        magnitude(S);

    return face;
}

// ================================================================
// READ EXISTING O-GRID
//
// Expected:
// i,j,x,y
// ================================================================

vector<vector<Node>> readGrid(
    const string& filename,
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

    vector<Record> records;

    string line;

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

    vector<vector<Node>> grid(
        Ni,
        vector<Node>(
            Nj
        )
    );

    vector<vector<bool>> found(
        Ni,
        vector<bool>(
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
        i *
        radialCells +
        j;
}

// ================================================================
// BUILD NACA MESH
// ================================================================

Mesh buildMesh(
    const string& meshFile,
    double Uinf,
    double Vinf)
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

    mesh.cells.resize(
        mesh.Nc *
        mesh.Nr
    );

    // ============================================================
    // CELLS
    // ============================================================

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

            vector<Vec2> vertices =
            {
                {
                    grid[i][j].x,
                    grid[i][j].y
                },

                {
                    grid[iNext][j].x,
                    grid[iNext][j].y
                },

                {
                    grid[iNext][j + 1].x,
                    grid[iNext][j + 1].y
                },

                {
                    grid[i][j + 1].x,
                    grid[i][j + 1].y
                }
            };

            Cell& cell =
                mesh.cells[id];

            cell.id =
                id;

            cell.i =
                i;

            cell.j =
                j;

            polygonAreaAndCentroid(
                vertices,
                cell.area,
                cell.centre
            );

            // Initial condition:
            // entire field starts as freestream.
            cell.u =
                Uinf;

            cell.v =
                Vinf;

            cell.p =
                0.0;
        }
    }

    // ============================================================
    // CIRCUMFERENTIAL INTERIOR FACES
    // ============================================================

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

            mesh.faces.push_back(
                makeFace(
                    faceID,
                    owner,
                    neighbour,
                    A,
                    B,
                    mesh.cells[owner].centre,
                    BoundaryType::INTERIOR
                )
            );

            mesh.cells[owner]
                .faceIDs
                .push_back(
                    faceID
                );

            mesh.cells[neighbour]
                .faceIDs
                .push_back(
                    faceID
                );
        }
    }

    // ============================================================
    // RADIAL INTERIOR FACES
    // ============================================================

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

            mesh.faces.push_back(
                makeFace(
                    faceID,
                    owner,
                    neighbour,
                    A,
                    B,
                    mesh.cells[owner].centre,
                    BoundaryType::INTERIOR
                )
            );

            mesh.cells[owner]
                .faceIDs
                .push_back(
                    faceID
                );

            mesh.cells[neighbour]
                .faceIDs
                .push_back(
                    faceID
                );
        }
    }

    // ============================================================
    // AIRFOIL WALL
    // ============================================================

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

        mesh.faces.push_back(
            makeFace(
                faceID,
                owner,
                -1,
                A,
                B,
                mesh.cells[owner].centre,
                BoundaryType::WALL
            )
        );

        mesh.cells[owner]
            .faceIDs
            .push_back(
                faceID
            );
    }

    // ============================================================
    // FARFIELD
    // ============================================================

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

        mesh.faces.push_back(
            makeFace(
                faceID,
                owner,
                -1,
                A,
                B,
                mesh.cells[owner].centre,
                BoundaryType::FARFIELD
            )
        );

        mesh.cells[owner]
            .faceIDs
            .push_back(
                faceID
            );
    }

    return mesh;
}

// ================================================================
// LOCAL OUTWARD AREA VECTOR
// ================================================================

Vec2 localAreaVector(
    const Face& face,
    int cellID)
{
    if (
        face.owner ==
        cellID
    )
    {
        return face.S;
    }

    if (
        face.neighbour ==
        cellID
    )
    {
        return -face.S;
    }

    throw std::runtime_error(
        "Bad face connectivity."
    );
}

// ================================================================
// OTHER CELL ACROSS FACE
// ================================================================

int otherCell(
    const Face& face,
    int cellID)
{
    if (
        face.owner ==
        cellID
    )
    {
        return face.neighbour;
    }

    if (
        face.neighbour ==
        cellID
    )
    {
        return face.owner;
    }

    return -1;
}

// ================================================================
// INTERPOLATION WEIGHT
//
// phi_f = wP phi_P + (1-wP) phi_N
// ================================================================

double ownerInterpolationWeight(
    const Mesh& mesh,
    const Face& face)
{
    const Cell& P =
        mesh.cells[
            face.owner
        ];

    const Cell& N =
        mesh.cells[
            face.neighbour
        ];

    double dP =
        magnitude(
            face.centre -
            P.centre
        );

    double dN =
        magnitude(
            face.centre -
            N.centre
        );

    double total =
        dP + dN;

    if (
        total <
        1e-30
    )
    {
        return 0.5;
    }

    return
        dN /
        total;
}

// ================================================================
// ORTHOGONAL DIFFUSION CONDUCTANCE
//
// D = mu |S|^2 / (d . S)
//
// This is the orthogonal contribution.
// Non-orthogonal correction comes later in the project.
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
        int neighbour =
            otherCell(
                face,
                cellID
            );

        d =
            mesh.cells[neighbour]
                .centre -
            P.centre;
    }
    else
    {
        d =
            face.centre -
            P.centre;
    }

    double denominator =
        dot(
            d,
            S
        );

    if (
        denominator <=
        1e-16
    )
    {
        throw std::runtime_error(
            "Non-positive projected face distance."
        );
    }

    return
        mu *
        dot(S, S) /
        denominator;
}

// ================================================================
// GENERAL GREEN-GAUSS SCALAR GRADIENT
//
// Boundary treatment here is zero normal gradient:
// phi_f = phi_P
// ================================================================

vector<Vec2> scalarGradient(
    const Mesh& mesh,
    const vector<double>& phi)
{
    vector<Vec2> gradient(
        mesh.cells.size(),
        {0.0, 0.0}
    );

    for (
        const Cell& P :
        mesh.cells
    )
    {
        Vec2 sum =
        {
            0.0,
            0.0
        };

        for (
            int faceID :
            P.faceIDs
        )
        {
            const Face& face =
                mesh.faces[
                    faceID
                ];

            Vec2 S =
                localAreaVector(
                    face,
                    P.id
                );

            double phiFace =
                phi[P.id];

            if (
                face.type ==
                BoundaryType::INTERIOR
            )
            {
                int neighbour =
                    otherCell(
                        face,
                        P.id
                    );

                double ownerWeight =
                    ownerInterpolationWeight(
                        mesh,
                        face
                    );

                double weightP =
                    (
                        face.owner ==
                        P.id
                    )
                    ?
                    ownerWeight
                    :
                    1.0 -
                    ownerWeight;

                phiFace =
                    weightP *
                    phi[P.id]
                    +
                    (
                        1.0 -
                        weightP
                    )
                    *
                    phi[neighbour];
            }

            sum =
                sum +
                phiFace *
                S;
        }

        gradient[P.id] =
            sum /
            P.area;
    }

    return gradient;
}

// ================================================================
// PRESSURE GRADIENT
// ================================================================

vector<Vec2> pressureGradient(
    const Mesh& mesh)
{
    vector<double> pressure(
        mesh.cells.size()
    );

    for (
        const Cell& cell :
        mesh.cells
    )
    {
        pressure[cell.id] =
            cell.p;
    }

    return
        scalarGradient(
            mesh,
            pressure
        );
}

// ================================================================
// INITIAL FACE MASS FLUX
//
// Farfield begins as uniform freestream.
//
// Wall:
// F = 0
// ================================================================

vector<double> initialFaceMassFlux(
    const Mesh& mesh,
    double rho,
    double Uinf,
    double Vinf)
{
    vector<double> massFlux(
        mesh.faces.size(),
        0.0
    );

    Vec2 freestream =
    {
        Uinf,
        Vinf
    };

    for (
        const Face& face :
        mesh.faces
    )
    {
        if (
            face.type ==
            BoundaryType::WALL
        )
        {
            massFlux[face.id] =
                0.0;
        }
        else
        {
            massFlux[face.id] =
                rho *
                dot(
                    freestream,
                    face.S
                );
        }
    }

    return massFlux;
}

// ================================================================
// NaN / INF CHECK
// ================================================================

void checkFiniteMesh(
    const Mesh& mesh,
    const string& location)
{
    for (
        const Cell& cell :
        mesh.cells
    )
    {
        if (
            !isFiniteNumber(cell.u) ||
            !isFiniteNumber(cell.v) ||
            !isFiniteNumber(cell.p) ||
            !isFiniteNumber(cell.aPu) ||
            !isFiniteNumber(cell.aPv)
        )
        {
            throw std::runtime_error(
                "Non-finite field in " +
                location +
                " at cell " +
                std::to_string(
                    cell.id
                )
            );
        }
    }
}

// ================================================================
// MOMENTUM SWEEPS
//
// Uses the current face mass fluxes.
//
// First-order upwind convection.
// Orthogonal diffusion.
// Cell-centred pressure gradient.
// ================================================================

double momentumSweeps(
    Mesh& mesh,
    const vector<double>& massFlux,
    double mu,
    double Uinf,
    double Vinf,
    double alphaMomentum,
    int numberOfSweeps)
{
    double maximumOverallChange =
        0.0;

    for (
        int sweep = 0;
        sweep < numberOfSweeps;
        ++sweep)
    {
        vector<Vec2> gradP =
            pressureGradient(
                mesh
            );

        // component = 0 -> u
        // component = 1 -> v

        for (
            int component = 0;
            component < 2;
            ++component)
        {
            for (
                Cell& P :
                mesh.cells
            )
            {
                double aP0 =
                    0.0;

                double neighbourSource =
                    0.0;

                // -----------------------------------------------
                // Pressure force:
                //
                // -grad(p) V
                // -----------------------------------------------

                double source =
                    -
                    (
                        component == 0
                        ?
                        gradP[P.id].x
                        :
                        gradP[P.id].y
                    )
                    *
                    P.area;

                // -----------------------------------------------
                // ALL FOUR FACES
                // -----------------------------------------------

                for (
                    int faceID :
                    P.faceIDs
                )
                {
                    const Face& face =
                        mesh.faces[
                            faceID
                        ];

                    // Flux positive if leaving THIS cell.
                    double F =
                        (
                            face.owner ==
                            P.id
                        )
                        ?
                        massFlux[faceID]
                        :
                        -massFlux[faceID];

                    double D =
                        diffusionConductance(
                            mesh,
                            face,
                            P.id,
                            mu
                        );

                    // ===========================================
                    // INTERIOR FACE
                    // ===========================================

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
                            mesh.cells[
                                neighbourID
                            ];

                        double neighbourValue =
                            (
                                component == 0
                            )
                            ?
                            N.u
                            :
                            N.v;

                        // Upwind neighbour coefficient.
                        double aN =
                            D +
                            std::max(
                                -F,
                                0.0
                            );

                        // Central coefficient contribution.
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

                    // ===========================================
                    // WALL
                    // ===========================================

                    else if (
                        face.type ==
                        BoundaryType::WALL
                    )
                    {
                        // No slip:
                        //
                        // u_wall = v_wall = 0

                        aP0 +=
                            D;
                    }

                    // ===========================================
                    // FARFIELD
                    // ===========================================

                    else
                    {
                        double boundaryValue =
                            (
                                component == 0
                            )
                            ?
                            Uinf
                            :
                            Vinf;

                        // Diffusion always sees boundary value.
                        //
                        // Convection:
                        // F > 0 -> outflow -> P value
                        // F < 0 -> inflow  -> freestream value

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

                if (
                    aP0 <= 1e-20 ||
                    !isFiniteNumber(aP0)
                )
                {
                    throw std::runtime_error(
                        "Bad momentum diagonal at cell " +
                        std::to_string(
                            P.id
                        )
                    );
                }

                double oldValue =
                    (
                        component == 0
                    )
                    ?
                    P.u
                    :
                    P.v;

                // -----------------------------------------------
                // MOMENTUM UNDER-RELAXATION
                // -----------------------------------------------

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

                if (
                    !isFiniteNumber(
                        newValue
                    )
                )
                {
                    throw std::runtime_error(
                        "Momentum diverged at cell " +
                        std::to_string(
                            P.id
                        )
                    );
                }

                if (
                    component == 0
                )
                {
                    P.u =
                        newValue;

                    P.aPu =
                        aP;

                    P.dU =
                        P.area /
                        aP;
                }
                else
                {
                    P.v =
                        newValue;

                    P.aPv =
                        aP;

                    P.dV =
                        P.area /
                        aP;
                }

                maximumOverallChange =
                    std::max(
                        maximumOverallChange,
                        std::abs(
                            newValue -
                            oldValue
                        )
                    );
            }
        }
    }

    return
        maximumOverallChange;
}

// ================================================================
// RHIE-CHOW FACE MASS FLUX
//
// Prevents pressure checkerboarding on collocated grid.
//
// U_f = Ubar +
//       d_f (grad(p)_bar - grad(p)_direct)
//
// F_f = rho U_f . S_f
// ================================================================

vector<double> rhieChowMassFlux(
    const Mesh& mesh,
    double rho,
    double Uinf,
    double Vinf)
{
    vector<double> massFlux(
        mesh.faces.size(),
        0.0
    );

    vector<Vec2> gradP =
        pressureGradient(
            mesh
        );

    for (
        const Face& face :
        mesh.faces
    )
    {
        // --------------------------------------------------------
        // WALL
        // --------------------------------------------------------

        if (
            face.type ==
            BoundaryType::WALL
        )
        {
            massFlux[face.id] =
                0.0;

            continue;
        }

        // --------------------------------------------------------
        // FARFIELD
        //
        // Fixed freestream velocity.
        // --------------------------------------------------------

        if (
            face.type ==
            BoundaryType::FARFIELD
        )
        {
            Vec2 velocity =
            {
                Uinf,
                Vinf
            };

            massFlux[face.id] =
                rho *
                dot(
                    velocity,
                    face.S
                );

            continue;
        }

        // --------------------------------------------------------
        // INTERIOR
        // --------------------------------------------------------

        const Cell& P =
            mesh.cells[
                face.owner
            ];

        const Cell& N =
            mesh.cells[
                face.neighbour
            ];

        double weightP =
            ownerInterpolationWeight(
                mesh,
                face
            );

        double weightN =
            1.0 -
            weightP;

        Vec2 velocityAverage =
        {
            weightP * P.u +
            weightN * N.u,

            weightP * P.v +
            weightN * N.v
        };

        double dUFace =
            weightP * P.dU +
            weightN * N.dU;

        double dVFace =
            weightP * P.dV +
            weightN * N.dV;

        Vec2 gradientAverage =
            weightP *
            gradP[P.id]
            +
            weightN *
            gradP[N.id];

        Vec2 d =
            N.centre -
            P.centre;

        double denominator =
            dot(
                d,
                face.S
            );

        if (
            denominator <=
            1e-16
        )
        {
            throw std::runtime_error(
                "Bad Rhie-Chow geometry."
            );
        }

        // Direct pressure gradient along the face-normal direction.
        Vec2 directGradient =
            (
                (
                    N.p -
                    P.p
                )
                /
                denominator
            )
            *
            face.S;

        Vec2 faceVelocity =
        {
            velocityAverage.x
            +
            dUFace *
            (
                gradientAverage.x -
                directGradient.x
            ),

            velocityAverage.y
            +
            dVFace *
            (
                gradientAverage.y -
                directGradient.y
            )
        };

        double F =
            rho *
            dot(
                faceVelocity,
                face.S
            );

        if (
            !isFiniteNumber(F)
        )
        {
            throw std::runtime_error(
                "Non-finite Rhie-Chow flux."
            );
        }

        massFlux[face.id] =
            F;
    }

    return massFlux;
}

// ================================================================
// PRESSURE-CORRECTION FACE COEFFICIENT
//
// F'_f = c_f (p'_P - p'_N)
//
// Using diagonal velocity-correction coefficients.
// ================================================================

vector<double> pressureFaceCoefficient(
    const Mesh& mesh,
    double rho)
{
    vector<double> coefficient(
        mesh.faces.size(),
        0.0
    );

    for (
        const Face& face :
        mesh.faces
    )
    {
        if (
            face.type !=
            BoundaryType::INTERIOR
        )
        {
            continue;
        }

        const Cell& P =
            mesh.cells[
                face.owner
            ];

        const Cell& N =
            mesh.cells[
                face.neighbour
            ];

        double weightP =
            ownerInterpolationWeight(
                mesh,
                face
            );

        double weightN =
            1.0 -
            weightP;

        double dUFace =
            weightP * P.dU +
            weightN * N.dU;

        double dVFace =
            weightP * P.dV +
            weightN * N.dV;

        Vec2 d =
            N.centre -
            P.centre;

        double denominator =
            dot(
                d,
                face.S
            );

        if (
            denominator <=
            1e-16
        )
        {
            throw std::runtime_error(
                "Bad pressure-correction geometry."
            );
        }

        double c =
            rho *
            (
                dUFace *
                face.S.x *
                face.S.x
                +
                dVFace *
                face.S.y *
                face.S.y
            )
            /
            denominator;

        if (
            c <= 0.0 ||
            !isFiniteNumber(c)
        )
        {
            throw std::runtime_error(
                "Bad pressure face coefficient."
            );
        }

        coefficient[face.id] =
            c;
    }

    return coefficient;
}

// ================================================================
// CELL MASS RESIDUAL
//
// r_P = sum outward F_f
// ================================================================

void calculateMassResidual(
    const Mesh& mesh,
    const vector<double>& massFlux,
    vector<double>& residual,
    double& maximumResidual,
    double& totalAbsoluteResidual)
{
    residual.assign(
        mesh.cells.size(),
        0.0
    );

    for (
        const Face& face :
        mesh.faces
    )
    {
        double F =
            massFlux[
                face.id
            ];

        residual[
            face.owner
        ] +=
            F;

        if (
            face.neighbour >= 0
        )
        {
            residual[
                face.neighbour
            ] -=
                F;
        }
    }

    maximumResidual =
        0.0;

    totalAbsoluteResidual =
        0.0;

    for (
        double r :
        residual
    )
    {
        if (
            !isFiniteNumber(r)
        )
        {
            throw std::runtime_error(
                "Non-finite mass residual."
            );
        }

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
// PRESSURE-CORRECTION SOLVER
//
// aP p'_P = sum aN p'_N - massResidual
//
// Boundary mass fluxes are fixed, so pressure correction only
// acts through interior faces.
//
// One cell is fixed to p'=0 to remove pressure null space.
// ================================================================

int solvePressureCorrection(
    const Mesh& mesh,
    const vector<double>& massFlux,
    const vector<double>& faceCoefficient,
    vector<double>& pPrime,
    double tolerance,
    int maxIterations,
    double omega,
    double& finalMaximumChange)
{
    vector<double> residual;

    double maximumResidual;
    double totalResidual;

    calculateMassResidual(
        mesh,
        massFlux,
        residual,
        maximumResidual,
        totalResidual
    );

    pPrime.assign(
        mesh.cells.size(),
        0.0
    );

    // Reference cell near outer boundary.
    int referenceCell =
        cellID(
            0,
            mesh.Nr - 1,
            mesh.Nr
        );

    finalMaximumChange =
        0.0;

    for (
        int iteration = 1;
        iteration <= maxIterations;
        ++iteration)
    {
        double maximumChange =
            0.0;

        for (
            const Cell& P :
            mesh.cells
        )
        {
            if (
                P.id ==
                referenceCell
            )
            {
                pPrime[P.id] =
                    0.0;

                continue;
            }

            double aP =
                0.0;

            double rhs =
                -residual[
                    P.id
                ];

            for (
                int faceID :
                P.faceIDs
            )
            {
                const Face& face =
                    mesh.faces[
                        faceID
                    ];

                if (
                    face.type !=
                    BoundaryType::INTERIOR
                )
                {
                    continue;
                }

                int neighbour =
                    otherCell(
                        face,
                        P.id
                    );

                double aN =
                    faceCoefficient[
                        faceID
                    ];

                aP +=
                    aN;

                rhs +=
                    aN *
                    pPrime[
                        neighbour
                    ];
            }

            if (
                aP <=
                1e-30
            )
            {
                throw std::runtime_error(
                    "Pressure correction diagonal is zero."
                );
            }

            double gaussSeidel =
                rhs /
                aP;

            double oldValue =
                pPrime[
                    P.id
                ];

            pPrime[P.id] =
                oldValue
                +
                omega *
                (
                    gaussSeidel -
                    oldValue
                );

            if (
                !isFiniteNumber(
                    pPrime[P.id]
                )
            )
            {
                throw std::runtime_error(
                    "Pressure correction diverged."
                );
            }

            maximumChange =
                std::max(
                    maximumChange,
                    std::abs(
                        pPrime[P.id] -
                        oldValue
                    )
                );
        }

        finalMaximumChange =
            maximumChange;

        if (
            maximumChange <
            tolerance
        )
        {
            return iteration;
        }
    }

    return maxIterations;
}

// ================================================================
// APPLY SIMPLE CORRECTIONS
// ================================================================

void correctFields(
    Mesh& mesh,
    vector<double>& massFlux,
    const vector<double>& faceCoefficient,
    const vector<double>& pPrime,
    double alphaPressure)
{
    // Pressure-correction gradient
    vector<Vec2> gradPPrime =
        scalarGradient(
            mesh,
            pPrime
        );

    // ============================================================
    // CELL-CENTRED p,u,v
    // ============================================================

    for (
        Cell& P :
        mesh.cells
    )
    {
        P.p +=
            alphaPressure *
            pPrime[
                P.id
            ];

        P.u -=
            P.dU *
            gradPPrime[P.id].x;

        P.v -=
            P.dV *
            gradPPrime[P.id].y;

        if (
            !isFiniteNumber(P.u) ||
            !isFiniteNumber(P.v) ||
            !isFiniteNumber(P.p)
        )
        {
            throw std::runtime_error(
                "SIMPLE correction generated NaN."
            );
        }
    }

    // ============================================================
    // FACE MASS FLUX
    //
    // This correction is what directly enforces continuity.
    // ============================================================

    for (
        const Face& face :
        mesh.faces
    )
    {
        if (
            face.type ==
            BoundaryType::INTERIOR
        )
        {
            massFlux[
                face.id
            ] +=
                faceCoefficient[
                    face.id
                ]
                *
                (
                    pPrime[
                        face.owner
                    ]
                    -
                    pPrime[
                        face.neighbour
                    ]
                );
        }

        else if (
            face.type ==
            BoundaryType::WALL
        )
        {
            massFlux[
                face.id
            ] =
                0.0;
        }
    }
}

// ================================================================
// PRESSURE GAUGE
//
// Velocity farfield is fixed.
// Pressure uses a zero-gradient farfield condition.
//
// Pressure is therefore only defined up to a constant.
//
// Set mean pressure in outermost cell layer to zero.
// ================================================================

void normaliseFarfieldPressure(
    Mesh& mesh)
{
    double sum =
        0.0;

    int count =
        0;

    for (
        const Cell& cell :
        mesh.cells
    )
    {
        if (
            cell.j ==
            mesh.Nr - 1
        )
        {
            sum +=
                cell.p;

            ++count;
        }
    }

    double mean =
        (
            count > 0
        )
        ?
        sum /
        static_cast<double>(
            count
        )
        :
        0.0;

    for (
        Cell& cell :
        mesh.cells
    )
    {
        cell.p -=
            mean;
    }
}

// ================================================================
// WALL Cp AND FORCE INTEGRATION
//
// Pressure force is reliable enough for diagnostic use.
//
// Viscous contribution uses a simple one-cell wall-normal
// gradient and should be treated as an approximation at this stage.
// ================================================================

void calculateAerodynamicCoefficients(
    const Mesh& mesh,
    double rho,
    double freestreamSpeed,
    double alpha,
    double mu,
    double chord,
    double& ClPressure,
    double& CdPressure,
    double& ClViscous,
    double& CdViscous)
{
    double dynamicPressure =
        0.5 *
        rho *
        freestreamSpeed *
        freestreamSpeed;

    Vec2 dragDirection =
    {
        std::cos(alpha),
        std::sin(alpha)
    };

    Vec2 liftDirection =
    {
        -std::sin(alpha),
        std::cos(alpha)
    };

    Vec2 pressureForce =
    {
        0.0,
        0.0
    };

    Vec2 viscousForce =
    {
        0.0,
        0.0
    };

    std::ofstream cpFile(
        "naca_wall_cp.csv"
    );

    cpFile
        << "face_id,x,y,cp,p\n";

    cpFile
        << std::setprecision(15);

    for (
        const Face& face :
        mesh.faces
    )
    {
        if (
            face.type !=
            BoundaryType::WALL
        )
        {
            continue;
        }

        const Cell& P =
            mesh.cells[
                face.owner
            ];

        // Zero normal pressure gradient:
        //
        // p_wall ≈ p_adjacent_cell

        double wallPressure =
            P.p;

        double Cp =
            wallPressure /
            dynamicPressure;

        cpFile
            << face.id << ","
            << face.centre.x << ","
            << face.centre.y << ","
            << Cp << ","
            << wallPressure
            << "\n";

        // Pressure force on the aerofoil.
        //
        // S points outward FROM FLUID, i.e. toward the body.
        pressureForce =
            pressureForce +
            wallPressure *
            face.S;

        // --------------------------------------------------------
        // APPROXIMATE WALL SHEAR
        // --------------------------------------------------------

        Vec2 fluidNormal =
            face.S /
            face.length;

        // Body normal points into the fluid.
        Vec2 bodyNormal =
            -fluidNormal;

        Vec2 tangent =
        {
            -bodyNormal.y,
            bodyNormal.x
        };

        Vec2 wallToCell =
            P.centre -
            face.centre;

        double normalDistance =
            dot(
                wallToCell,
                bodyNormal
            );

        if (
            normalDistance >
            1e-14
        )
        {
            double tangentialVelocity =
                P.u *
                tangent.x
                +
                P.v *
                tangent.y;

            Vec2 shearForce =
                (
                    mu *
                    tangentialVelocity /
                    normalDistance *
                    face.length
                )
                *
                tangent;

            viscousForce =
                viscousForce +
                shearForce;
        }
    }

    cpFile.close();

    ClPressure =
        dot(
            pressureForce,
            liftDirection
        )
        /
        (
            dynamicPressure *
            chord
        );

    CdPressure =
        dot(
            pressureForce,
            dragDirection
        )
        /
        (
            dynamicPressure *
            chord
        );

    ClViscous =
        dot(
            viscousForce,
            liftDirection
        )
        /
        (
            dynamicPressure *
            chord
        );

    CdViscous =
        dot(
            viscousForce,
            dragDirection
        )
        /
        (
            dynamicPressure *
            chord
        );
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    try
    {
        // ========================================================
        // CASE SETUP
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

        // --------------------------------------------------------
        // DEVELOPMENT CASE
        //
        // This is NOT yet your final high-Re NACA case.
        // --------------------------------------------------------

        const double ReynoldsNumber =
            100.0;

        const double mu =
            rho *
            freestreamSpeed *
            chord /
            ReynoldsNumber;

        // ========================================================
        // SIMPLE PARAMETERS
        // ========================================================

        const double alphaMomentum =
            0.5;

        const double alphaPressure =
            0.2;

        // Momentum is not completely converged inside
        // every SIMPLE iteration.
        const int momentumInnerSweeps =
            2;

        const int maxSimpleIterations =
            10000;

        const double massTolerance =
            1e-9;

        const double velocityTolerance =
            1e-8;

        const double pressureCorrectionTolerance =
            1e-7;

        // ========================================================
        // BUILD MESH
        // ========================================================

        Mesh mesh =
            buildMesh(
                meshFile,
                Uinf,
                Vinf
            );

        vector<double> massFlux =
            initialFaceMassFlux(
                mesh,
                rho,
                Uinf,
                Vinf
            );

        vector<double> pPrime;

        std::cout
            << "\nRunning NACA SIMPLE solver...\n\n";

        // ========================================================
        // SIMPLE ITERATIONS
        // ========================================================

        int finalIteration =
            0;

        bool converged =
            false;

        double finalMassResidual =
            std::numeric_limits<double>::max();

        double finalTotalMassResidual =
            std::numeric_limits<double>::max();

        double finalVelocityChange =
            std::numeric_limits<double>::max();

        double finalPressureCorrection =
            std::numeric_limits<double>::max();

        int finalPressureIterations =
            0;

        for (
            int iteration = 1;
            iteration <= maxSimpleIterations;
            ++iteration)
        {
            finalIteration =
                iteration;

            // Store old velocity for SIMPLE convergence test.
            vector<double> oldU(
                mesh.cells.size()
            );

            vector<double> oldV(
                mesh.cells.size()
            );

            for (
                const Cell& cell :
                mesh.cells
            )
            {
                oldU[cell.id] =
                    cell.u;

                oldV[cell.id] =
                    cell.v;
            }

            // ====================================================
            // 1. MOMENTUM PREDICTOR
            // ====================================================

            double momentumChange =
                momentumSweeps(
                    mesh,
                    massFlux,
                    mu,
                    Uinf,
                    Vinf,
                    alphaMomentum,
                    momentumInnerSweeps
                );

            checkFiniteMesh(
                mesh,
                "momentum solve"
            );

            // ====================================================
            // 2. RHIE-CHOW PROVISIONAL FACE FLUX
            // ====================================================

            vector<double> provisionalMassFlux =
                rhieChowMassFlux(
                    mesh,
                    rho,
                    Uinf,
                    Vinf
                );

            // ====================================================
            // 3. PRESSURE-CORRECTION COEFFICIENTS
            // ====================================================

            vector<double> pressureCoefficient =
                pressureFaceCoefficient(
                    mesh,
                    rho
                );

            // ====================================================
            // 4. SOLVE p'
            // ====================================================

            double pressureSolverChange =
                0.0;

            finalPressureIterations =
                solvePressureCorrection(
                    mesh,
                    provisionalMassFlux,
                    pressureCoefficient,
                    pPrime,

                    // Inner pressure solve does not need to be
                    // perfectly converged each SIMPLE iteration.
                    1e-8,
                    300,
                    1.7,

                    pressureSolverChange
                );

            // ====================================================
            // 5. CORRECT p,u,v AND FACE FLUXES
            // ====================================================

            correctFields(
                mesh,
                provisionalMassFlux,
                pressureCoefficient,
                pPrime,
                alphaPressure
            );

            normaliseFarfieldPressure(
                mesh
            );

            // Corrected conservative flux becomes flux used in
            // next SIMPLE momentum step.
            massFlux =
                provisionalMassFlux;

            // ====================================================
            // 6. CONTINUITY
            // ====================================================

            vector<double> cellResidual;

            calculateMassResidual(
                mesh,
                massFlux,
                cellResidual,
                finalMassResidual,
                finalTotalMassResidual
            );

            // ====================================================
            // 7. VELOCITY CHANGE
            // ====================================================

            finalVelocityChange =
                0.0;

            for (
                const Cell& cell :
                mesh.cells
            )
            {
                double change =
                    std::hypot(
                        cell.u -
                        oldU[cell.id],

                        cell.v -
                        oldV[cell.id]
                    );

                finalVelocityChange =
                    std::max(
                        finalVelocityChange,
                        change
                    );
            }

            // ====================================================
            // 8. MAXIMUM PRESSURE CORRECTION
            // ====================================================

            finalPressureCorrection =
                0.0;

            for (
                double value :
                pPrime
            )
            {
                finalPressureCorrection =
                    std::max(
                        finalPressureCorrection,
                        std::abs(value)
                    );
            }

            if (
                !isFiniteNumber(
                    finalMassResidual
                )
                ||
                !isFiniteNumber(
                    finalVelocityChange
                )
                ||
                !isFiniteNumber(
                    finalPressureCorrection
                )
            )
            {
                throw std::runtime_error(
                    "SIMPLE diverged."
                );
            }

            // ====================================================
            // TERMINAL MONITOR
            // ====================================================

            if (
                iteration == 1 ||
                iteration % 50 == 0
            )
            {
                std::cout
                    << "Iteration "
                    << iteration

                    << "   max mass = "
                    << finalMassResidual

                    << "   total mass = "
                    << finalTotalMassResidual

                    << "   max dU = "
                    << finalVelocityChange

                    << "   max p' = "
                    << finalPressureCorrection

                    << "   momentum = "
                    << momentumChange

                    << "   pressure its = "
                    << finalPressureIterations

                    << "\n";
            }

            // ====================================================
            // CONVERGENCE
            // ====================================================

            if (
                finalMassResidual <
                massTolerance

                &&
                finalVelocityChange <
                velocityTolerance

                &&
                finalPressureCorrection <
                pressureCorrectionTolerance
            )
            {
                converged =
                    true;

                break;
            }
        }

        // ========================================================
        // FINAL FIELD RANGES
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

        double minimumPressure =
            std::numeric_limits<double>::max();

        double maximumPressure =
            -std::numeric_limits<double>::max();

        for (
            const Cell& cell :
            mesh.cells
        )
        {
            double speed =
                std::hypot(
                    cell.u,
                    cell.v
                );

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

            minimumPressure =
                std::min(
                    minimumPressure,
                    cell.p
                );

            maximumPressure =
                std::max(
                    maximumPressure,
                    cell.p
                );
        }

        // ========================================================
        // FINAL MASS RESIDUAL PER CELL
        // ========================================================

        vector<double> finalCellResidual;

        double maximumMassResidual;
        double totalMassResidual;

        calculateMassResidual(
            mesh,
            massFlux,
            finalCellResidual,
            maximumMassResidual,
            totalMassResidual
        );

        // ========================================================
        // EXPORT CELL SOLUTION
        // ========================================================

        std::ofstream solutionFile(
            "naca_simple_solution.csv"
        );

        solutionFile
            << "cell_id,"
            << "i,"
            << "j,"
            << "x,"
            << "y,"
            << "area,"
            << "u,"
            << "v,"
            << "p,"
            << "speed,"
            << "mass_residual\n";

        solutionFile
            << std::setprecision(15);

        for (
            const Cell& cell :
            mesh.cells
        )
        {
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
                << std::hypot(
                    cell.u,
                    cell.v
                ) << ","
                << finalCellResidual[
                    cell.id
                ]
                << "\n";
        }

        solutionFile.close();

        // ========================================================
        // EXPORT FACE FLUXES
        // ========================================================

        std::ofstream faceFile(
            "naca_simple_face_fluxes.csv"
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

        for (
            const Face& face :
            mesh.faces
        )
        {
            faceFile
                << face.id << ","
                << face.owner << ","
                << face.neighbour << ","
                << face.centre.x << ","
                << face.centre.y << ","
                << face.S.x << ","
                << face.S.y << ","
                << massFlux[
                    face.id
                ]
                << "\n";
        }

        faceFile.close();

        // ========================================================
        // Cp, Cl, Cd
        // ========================================================

        double ClPressure;
        double CdPressure;

        double ClViscous;
        double CdViscous;

        calculateAerodynamicCoefficients(
            mesh,
            rho,
            freestreamSpeed,
            alpha,
            mu,
            chord,
            ClPressure,
            CdPressure,
            ClViscous,
            CdViscous
        );

        // ========================================================
        // REPORT
        // ========================================================

        std::cout
            << "\n============================================\n";

        std::cout
            << "NACA 0012 LAMINAR SIMPLE SOLVER\n";

        std::cout
            << "============================================\n\n";

        std::cout
            << "Cells: "
            << mesh.cells.size()
            << "\n";

        std::cout
            << "Faces: "
            << mesh.faces.size()
            << "\n";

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

        if (converged)
        {
            std::cout
                << "STATUS: CONVERGED\n";
        }
        else
        {
            std::cout
                << "STATUS: MAXIMUM ITERATIONS REACHED\n";
        }

        std::cout
            << "Final SIMPLE iteration: "
            << finalIteration
            << "\n";

        std::cout
            << "Maximum mass residual: "
            << maximumMassResidual
            << "\n";

        std::cout
            << "Total absolute mass residual: "
            << totalMassResidual
            << "\n";

        std::cout
            << "Maximum SIMPLE velocity change: "
            << finalVelocityChange
            << "\n";

        std::cout
            << "Maximum pressure correction: "
            << finalPressureCorrection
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
            << "\n";

        std::cout
            << "speed range: "
            << minimumSpeed
            << " to "
            << maximumSpeed
            << "\n";

        std::cout
            << "pressure range: "
            << minimumPressure
            << " to "
            << maximumPressure
            << "\n\n";

        std::cout
            << "AERODYNAMIC COEFFICIENTS\n";

        std::cout
            << "Pressure only:\n";

        std::cout
            << "  Cl_p = "
            << ClPressure
            << "\n";

        std::cout
            << "  Cd_p = "
            << CdPressure
            << "\n\n";

        std::cout
            << "Approximate viscous contribution:\n";

        std::cout
            << "  Cl_v = "
            << ClViscous
            << "\n";

        std::cout
            << "  Cd_v = "
            << CdViscous
            << "\n\n";

        std::cout
            << "Approximate total:\n";

        std::cout
            << "  Cl = "
            << ClPressure +
               ClViscous
            << "\n";

        std::cout
            << "  Cd = "
            << CdPressure +
               CdViscous
            << "\n\n";

        std::cout
            << "Generated:\n";

        std::cout
            << "  naca_simple_solution.csv\n";

        std::cout
            << "  naca_simple_face_fluxes.csv\n";

        std::cout
            << "  naca_wall_cp.csv\n";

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