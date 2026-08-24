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
// VECTOR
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

bool finiteNumber(double x)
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

    // outward from owner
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

    double u = 0.0;
    double v = 0.0;
    double p = 0.0;

    double aPu = 1.0;
    double aPv = 1.0;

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
// POLYGON GEOMETRY
// ================================================================

void polygonAreaAndCentroid(
    const vector<Vec2>& vertices,
    double& area,
    Vec2& centre)
{
    double twiceSignedArea = 0.0;

    double Cx = 0.0;
    double Cy = 0.0;

    for (
        std::size_t k = 0;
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
// FACE CREATION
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
// CELL ID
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
// BUILD MESH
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

            cell.id = id;
            cell.i = i;
            cell.j = j;

            polygonAreaAndCentroid(
                vertices,
                cell.area,
                cell.centre
            );

            cell.u = Uinf;
            cell.v = Vinf;
            cell.p = 0.0;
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
                .push_back(faceID);

            mesh.cells[neighbour]
                .faceIDs
                .push_back(faceID);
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
                .push_back(faceID);

            mesh.cells[neighbour]
                .faceIDs
                .push_back(faceID);
        }
    }

    // ------------------------------------------------------------
    // WALL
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
            .push_back(faceID);
    }

    // ------------------------------------------------------------
    // FAR FIELD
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
            .push_back(faceID);
    }

    return mesh;
}

// ================================================================
// CONNECTIVITY HELPERS
// ================================================================

Vec2 localAreaVector(
    const Face& face,
    int cellID)
{
    if (face.owner == cellID)
        return face.S;

    if (face.neighbour == cellID)
        return -face.S;

    throw std::runtime_error(
        "Bad face connectivity."
    );
}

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
// INTERPOLATION WEIGHT
// ================================================================

double ownerInterpolationWeight(
    const Mesh& mesh,
    const Face& face)
{
    const Cell& P =
        mesh.cells[face.owner];

    const Cell& N =
        mesh.cells[face.neighbour];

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

    if (
        dP + dN <
        1e-30
    )
    {
        return 0.5;
    }

    return
        dN /
        (dP + dN);
}

// ================================================================
// ORTHOGONAL + NON-ORTHOGONAL FACE DECOMPOSITION
//
// S = E + T
//
// E = d |S|^2 / (d.S)
// ================================================================

void faceDecomposition(
    const Mesh& mesh,
    const Face& face,
    int cellID,
    Vec2& E,
    Vec2& T,
    Vec2& d)
{
    const Cell& P =
        mesh.cells[cellID];

    Vec2 S =
        localAreaVector(
            face,
            cellID
        );

    if (
        face.type ==
        BoundaryType::INTERIOR
    )
    {
        int N =
            otherCell(
                face,
                cellID
            );

        d =
            mesh.cells[N].centre -
            P.centre;
    }
    else
    {
        d =
            face.centre -
            P.centre;
    }

    double dDotS =
        dot(
            d,
            S
        );

    if (
        dDotS <=
        1e-16
    )
    {
        throw std::runtime_error(
            "Bad non-orthogonal geometry."
        );
    }

    E =
        (
            dot(S, S) /
            dDotS
        )
        *
        d;

    T =
        S -
        E;
}

// ================================================================
// ORTHOGONAL DIFFUSION COEFFICIENT
// ================================================================

double diffusionConductance(
    const Mesh& mesh,
    const Face& face,
    int cellID,
    double mu)
{
    Vec2 E;
    Vec2 T;
    Vec2 d;

    faceDecomposition(
        mesh,
        face,
        cellID,
        E,
        T,
        d
    );

    Vec2 S =
        localAreaVector(
            face,
            cellID
        );

    return
        mu *
        dot(S, S) /
        dot(d, S);
}

// ================================================================
// GREEN-GAUSS GRADIENT
//
// Boundary values may be Dirichlet.
// ================================================================

vector<Vec2> scalarGradientDirichlet(
    const Mesh& mesh,
    const vector<double>& phi,
    double wallValue,
    double farfieldValue)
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
                mesh.faces[faceID];

            Vec2 S =
                localAreaVector(
                    face,
                    P.id
                );

            double phiFace;

            if (
                face.type ==
                BoundaryType::INTERIOR
            )
            {
                int N =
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
                    phi[N];
            }

            else if (
                face.type ==
                BoundaryType::WALL
            )
            {
                phiFace =
                    wallValue;
            }

            else
            {
                phiFace =
                    farfieldValue;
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
//
// Zero normal pressure gradient at wall and farfield.
// ================================================================

vector<Vec2> pressureGradient(
    const Mesh& mesh)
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
                mesh.faces[faceID];

            Vec2 S =
                localAreaVector(
                    face,
                    P.id
                );

            double pFace =
                P.p;

            if (
                face.type ==
                BoundaryType::INTERIOR
            )
            {
                int N =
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

                pFace =
                    weightP *
                    P.p
                    +
                    (
                        1.0 -
                        weightP
                    )
                    *
                    mesh.cells[N].p;
            }

            sum =
                sum +
                pFace *
                S;
        }

        gradient[P.id] =
            sum /
            P.area;
    }

    return gradient;
}

// ================================================================
// BOUNDARY-CORRECTED GRADIENT
//
// Force the gradient to satisfy:
//
// grad(phi).d = phi_B - phi_P
// ================================================================

Vec2 correctedBoundaryGradient(
    const Vec2& cellGradient,
    const Vec2& d,
    double phiP,
    double phiBoundary)
{
    double d2 =
        dot(
            d,
            d
        );

    if (
        d2 <
        1e-30
    )
    {
        return cellGradient;
    }

    double correction =
        (
            (
                phiBoundary -
                phiP
            )
            -
            dot(
                cellGradient,
                d
            )
        )
        /
        d2;

    return
        cellGradient +
        correction *
        d;
}

// ================================================================
// FACE GRADIENT FOR EXPLICIT NON-ORTHOGONAL CORRECTION
// ================================================================

Vec2 faceScalarGradient(
    const Mesh& mesh,
    const Face& face,
    int cellID,
    const vector<double>& phi,
    const vector<Vec2>& gradients,
    double wallValue,
    double farfieldValue)
{
    const Cell& P =
        mesh.cells[cellID];

    if (
        face.type ==
        BoundaryType::INTERIOR
    )
    {
        int N =
            otherCell(
                face,
                cellID
            );

        double ownerWeight =
            ownerInterpolationWeight(
                mesh,
                face
            );

        double weightP =
            (
                face.owner ==
                cellID
            )
            ?
            ownerWeight
            :
            1.0 -
            ownerWeight;

        return
            weightP *
            gradients[cellID]
            +
            (
                1.0 -
                weightP
            )
            *
            gradients[N];
    }

    Vec2 d =
        face.centre -
        P.centre;

    double boundaryValue =
        (
            face.type ==
            BoundaryType::WALL
        )
        ?
        wallValue
        :
        farfieldValue;

    return
        correctedBoundaryGradient(
            gradients[cellID],
            d,
            phi[cellID],
            boundaryValue
        );
}

// ================================================================
// INITIAL MASS FLUX
// ================================================================

vector<double> initialFaceMassFlux(
    const Mesh& mesh,
    double rho,
    double Uinf,
    double Vinf)
{
    vector<double> flux(
        mesh.faces.size(),
        0.0
    );

    Vec2 U =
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
            flux[face.id] =
                0.0;
        }
        else
        {
            flux[face.id] =
                rho *
                dot(
                    U,
                    face.S
                );
        }
    }

    return flux;
}

// ================================================================
// MOMENTUM
//
// Adds explicit non-orthogonal diffusion:
// mu grad(phi)_f . T_f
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
    double maximumChange =
        0.0;

    for (
        int sweep = 0;
        sweep < numberOfSweeps;
        ++sweep)
    {
        vector<Vec2> gradP =
            pressureGradient(mesh);

        // ========================================================
        // U MOMENTUM
        // ========================================================

        vector<double> uField(
            mesh.cells.size()
        );

        for (
            const Cell& cell :
            mesh.cells
        )
        {
            uField[cell.id] =
                cell.u;
        }

        vector<Vec2> gradU =
            scalarGradientDirichlet(
                mesh,
                uField,
                0.0,
                Uinf
            );

        for (
            Cell& P :
            mesh.cells
        )
        {
            double aP0 =
                0.0;

            double neighbourSource =
                0.0;

            double source =
                -gradP[P.id].x *
                P.area;

            for (
                int faceID :
                P.faceIDs
            )
            {
                const Face& face =
                    mesh.faces[faceID];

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

                Vec2 E;
                Vec2 T;
                Vec2 d;

                faceDecomposition(
                    mesh,
                    face,
                    P.id,
                    E,
                    T,
                    d
                );

                Vec2 gradFace =
                    faceScalarGradient(
                        mesh,
                        face,
                        P.id,
                        uField,
                        gradU,
                        0.0,
                        Uinf
                    );

                // Explicit non-orthogonal diffusion
                source +=
                    mu *
                    dot(
                        gradFace,
                        T
                    );

                if (
                    face.type ==
                    BoundaryType::INTERIOR
                )
                {
                    int N =
                        otherCell(
                            face,
                            P.id
                        );

                    double aN =
                        D +
                        std::max(
                            -F,
                            0.0
                        );

                    aP0 +=
                        D +
                        std::max(
                            F,
                            0.0
                        );

                    neighbourSource +=
                        aN *
                        mesh.cells[N].u;
                }

                else if (
                    face.type ==
                    BoundaryType::WALL
                )
                {
                    // u_wall = 0
                    aP0 +=
                        D;
                }

                else
                {
                    // farfield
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
                        Uinf;
                }
            }

            if (
                aP0 <= 1e-20
            )
            {
                throw std::runtime_error(
                    "Bad u momentum diagonal."
                );
            }

            double oldU =
                P.u;

            double aP =
                aP0 /
                alphaMomentum;

            double relaxation =
                (
                    1.0 -
                    alphaMomentum
                )
                /
                alphaMomentum
                *
                aP0 *
                oldU;

            double newU =
                (
                    neighbourSource +
                    source +
                    relaxation
                )
                /
                aP;

            if (!finiteNumber(newU))
            {
                throw std::runtime_error(
                    "u momentum diverged."
                );
            }

            P.u =
                newU;

            P.aPu =
                aP;

            P.dU =
                P.area /
                aP;

            maximumChange =
                std::max(
                    maximumChange,
                    std::abs(
                        newU -
                        oldU
                    )
                );
        }

        // ========================================================
        // V MOMENTUM
        // ========================================================

        vector<double> vField(
            mesh.cells.size()
        );

        for (
            const Cell& cell :
            mesh.cells
        )
        {
            vField[cell.id] =
                cell.v;
        }

        vector<Vec2> gradV =
            scalarGradientDirichlet(
                mesh,
                vField,
                0.0,
                Vinf
            );

        for (
            Cell& P :
            mesh.cells
        )
        {
            double aP0 =
                0.0;

            double neighbourSource =
                0.0;

            double source =
                -gradP[P.id].y *
                P.area;

            for (
                int faceID :
                P.faceIDs
            )
            {
                const Face& face =
                    mesh.faces[faceID];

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

                Vec2 E;
                Vec2 T;
                Vec2 d;

                faceDecomposition(
                    mesh,
                    face,
                    P.id,
                    E,
                    T,
                    d
                );

                Vec2 gradFace =
                    faceScalarGradient(
                        mesh,
                        face,
                        P.id,
                        vField,
                        gradV,
                        0.0,
                        Vinf
                    );

                source +=
                    mu *
                    dot(
                        gradFace,
                        T
                    );

                if (
                    face.type ==
                    BoundaryType::INTERIOR
                )
                {
                    int N =
                        otherCell(
                            face,
                            P.id
                        );

                    double aN =
                        D +
                        std::max(
                            -F,
                            0.0
                        );

                    aP0 +=
                        D +
                        std::max(
                            F,
                            0.0
                        );

                    neighbourSource +=
                        aN *
                        mesh.cells[N].v;
                }

                else if (
                    face.type ==
                    BoundaryType::WALL
                )
                {
                    aP0 +=
                        D;
                }

                else
                {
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
                        Vinf;
                }
            }

            if (
                aP0 <= 1e-20
            )
            {
                throw std::runtime_error(
                    "Bad v momentum diagonal."
                );
            }

            double oldV =
                P.v;

            double aP =
                aP0 /
                alphaMomentum;

            double relaxation =
                (
                    1.0 -
                    alphaMomentum
                )
                /
                alphaMomentum
                *
                aP0 *
                oldV;

            double newV =
                (
                    neighbourSource +
                    source +
                    relaxation
                )
                /
                aP;

            if (!finiteNumber(newV))
            {
                throw std::runtime_error(
                    "v momentum diverged."
                );
            }

            P.v =
                newV;

            P.aPv =
                aP;

            P.dV =
                P.area /
                aP;

            maximumChange =
                std::max(
                    maximumChange,
                    std::abs(
                        newV -
                        oldV
                    )
                );
        }
    }

    return maximumChange;
}

// ================================================================
// PRESSURE GRADIENT AS SCALAR FIELD
// ================================================================

vector<Vec2> pressureGradientFromField(
    const Mesh& mesh,
    const vector<double>& pressure)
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
                mesh.faces[faceID];

            Vec2 S =
                localAreaVector(
                    face,
                    P.id
                );

            double pf =
                pressure[P.id];

            if (
                face.type ==
                BoundaryType::INTERIOR
            )
            {
                int N =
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

                pf =
                    weightP *
                    pressure[P.id]
                    +
                    (
                        1.0 -
                        weightP
                    )
                    *
                    pressure[N];
            }

            sum =
                sum +
                pf *
                S;
        }

        gradient[P.id] =
            sum /
            P.area;
    }

    return gradient;
}

// ================================================================
// RHIE-CHOW
// ================================================================

vector<double> rhieChowMassFlux(
    const Mesh& mesh,
    double rho,
    double Uinf,
    double Vinf)
{
    vector<double> flux(
        mesh.faces.size(),
        0.0
    );

    vector<Vec2> gradP =
        pressureGradient(mesh);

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
            flux[face.id] =
                0.0;

            continue;
        }

        if (
            face.type ==
            BoundaryType::FARFIELD
        )
        {
            flux[face.id] =
                rho *
                (
                    Uinf *
                    face.S.x
                    +
                    Vinf *
                    face.S.y
                );

            continue;
        }

        const Cell& P =
            mesh.cells[face.owner];

        const Cell& N =
            mesh.cells[face.neighbour];

        double wP =
            ownerInterpolationWeight(
                mesh,
                face
            );

        double wN =
            1.0 -
            wP;

        Vec2 Ubar =
        {
            wP * P.u +
            wN * N.u,

            wP * P.v +
            wN * N.v
        };

        double dUface =
            wP * P.dU +
            wN * N.dU;

        double dVface =
            wP * P.dV +
            wN * N.dV;

        Vec2 gradBar =
            wP *
            gradP[P.id]
            +
            wN *
            gradP[N.id];

        Vec2 d =
            N.centre -
            P.centre;

        double dDotS =
            dot(
                d,
                face.S
            );

        if (
            dDotS <=
            1e-16
        )
        {
            throw std::runtime_error(
                "Bad Rhie-Chow geometry."
            );
        }

        Vec2 directGradient =
            (
                (
                    N.p -
                    P.p
                )
                /
                dDotS
            )
            *
            face.S;

        Vec2 Uf =
        {
            Ubar.x
            +
            dUface *
            (
                gradBar.x -
                directGradient.x
            ),

            Ubar.y
            +
            dVface *
            (
                gradBar.y -
                directGradient.y
            )
        };

        flux[face.id] =
            rho *
            dot(
                Uf,
                face.S
            );

        if (
            !finiteNumber(
                flux[face.id]
            )
        )
        {
            throw std::runtime_error(
                "Rhie-Chow produced NaN."
            );
        }
    }

    return flux;
}

// ================================================================
// PRESSURE CORRECTION COEFFICIENT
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
            mesh.cells[face.owner];

        const Cell& N =
            mesh.cells[face.neighbour];

        double wP =
            ownerInterpolationWeight(
                mesh,
                face
            );

        double wN =
            1.0 -
            wP;

        double dUface =
            wP * P.dU +
            wN * N.dU;

        double dVface =
            wP * P.dV +
            wN * N.dV;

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
                "Bad pressure correction geometry."
            );
        }

        double c =
            rho *
            (
                dUface *
                face.S.x *
                face.S.x
                +
                dVface *
                face.S.y *
                face.S.y
            )
            /
            denominator;

        if (
            c <= 0.0 ||
            !finiteNumber(c)
        )
        {
            throw std::runtime_error(
                "Bad pressure coefficient."
            );
        }

        coefficient[face.id] =
            c;
    }

    return coefficient;
}

// ================================================================
// MASS RESIDUAL
// ================================================================

void calculateMassResidual(
    const Mesh& mesh,
    const vector<double>& flux,
    vector<double>& residual,
    double& maxResidual,
    double& totalResidual)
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
            flux[face.id];

        residual[face.owner] +=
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

    maxResidual =
        0.0;

    totalResidual =
        0.0;

    for (
        double r :
        residual
    )
    {
        if (!finiteNumber(r))
        {
            throw std::runtime_error(
                "Non-finite continuity residual."
            );
        }

        maxResidual =
            std::max(
                maxResidual,
                std::abs(r)
            );

        totalResidual +=
            std::abs(r);
    }
}

// ================================================================
// PRESSURE CORRECTION SOLVER
// ================================================================

int solvePressureCorrection(
    const Mesh& mesh,
    const vector<double>& massFlux,
    const vector<double>& coefficient,
    vector<double>& pPrime,
    double tolerance,
    int maxIterations,
    double omega,
    double& finalChange)
{
    vector<double> residual;

    double maxResidual;
    double totalResidual;

    calculateMassResidual(
        mesh,
        massFlux,
        residual,
        maxResidual,
        totalResidual
    );

    pPrime.assign(
        mesh.cells.size(),
        0.0
    );

    int reference =
        cellID(
            0,
            mesh.Nr - 1,
            mesh.Nr
        );

    finalChange =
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
                reference
            )
            {
                pPrime[P.id] =
                    0.0;

                continue;
            }

            double aP =
                0.0;

            double rhs =
                -residual[P.id];

            for (
                int faceID :
                P.faceIDs
            )
            {
                const Face& face =
                    mesh.faces[faceID];

                if (
                    face.type !=
                    BoundaryType::INTERIOR
                )
                {
                    continue;
                }

                int N =
                    otherCell(
                        face,
                        P.id
                    );

                double aN =
                    coefficient[faceID];

                aP +=
                    aN;

                rhs +=
                    aN *
                    pPrime[N];
            }

            if (
                aP <=
                1e-30
            )
            {
                throw std::runtime_error(
                    "Zero pressure correction diagonal."
                );
            }

            double gs =
                rhs /
                aP;

            double old =
                pPrime[P.id];

            pPrime[P.id] =
                old +
                omega *
                (
                    gs -
                    old
                );

            if (
                !finiteNumber(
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
                        old
                    )
                );
        }

        finalChange =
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
// SIMPLE FIELD CORRECTION
// ================================================================

void correctFields(
    Mesh& mesh,
    vector<double>& flux,
    const vector<double>& coefficient,
    const vector<double>& pPrime,
    double alphaPressure)
{
    vector<Vec2> gradPrime =
        pressureGradientFromField(
            mesh,
            pPrime
        );

    for (
        Cell& P :
        mesh.cells
    )
    {
        P.p +=
            alphaPressure *
            pPrime[P.id];

        P.u -=
            P.dU *
            gradPrime[P.id].x;

        P.v -=
            P.dV *
            gradPrime[P.id].y;

        if (
            !finiteNumber(P.u) ||
            !finiteNumber(P.v) ||
            !finiteNumber(P.p)
        )
        {
            throw std::runtime_error(
                "Field correction diverged."
            );
        }
    }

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
            flux[face.id] +=
                coefficient[face.id]
                *
                (
                    pPrime[face.owner]
                    -
                    pPrime[face.neighbour]
                );
        }

        else if (
            face.type ==
            BoundaryType::WALL
        )
        {
            flux[face.id] =
                0.0;
        }
    }
}

// ================================================================
// PRESSURE GAUGE
// ================================================================

void normalisePressure(
    Mesh& mesh)
{
    double sum =
        0.0;

    int count =
        0;

    for (
        const Cell& P :
        mesh.cells
    )
    {
        if (
            P.j ==
            mesh.Nr - 1
        )
        {
            sum +=
                P.p;

            ++count;
        }
    }

    double mean =
        sum /
        static_cast<double>(
            count
        );

    for (
        Cell& P :
        mesh.cells
    )
    {
        P.p -=
            mean;
    }
}

// ================================================================
// IMPROVED WALL FORCES
//
// Uses complete laminar viscous stress tensor.
// ================================================================

void calculateForces(
    const Mesh& mesh,
    double rho,
    double UinfMagnitude,
    double Uinf,
    double Vinf,
    double alpha,
    double mu,
    double chord,
    double& ClP,
    double& CdP,
    double& ClV,
    double& CdV)
{
    vector<double> uField(
        mesh.cells.size()
    );

    vector<double> vField(
        mesh.cells.size()
    );

    for (
        const Cell& P :
        mesh.cells
    )
    {
        uField[P.id] =
            P.u;

        vField[P.id] =
            P.v;
    }

    vector<Vec2> gradU =
        scalarGradientDirichlet(
            mesh,
            uField,
            0.0,
            Uinf
        );

    vector<Vec2> gradV =
        scalarGradientDirichlet(
            mesh,
            vField,
            0.0,
            Vinf
        );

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

    double q =
        0.5 *
        rho *
        UinfMagnitude *
        UinfMagnitude;

    std::ofstream cpFile(
        "naca_wall_cp_nonorth.csv"
    );

    cpFile
        << "face_id,x,y,p,cp,tau_x,tau_y\n";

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
            mesh.cells[face.owner];

        Vec2 d =
            face.centre -
            P.centre;

        Vec2 gradUwall =
            correctedBoundaryGradient(
                gradU[P.id],
                d,
                P.u,
                0.0
            );

        Vec2 gradVwall =
            correctedBoundaryGradient(
                gradV[P.id],
                d,
                P.v,
                0.0
            );

        // --------------------------------------------------------
        // VISCOUS STRESS TENSOR
        // --------------------------------------------------------

        double tauXX =
            2.0 *
            mu *
            gradUwall.x;

        double tauXY =
            mu *
            (
                gradUwall.y +
                gradVwall.x
            );

        double tauYY =
            2.0 *
            mu *
            gradVwall.y;

        Vec2 nFluid =
            face.S /
            face.length;

        // Viscous traction acting ON FLUID
        Vec2 tractionFluid =
        {
            tauXX *
            nFluid.x
            +
            tauXY *
            nFluid.y,

            tauXY *
            nFluid.x
            +
            tauYY *
            nFluid.y
        };

        // Force on BODY is opposite.
        Vec2 bodyViscousForce =
            -face.length *
            tractionFluid;

        viscousForce =
            viscousForce +
            bodyViscousForce;

        // --------------------------------------------------------
        // PRESSURE FORCE ON BODY
        //
        // face.S points outward from fluid and into body.
        // --------------------------------------------------------

        double wallPressure =
            P.p;

        Vec2 localPressureForce =
            wallPressure *
            face.S;

        pressureForce =
            pressureForce +
            localPressureForce;

        double Cp =
            wallPressure /
            q;

        cpFile
            << face.id << ","
            << face.centre.x << ","
            << face.centre.y << ","
            << wallPressure << ","
            << Cp << ","
            << bodyViscousForce.x << ","
            << bodyViscousForce.y
            << "\n";
    }

    cpFile.close();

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

    CdP =
        dot(
            pressureForce,
            dragDirection
        )
        /
        (
            q *
            chord
        );

    ClP =
        dot(
            pressureForce,
            liftDirection
        )
        /
        (
            q *
            chord
        );

    CdV =
        dot(
            viscousForce,
            dragDirection
        )
        /
        (
            q *
            chord
        );

    ClV =
        dot(
            viscousForce,
            liftDirection
        )
        /
        (
            q *
            chord
        );
}

// ================================================================
// NON-ORTHOGONALITY DIAGNOSTIC
// ================================================================

double maximumNonOrthogonality(
    const Mesh& mesh)
{
    const double pi =
        std::acos(-1.0);

    double maximum =
        0.0;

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

        Vec2 d =
            mesh.cells[
                face.neighbour
            ].centre
            -
            mesh.cells[
                face.owner
            ].centre;

        double cosine =
            dot(
                d,
                face.S
            )
            /
            (
                magnitude(d) *
                magnitude(face.S)
            );

        cosine =
            std::clamp(
                cosine,
                -1.0,
                1.0
            );

        double angle =
            std::acos(
                std::abs(cosine)
            )
            *
            180.0 /
            pi;

        maximum =
            std::max(
                maximum,
                angle
            );
    }

    return maximum;
}

// ================================================================
// MAIN
// ================================================================

int main()
{
    try
    {
        // ========================================================
        // PHYSICS
        // ========================================================

        const string meshFile =
            "ogrid_v2.csv";

        const double rho =
            1.0;

        const double chord =
            1.0;

        const double speedInf =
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
            speedInf *
            std::cos(alpha);

        const double Vinf =
            speedInf *
            std::sin(alpha);

        // Still the laminar development case.
        const double Re =
            100.0;

        const double mu =
            rho *
            speedInf *
            chord /
            Re;

        // ========================================================
        // SIMPLE SETTINGS
        // ========================================================

        // Slightly more conservative because explicit
        // non-orthogonal terms have now been introduced.
        const double alphaMomentum =
            0.45;

        const double alphaPressure =
            0.20;

        const int momentumInnerSweeps =
            2;

        const int maxSimpleIterations =
            12000;

        const double massTolerance =
            1e-9;

        const double velocityTolerance =
            1e-8;

        const double pressureTolerance =
            1e-7;

        // ========================================================
        // MESH
        // ========================================================

        Mesh mesh =
            buildMesh(
                meshFile,
                Uinf,
                Vinf
            );

        std::cout
            << "\nNACA SIMPLE WITH NON-ORTHOGONAL CORRECTION\n";

        std::cout
            << "Maximum interior non-orthogonality = "
            << maximumNonOrthogonality(mesh)
            << " degrees\n\n";

        vector<double> massFlux =
            initialFaceMassFlux(
                mesh,
                rho,
                Uinf,
                Vinf
            );

        vector<double> pPrime;

        bool converged =
            false;

        int finalIteration =
            0;

        double finalMaxMass =
            1e30;

        double finalTotalMass =
            1e30;

        double finalVelocityChange =
            1e30;

        double finalPPrime =
            1e30;

        // ========================================================
        // SIMPLE LOOP
        // ========================================================

        for (
            int iteration = 1;
            iteration <= maxSimpleIterations;
            ++iteration)
        {
            finalIteration =
                iteration;

            vector<double> oldU(
                mesh.cells.size()
            );

            vector<double> oldV(
                mesh.cells.size()
            );

            for (
                const Cell& P :
                mesh.cells
            )
            {
                oldU[P.id] =
                    P.u;

                oldV[P.id] =
                    P.v;
            }

            // ----------------------------------------------------
            // Momentum
            // ----------------------------------------------------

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

            // ----------------------------------------------------
            // Rhie-Chow provisional flux
            // ----------------------------------------------------

            vector<double> provisionalFlux =
                rhieChowMassFlux(
                    mesh,
                    rho,
                    Uinf,
                    Vinf
                );

            vector<double> pCoefficient =
                pressureFaceCoefficient(
                    mesh,
                    rho
                );

            // ----------------------------------------------------
            // Pressure correction
            // ----------------------------------------------------

            double pressureSolverChange =
                0.0;

            solvePressureCorrection(
                mesh,
                provisionalFlux,
                pCoefficient,
                pPrime,
                1e-8,
                300,
                1.7,
                pressureSolverChange
            );

            // ----------------------------------------------------
            // Correct
            // ----------------------------------------------------

            correctFields(
                mesh,
                provisionalFlux,
                pCoefficient,
                pPrime,
                alphaPressure
            );

            normalisePressure(mesh);

            massFlux =
                provisionalFlux;

            // ----------------------------------------------------
            // Continuity
            // ----------------------------------------------------

            vector<double> residual;

            calculateMassResidual(
                mesh,
                massFlux,
                residual,
                finalMaxMass,
                finalTotalMass
            );

            // ----------------------------------------------------
            // Velocity change
            // ----------------------------------------------------

            finalVelocityChange =
                0.0;

            for (
                const Cell& P :
                mesh.cells
            )
            {
                double change =
                    std::hypot(
                        P.u -
                        oldU[P.id],

                        P.v -
                        oldV[P.id]
                    );

                finalVelocityChange =
                    std::max(
                        finalVelocityChange,
                        change
                    );
            }

            // ----------------------------------------------------
            // p'
            // ----------------------------------------------------

            finalPPrime =
                0.0;

            for (
                double pp :
                pPrime
            )
            {
                finalPPrime =
                    std::max(
                        finalPPrime,
                        std::abs(pp)
                    );
            }

            if (
                !finiteNumber(finalMaxMass) ||
                !finiteNumber(finalVelocityChange) ||
                !finiteNumber(finalPPrime)
            )
            {
                throw std::runtime_error(
                    "Non-orthogonal SIMPLE diverged."
                );
            }

            if (
                iteration == 1 ||
                iteration % 100 == 0
            )
            {
                std::cout
                    << "Iteration "
                    << iteration

                    << "   max mass = "
                    << finalMaxMass

                    << "   total = "
                    << finalTotalMass

                    << "   max dU = "
                    << finalVelocityChange

                    << "   max p' = "
                    << finalPPrime

                    << "   momentum = "
                    << momentumChange

                    << "\n";
            }

            if (
                finalMaxMass <
                massTolerance

                &&
                finalVelocityChange <
                velocityTolerance

                &&
                finalPPrime <
                pressureTolerance
            )
            {
                converged =
                    true;

                break;
            }
        }

        // ========================================================
        // FINAL RESIDUAL
        // ========================================================

        vector<double> finalResidual;

        double maxMass;
        double totalMass;

        calculateMassResidual(
            mesh,
            massFlux,
            finalResidual,
            maxMass,
            totalMass
        );

        // ========================================================
        // FORCE CALCULATION
        // ========================================================

        double ClP = 0.0;
        double CdP = 0.0;

        double ClV = 0.0;
        double CdV = 0.0;

        calculateForces(
            mesh,
            rho,
            speedInf,
            Uinf,
            Vinf,
            alpha,
            mu,
            chord,
            ClP,
            CdP,
            ClV,
            CdV
        );

        // ========================================================
        // FIELD EXTREMA
        // ========================================================

        double minU =
            std::numeric_limits<double>::max();

        double maxU =
            -std::numeric_limits<double>::max();

        double minV =
            std::numeric_limits<double>::max();

        double maxV =
            -std::numeric_limits<double>::max();

        double minSpeed =
            std::numeric_limits<double>::max();

        double maxSpeed =
            -std::numeric_limits<double>::max();

        double minP =
            std::numeric_limits<double>::max();

        double maxP =
            -std::numeric_limits<double>::max();

        for (
            const Cell& P :
            mesh.cells
        )
        {
            double speed =
                std::hypot(
                    P.u,
                    P.v
                );

            minU =
                std::min(
                    minU,
                    P.u
                );

            maxU =
                std::max(
                    maxU,
                    P.u
                );

            minV =
                std::min(
                    minV,
                    P.v
                );

            maxV =
                std::max(
                    maxV,
                    P.v
                );

            minSpeed =
                std::min(
                    minSpeed,
                    speed
                );

            maxSpeed =
                std::max(
                    maxSpeed,
                    speed
                );

            minP =
                std::min(
                    minP,
                    P.p
                );

            maxP =
                std::max(
                    maxP,
                    P.p
                );
        }

        // ========================================================
        // EXPORT SOLUTION
        // ========================================================

        std::ofstream solutionFile(
            "naca_simple_nonorth_solution.csv"
        );

        solutionFile
            << "cell_id,i,j,x,y,area,u,v,p,speed,mass_residual\n";

        solutionFile
            << std::setprecision(15);

        for (
            const Cell& P :
            mesh.cells
        )
        {
            solutionFile
                << P.id << ","
                << P.i << ","
                << P.j << ","
                << P.centre.x << ","
                << P.centre.y << ","
                << P.area << ","
                << P.u << ","
                << P.v << ","
                << P.p << ","
                << std::hypot(
                    P.u,
                    P.v
                ) << ","
                << finalResidual[P.id]
                << "\n";
        }

        solutionFile.close();

        // ========================================================
        // REPORT
        // ========================================================

        std::cout
            << "\n============================================\n";

        std::cout
            << "NACA 0012 SIMPLE - NON-ORTHOGONAL VERSION\n";

        std::cout
            << "============================================\n\n";

        std::cout
            << "Re = "
            << Re
            << "\n";

        std::cout
            << "alpha = "
            << alphaDegrees
            << " degrees\n";

        std::cout
            << "Cells = "
            << mesh.cells.size()
            << "\n\n";

        std::cout
            << "STATUS: "
            << (
                converged
                ?
                "CONVERGED"
                :
                "MAX ITERATIONS"
            )
            << "\n";

        std::cout
            << "SIMPLE iterations: "
            << finalIteration
            << "\n";

        std::cout
            << "Maximum mass residual: "
            << maxMass
            << "\n";

        std::cout
            << "Total mass residual: "
            << totalMass
            << "\n";

        std::cout
            << "Maximum velocity change: "
            << finalVelocityChange
            << "\n";

        std::cout
            << "Maximum p' correction: "
            << finalPPrime
            << "\n\n";

        std::cout
            << "u range: "
            << minU
            << " to "
            << maxU
            << "\n";

        std::cout
            << "v range: "
            << minV
            << " to "
            << maxV
            << "\n";

        std::cout
            << "speed range: "
            << minSpeed
            << " to "
            << maxSpeed
            << "\n";

        std::cout
            << "pressure range: "
            << minP
            << " to "
            << maxP
            << "\n\n";

        std::cout
            << "PRESSURE FORCES\n";

        std::cout
            << "Cl_p = "
            << ClP
            << "\n";

        std::cout
            << "Cd_p = "
            << CdP
            << "\n\n";

        std::cout
            << "VISCOUS FORCES - FULL STRESS TENSOR\n";

        std::cout
            << "Cl_v = "
            << ClV
            << "\n";

        std::cout
            << "Cd_v = "
            << CdV
            << "\n\n";

        std::cout
            << "TOTAL\n";

        std::cout
            << "Cl = "
            << ClP + ClV
            << "\n";

        std::cout
            << "Cd = "
            << CdP + CdV
            << "\n\n";

        std::cout
            << "Generated:\n";

        std::cout
            << "  naca_simple_nonorth_solution.csv\n";

        std::cout
            << "  naca_wall_cp_nonorth.csv\n";

        std::cout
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