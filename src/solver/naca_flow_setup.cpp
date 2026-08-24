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
// BASIC VECTOR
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
// BOUNDARY TYPE
// ================================================================

enum class BoundaryType
{
    INTERIOR,
    WALL,
    FARFIELD
};

string boundaryName(BoundaryType type)
{
    if (type == BoundaryType::WALL)
        return "wall";

    if (type == BoundaryType::FARFIELD)
        return "farfield";

    return "interior";
}

// ================================================================
// GLOBAL FACE
//
// Every physical face is stored ONCE.
//
// S points outward from the OWNER cell.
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

    // IDs of its four global faces
    vector<int> faceIDs;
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

    if (std::abs(twiceSignedArea) < 1e-20)
    {
        throw std::runtime_error(
            "Degenerate cell encountered."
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
        std::abs(twiceSignedArea);
}

// ================================================================
// MAKE FACE
//
// A -> B defines the geometric edge.
//
// We then orient S so that it points AWAY from the owner cell.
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
//
// Expected:
//
// i,j,x,y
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
                    "Missing O-grid node."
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
        // 1. READ MESH
        // ========================================================

        const string meshFile =
            "ogrid_v2.csv";

        int Ni = 0;
        int Nj = 0;

        auto grid =
            readGrid(
                meshFile,
                Ni,
                Nj
            );

        const int Nc =
            Ni;

        const int Nr =
            Nj - 1;

        const int totalCells =
            Nc * Nr;

        // ========================================================
        // 2. PHYSICAL PARAMETERS
        // ========================================================

        const double rho =
            1.0;

        const double chord =
            1.0;

        const double UinfMagnitude =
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
            UinfMagnitude *
            std::cos(alpha);

        const double Vinf =
            UinfMagnitude *
            std::sin(alpha);

        // Development Reynolds number.
        //
        // NOT the final high-Re NACA case.
        const double ReynoldsNumber =
            100.0;

        const double mu =
            rho *
            UinfMagnitude *
            chord /
            ReynoldsNumber;

        const double farfieldPressure =
            0.0;

        // ========================================================
        // 3. BUILD CELLS FIRST
        // ========================================================

        vector<Cell> cells(
            totalCells
        );

        for (int i = 0; i < Nc; ++i)
        {
            int iNext =
                (i + 1) % Nc;

            for (int j = 0; j < Nr; ++j)
            {
                int id =
                    cellID(
                        i,
                        j,
                        Nr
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

                cells[id].id =
                    id;

                cells[id].i =
                    i;

                cells[id].j =
                    j;

                polygonAreaAndCentroid(
                    vertices,
                    cells[id].area,
                    cells[id].centre
                );

                // -----------------------------------------------
                // Initial field
                //
                // Start the domain at freestream velocity.
                // -----------------------------------------------

                cells[id].u =
                    Uinf;

                cells[id].v =
                    Vinf;

                cells[id].p =
                    farfieldPressure;
            }
        }

        // ========================================================
        // 4. BUILD GLOBAL FACES
        // ========================================================

        vector<Face> faces;

        // --------------------------------------------------------
        // A. CIRCUMFERENTIAL INTERIOR FACES
        //
        // These run radially outward.
        //
        // Includes periodic seam automatically.
        // --------------------------------------------------------

        for (int i = 0; i < Nc; ++i)
        {
            int iNext =
                (i + 1) % Nc;

            for (int j = 0; j < Nr; ++j)
            {
                int owner =
                    cellID(
                        i,
                        j,
                        Nr
                    );

                int neighbour =
                    cellID(
                        iNext,
                        j,
                        Nr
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

                int faceId =
                    static_cast<int>(
                        faces.size()
                    );

                Face face =
                    makeFace(
                        faceId,
                        owner,
                        neighbour,
                        A,
                        B,
                        cells[owner].centre,
                        BoundaryType::INTERIOR
                    );

                faces.push_back(face);

                cells[owner].faceIDs.push_back(
                    faceId
                );

                cells[neighbour].faceIDs.push_back(
                    faceId
                );
            }
        }

        // --------------------------------------------------------
        // B. RADIAL INTERIOR FACES
        //
        // Between radial layers.
        // --------------------------------------------------------

        for (int i = 0; i < Nc; ++i)
        {
            int iNext =
                (i + 1) % Nc;

            for (int j = 0; j < Nr - 1; ++j)
            {
                int owner =
                    cellID(
                        i,
                        j,
                        Nr
                    );

                int neighbour =
                    cellID(
                        i,
                        j + 1,
                        Nr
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

                int faceId =
                    static_cast<int>(
                        faces.size()
                    );

                Face face =
                    makeFace(
                        faceId,
                        owner,
                        neighbour,
                        A,
                        B,
                        cells[owner].centre,
                        BoundaryType::INTERIOR
                    );

                faces.push_back(face);

                cells[owner].faceIDs.push_back(
                    faceId
                );

                cells[neighbour].faceIDs.push_back(
                    faceId
                );
            }
        }

        // --------------------------------------------------------
        // C. AIRFOIL WALL
        // --------------------------------------------------------

        for (int i = 0; i < Nc; ++i)
        {
            int iNext =
                (i + 1) % Nc;

            int owner =
                cellID(
                    i,
                    0,
                    Nr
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

            int faceId =
                static_cast<int>(
                    faces.size()
                );

            Face face =
                makeFace(
                    faceId,
                    owner,
                    -1,
                    A,
                    B,
                    cells[owner].centre,
                    BoundaryType::WALL
                );

            faces.push_back(face);

            cells[owner].faceIDs.push_back(
                faceId
            );
        }

        // --------------------------------------------------------
        // D. FAR FIELD
        // --------------------------------------------------------

        for (int i = 0; i < Nc; ++i)
        {
            int iNext =
                (i + 1) % Nc;

            int owner =
                cellID(
                    i,
                    Nr - 1,
                    Nr
                );

            Vec2 A =
            {
                grid[i][Nj - 1].x,
                grid[i][Nj - 1].y
            };

            Vec2 B =
            {
                grid[iNext][Nj - 1].x,
                grid[iNext][Nj - 1].y
            };

            int faceId =
                static_cast<int>(
                    faces.size()
                );

            Face face =
                makeFace(
                    faceId,
                    owner,
                    -1,
                    A,
                    B,
                    cells[owner].centre,
                    BoundaryType::FARFIELD
                );

            faces.push_back(face);

            cells[owner].faceIDs.push_back(
                faceId
            );
        }

        // ========================================================
        // 5. CONNECTIVITY CHECKS
        // ========================================================

        int interiorFaces = 0;
        int wallFaces = 0;
        int farfieldFaces = 0;

        int invalidInteriorFaces = 0;

        for (const Face& face : faces)
        {
            if (
                face.type ==
                BoundaryType::INTERIOR
            )
            {
                ++interiorFaces;

                if (
                    face.owner < 0 ||
                    face.neighbour < 0
                )
                {
                    ++invalidInteriorFaces;
                }
            }

            else if (
                face.type ==
                BoundaryType::WALL
            )
            {
                ++wallFaces;
            }

            else if (
                face.type ==
                BoundaryType::FARFIELD
            )
            {
                ++farfieldFaces;
            }
        }

        int cellsWithoutFourFaces =
            0;

        for (const Cell& cell : cells)
        {
            if (cell.faceIDs.size() != 4)
            {
                ++cellsWithoutFourFaces;
            }
        }

        // ========================================================
        // 6. GLOBAL FACE CONSERVATION TEST
        //
        // Give every face the same uniform velocity.
        //
        // Interior flux is added to owner and subtracted from
        // neighbour.
        //
        // If connectivity is correct, all internal contributions
        // cancel exactly.
        // ========================================================

        vector<double> cellResidual(
            totalCells,
            0.0
        );

        double totalInternalFluxCancellation =
            0.0;

        Vec2 uniformVelocity =
        {
            Uinf,
            Vinf
        };

        for (const Face& face : faces)
        {
            // For this purely geometric test we deliberately use
            // uniform velocity on every face, including boundaries.

            double F =
                rho *
                dot(
                    uniformVelocity,
                    face.S
                );

            cellResidual[face.owner] +=
                F;

            if (
                face.neighbour >= 0
            )
            {
                cellResidual[face.neighbour] -=
                    F;

                // Pair cancels globally
                totalInternalFluxCancellation +=
                    F - F;
            }
        }

        double maximumUniformResidual =
            0.0;

        double totalUniformResidual =
            0.0;

        for (double r : cellResidual)
        {
            maximumUniformResidual =
                std::max(
                    maximumUniformResidual,
                    std::abs(r)
                );

            totalUniformResidual +=
                std::abs(r);
        }

        // ========================================================
        // 7. BOUNDARY VECTOR CLOSURE
        //
        // Sum of all OUTWARD boundary area vectors for the annular
        // fluid domain should be zero.
        // ========================================================

        Vec2 boundarySum =
        {
            0.0,
            0.0
        };

        for (const Face& face : faces)
        {
            if (
                face.type !=
                BoundaryType::INTERIOR
            )
            {
                boundarySum =
                    boundarySum +
                    face.S;
            }
        }

        double boundaryClosure =
            magnitude(
                boundarySum
            );

        // ========================================================
        // 8. PHYSICAL BOUNDARY-CONDITION TEST
        //
        // WALL:
        // Uf = (0,0)
        //
        // Therefore normal mass flux must be exactly zero.
        //
        // FAR FIELD:
        // Uf = Uinf
        // ========================================================

        double maximumWallMassFlux =
            0.0;

        double farfieldNetMassFlux =
            0.0;

        for (const Face& face : faces)
        {
            if (
                face.type ==
                BoundaryType::WALL
            )
            {
                Vec2 wallVelocity =
                {
                    0.0,
                    0.0
                };

                double F =
                    rho *
                    dot(
                        wallVelocity,
                        face.S
                    );

                maximumWallMassFlux =
                    std::max(
                        maximumWallMassFlux,
                        std::abs(F)
                    );
            }

            if (
                face.type ==
                BoundaryType::FARFIELD
            )
            {
                double F =
                    rho *
                    dot(
                        uniformVelocity,
                        face.S
                    );

                farfieldNetMassFlux +=
                    F;
            }
        }

        // ========================================================
        // 9. EXPORT CELL FIELD
        // ========================================================

        std::ofstream cellFile(
            "naca_initial_cells.csv"
        );

        cellFile
            << "cell_id,"
            << "i,"
            << "j,"
            << "x,"
            << "y,"
            << "area,"
            << "u,"
            << "v,"
            << "p,"
            << "number_of_faces\n";

        cellFile
            << std::setprecision(15);

        for (const Cell& cell : cells)
        {
            cellFile
                << cell.id << ","
                << cell.i << ","
                << cell.j << ","
                << cell.centre.x << ","
                << cell.centre.y << ","
                << cell.area << ","
                << cell.u << ","
                << cell.v << ","
                << cell.p << ","
                << cell.faceIDs.size()
                << "\n";
        }

        cellFile.close();

        // ========================================================
        // 10. EXPORT GLOBAL FACE LIST
        // ========================================================

        std::ofstream faceFile(
            "naca_faces.csv"
        );

        faceFile
            << "face_id,"
            << "owner,"
            << "neighbour,"
            << "boundary_type,"
            << "x,"
            << "y,"
            << "Sx,"
            << "Sy,"
            << "length\n";

        faceFile
            << std::setprecision(15);

        for (const Face& face : faces)
        {
            faceFile
                << face.id << ","
                << face.owner << ","
                << face.neighbour << ","
                << boundaryName(face.type) << ","
                << face.centre.x << ","
                << face.centre.y << ","
                << face.S.x << ","
                << face.S.y << ","
                << face.length
                << "\n";
        }

        faceFile.close();

        // ========================================================
        // 11. REPORT
        // ========================================================

        std::cout
            << "\n============================================\n";

        std::cout
            << "NACA 0012 FLOW SOLVER\n";

        std::cout
            << "STAGE 2: GLOBAL FACE TOPOLOGY + FIELDS\n";

        std::cout
            << "============================================\n\n";

        std::cout
            << "Mesh:\n";

        std::cout
            << "  Cells = "
            << totalCells
            << "\n";

        std::cout
            << "  Global faces = "
            << faces.size()
            << "\n\n";

        std::cout
            << "Face types:\n";

        std::cout
            << "  Interior = "
            << interiorFaces
            << "\n";

        std::cout
            << "  Wall = "
            << wallFaces
            << "\n";

        std::cout
            << "  Farfield = "
            << farfieldFaces
            << "\n\n";

        std::cout
            << "Connectivity:\n";

        std::cout
            << "  Invalid interior faces = "
            << invalidInteriorFaces
            << "\n";

        std::cout
            << "  Cells without four faces = "
            << cellsWithoutFourFaces
            << "\n\n";

        std::cout
            << "Freestream:\n";

        std::cout
            << "  alpha = "
            << alphaDegrees
            << " degrees\n";

        std::cout
            << "  Uinf = "
            << Uinf
            << "\n";

        std::cout
            << "  Vinf = "
            << Vinf
            << "\n";

        std::cout
            << "  Re = "
            << ReynoldsNumber
            << "\n";

        std::cout
            << "  mu = "
            << mu
            << "\n\n";

        std::cout
            << "GLOBAL GEOMETRY TESTS\n";

        std::cout
            << "Boundary vector closure: "
            << boundaryClosure
            << "\n";

        std::cout
            << "Uniform-flow max cell residual: "
            << maximumUniformResidual
            << "\n";

        std::cout
            << "Uniform-flow total abs residual: "
            << totalUniformResidual
            << "\n\n";

        std::cout
            << "BOUNDARY CONDITIONS\n";

        std::cout
            << "Maximum wall mass flux: "
            << maximumWallMassFlux
            << "\n";

        std::cout
            << "Net farfield mass flux for uniform flow: "
            << farfieldNetMassFlux
            << "\n\n";

        std::cout
            << "Generated:\n";

        std::cout
            << "  naca_initial_cells.csv\n";

        std::cout
            << "  naca_faces.csv\n";

        std::cout
            << "\n============================================\n";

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