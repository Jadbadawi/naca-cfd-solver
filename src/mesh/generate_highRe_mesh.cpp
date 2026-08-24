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

// ================================================================
// VECTOR OPERATIONS
// ================================================================

Vec2 operator+(
    const Vec2& a,
    const Vec2& b)
{
    return {
        a.x + b.x,
        a.y + b.y
    };
}

Vec2 operator-(
    const Vec2& a,
    const Vec2& b)
{
    return {
        a.x - b.x,
        a.y - b.y
    };
}

Vec2 operator-(
    const Vec2& a)
{
    return {
        -a.x,
        -a.y
    };
}

Vec2 operator*(
    double s,
    const Vec2& a)
{
    return {
        s * a.x,
        s * a.y
    };
}

Vec2 operator*(
    const Vec2& a,
    double s)
{
    return s * a;
}

Vec2 operator/(
    const Vec2& a,
    double s)
{
    return {
        a.x / s,
        a.y / s
    };
}

double dot(
    const Vec2& a,
    const Vec2& b)
{
    return
        a.x * b.x +
        a.y * b.y;
}

double cross(
    const Vec2& a,
    const Vec2& b)
{
    return
        a.x * b.y -
        a.y * b.x;
}

double magnitude(
    const Vec2& a)
{
    return
        std::sqrt(
            dot(a, a)
        );
}

Vec2 normalised(
    const Vec2& a)
{
    double m =
        magnitude(a);

    if (m < 1e-30)
    {
        return {
            0.0,
            0.0
        };
    }

    return a / m;
}

// ================================================================
// NACA 0012 THICKNESS
// ================================================================

double nacaThickness(
    double x)
{
    const double t =
        0.12;

    x =
        std::clamp(
            x,
            0.0,
            1.0
        );

    return
        5.0 *
        t *
        (
            0.2969 * std::sqrt(x)

            - 0.1260 * x

            - 0.3516 *
              x * x

            + 0.2843 *
              x * x * x

            - 0.1036 *
              x * x * x * x
        );
}

// ================================================================
// SURFACE GENERATION
//
// Order:
//
// TE -> upper surface -> LE
//    -> lower surface -> TE
//
// Circumferential direction is periodic.
// ================================================================

std::vector<Vec2>
generateSurface(
    int N)
{
    if (
        N < 40 ||
        N % 2 != 0)
    {
        throw std::runtime_error(
            "Circumferential node count "
            "must be even and >= 40."
        );
    }

    const double pi =
        std::acos(-1.0);

    int half =
        N / 2;

    std::vector<Vec2>
        surface;

    surface.reserve(N);

    // ------------------------------------------------------------
    // UPPER:
    // TE -> LE
    // ------------------------------------------------------------

    for (
        int k = 0;
        k <= half;
        ++k)
    {
        double theta =
            pi *
            static_cast<double>(k)
            /
            static_cast<double>(
                half
            );

        double x =
            0.5 *
            (
                1.0 +
                std::cos(theta)
            );

        double y =
            nacaThickness(x);

        surface.push_back(
            {
                x,
                y
            }
        );
    }

    // ------------------------------------------------------------
    // LOWER:
    // LE -> TE
    //
    // LE and TE not repeated.
    // ------------------------------------------------------------

    for (
        int k = 1;
        k < half;
        ++k)
    {
        double theta =
            pi *
            static_cast<double>(k)
            /
            static_cast<double>(
                half
            );

        double x =
            0.5 *
            (
                1.0 -
                std::cos(theta)
            );

        double y =
            -nacaThickness(x);

        surface.push_back(
            {
                x,
                y
            }
        );
    }

    if (
        static_cast<int>(
            surface.size()
        )
        != N)
    {
        throw std::runtime_error(
            "Surface point count mismatch."
        );
    }

    return surface;
}

// ================================================================
// CUBIC BEZIER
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

        (a * a * a)
        * P0

        +

        (
            3.0 *
            a * a *
            q
        )
        * P1

        +

        (
            3.0 *
            a *
            q * q
        )
        * P2

        +

        (
            q * q * q
        )
        * P3;
}

// ================================================================
// DENSE ARC-LENGTH REPRESENTATION OF A BEZIER CURVE
// ================================================================

struct ArcCurve
{
    std::vector<double> q;
    std::vector<double> s;

    std::vector<Vec2> point;

    double length =
        0.0;
};

ArcCurve sampleCurve(
    const Vec2& P0,
    const Vec2& P1,
    const Vec2& P2,
    const Vec2& P3,
    int samples)
{
    ArcCurve curve;

    curve.q.resize(
        samples + 1
    );

    curve.s.resize(
        samples + 1
    );

    curve.point.resize(
        samples + 1
    );

    curve.q[0] =
        0.0;

    curve.s[0] =
        0.0;

    curve.point[0] =
        P0;

    for (
        int k = 1;
        k <= samples;
        ++k)
    {
        double q =
            static_cast<double>(k)
            /
            static_cast<double>(
                samples
            );

        Vec2 point =
            cubicBezier(
                P0,
                P1,
                P2,
                P3,
                q
            );

        curve.q[k] =
            q;

        curve.point[k] =
            point;

        curve.s[k] =
            curve.s[k - 1]

            +

            magnitude(
                point -
                curve.point[k - 1]
            );
    }

    curve.length =
        curve.s.back();

    return curve;
}

// ================================================================
// GET POINT AT DESIRED ARC LENGTH
// ================================================================

Vec2 pointAtArcLength(
    const ArcCurve& curve,
    double target)
{
    if (target <= 0.0)
    {
        return
            curve.point.front();
    }

    if (
        target >=
        curve.length)
    {
        return
            curve.point.back();
    }

    auto it =
        std::lower_bound(
            curve.s.begin(),
            curve.s.end(),
            target
        );

    std::size_t k =
        static_cast<std::size_t>(
            std::distance(
                curve.s.begin(),
                it
            )
        );

    if (k == 0)
    {
        return
            curve.point[0];
    }

    double s0 =
        curve.s[k - 1];

    double s1 =
        curve.s[k];

    double fraction =
        (
            target -
            s0
        )
        /
        (
            s1 -
            s0
        );

    return
        (
            1.0 -
            fraction
        )
        *
        curve.point[k - 1]

        +

        fraction *
        curve.point[k];
}

// ================================================================
// GEOMETRIC SPACING
//
// delta_j = delta_1 r^(j-1)
//
// Total:
//
// L = delta_1 (r^N - 1)/(r - 1)
// ================================================================

double geometricSum(
    double firstSpacing,
    double ratio,
    int numberIntervals)
{
    if (
        std::abs(
            ratio - 1.0
        )
        < 1e-12)
    {
        return
            firstSpacing *
            numberIntervals;
    }

    return
        firstSpacing
        *
        (
            std::pow(
                ratio,
                numberIntervals
            )
            -
            1.0
        )
        /
        (
            ratio -
            1.0
        );
}

// ================================================================
// SOLVE GROWTH RATIO USING BISECTION
// ================================================================

double solveGrowthRatio(
    double firstSpacing,
    double totalLength,
    int numberIntervals)
{
    if (
        firstSpacing *
        numberIntervals
        >= totalLength)
    {
        return 1.0;
    }

    double lower =
        1.0;

    double upper =
        1.20;

    while (
        geometricSum(
            firstSpacing,
            upper,
            numberIntervals
        )
        <
        totalLength)
    {
        upper +=
            0.05;

        if (
            upper >
            2.0)
        {
            throw std::runtime_error(
                "Could not bracket "
                "grid growth ratio."
            );
        }
    }

    for (
        int iteration = 0;
        iteration < 100;
        ++iteration)
    {
        double middle =
            0.5 *
            (
                lower +
                upper
            );

        double sum =
            geometricSum(
                firstSpacing,
                middle,
                numberIntervals
            );

        if (
            sum <
            totalLength)
        {
            lower =
                middle;
        }

        else
        {
            upper =
                middle;
        }
    }

    return
        0.5 *
        (
            lower +
            upper
        );
}

// ================================================================
// CELL SIGNED AREA
// ================================================================

double signedCellArea(
    const Vec2& A,
    const Vec2& B,
    const Vec2& C,
    const Vec2& D)
{
    std::vector<Vec2> vertices =
    {
        A,
        B,
        C,
        D
    };

    double twiceArea =
        0.0;

    for (
        int k = 0;
        k < 4;
        ++k)
    {
        const Vec2& P =
            vertices[k];

        const Vec2& Q =
            vertices[
                (k + 1) %
                4
            ];

        twiceArea +=
            cross(
                P,
                Q
            );
    }

    return
        0.5 *
        twiceArea;
}

// ================================================================
// CELL AREA + CENTROID
// ================================================================

void cellAreaAndCentroid(
    const Vec2& A,
    const Vec2& B,
    const Vec2& C,
    const Vec2& D,
    double& area,
    Vec2& centroid)
{
    std::vector<Vec2> vertices =
    {
        A,
        B,
        C,
        D
    };

    double twiceSignedArea =
        0.0;

    double Cx =
        0.0;

    double Cy =
        0.0;

    for (
        int k = 0;
        k < 4;
        ++k)
    {
        const Vec2& P =
            vertices[k];

        const Vec2& Q =
            vertices[
                (k + 1) %
                4
            ];

        double c =
            cross(
                P,
                Q
            );

        twiceSignedArea +=
            c;

        Cx +=
            (
                P.x +
                Q.x
            )
            *
            c;

        Cy +=
            (
                P.y +
                Q.y
            )
            *
            c;
    }

    if (
        std::abs(
            twiceSignedArea
        )
        < 1e-30)
    {
        throw std::runtime_error(
            "Degenerate cell."
        );
    }

    centroid.x =
        Cx
        /
        (
            3.0 *
            twiceSignedArea
        );

    centroid.y =
        Cy
        /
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
// MAIN
// ================================================================

int main()
{
    try
    {
        // ========================================================
        // HIGH-RE MESH SETTINGS
        // ========================================================

        // More surface and radial resolution than the
        // Re=100 development grid.

        const int Ni =
            240;

        const int Nj =
            180;

        const int radialCells =
            Nj - 1;

        // --------------------------------------------------------
        // Target flow
        // --------------------------------------------------------

        const double Reynolds =
            6.0e6;

        const double targetYPlus =
            1.0;

        const double Uinf =
            1.0;

        const double chord =
            1.0;

        const double rho =
            1.0;

        // --------------------------------------------------------
        // Nondimensional molecular viscosity
        // --------------------------------------------------------

        const double nu =
            Uinf *
            chord /
            Reynolds;

        const double mu =
            rho *
            nu;

        // ========================================================
        // FIRST CELL HEIGHT ESTIMATE
        //
        // Cf = 0.0592 / Re^(1/5)
        //
        // u_tau = Uinf sqrt(Cf/2)
        //
        // y = y+ nu / u_tau
        // ========================================================

        const double CfEstimate =
            0.0592
            /
            std::pow(
                Reynolds,
                0.2
            );

        const double uTauEstimate =
            Uinf
            *
            std::sqrt(
                CfEstimate /
                2.0
            );

        const double
            targetCellCentreDistance =
                targetYPlus
                *
                nu
                /
                uTauEstimate;

        // Grid node spacing is approximately twice
        // the desired first cell-centre distance.

        const double
            firstNodeSpacing =
                2.0
                *
                targetCellCentreDistance;

        // ========================================================
        // O-GRID OUTER BOUNDARY
        // ========================================================

        const double farfieldRadius =
            10.0;

        const Vec2 farfieldCentre =
        {
            0.5,
            0.0
        };

        // Bezier shape controls.

        const double
            wallControlFraction =
                0.04;

        const double
            farfieldControlFraction =
                0.16;

        // Dense samples used only to redistribute
        // nodes according to physical arc length.

        const int arcSamples =
            5000;

        const double pi =
            std::acos(-1.0);

        // ========================================================
        // GENERATE AIRFOIL
        // ========================================================

        std::vector<Vec2> surface =
            generateSurface(Ni);

        // ========================================================
        // GRID STORAGE
        // ========================================================

        std::vector<
            std::vector<Vec2>
        >
        grid(
            Ni,
            std::vector<Vec2>(
                Nj
            )
        );

        std::vector<double>
            growthRatio(Ni);

        std::vector<double>
            radialLineLength(Ni);

        // ========================================================
        // BUILD EACH WALL-NORMAL GRID LINE
        // ========================================================

        for (
            int i = 0;
            i < Ni;
            ++i)
        {
            int previous =
                (
                    i - 1 +
                    Ni
                )
                %
                Ni;

            int next =
                (
                    i + 1
                )
                %
                Ni;

            Vec2 P0 =
                surface[i];

            // ----------------------------------------------------
            // SURFACE NORMAL
            // ----------------------------------------------------

            Vec2 tangent =
                normalised(
                    surface[next]
                    -
                    surface[previous]
                );

            Vec2 wallNormal =
            {
                tangent.y,
                -tangent.x
            };

            Vec2 approximateOutward =
                P0 -
                farfieldCentre;

            if (
                dot(
                    wallNormal,
                    approximateOutward
                )
                <
                0.0)
            {
                wallNormal =
                    -wallNormal;
            }

            wallNormal =
                normalised(
                    wallNormal
                );

            // ----------------------------------------------------
            // FAR-FIELD POINT
            // ----------------------------------------------------

            double theta =
                2.0 *
                pi *
                static_cast<double>(i)
                /
                static_cast<double>(
                    Ni
                );

            Vec2 outerNormal =
            {
                std::cos(theta),
                std::sin(theta)
            };

            Vec2 P3 =
                farfieldCentre
                +
                farfieldRadius
                *
                outerNormal;

            double straightDistance =
                magnitude(
                    P3 -
                    P0
                );

            // ----------------------------------------------------
            // BEZIER CONTROL POINTS
            //
            // P1 forces the curve to leave the wall
            // approximately normally.
            // ----------------------------------------------------

            Vec2 P1 =
                P0
                +
                (
                    wallControlFraction
                    *
                    straightDistance
                )
                *
                wallNormal;

            Vec2 P2 =
                P3
                -
                (
                    farfieldControlFraction
                    *
                    straightDistance
                )
                *
                outerNormal;

            // ----------------------------------------------------
            // SAMPLE CURVE BY ARC LENGTH
            // ----------------------------------------------------

            ArcCurve curve =
                sampleCurve(
                    P0,
                    P1,
                    P2,
                    P3,
                    arcSamples
                );

            radialLineLength[i] =
                curve.length;

            // ----------------------------------------------------
            // FIND GEOMETRIC GROWTH RATIO
            //
            // first spacing is fixed by y+
            // last point must still reach farfield.
            // ----------------------------------------------------

            double ratio =
                solveGrowthRatio(
                    firstNodeSpacing,
                    curve.length,
                    radialCells
                );

            growthRatio[i] =
                ratio;

            // ----------------------------------------------------
            // WALL NODE
            // ----------------------------------------------------

            grid[i][0] =
                P0;

            // ----------------------------------------------------
            // RADIAL NODES
            // ----------------------------------------------------

            double cumulativeLength =
                0.0;

            double spacing =
                firstNodeSpacing;

            for (
                int j = 1;
                j < Nj;
                ++j)
            {
                cumulativeLength +=
                    spacing;

                // Force exact outer boundary on final node.

                if (
                    j ==
                    Nj - 1)
                {
                    cumulativeLength =
                        curve.length;
                }

                grid[i][j] =
                    pointAtArcLength(
                        curve,
                        cumulativeLength
                    );

                spacing *=
                    ratio;
            }

            grid[i][Nj - 1] =
                P3;
        }

        // ========================================================
        // BUILD CELL CENTRES + QUALITY
        // ========================================================

        std::vector<
            std::vector<Vec2>
        >
        cellCentres(
            Ni,
            std::vector<Vec2>(
                radialCells
            )
        );

        double minimumArea =
            std::numeric_limits<
                double
            >::max();

        double maximumArea =
            0.0;

        double maximumAspectRatio =
            0.0;

        int invalidCells =
            0;

        int referenceSign =
            0;

        for (
            int i = 0;
            i < Ni;
            ++i)
        {
            int next =
                (
                    i + 1
                )
                %
                Ni;

            for (
                int j = 0;
                j < radialCells;
                ++j)
            {
                Vec2 A =
                    grid[i][j];

                Vec2 B =
                    grid[next][j];

                Vec2 C =
                    grid[next][j + 1];

                Vec2 D =
                    grid[i][j + 1];

                double signedArea =
                    signedCellArea(
                        A,
                        B,
                        C,
                        D
                    );

                double area;

                Vec2 centre;

                cellAreaAndCentroid(
                    A,
                    B,
                    C,
                    D,
                    area,
                    centre
                );

                cellCentres[i][j] =
                    centre;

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
                    1e-16)
                {
                    ++invalidCells;
                }

                if (
                    referenceSign ==
                    0
                    &&
                    area >
                    1e-16)
                {
                    referenceSign =
                        signedArea > 0.0
                        ?
                        1
                        :
                        -1;
                }

                if (
                    referenceSign != 0
                    &&
                    signedArea
                    *
                    referenceSign
                    <
                    0.0)
                {
                    ++invalidCells;
                }

                // ------------------------------------------------
                // SIMPLE EDGE-BASED ASPECT RATIO
                // ------------------------------------------------

                double edge1 =
                    magnitude(
                        B - A
                    );

                double edge2 =
                    magnitude(
                        C - B
                    );

                double edge3 =
                    magnitude(
                        D - C
                    );

                double edge4 =
                    magnitude(
                        A - D
                    );

                double largest =
                    std::max(
                        {
                            edge1,
                            edge2,
                            edge3,
                            edge4
                        }
                    );

                double smallest =
                    std::min(
                        {
                            edge1,
                            edge2,
                            edge3,
                            edge4
                        }
                    );

                if (
                    smallest >
                    1e-30)
                {
                    maximumAspectRatio =
                        std::max(
                            maximumAspectRatio,
                            largest /
                            smallest
                        );
                }
            }
        }

        // ========================================================
        // INTERIOR NON-ORTHOGONALITY
        // ========================================================

        double maximumNonOrthogonality =
            0.0;

        // --------------------------------------------------------
        // CIRCUMFERENTIAL FACES
        // --------------------------------------------------------

        for (
            int i = 0;
            i < Ni;
            ++i)
        {
            int next =
                (
                    i + 1
                )
                %
                Ni;

            for (
                int j = 0;
                j < radialCells;
                ++j)
            {
                Vec2 A =
                    grid[next][j];

                Vec2 B =
                    grid[next][j + 1];

                Vec2 edge =
                    B - A;

                Vec2 S =
                {
                    edge.y,
                    -edge.x
                };

                Vec2 faceCentre =
                    0.5 *
                    (
                        A +
                        B
                    );

                if (
                    dot(
                        S,
                        faceCentre
                        -
                        cellCentres[i][j]
                    )
                    <
                    0.0)
                {
                    S =
                        -S;
                }

                Vec2 d =
                    cellCentres[next][j]
                    -
                    cellCentres[i][j];

                double cosine =
                    std::abs(
                        dot(
                            d,
                            S
                        )
                        /
                        (
                            magnitude(d)
                            *
                            magnitude(S)
                        )
                    );

                cosine =
                    std::clamp(
                        cosine,
                        -1.0,
                        1.0
                    );

                double angle =
                    std::acos(
                        cosine
                    )
                    *
                    180.0 /
                    pi;

                maximumNonOrthogonality =
                    std::max(
                        maximumNonOrthogonality,
                        angle
                    );
            }
        }

        // --------------------------------------------------------
        // RADIAL FACES
        // --------------------------------------------------------

        for (
            int i = 0;
            i < Ni;
            ++i)
        {
            int next =
                (
                    i + 1
                )
                %
                Ni;

            for (
                int j = 0;
                j < radialCells - 1;
                ++j)
            {
                Vec2 A =
                    grid[i][j + 1];

                Vec2 B =
                    grid[next][j + 1];

                Vec2 edge =
                    B - A;

                Vec2 S =
                {
                    edge.y,
                    -edge.x
                };

                Vec2 faceCentre =
                    0.5 *
                    (
                        A +
                        B
                    );

                if (
                    dot(
                        S,
                        faceCentre
                        -
                        cellCentres[i][j]
                    )
                    <
                    0.0)
                {
                    S =
                        -S;
                }

                Vec2 d =
                    cellCentres[i][j + 1]
                    -
                    cellCentres[i][j];

                double cosine =
                    std::abs(
                        dot(
                            d,
                            S
                        )
                        /
                        (
                            magnitude(d)
                            *
                            magnitude(S)
                        )
                    );

                cosine =
                    std::clamp(
                        cosine,
                        -1.0,
                        1.0
                    );

                double angle =
                    std::acos(
                        cosine
                    )
                    *
                    180.0 /
                    pi;

                maximumNonOrthogonality =
                    std::max(
                        maximumNonOrthogonality,
                        angle
                    );
            }
        }

        // ========================================================
        // ACTUAL FIRST-CELL y+ ESTIMATE
        // ========================================================

        double minimumYPlus =
            std::numeric_limits<
                double
            >::max();

        double maximumYPlus =
            0.0;

        double sumYPlus =
            0.0;

        double minimumNormalDistance =
            std::numeric_limits<
                double
            >::max();

        double maximumNormalDistance =
            0.0;

        std::ofstream wallFile(
            "highRe_wall_spacing.csv"
        );

        wallFile
            << "i,x,y,"
            << "node_spacing,"
            << "cell_center_normal_distance,"
            << "estimated_yplus,"
            << "growth_ratio\n";

        wallFile
            << std::setprecision(15);

        for (
            int i = 0;
            i < Ni;
            ++i)
        {
            int next =
                (
                    i + 1
                )
                %
                Ni;

            Vec2 A =
                grid[i][0];

            Vec2 B =
                grid[next][0];

            Vec2 faceCentre =
                0.5 *
                (
                    A +
                    B
                );

            Vec2 edge =
                B - A;

            Vec2 normal =
            {
                edge.y,
                -edge.x
            };

            normal =
                normalised(
                    normal
                );

            Vec2 toCell =
                cellCentres[i][0]
                -
                faceCentre;

            if (
                dot(
                    normal,
                    toCell
                )
                <
                0.0)
            {
                normal =
                    -normal;
            }

            double normalDistance =
                dot(
                    toCell,
                    normal
                );

            double estimatedYPlus =
                normalDistance
                *
                uTauEstimate
                /
                nu;

            double actualNodeSpacing =
                0.5
                *
                (
                    magnitude(
                        grid[i][1]
                        -
                        grid[i][0]
                    )

                    +

                    magnitude(
                        grid[next][1]
                        -
                        grid[next][0]
                    )
                );

            minimumYPlus =
                std::min(
                    minimumYPlus,
                    estimatedYPlus
                );

            maximumYPlus =
                std::max(
                    maximumYPlus,
                    estimatedYPlus
                );

            sumYPlus +=
                estimatedYPlus;

            minimumNormalDistance =
                std::min(
                    minimumNormalDistance,
                    normalDistance
                );

            maximumNormalDistance =
                std::max(
                    maximumNormalDistance,
                    normalDistance
                );

            wallFile
                << i << ","

                << faceCentre.x << ","

                << faceCentre.y << ","

                << actualNodeSpacing << ","

                << normalDistance << ","

                << estimatedYPlus << ","

                << growthRatio[i]

                << "\n";
        }

        wallFile.close();

        // ========================================================
        // WRITE FULL HIGH-RE GRID
        // ========================================================

        std::ofstream gridFile(
            "ogrid_highRe.csv"
        );

        gridFile
            << "i,j,x,y\n";

        gridFile
            << std::setprecision(15);

        for (
            int i = 0;
            i < Ni;
            ++i)
        {
            for (
                int j = 0;
                j < Nj;
                ++j)
            {
                gridFile
                    << i << ","

                    << j << ","

                    << grid[i][j].x << ","

                    << grid[i][j].y

                    << "\n";
            }
        }

        gridFile.close();

        // ========================================================
        // REPORT
        // ========================================================

        double minimumGrowthRatio =
            *std::min_element(
                growthRatio.begin(),
                growthRatio.end()
            );

        double maximumGrowthRatio =
            *std::max_element(
                growthRatio.begin(),
                growthRatio.end()
            );

        std::cout
            << std::setprecision(8);

        std::cout
            << "\n============================================\n";

        std::cout
            << "NACA 0012 HIGH-RE SST MESH GENERATOR\n";

        std::cout
            << "============================================\n\n";

        std::cout
            << "Target Reynolds number: "
            << Reynolds
            << "\n";

        std::cout
            << "Target design y+: "
            << targetYPlus
            << "\n\n";

        std::cout
            << "Nodes: "
            << Ni
            << " x "
            << Nj
            << "\n";

        std::cout
            << "Cells: "
            << Ni *
               radialCells
            << "\n";

        std::cout
            << "Farfield radius: "
            << farfieldRadius
            << " c\n\n";

        std::cout
            << "DESIGN WALL SPACING\n";

        std::cout
            << "nu = "
            << nu
            << "\n";

        std::cout
            << "mu = "
            << mu
            << "\n";

        std::cout
            << "Estimated Cf = "
            << CfEstimate
            << "\n";

        std::cout
            << "Estimated u_tau / Uinf = "
            << uTauEstimate /
               Uinf
            << "\n";

        std::cout
            << "Target first cell-centre distance = "
            << targetCellCentreDistance
            << " c\n";

        std::cout
            << "Specified first wall-normal node spacing = "
            << firstNodeSpacing
            << " c\n\n";

        std::cout
            << "ACTUAL FIRST-CELL DIAGNOSTIC\n";

        std::cout
            << "Normal cell-centre distance range: "
            << minimumNormalDistance
            << " to "
            << maximumNormalDistance
            << " c\n";

        std::cout
            << "Estimated y+ range: "
            << minimumYPlus
            << " to "
            << maximumYPlus
            << "\n";

        std::cout
            << "Estimated mean y+: "
            << sumYPlus /
               static_cast<double>(
                   Ni
               )
            << "\n\n";

        std::cout
            << "GRID QUALITY\n";

        std::cout
            << "Invalid/flipped cells: "
            << invalidCells
            << "\n";

        std::cout
            << "Minimum cell area: "
            << minimumArea
            << "\n";

        std::cout
            << "Maximum cell area: "
            << maximumArea
            << "\n";

        std::cout
            << "Maximum edge aspect ratio: "
            << maximumAspectRatio
            << "\n";

        std::cout
            << "Maximum interior non-orthogonality: "
            << maximumNonOrthogonality
            << " degrees\n";

        std::cout
            << "Growth-ratio range: "
            << minimumGrowthRatio
            << " to "
            << maximumGrowthRatio
            << "\n\n";

        std::cout
            << "Generated:\n";

        std::cout
            << "  ogrid_highRe.csv\n";

        std::cout
            << "  highRe_wall_spacing.csv\n";

        std::cout
            << "============================================\n";

        return 0;
    }

    catch (
        const std::exception& e)
    {
        std::cerr
            << "\nERROR: "
            << e.what()
            << "\n";

        return 1;
    }
}