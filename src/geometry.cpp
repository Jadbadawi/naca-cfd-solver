#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>

double nacaThickness(double x, double chord, double thicknessRatio)
{
    double xc = x / chord;

    // NACA 4-digit thickness equation
    // -0.1036 gives a closed trailing edge, useful for our mesh later
    return 5.0 * thicknessRatio * chord *
           (0.2969 * std::sqrt(xc)
          - 0.1260 * xc
          - 0.3516 * std::pow(xc, 2)
          + 0.2843 * std::pow(xc, 3)
          - 0.1036 * std::pow(xc, 4));
}

int main()
{
    const double PI = std::acos(-1.0);

    const double chord = 1.0;          // metres
    const double thicknessRatio = 0.12; // NACA 0012
    const int N = 100;                 // intervals per surface

    std::ofstream file("naca0012.csv");

    if (!file.is_open())
    {
        std::cerr << "Could not create output file.\n";
        return 1;
    }

    file << "x,y_upper,y_lower\n";
    file << std::setprecision(10);

    for (int i = 0; i <= N; ++i)
    {
        // Cosine spacing:
        // concentrates points near LE and TE
        double theta = PI * static_cast<double>(i) / N;

        double x = 0.5 * chord * (1.0 - std::cos(theta));

        double yt = nacaThickness(x, chord, thicknessRatio);

        double yUpper = yt;
        double yLower = -yt;

        file << x << ","
             << yUpper << ","
             << yLower << "\n";
    }

    file.close();

    std::cout << "NACA 0012 geometry generated successfully.\n";
    std::cout << "Output: naca0012.csv\n";

    return 0;
}