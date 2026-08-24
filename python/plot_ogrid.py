import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# ------------------------------------------------
# Read the NEW V2 mesh
# ------------------------------------------------
data = pd.read_csv("ogrid_v2.csv")

# Number of grid points
ni = int(data["i"].max() + 1)
nj = int(data["j"].max() + 1)

# Convert CSV columns into 2D arrays:
# x[i, j], y[i, j]
x = data["x"].to_numpy().reshape(ni, nj)
y = data["y"].to_numpy().reshape(ni, nj)

# ------------------------------------------------
# Plot function
# ------------------------------------------------
def plot_grid(title, x_limits=None, y_limits=None):
    plt.figure(figsize=(12, 7))

    # Grid lines going outward from the aerofoil
    for i in range(ni):
        plt.plot(
            x[i, :],
            y[i, :],
            linewidth=0.4
        )

    # Grid lines going around the aerofoil
    for j in range(nj):
        # Close the O-grid ring by connecting
        # the last i-point back to i = 0
        x_ring = np.append(x[:, j], x[0, j])
        y_ring = np.append(y[:, j], y[0, j])

        plt.plot(
            x_ring,
            y_ring,
            linewidth=0.4
        )

    plt.axis("equal")

    plt.xlabel("x/c")
    plt.ylabel("y/c")

    plt.title(title)

    plt.grid(False)

    if x_limits is not None:
        plt.xlim(x_limits)

    if y_limits is not None:
        plt.ylim(y_limits)

    plt.tight_layout()
    plt.show()


# ================================================================
# 1. FULL DOMAIN
# ================================================================

plot_grid(
    "NACA 0012 Structured O-Grid V2 - Full Domain"
)

# ================================================================
# 2. AEROFOIL ZOOM
# ================================================================

plot_grid(
    "NACA 0012 Structured O-Grid V2 - Aerofoil Zoom",
    x_limits=(-0.2, 1.2),
    y_limits=(-0.4, 0.4)
)

# ================================================================
# 3. TRAILING EDGE ZOOM
# ================================================================

plot_grid(
    "NACA 0012 Structured O-Grid V2 - Trailing Edge",
    x_limits=(0.8, 1.1),
    y_limits=(-0.15, 0.15)
)