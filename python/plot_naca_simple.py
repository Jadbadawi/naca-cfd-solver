import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as tri

# ================================================================
# LOAD DATA
# ================================================================

solution = pd.read_csv("naca_simple_solution.csv")
cp_data = pd.read_csv("naca_wall_cp.csv")
mesh = pd.read_csv("ogrid_v2.csv")

x = solution["x"].to_numpy()
y = solution["y"].to_numpy()

u = solution["u"].to_numpy()
v = solution["v"].to_numpy()

p = solution["p"].to_numpy()
speed = solution["speed"].to_numpy()

mass_residual = solution["mass_residual"].to_numpy()

# ================================================================
# TRIANGULATION FOR CONTOURS
# ================================================================

triangulation = tri.Triangulation(x, y)

# ------------------------------------------------
# Mask triangles whose centres lie inside NACA 0012
#
# This prevents matplotlib from filling the solid
# aerofoil interior.
# ------------------------------------------------

triangles = triangulation.triangles

xc = np.mean(x[triangles], axis=1)
yc = np.mean(y[triangles], axis=1)

t = 0.12

x_clipped = np.clip(xc, 0.0, 1.0)

yt = (
    5.0
    * t
    * (
        0.2969 * np.sqrt(x_clipped)
        - 0.1260 * x_clipped
        - 0.3516 * x_clipped**2
        + 0.2843 * x_clipped**3
        - 0.1036 * x_clipped**4
    )
)

inside_airfoil = (
    (xc >= 0.0)
    & (xc <= 1.0)
    & (np.abs(yc) <= yt)
)

triangulation.set_mask(inside_airfoil)

# ================================================================
# AIRFOIL OUTLINE
# ================================================================

wall_nodes = mesh[mesh["j"] == 0]

airfoil_x = wall_nodes["x"].to_numpy()
airfoil_y = wall_nodes["y"].to_numpy()

airfoil_x = np.append(
    airfoil_x,
    airfoil_x[0]
)

airfoil_y = np.append(
    airfoil_y,
    airfoil_y[0]
)

# ================================================================
# 1. VELOCITY MAGNITUDE
# ================================================================

plt.figure(figsize=(11, 6))

contour = plt.tricontourf(
    triangulation,
    speed,
    levels=60
)

plt.colorbar(
    contour,
    label="Velocity magnitude"
)

plt.plot(
    airfoil_x,
    airfoil_y
)

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - Velocity Magnitude\n"
    "Re = 100, alpha = 10 degrees"
)

plt.xlim(-0.5, 1.5)
plt.ylim(-0.6, 0.6)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()
plt.show()

# ================================================================
# 2. PRESSURE FIELD
# ================================================================

plt.figure(figsize=(11, 6))

contour = plt.tricontourf(
    triangulation,
    p,
    levels=60
)

plt.colorbar(
    contour,
    label="Pressure"
)

plt.plot(
    airfoil_x,
    airfoil_y
)

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - Pressure\n"
    "Re = 100, alpha = 10 degrees"
)

plt.xlim(-0.5, 1.5)
plt.ylim(-0.6, 0.6)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()
plt.show()

# ================================================================
# 3. VELOCITY VECTOR FIELD
#
# A true streamline plot is awkward directly on our
# body-fitted unstructured cell centres, so first inspect
# the velocity field with quiver arrows.
# ================================================================

skip = 20

plt.figure(figsize=(11, 6))

plt.tricontourf(
    triangulation,
    speed,
    levels=40,
    alpha=0.6
)

plt.quiver(
    x[::skip],
    y[::skip],
    u[::skip],
    v[::skip]
)

plt.plot(
    airfoil_x,
    airfoil_y
)

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - Velocity Field\n"
    "Re = 100, alpha = 10 degrees"
)

plt.xlim(-0.5, 1.5)
plt.ylim(-0.6, 0.6)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()
plt.show()

# ================================================================
# 4. Cp DISTRIBUTION
# ================================================================

cp_x = cp_data["x"].to_numpy()
cp_y = cp_data["y"].to_numpy()
cp = cp_data["cp"].to_numpy()

upper = cp_y >= 0.0
lower = cp_y < 0.0

upper_x = cp_x[upper]
upper_cp = cp[upper]

lower_x = cp_x[lower]
lower_cp = cp[lower]

# Sort by x/c
upper_order = np.argsort(upper_x)
lower_order = np.argsort(lower_x)

upper_x = upper_x[upper_order]
upper_cp = upper_cp[upper_order]

lower_x = lower_x[lower_order]
lower_cp = lower_cp[lower_order]

plt.figure(figsize=(9, 6))

plt.plot(
    upper_x,
    upper_cp,
    label="Upper surface"
)

plt.plot(
    lower_x,
    lower_cp,
    label="Lower surface"
)

# Aerodynamic Cp convention:
# negative Cp is normally plotted upward.
plt.gca().invert_yaxis()

plt.xlabel("x / c")
plt.ylabel("$C_p$")

plt.title(
    "NACA 0012 Surface Pressure Distribution\n"
    "Re = 100, alpha = 10 degrees"
)

plt.grid()
plt.legend()

plt.tight_layout()
plt.show()

# ================================================================
# 5. MASS RESIDUAL
# ================================================================

plt.figure(figsize=(11, 6))

log_residual = np.log10(
    np.abs(mass_residual) + 1e-30
)

contour = plt.tricontourf(
    triangulation,
    log_residual,
    levels=50
)

plt.colorbar(
    contour,
    label=r"$\log_{10}(|\dot m_{imbalance}|)$"
)

plt.plot(
    airfoil_x,
    airfoil_y
)

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - Local Mass Conservation"
)

plt.xlim(-0.5, 1.5)
plt.ylim(-0.6, 0.6)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()
plt.show()

# ================================================================
# TERMINAL SUMMARY
# ================================================================

print()
print("============================================")
print("NACA SIMPLE POST-PROCESSING")
print("============================================")

print()
print("Velocity:")
print("minimum speed =", np.min(speed))
print("maximum speed =", np.max(speed))

print()
print("Pressure:")
print("minimum pressure =", np.min(p))
print("maximum pressure =", np.max(p))

print()
print("Cp:")
print("minimum Cp =", np.min(cp))
print("maximum Cp =", np.max(cp))

print()
print("Mass conservation:")
print(
    "maximum absolute cell residual =",
    np.max(np.abs(mass_residual))
)

print(
    "mean absolute cell residual =",
    np.mean(np.abs(mass_residual))
)

print("============================================")