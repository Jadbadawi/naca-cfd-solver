import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# ================================================================
# LOAD OUR C++ SOLUTION
# ================================================================

data = pd.read_csv("cavity_solution.csv")

x_values = np.sort(data["x"].unique())
y_values = np.sort(data["y"].unique())

Nx = len(x_values)
Ny = len(y_values)

# Pivot into 2D matrices.
# Rows = y
# Columns = x
U = (
    data.pivot(index="y", columns="x", values="u")
    .sort_index()
    .sort_index(axis=1)
    .to_numpy()
)

V = (
    data.pivot(index="y", columns="x", values="v")
    .sort_index()
    .sort_index(axis=1)
    .to_numpy()
)

P = (
    data.pivot(index="y", columns="x", values="p")
    .sort_index()
    .sort_index(axis=1)
    .to_numpy()
)

speed = np.sqrt(U**2 + V**2)

X, Y = np.meshgrid(x_values, y_values)

# ================================================================
# 1. VELOCITY MAGNITUDE
# ================================================================

plt.figure(figsize=(8, 7))

contour = plt.contourf(
    X,
    Y,
    speed,
    levels=40
)

plt.colorbar(
    contour,
    label="Velocity magnitude"
)

plt.xlabel("x")
plt.ylabel("y")

plt.title(
    "Lid-Driven Cavity, Re = 100\n"
    "Velocity Magnitude"
)

plt.axis("equal")
plt.tight_layout()
plt.show()

# ================================================================
# 2. STREAMLINES
# ================================================================

plt.figure(figsize=(8, 7))

plt.streamplot(
    X,
    Y,
    U,
    V,
    density=1.5
)

plt.xlabel("x")
plt.ylabel("y")

plt.title(
    "Lid-Driven Cavity, Re = 100\n"
    "Streamlines"
)

plt.xlim(0, 1)
plt.ylim(0, 1)

plt.axis("equal")
plt.tight_layout()
plt.show()

# ================================================================
# 3. PRESSURE FIELD
# ================================================================

plt.figure(figsize=(8, 7))

contour = plt.contourf(
    X,
    Y,
    P,
    levels=40
)

plt.colorbar(
    contour,
    label="Pressure"
)

plt.xlabel("x")
plt.ylabel("y")

plt.title(
    "Lid-Driven Cavity, Re = 100\n"
    "Pressure"
)

plt.axis("equal")
plt.tight_layout()
plt.show()

# ================================================================
# EXTRACT OUR CENTRELINE DATA
#
# The grid has cell centres at 0.49 and 0.51 rather than exactly
# 0.50, so interpolate to x = 0.5 and y = 0.5.
# ================================================================

u_centerline = np.zeros(Ny)

for j in range(Ny):
    u_centerline[j] = np.interp(
        0.5,
        x_values,
        U[j, :]
    )

v_centerline = np.zeros(Nx)

for i in range(Nx):
    v_centerline[i] = np.interp(
        0.5,
        y_values,
        V[:, i]
    )

# Include exact wall values for plotting.
y_ours_u = np.concatenate(
    ([0.0], y_values, [1.0])
)

u_ours = np.concatenate(
    ([0.0], u_centerline, [1.0])
)

x_ours_v = np.concatenate(
    ([0.0], x_values, [1.0])
)

v_ours = np.concatenate(
    ([0.0], v_centerline, [0.0])
)

# ================================================================
# GHIA ET AL. (1982), Re = 100
#
# u velocity on vertical centreline x = 0.5
# ================================================================

ghia_y_u = np.array([
    1.0000,
    0.9766,
    0.9688,
    0.9609,
    0.9531,
    0.8516,
    0.7344,
    0.6172,
    0.5000,
    0.4531,
    0.2813,
    0.1719,
    0.1016,
    0.0703,
    0.0625,
    0.0547,
    0.0000
])

ghia_u = np.array([
     1.00000,
     0.84123,
     0.78871,
     0.73722,
     0.68717,
     0.23151,
     0.00332,
    -0.13641,
    -0.20581,
    -0.21090,
    -0.15662,
    -0.10150,
    -0.06434,
    -0.04775,
    -0.04192,
    -0.03717,
     0.00000
])

# ================================================================
# GHIA ET AL. (1982), Re = 100
#
# v velocity on horizontal centreline y = 0.5
# ================================================================

ghia_x_v = np.array([
    1.0000,
    0.9688,
    0.9609,
    0.9531,
    0.9453,
    0.9063,
    0.8594,
    0.8047,
    0.5000,
    0.2344,
    0.2266,
    0.1563,
    0.0938,
    0.0781,
    0.0703,
    0.0625,
    0.0000
])

ghia_v = np.array([
     0.00000,
    -0.05906,
    -0.07391,
    -0.08864,
    -0.10313,
    -0.16914,
    -0.22445,
    -0.24533,
     0.05454,
     0.17527,
     0.17507,
     0.16077,
     0.12317,
     0.10890,
     0.10091,
     0.09233,
     0.00000
])

# ================================================================
# 4. u CENTRELINE COMPARISON
# ================================================================

plt.figure(figsize=(7, 7))

plt.plot(
    u_ours,
    y_ours_u,
    label="Our SIMPLE solver"
)

plt.scatter(
    ghia_u,
    ghia_y_u,
    label="Ghia et al. (1982)"
)

plt.xlabel("u")
plt.ylabel("y")

plt.title(
    "Vertical Centreline Velocity\n"
    "x = 0.5, Re = 100"
)

plt.grid()
plt.legend()

plt.tight_layout()
plt.show()

# ================================================================
# 5. v CENTRELINE COMPARISON
# ================================================================

plt.figure(figsize=(7, 7))

plt.plot(
    x_ours_v,
    v_ours,
    label="Our SIMPLE solver"
)

plt.scatter(
    ghia_x_v,
    ghia_v,
    label="Ghia et al. (1982)"
)

plt.xlabel("x")
plt.ylabel("v")

plt.title(
    "Horizontal Centreline Velocity\n"
    "y = 0.5, Re = 100"
)

plt.grid()
plt.legend()

plt.tight_layout()
plt.show()

# ================================================================
# NUMERICAL COMPARISON
# ================================================================

# np.interp expects ascending coordinates.
order_u = np.argsort(ghia_y_u)

ours_at_ghia_u = np.interp(
    ghia_y_u[order_u],
    y_ours_u,
    u_ours
)

u_errors = (
    ours_at_ghia_u
    -
    ghia_u[order_u]
)

u_rmse = np.sqrt(
    np.mean(u_errors**2)
)

u_max_error = np.max(
    np.abs(u_errors)
)

order_v = np.argsort(ghia_x_v)

ours_at_ghia_v = np.interp(
    ghia_x_v[order_v],
    x_ours_v,
    v_ours
)

v_errors = (
    ours_at_ghia_v
    -
    ghia_v[order_v]
)

v_rmse = np.sqrt(
    np.mean(v_errors**2)
)

v_max_error = np.max(
    np.abs(v_errors)
)

print()
print("==========================================")
print("GHIA Re=100 VALIDATION")
print("==========================================")

print()
print("u vertical centreline:")
print("RMSE =", u_rmse)
print("Max absolute error =", u_max_error)

print()
print("v horizontal centreline:")
print("RMSE =", v_rmse)
print("Max absolute error =", v_max_error)

print()
print("Our centreline extrema:")
print("min u(x=0.5) =", np.min(u_ours))
print("max u(x=0.5) =", np.max(u_ours))

print("min v(y=0.5) =", np.min(v_ours))
print("max v(y=0.5) =", np.max(v_ours))

print("==========================================")