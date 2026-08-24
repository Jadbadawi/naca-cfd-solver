import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as tri

# ================================================================
# CASE SETTINGS
# ================================================================

RE = 6.0e6
ALPHA_DEG = 10.0

RHO = 1.0
U_INF = 1.0

Q_INF = 0.5 * RHO * U_INF**2

# Your current CFD result
CL_SOLVER = 1.00641
CD_SOLVER = 0.0473084

# Fluent result we have been targeting
CL_FLUENT = 1.06


# ================================================================
# LOAD FILES
# ================================================================

solution = pd.read_csv(
    "naca_sst_solution.csv"
)

wall = pd.read_csv(
    "naca_sst_wall.csv"
)

mesh = pd.read_csv(
    "ogrid_highRe.csv"
)


# ================================================================
# CELL DATA
# ================================================================

x = solution["x"].to_numpy()
y = solution["y"].to_numpy()

u = solution["u"].to_numpy()
v = solution["v"].to_numpy()

p = solution["p"].to_numpy()

speed = solution["speed"].to_numpy()

k = solution["k"].to_numpy()

omega = solution["omega"].to_numpy()

mut_ratio = solution[
    "mut_over_mu"
].to_numpy()

mass_residual = solution[
    "mass_residual"
].to_numpy()

cp_field = p / Q_INF


# ================================================================
# TRIANGULATION
# ================================================================

triangulation = tri.Triangulation(
    x,
    y
)

triangles = triangulation.triangles

xc = np.mean(
    x[triangles],
    axis=1
)

yc = np.mean(
    y[triangles],
    axis=1
)


# ================================================================
# NACA 0012 SOLID MASK
# ================================================================

t = 0.12

xc_clip = np.clip(
    xc,
    0.0,
    1.0
)

yt = (
    5.0
    * t
    * (
        0.2969 * np.sqrt(xc_clip)
        - 0.1260 * xc_clip
        - 0.3516 * xc_clip**2
        + 0.2843 * xc_clip**3
        - 0.1036 * xc_clip**4
    )
)

inside_airfoil = (
    (xc >= 0.0)
    & (xc <= 1.0)
    & (np.abs(yc) <= yt)
)

triangulation.set_mask(
    inside_airfoil
)


# ================================================================
# AIRFOIL OUTLINE
# ================================================================

wall_nodes = mesh[
    mesh["j"] == 0
]

airfoil_x = wall_nodes[
    "x"
].to_numpy()

airfoil_y = wall_nodes[
    "y"
].to_numpy()

airfoil_x = np.append(
    airfoil_x,
    airfoil_x[0]
)

airfoil_y = np.append(
    airfoil_y,
    airfoil_y[0]
)


# ================================================================
# HELPER FUNCTION
# ================================================================

def draw_airfoil():

    plt.fill(
        airfoil_x,
        airfoil_y,
        "white"
    )

    plt.plot(
        airfoil_x,
        airfoil_y,
        linewidth=1.0
    )


# ================================================================
# 1. VELOCITY MAGNITUDE
# ================================================================

plt.figure(
    figsize=(11, 6)
)

contour = plt.tricontourf(
    triangulation,
    speed,
    levels=70
)

plt.colorbar(
    contour,
    label=r"$|\mathbf{U}|/U_\infty$"
)

draw_airfoil()

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - SST Velocity Magnitude\n"
    f"Re = {RE:.1e}, alpha = {ALPHA_DEG:.0f}°"
)

plt.xlim(
    -0.5,
    2.0
)

plt.ylim(
    -0.8,
    0.8
)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()

plt.savefig(
    "sst_velocity.png",
    dpi=300
)

plt.show()


# ================================================================
# 2. PRESSURE COEFFICIENT FIELD
# ================================================================

plt.figure(
    figsize=(11, 6)
)

contour = plt.tricontourf(
    triangulation,
    cp_field,
    levels=70
)

plt.colorbar(
    contour,
    label=r"$C_p$"
)

draw_airfoil()

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - Pressure Coefficient Field\n"
    f"Re = {RE:.1e}, alpha = {ALPHA_DEG:.0f}°"
)

plt.xlim(
    -0.5,
    2.0
)

plt.ylim(
    -0.8,
    0.8
)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()

plt.savefig(
    "sst_cp_field.png",
    dpi=300
)

plt.show()


# ================================================================
# 3. TURBULENT VISCOSITY RATIO
#
# Use log scale because mut/mu spans a very large range.
# ================================================================

log_mut_ratio = np.log10(
    mut_ratio + 1e-10
)

plt.figure(
    figsize=(11, 6)
)

contour = plt.tricontourf(
    triangulation,
    log_mut_ratio,
    levels=70
)

plt.colorbar(
    contour,
    label=r"$\log_{10}(\mu_t/\mu)$"
)

draw_airfoil()

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - SST Turbulent Viscosity Ratio"
)

plt.xlim(
    -0.2,
    2.0
)

plt.ylim(
    -0.5,
    0.5
)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()

plt.savefig(
    "sst_mut_ratio.png",
    dpi=300
)

plt.show()


# ================================================================
# 4. TURBULENT KINETIC ENERGY
# ================================================================

plt.figure(
    figsize=(11, 6)
)

contour = plt.tricontourf(
    triangulation,
    k,
    levels=70
)

plt.colorbar(
    contour,
    label=r"$k/U_\infty^2$"
)

draw_airfoil()

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - Turbulent Kinetic Energy"
)

plt.xlim(
    -0.2,
    2.0
)

plt.ylim(
    -0.5,
    0.5
)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()

plt.savefig(
    "sst_k.png",
    dpi=300
)

plt.show()


# ================================================================
# WALL DATA
# ================================================================

wall_x = wall["x"].to_numpy()
wall_y = wall["y"].to_numpy()

wall_cp = wall["cp"].to_numpy()

wall_yplus = wall[
    "yplus"
].to_numpy()

wall_tau = wall[
    "tau_t"
].to_numpy()


# ================================================================
# SPLIT UPPER / LOWER SURFACES
# ================================================================

upper = wall_y >= 0.0
lower = wall_y < 0.0

xu = wall_x[upper]
cpu = wall_cp[upper]

xl = wall_x[lower]
cpl = wall_cp[lower]

upper_order = np.argsort(
    xu
)

lower_order = np.argsort(
    xl
)

xu = xu[upper_order]
cpu = cpu[upper_order]

xl = xl[lower_order]
cpl = cpl[lower_order]


# ================================================================
# 5. SURFACE Cp
# ================================================================

plt.figure(
    figsize=(9, 6)
)

plt.plot(
    xu,
    cpu,
    label="Upper surface"
)

plt.plot(
    xl,
    cpl,
    label="Lower surface"
)

plt.gca().invert_yaxis()

plt.xlabel("x / c")
plt.ylabel(r"$C_p$")

plt.title(
    "NACA 0012 Surface Pressure Distribution\n"
    f"Re = {RE:.1e}, alpha = {ALPHA_DEG:.0f}°"
)

plt.grid()
plt.legend()

plt.tight_layout()

plt.savefig(
    "sst_surface_cp.png",
    dpi=300
)

plt.show()


# ================================================================
# 6. WALL y+
# ================================================================

plt.figure(
    figsize=(9, 6)
)

plt.scatter(
    wall_x,
    wall_yplus,
    s=10
)

plt.axhline(
    1.0,
    linestyle="--",
    label="y+ = 1"
)

plt.xlabel("x / c")
plt.ylabel(r"$y^+$")

plt.title(
    "NACA 0012 - Actual Wall y+"
)

plt.grid()

plt.legend()

plt.tight_layout()

plt.savefig(
    "sst_yplus.png",
    dpi=300
)

plt.show()


# ================================================================
# 7. WALL SHEAR STRESS
# ================================================================

plt.figure(
    figsize=(9, 6)
)

plt.scatter(
    wall_x,
    wall_tau,
    s=10
)

plt.axhline(
    0.0,
    linestyle="--"
)

plt.xlabel("x / c")
plt.ylabel(r"$\tau_w$")

plt.title(
    "NACA 0012 - Wall Shear Stress"
)

plt.grid()

plt.tight_layout()

plt.savefig(
    "sst_wall_shear.png",
    dpi=300
)

plt.show()


# ================================================================
# 8. MASS RESIDUAL FIELD
# ================================================================

log_mass = np.log10(
    np.abs(
        mass_residual
    )
    + 1e-30
)

plt.figure(
    figsize=(11, 6)
)

contour = plt.tricontourf(
    triangulation,
    log_mass,
    levels=70
)

plt.colorbar(
    contour,
    label=r"$\log_{10}(|\dot m_{res}|)$"
)

draw_airfoil()

plt.xlabel("x / c")
plt.ylabel("y / c")

plt.title(
    "NACA 0012 - Local Continuity Residual"
)

plt.xlim(
    -0.5,
    2.0
)

plt.ylim(
    -0.8,
    0.8
)

plt.gca().set_aspect(
    "equal",
    adjustable="box"
)

plt.tight_layout()

plt.savefig(
    "sst_mass_residual.png",
    dpi=300
)

plt.show()


# ================================================================
# BASIC VALIDATION NUMBERS
# ================================================================

lift_difference = (
    CL_SOLVER
    -
    CL_FLUENT
)

lift_percentage_error = (
    abs(
        lift_difference
    )
    /
    CL_FLUENT
    *
    100.0
)


# ================================================================
# TERMINAL SUMMARY
# ================================================================

print()
print("================================================")
print("NACA 0012 SST POST-PROCESSING")
print("================================================")

print()
print("FLOW")
print("-----------------------------------------------")

print(
    "Maximum speed:",
    np.max(speed)
)

print(
    "Minimum Cp:",
    np.min(wall_cp)
)

print(
    "Maximum Cp:",
    np.max(wall_cp)
)

print()

print("TURBULENCE")
print("-----------------------------------------------")

print(
    "Maximum k:",
    np.max(k)
)

print(
    "Maximum omega:",
    np.max(omega)
)

print(
    "Maximum mut/mu:",
    np.max(mut_ratio)
)

print()

print("WALL RESOLUTION")
print("-----------------------------------------------")

print(
    "Minimum y+:",
    np.min(wall_yplus)
)

print(
    "Mean y+:",
    np.mean(wall_yplus)
)

print(
    "Maximum y+:",
    np.max(wall_yplus)
)

print()

print("AERODYNAMIC COEFFICIENTS")
print("-----------------------------------------------")

print(
    "Custom SST Cl:",
    CL_SOLVER
)

print(
    "Custom SST Cd:",
    CD_SOLVER
)

print()

print(
    "Fluent reference Cl:",
    CL_FLUENT
)

print(
    "Cl difference:",
    lift_difference
)

print(
    "Cl percentage difference:",
    f"{lift_percentage_error:.3f} %"
)

print()

print("CONTINUITY")
print("-----------------------------------------------")

print(
    "Maximum absolute cell residual:",
    np.max(
        np.abs(
            mass_residual
        )
    )
)

print(
    "Mean absolute cell residual:",
    np.mean(
        np.abs(
            mass_residual
        )
    )
)

print()

print("Generated figures:")
print("  sst_velocity.png")
print("  sst_cp_field.png")
print("  sst_mut_ratio.png")
print("  sst_k.png")
print("  sst_surface_cp.png")
print("  sst_yplus.png")
print("  sst_wall_shear.png")
print("  sst_mass_residual.png")

print()
print("================================================")