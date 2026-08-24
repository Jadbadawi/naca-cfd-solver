import pandas as pd
import matplotlib.pyplot as plt

data = pd.read_csv("laplace_solution.csv")

x = data["x"]
y = data["y"]
phi = data["phi"]

plt.figure(figsize=(12, 7))

contour = plt.tricontourf(
    x,
    y,
    phi,
    levels=50
)

plt.colorbar(
    contour,
    label=r"$\phi$"
)

plt.xlabel("x/c")
plt.ylabel("y/c")

plt.title(
    "Finite-Volume Laplace Solution "
    "on Custom NACA 0012 O-Grid"
)

plt.axis("equal")

plt.xlim(-1.0, 2.0)
plt.ylim(-1.2, 1.2)

plt.tight_layout()
plt.show()