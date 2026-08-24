import pandas as pd
import matplotlib.pyplot as plt

data = pd.read_csv("naca0012.csv")

x = data["x"]
yu = data["y_upper"]
yl = data["y_lower"]

plt.figure(figsize=(12, 4))

plt.plot(x, yu, label="Upper surface")
plt.plot(x, yl, label="Lower surface")

plt.xlabel("x/c")
plt.ylabel("y/c")
plt.title("NACA 0012 Geometry Generated in C++")

plt.axis("equal")
plt.grid()
plt.legend()

plt.show()

import pandas as pd
import matplotlib.pyplot as plt

data = pd.read_csv("surface.csv")

x = data["x"].to_numpy()
y = data["y"].to_numpy()

# Add first point only for plotting the closing line
x_closed = list(x) + [x[0]]
y_closed = list(y) + [y[0]]

plt.figure(figsize=(12, 4))

plt.plot(x_closed, y_closed, "-o", markersize=2)

plt.xlabel("x/c")
plt.ylabel("y/c")
plt.title("Ordered NACA 0012 Surface Nodes")

plt.axis("equal")
plt.grid()

plt.show()