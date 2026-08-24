import re
import pandas as pd

# ================================================================
# FILES
# ================================================================

cases = {
    "Coarse": {
        "file": "run_coarse.txt",
        "nodes": "100 x 40",
        "cells": 3900
    },

    "Medium": {
        "file": "run_medium.txt",
        "nodes": "150 x 60",
        "cells": 8850
    },

    "Fine": {
        "file": "run_fine.txt",
        "nodes": "200 x 80",
        "cells": 15800
    }
}

# ================================================================
# PARSER
# ================================================================

def get_value(text, label):

    pattern = (
        r"^"
        + re.escape(label)
        + r"\s*=\s*([-+0-9.eE]+)"
    )

    match = re.search(
        pattern,
        text,
        re.MULTILINE
    )

    if match is None:
        return None

    return float(
        match.group(1)
    )


def get_colon_value(text, label):

    pattern = (
        r"^"
        + re.escape(label)
        + r":\s*([-+0-9.eE]+)"
    )

    match = re.search(
        pattern,
        text,
        re.MULTILINE
    )

    if match is None:
        return None

    return float(
        match.group(1)
    )

# ================================================================
# READ RESULTS
# ================================================================

rows = []

for case_name, data in cases.items():

    with open(
        data["file"],
        "r"
    ) as file:

        text = file.read()

    row = {

        "Mesh": case_name,

        "Nodes": data["nodes"],

        "Cells": data["cells"],

        "Cl_p":
            get_value(
                text,
                "Cl_p"
            ),

        "Cd_p":
            get_value(
                text,
                "Cd_p"
            ),

        "Cl_v":
            get_value(
                text,
                "Cl_v"
            ),

        "Cd_v":
            get_value(
                text,
                "Cd_v"
            ),

        "Cl":
            get_value(
                text,
                "Cl"
            ),

        "Cd":
            get_value(
                text,
                "Cd"
            ),

        "Max mass residual":
            get_colon_value(
                text,
                "Maximum mass residual"
            )
    }

    rows.append(row)


df = pd.DataFrame(rows)

# ================================================================
# DISPLAY RAW RESULTS
# ================================================================

print()
print("==============================================================")
print("NACA 0012 GRID CONVERGENCE STUDY")
print("Re = 100, alpha = 10 degrees")
print("==============================================================")
print()

print(
    df.to_string(
        index=False
    )
)

# ================================================================
# PERCENTAGE DIFFERENCES
# ================================================================

Cl_coarse = df.loc[0, "Cl"]
Cl_medium = df.loc[1, "Cl"]
Cl_fine = df.loc[2, "Cl"]

Cd_coarse = df.loc[0, "Cd"]
Cd_medium = df.loc[1, "Cd"]
Cd_fine = df.loc[2, "Cd"]


def percentage_change(old, new):

    return (
        abs(new - old)
        /
        abs(new)
        *
        100.0
    )


Cl_CM = percentage_change(
    Cl_coarse,
    Cl_medium
)

Cl_MF = percentage_change(
    Cl_medium,
    Cl_fine
)

Cd_CM = percentage_change(
    Cd_coarse,
    Cd_medium
)

Cd_MF = percentage_change(
    Cd_medium,
    Cd_fine
)

print()
print("==============================================================")
print("COEFFICIENT CHANGES")
print("==============================================================")

print()
print("Lift coefficient:")
print(
    "Coarse -> Medium =",
    f"{Cl_CM:.4f} %"
)

print(
    "Medium -> Fine   =",
    f"{Cl_MF:.4f} %"
)

print()

print("Drag coefficient:")
print(
    "Coarse -> Medium =",
    f"{Cd_CM:.4f} %"
)

print(
    "Medium -> Fine   =",
    f"{Cd_MF:.4f} %"
)

# ================================================================
# CONVERGENCE RATIOS
#
# If the fine-grid change becomes smaller, this should generally
# be less than 1.
# ================================================================

Cl_ratio = (
    abs(Cl_fine - Cl_medium)
    /
    abs(Cl_medium - Cl_coarse)
)

Cd_ratio = (
    abs(Cd_fine - Cd_medium)
    /
    abs(Cd_medium - Cd_coarse)
)

print()
print("==============================================================")
print("REFINEMENT BEHAVIOUR")
print("==============================================================")

print()

print(
    "|Cl_f - Cl_m| / |Cl_m - Cl_c| =",
    Cl_ratio
)

print(
    "|Cd_f - Cd_m| / |Cd_m - Cd_c| =",
    Cd_ratio
)

print()

if Cl_ratio < 1.0:
    print(
        "Lift: refinement difference is decreasing."
    )
else:
    print(
        "Lift: refinement difference is NOT decreasing."
    )

if Cd_ratio < 1.0:
    print(
        "Drag: refinement difference is decreasing."
    )
else:
    print(
        "Drag: refinement difference is NOT decreasing."
    )

# ================================================================
# SAVE TABLE
# ================================================================

df.to_csv(
    "grid_convergence_results.csv",
    index=False
)

print()
print("Generated:")
print(
    "  grid_convergence_results.csv"
)

print()
print("==============================================================")