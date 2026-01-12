import numpy as np
import matplotlib.pyplot as plt


def read_field(filename):
    fields = {}
    current = None
    buffer = []

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()

            if line.endswith(":"):
                if current is not None:
                    fields[current] = np.array(buffer, dtype=float)
                current = line[:-1]
                buffer = []
                continue

            if not line:
                continue

            buffer.append([float(x) for x in line.split()])

    if current is not None:
        fields[current] = np.array(buffer, dtype=float)

    return fields


def plot_field_data(input_file):
    # -----------------------------
    # Read raw data
    # -----------------------------
    data = read_field(input_file)

    rvel = data["rvel"]
    zvel = data["zvel"]
    pressure = data["pressure"]
    temperature = data["temperature"]
    fluid_frac = data.get("fluid_fraction", None)

    # -----------------------------
    # Sanity check
    # -----------------------------
    print("Final shapes:")
    print("u:", rvel.shape)
    print("v:", zvel.shape)
    print("p:", pressure.shape)
    print("T:", temperature.shape)
    if fluid_frac is not None:
        print("fluid_fraction:", fluid_frac.shape)

    # -----------------------------
    # Coordinates
    # -----------------------------
    # Data comes in as rvel[z_index, r_index] from file
    # (Fortran writes: for each z, write all r values)
    nz = rvel.shape[0]  # First dimension is Z
    nr = rvel.shape[1]  # Second dimension is R
    z_coords = np.arange(nz)
    r_coords = np.arange(nr)
    Z, R = np.meshgrid(z_coords, r_coords)

    # -----------------------------
    # Plot
    # -----------------------------
    if fluid_frac is not None:
        fig, axes = plt.subplots(2, 3, figsize=(18, 10))
        axes = axes.flat
        fields = [
            (rvel, "Radial Velocity (u)", "u"),
            (zvel, "Axial Velocity (v)", "v"),
            (pressure, "Pressure (p)", "p"),
            (temperature, "Temperature (T)", "T"),
            (fluid_frac, "Fluid Fraction", "α"),
            (np.sqrt(rvel**2 + zvel**2), "Velocity Magnitude", "|V|"),
        ]
    else:
        fig, axes = plt.subplots(2, 2, figsize=(12, 10))
        axes = axes.flat
        fields = [
            (rvel, "Radial Velocity (u)", "u"),
            (zvel, "Axial Velocity (v)", "v"),
            (pressure, "Pressure (p)", "p"),
            (temperature, "Temperature (T)", "T"),
        ]

    for ax, (field, title, label) in zip(axes, fields):
        # field[z, r] but contourf expects (X[ny,nx], Y[ny,nx], Z[ny,nx])
        # Z, R from meshgrid are [r, z] indexed
        # So we need to transpose field to match: field.T gives [r, z]
        cf = ax.contourf(Z, R, field.T, levels=50, cmap="viridis")
        ax.set_title(title)
        ax.set_xlabel("z (axial)")
        ax.set_ylabel("r (radial)")
        plt.colorbar(cf, ax=ax, label=label)

        # Overlay cylinder boundary if fluid fraction exists
        if fluid_frac is not None and label != "α":
            ax.contour(Z, R, fluid_frac.T, levels=[0.5], colors='red', linewidths=2)

    fig.tight_layout()
    plt.savefig("field_contours.png", dpi=300)
    plt.show()


# -----------------------------
# Run
# -----------------------------
plot_field_data("test.txt")
