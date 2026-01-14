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
    fluid_frac = data.get("fluid_fraction", None)

    # -----------------------------
    # Sanity check
    # -----------------------------
    print("Final shapes:")
    print("u:", rvel.shape)
    print("v:", zvel.shape)
    print("p:", pressure.shape)
    if fluid_frac is not None:
        print("fluid_fraction:", fluid_frac.shape)

    # -----------------------------
    # Plot
    # -----------------------------
    fig, axes = plt.subplots(1, 4, figsize=(20, 5))
    fields = [
        (rvel, "Radial Velocity (u)", "u"),
        (zvel, "Axial Velocity (v)", "v"),
        (pressure, "Pressure (p)", "p"),
        (fluid_frac, "Fluid Fraction", "α"),
    ]

    for ax, (field, title, label) in zip(axes, fields):
        # Each field can have different dimensions (staggered grid)
        # Data comes in as field[z_index, r_index] from Fortran file
        nz_field = field.shape[0]  # First dimension is Z
        nr_field = field.shape[1]  # Second dimension is R
        z_coords = np.arange(nz_field)
        r_coords = np.arange(nr_field)
        Z_field, R_field = np.meshgrid(z_coords, r_coords)

        # field[z, r] but contourf expects (X[ny,nx], Y[ny,nx], Z[ny,nx])
        # Z_field, R_field from meshgrid are [r, z] indexed
        # So we need to transpose field to match: field.T gives [r, z]
        cf = ax.contourf(Z_field, R_field, field.T, levels=50, cmap="viridis")
        ax.set_title(title, fontsize=16)
        ax.set_xlabel("z", fontsize=14)
        ax.set_ylabel("r", fontsize=14)
        ax.tick_params(labelsize=12)
        cbar = plt.colorbar(cf, ax=ax, label=label)
        cbar.ax.tick_params(labelsize=12)
        cbar.set_label(label, fontsize=14)

        # Overlay cylinder boundary if fluid fraction exists
        if fluid_frac is not None and label != "α":
            # Create meshgrid for fluid_frac specifically
            nz_frac = fluid_frac.shape[0]
            nr_frac = fluid_frac.shape[1]
            z_frac = np.arange(nz_frac)
            r_frac = np.arange(nr_frac)
            Z_frac, R_frac = np.meshgrid(z_frac, r_frac)
            ax.contour(Z_frac, R_frac, fluid_frac.T, levels=[0.5], colors='red', linewidths=2)

    fig.tight_layout()
    plt.savefig("field_contours.png", dpi=300)
    plt.show()


# -----------------------------
# Run
# -----------------------------
plot_field_data("test.txt")
