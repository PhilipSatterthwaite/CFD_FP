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
    data = read_field(input_file)

    rvel = data["rvel"]
    zvel = data["zvel"]
    pressure = data["pressure"]
    fluid_frac = data.get("fluid_fraction", None)

    fig, axes = plt.subplots(1, 4, figsize=(20, 5))
    fields = [
        (rvel, "Radial Velocity (u)", "u"),
        (zvel, "Axial Velocity (v)", "v"),
        (pressure, "Pressure (p)", "p"),
        (fluid_frac, "Fluid Fraction", "α"),
    ]

    for ax, (field, title, label) in zip(axes, fields):
        nz_field = field.shape[0]
        nr_field = field.shape[1] 
        z_coords = np.arange(nz_field)
        r_coords = np.arange(nr_field)
        Z_field, R_field = np.meshgrid(z_coords, r_coords)

        cf = ax.contourf(Z_field, R_field, field.T, levels=50, cmap="viridis")
        ax.set_title(title, fontsize=16)
        ax.set_xlabel("z", fontsize=14)
        ax.set_ylabel("r", fontsize=14)
        ax.tick_params(labelsize=12)
        cbar = plt.colorbar(cf, ax=ax, label=label)
        cbar.ax.tick_params(labelsize=12)
        cbar.set_label(label, fontsize=14)

        if fluid_frac is not None and label != "α":
            nz_frac = fluid_frac.shape[0]
            nr_frac = fluid_frac.shape[1]
            z_frac = np.arange(nz_frac)
            r_frac = np.arange(nr_frac)
            Z_frac, R_frac = np.meshgrid(z_frac, r_frac)
            ax.contour(Z_frac, R_frac, fluid_frac.T, levels=[0.5], colors='red', linewidths=2)

    fig.tight_layout()
    plt.savefig("field_contours.png", dpi=300)
    plt.show()

plot_field_data("test.txt")
