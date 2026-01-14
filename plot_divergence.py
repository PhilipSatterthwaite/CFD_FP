import numpy as np
import matplotlib.pyplot as plt
import sys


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


def plot_divergence(input_file, len_R=1.0, len_Z=1.0):
    # Read data
    data = read_field(input_file)

    div_vel = data["divergence"]  # Divergence is stored in temperature field

    # Get dimensions
    nz = div_vel.shape[0]  # First dimension is Z (rows in file)
    nr = div_vel.shape[1]  # Second dimension is R (columns in file)

    # Create physical coordinate arrays for cell centers
    # Divergence is computed at cell centers (1:NR, 1:NZ)
    delr = len_R / nr
    delz = len_Z / nz

    # Cell center coordinates
    r_centers = np.linspace(delr/2, len_R - delr/2, nr)
    z_centers = np.linspace(delz/2, len_Z - delz/2, nz)

    # Create meshgrid (Z, R) for plotting
    Z, R = np.meshgrid(z_centers, r_centers)

    # Create figure
    fig, ax = plt.subplots(figsize=(10, 6))

    # Plot divergence
    # div_vel is [nz, nr] from file (z_index, r_index)
    # For contourf: need to transpose to [nr, nz] to match meshgrid orientation
    cf = ax.contourf(Z, R, div_vel.T, levels=50, cmap="viridis")

    ax.set_title("Velocity Divergence", fontsize=14)
    ax.set_xlabel("z [m]", fontsize=12)
    ax.set_ylabel("r [m]", fontsize=12)

    cbar = plt.colorbar(cf, ax=ax, label="∇·u [1/s]")

    # Add grid
    ax.grid(True, alpha=0.3, linestyle='--', linewidth=0.5)

    plt.tight_layout()
    plt.savefig("divergence_plot.png", dpi=300, bbox_inches='tight')
    plt.show()


if __name__ == "__main__":
    # Default parameters
    input_file = "test.txt"
    len_R = 1.0
    len_Z = 1.0

    # Parse command line arguments
    if len(sys.argv) > 1:
        input_file = sys.argv[1]
    if len(sys.argv) > 2:
        len_R = float(sys.argv[2])
    if len(sys.argv) > 3:
        len_Z = float(sys.argv[3])

    plot_divergence(input_file, len_R, len_Z)
