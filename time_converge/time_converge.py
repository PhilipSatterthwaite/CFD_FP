import subprocess
import numpy as np
import matplotlib.pyplot as plt
import os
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


def run_simulation(dt, output_dir):
    output_file = os.path.abspath(os.path.join(output_dir, f"result_dt{dt:.1e}.txt"))

    if os.path.exists(output_file):
        return output_file

    print(f"Running dt={dt:.1e}")
    cmd = [
        "./axisym",
        "30", "30",
        "1.0", "1.0",
        str(dt), "0.1",
        output_file,
        "0.25", "1.0"
    ]
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    print(f"Completed dt={dt:.1e}")
    return output_file


def probe_midpoint(field, nr, nz):
    mid_r = nr // 2
    mid_z = nz // 2
    return field[mid_z, mid_r]


def main():
    timesteps = [5e-5, 4e-5, 3e-5, 2e-5, 1e-5, 9e-6, 8e-6, 1e-6]

    output_dir = os.path.join(os.getcwd(), "time_converge", "convergence_results")
    os.makedirs(output_dir, exist_ok=True)

    results = {}
    nr = nz = 30

    for dt in timesteps:
        output_file = run_simulation(dt, output_dir)

        if output_file and os.path.exists(output_file):
            fields = read_field(output_file)
            results[dt] = {
                'output_file': output_file,
                'fields': fields
            }

    zvel_midpoint = {}
    for dt in timesteps:
        if dt in results:
            zvel = results[dt]['fields']['zvel']
            zvel_midpoint[dt] = probe_midpoint(zvel, nr, nz)

    finest_dt = timesteps[-1]
    finest_value = zvel_midpoint[finest_dt]

    errors = []
    dt_values = []

    for dt in timesteps[:-1]:
        if dt in zvel_midpoint:
            error = abs(zvel_midpoint[dt] - finest_value)
            errors.append(error)
            dt_values.append(dt)

    # Create convergence plot
    fig, ax = plt.subplots(figsize=(8, 6))

    ax.loglog(dt_values, errors, 'o-', linewidth=2, markersize=8, label='Error')

    if len(dt_values) > 1:
        dt_ref = np.array(dt_values)
        # First order reference
        first_order = errors[0] * (dt_ref / dt_ref[0])
        ax.loglog(dt_ref, first_order, '--', color='gray', alpha=0.5, label='1st order')

    ax.set_xlabel('Time step [s]', fontsize=12)
    ax.set_ylabel('Error', fontsize=12)
    ax.set_title('Temporal Convergence', fontsize=14)
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(fontsize=10)

    plot_file = os.path.join(os.getcwd(), "time_converge", "convergence_plot.png")
    plt.savefig(plot_file, dpi=300, bbox_inches='tight')

    # Compute convergence order from last two points
    if len(errors) >= 2:
        order = np.log(errors[-1] / errors[-2]) / np.log(dt_values[-1] / dt_values[-2])
        print(f"Convergence order: {order:.3f}")


if __name__ == "__main__":
    main()
