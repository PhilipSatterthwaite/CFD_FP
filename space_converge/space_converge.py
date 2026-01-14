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


def run_simulation(nr, nz, output_dir):
    output_file = os.path.abspath(os.path.join(output_dir, f"result_nr{nr}_nz{nz}.txt"))

    if os.path.exists(output_file):
        return output_file

    print(f"Running {nr}x{nz}")
    cmd = [
        "./axisym",
        str(nr), str(nz),
        "1.0", "1.0",
        "0.00001", "0.1",
        output_file,
        "0.25", "1.0"
    ]
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    print(f"  Completed {nr}x{nz}")
    return output_file


def probe_midpoint(field, nr, nz):
    mid_r = nr // 2
    mid_z = nz // 2

    return field[mid_z, mid_r]


def main():
    resolutions = [40, 50, 60, 70, 80, 100, 200]

    output_dir = os.path.join(os.getcwd(), "space_converge", "convergence_results")
    os.makedirs(output_dir, exist_ok=True)

    results = {}

    for res in resolutions:
        nr = nz = res
        output_file = run_simulation(nr, nz, output_dir)

        if output_file and os.path.exists(output_file):
            fields = read_field(output_file)
            results[res] = {
                'output_file': output_file,
                'fields': fields
            }

    zvel_midpoint = {}
    for res in resolutions:
        if res in results:
            zvel = results[res]['fields']['zvel']
            zvel_midpoint[res] = probe_midpoint(zvel, res, res)

    finest_res = resolutions[-1]
    finest_value = zvel_midpoint[finest_res]

    errors = []
    h_values = []

    for res in resolutions[:-1]:
        if res in zvel_midpoint:
            error = abs(zvel_midpoint[res] - finest_value)
            errors.append(error)
            h_values.append(1.0 / res)

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.loglog(h_values, errors, 'o-', linewidth=2, markersize=8, label='Radial velocity error')

    if len(h_values) > 1:
        h_ref = np.array(h_values)
        first_order = errors[0] * (h_ref / h_ref[0])
        ax.loglog(h_ref, first_order, '--', color='red', alpha=0.5, label='1st order')
        second_order = errors[0] * (h_ref / h_ref[0])**2
        ax.loglog(h_ref, second_order, '--', color='red', alpha=0.5, label='2nd order')

    ax.set_xlabel('Grid size [m]', fontsize=12)
    ax.set_ylabel('Error', fontsize=12)
    ax.set_title('Spatial Convergence', fontsize=14)
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(fontsize=10)

    plot_file = os.path.join(os.getcwd(), "space_converge", "convergence_plot.png")
    plt.savefig(plot_file, dpi=300, bbox_inches='tight')

    if len(errors) >= 2:
        order = np.log(errors[-1] / errors[-2]) / np.log(h_values[-1] / h_values[-2])
        print(f"Convergence order: {order:.3f}")


if __name__ == "__main__":
    main()
