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


def plot_conservation_vs_timestep(results_dir, output_name="conservation_analysis.png"):
    # Find all result files in the directory
    import glob
    result_files = sorted(glob.glob(os.path.join(results_dir, "result_dt*.txt")))

    print(f"Found {len(result_files)} result files")

    # Extract timesteps and conservation data
    timesteps = []
    mass_drift = []
    momentum_drift = []
    energy_drift = []

    for result_file in result_files:
        # Extract dt from filename
        filename = os.path.basename(result_file)
        dt_str = filename.replace("result_dt", "").replace(".txt", "")
        dt = float(dt_str)
        timesteps.append(dt)

        # Read conservation vectors
        fields = read_field(result_file)

        if 'conservation_mass' in fields:
            mass = fields['conservation_mass'].flatten()
            mass_drift.append((mass[-1] - mass[0]) / (mass[0] + 1e-10))
        else:
            mass_drift.append(0.0)

        if 'conservation_rmomentum' in fields:
            momentum = fields['conservation_rmomentum'].flatten()
            momentum_drift.append((momentum[-1] - momentum[0]) / (abs(momentum[0]) + 1e-10))
        else:
            momentum_drift.append(0.0)

        if 'conservation_energy' in fields:
            energy = fields['conservation_energy'].flatten()
            energy_drift.append((energy[-1] - energy[0]) / (energy[0] + 1e-10))
        else:
            energy_drift.append(0.0)

    # Sort by timestep
    sorted_indices = np.argsort(timesteps)
    timesteps = np.array(timesteps)[sorted_indices]
    mass_drift = np.array(mass_drift)[sorted_indices]
    momentum_drift = np.array(momentum_drift)[sorted_indices]
    energy_drift = np.array(energy_drift)[sorted_indices]

    # Create plot
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))

    # Mass conservation
    axes[0].loglog(timesteps, np.abs(mass_drift), 'o-', linewidth=2, markersize=8, label='Mass drift')
    axes[0].set_xlabel('Time step [s]', fontsize=12)
    axes[0].set_ylabel('Relative drift', fontsize=12)
    axes[0].set_title('Mass Conservation', fontsize=14)
    axes[0].grid(True, which='both', alpha=0.3)
    axes[0].legend(fontsize=10)

    # Momentum conservation
    axes[1].loglog(timesteps, np.abs(momentum_drift), 'o-', linewidth=2, markersize=8,
                   label='Momentum drift', color='orange')
    axes[1].set_xlabel('Time step [s]', fontsize=12)
    axes[1].set_ylabel('Relative drift', fontsize=12)
    axes[1].set_title('Radial Momentum Conservation', fontsize=14)
    axes[1].grid(True, which='both', alpha=0.3)
    axes[1].legend(fontsize=10)

    # Energy conservation
    axes[2].loglog(timesteps, np.abs(energy_drift), 'o-', linewidth=2, markersize=8,
                   label='Energy drift', color='green')
    axes[2].set_xlabel('Time step [s]', fontsize=12)
    axes[2].set_ylabel('Relative drift', fontsize=12)
    axes[2].set_title('Kinetic Energy Conservation', fontsize=14)
    axes[2].grid(True, which='both', alpha=0.3)
    axes[2].legend(fontsize=10)

    fig.tight_layout()
    plot_path = os.path.join(os.path.dirname(results_dir), output_name)
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    plt.show()


def plot_conservation_evolution(result_file, output_name="conservation_evolution.png"):
    fields = read_field(result_file)

    if 'conservation_mass' not in fields:
        print("No conservation data found in file")
        return

    mass = fields['conservation_mass'].flatten()[0:-2]
    momentum = fields['conservation_rmomentum'].flatten()[0:-2]
    energy = fields['conservation_energy'].flatten()[0:-2]

    n_steps = len(mass)
    time_indices = np.arange(n_steps)

    # Normalize to initial values
    mass_norm = mass / max(mass)
    momentum_norm = momentum / max(abs(momentum))
    energy_norm = energy / max(abs(energy))

    # Create plot
    fig, axes = plt.subplots(3, 1, figsize=(10, 12))

    # Mass
    axes[0].plot(time_indices, mass_norm, linewidth=2, label='Normalized mass')
    axes[0].set_xlabel('Time step', fontsize=12)
    axes[0].set_ylabel('Mass', fontsize=12)
    axes[0].set_title('Mass Conservation', fontsize=14)
    axes[0].grid(True, alpha=0.3)

    # Momentum
    axes[1].plot(time_indices, momentum_norm, linewidth=2, color='orange', label='Normalized momentum')
    axes[1].set_xlabel('Time step', fontsize=12)
    axes[1].set_ylabel('Momentum', fontsize=12)
    axes[1].set_title('Momentum Conservation', fontsize=14)
    axes[1].grid(True, alpha=0.3)

    # Energy
    axes[2].plot(time_indices, energy_norm, linewidth=2, color='green', label='Normalized energy')
    axes[2].set_xlabel('Time step', fontsize=12)
    axes[2].set_ylabel('Energy', fontsize=12)
    axes[2].set_title('Kinetic Energy Conservation', fontsize=14)
    axes[2].grid(True, alpha=0.3)

    fig.tight_layout()
    output_path = os.path.join(os.path.dirname(result_file), output_name)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    print(f"Saved evolution plot to {output_path}")
    plt.show()


def main():
    if len(sys.argv) > 1:
        # If path provided as argument
        path = sys.argv[1]
        if os.path.isfile(path):
            # Single file - do evolution plot
            plot_conservation_evolution(path)
        else:
            print(f"Error: {path} not found")
    else:
        # Default: look for test.txt in current directory
        test_file = os.path.join(os.getcwd(), "test.txt")

        if os.path.exists(test_file):
            print(f"Analyzing conservation evolution from {test_file}...")
            plot_conservation_evolution(test_file)
        else:
            print(f"File not found: {test_file}")
            print("Usage: python3 plot_conservation.py [path_to_result_file]")


if __name__ == "__main__":
    main()
