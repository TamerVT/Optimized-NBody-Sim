import sys
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# directory to save plots
def ensure_plot_dir():
    plot_dir = Path(__file__).parent / "plots"
    plot_dir.mkdir(exist_ok=True)
    return plot_dir

# colors and markers for different implementations
COLORS = ['#b22222', '#1f77b4', '#2ca02c', '#ff7f0e', '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']
MARKERS = ['o', 's', '^', 'D', 'v', 'P', 'H', 'X', 'd', 'p']

# Configure which implementations to include in the plot
# Set to None to include all implementations, or provide a list of implementation names
INCLUDE_IMPLEMENTATIONS = ['base', 'v1', 'v2', 'v3', 'v4', 'v5', 'v6', 'v7','v8', 'v9',  "flops_opt"]
CPU_NAME = "Apple M4 Pro"

# Configure which binary suffix to process
BINARY_SUFFIX = 'max'  # Specify the binary suffix to plot

# Configure plot type: 'speedup' or 'flops_per_cycle'
PLOT_TYPE = 'speedup'  # Options: 'speedup', 'flops_per_cycle'

def main():
    # get CSV file path from command-line
    if len(sys.argv) != 2:
        print("Usage: python plot_implementations.py <file.csv>")
        sys.exit(1)

    csv_file = Path(sys.argv[1])
    if not csv_file.exists():
        print(f"Error: file {csv_file} not found")
        sys.exit(1)

    # read CSV and group by implementation
    df = pd.read_csv(csv_file)

    # Aggregate duplicate entries by taking mean
    df_agg = df.groupby(['n_bodies', 'implementation', 'binary_suffix'], as_index=False).agg({
        'avg_cycles': 'mean',
        'avg_instructions': 'mean'
    }).reset_index()

    # Filter data for the specified binary suffix
    if BINARY_SUFFIX not in df_agg['binary_suffix'].unique():
        print(f"Error: Binary suffix '{BINARY_SUFFIX}' not found in data")
        print(f"Available suffixes: {df_agg['binary_suffix'].unique()}")
        sys.exit(1)

    df_suffix = df_agg[df_agg['binary_suffix'] == BINARY_SUFFIX]
    implementations = df_suffix['implementation'].unique()
    print(f"Processing binary suffix: {BINARY_SUFFIX}")

    # Filter implementations if specified
    if INCLUDE_IMPLEMENTATIONS is not None:
        # Keep only specified implementations, but ensure baseline is included
        available_impls = set(implementations)
        requested_impls = set(INCLUDE_IMPLEMENTATIONS)

        # Find baseline implementation (prefer 'base', otherwise use first available)
        if 'base' in available_impls:
            baseline_impl = 'base'
        else:
            baseline_impl = implementations[0]

        # Add baseline to requested implementations if not already there
        requested_impls.add(baseline_impl)

        # Filter to only requested implementations that exist in data
        implementations = [impl for impl in implementations if impl in requested_impls]

        if not implementations:
            print(f"Error: None of the specified implementations found for suffix {BINARY_SUFFIX}")
            sys.exit(1)
    else:
        # Find baseline implementation (prefer 'base', otherwise use first)
        if 'base' in implementations:
            baseline_impl = 'base'
        else:
            baseline_impl = implementations[0]

    # Get unique body counts
    body_counts = sorted(df_suffix['n_bodies'].unique())

    if PLOT_TYPE == 'speedup':
        # Calculate speedup relative to baseline for each body count
        plot_data = []

        for n_bodies in body_counts:
            # Get baseline time for this body count
            baseline_data = df_suffix[(df_suffix['n_bodies'] == n_bodies) &
                                    (df_suffix['implementation'] == baseline_impl)]
            if len(baseline_data) == 0:
                continue

            baseline_cycles = baseline_data['avg_cycles'].iloc[0]

            # Calculate speedup for each implementation
            for impl in implementations:
                if impl == baseline_impl:
                    continue  # Skip baseline in speedup plot

                impl_data = df_suffix[(df_suffix['n_bodies'] == n_bodies) &
                                    (df_suffix['implementation'] == impl)]
                if len(impl_data) == 0:
                    continue

                impl_cycles = impl_data['avg_cycles'].iloc[0]
                speedup = baseline_cycles / impl_cycles  # Speedup factor
                plot_data.append((impl, n_bodies, speedup))

    elif PLOT_TYPE == 'flops_per_cycle':
        # Calculate FLOPs per cycle for each implementation
        plot_data = []

        for n_bodies in body_counts:
            for impl in implementations:
                impl_data = df_suffix[(df_suffix['n_bodies'] == n_bodies) &
                                    (df_suffix['implementation'] == impl)]
                if len(impl_data) == 0:
                    continue

                cycles = impl_data['avg_cycles'].iloc[0]
                instructions = impl_data['avg_instructions'].iloc[0]
                # Estimate FLOPs as instructions (rough approximation)
                flops_per_cycle = instructions / cycles if cycles > 0 else 0
                plot_data.append((impl, n_bodies, flops_per_cycle))

    # Group plot data by implementation
    impl_data_dict = {}
    for impl, n_bodies, value in plot_data:
        if impl not in impl_data_dict:
            impl_data_dict[impl] = {'sizes': [], 'values': []}
        impl_data_dict[impl]['sizes'].append(n_bodies)
        impl_data_dict[impl]['values'].append(value)

    if len(impl_data_dict) == 0:
        print(f"Error: No data to plot for suffix {BINARY_SUFFIX}")
        sys.exit(1)

    if len(impl_data_dict) > len(COLORS):
        print(f"Error: can only plot up to {len(COLORS)} implementations at once")
        sys.exit(1)

    # plotting setup
    import matplotlib as mpl
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.size': 12,
        'axes.spines.right': False,
        'axes.spines.left': False,
        'axes.spines.top': False,
    })

    fig, ax = plt.subplots(figsize=(7.5, 4.5))

    if PLOT_TYPE == 'speedup':
        # Add horizontal line at y=1 (no speedup)
        ax.axhline(y=1, color='gray', linestyle='--', alpha=0.7, zorder=1)
        title = f'Implementation Speedup vs {baseline_impl} ({CPU_NAME}) - {BINARY_SUFFIX}'
        ylabel = '[speedup factor]'
        filename_prefix = f'implementations_speedup_{BINARY_SUFFIX}'
    else:  # flops_per_cycle
        title = f'Implementation FLOPs/Cycle ({CPU_NAME}) - {BINARY_SUFFIX}'
        ylabel = '[FLOPs per cycle]'
        filename_prefix = f'implementations_flops_per_cycle_{BINARY_SUFFIX}'

    # plot each implementation
    for idx, (impl, data) in enumerate(impl_data_dict.items()):
        ax.plot(
            data['sizes'],
            data['values'],
            marker=MARKERS[idx],
            linewidth=2.2,
            color=COLORS[idx],
            label=impl,
            zorder=2,
            markersize=6
        )

    ax.set_title(
        title,
        loc='left',
        fontweight='bold',
        pad=12
    )
    ax.set_ylabel(ylabel, rotation=0, labelpad=55, ha='left', va='center')
    ax.yaxis.set_label_coords(0, 1.02)
    ax.set_xlabel('input size n')
    ax.tick_params(axis='y', length=0)
    ax.grid(axis='y', color='lightgray', linewidth=0.5, alpha=0.7)
    ax.set_axisbelow(True)

    # Set x-axis to log scale since body counts span orders of magnitude
    ax.set_xscale('log')

    # Improve y-axis formatting
    ax.set_ylim(bottom=0)

    # legend
    ax.legend(title='Implementation', loc='upper left', bbox_to_anchor=(1, 1))

    plt.tight_layout()

    # save
    plot_dir = ensure_plot_dir()
    idx = 0
    while True:
        out_png = plot_dir / f"{filename_prefix}_{idx:02d}.png"
        if not out_png.exists():
            break
        idx += 1
    plt.savefig(out_png, dpi=300)
    print(f"\nPlot saved to {out_png}")
    plt.show()


if __name__ == '__main__':
    main()
