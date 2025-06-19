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
INCLUDE_IMPLEMENTATIONS = ['base', 'v1', 'v2', 'v3', 'v4', 'v5', 'v6', 'v7','v8', 'v9', 'v10']
CPU_NAME = "Apple M4 Pro"

# Configure which binary suffix to process
BINARY_SUFFIX = 'max'  # Specify the binary suffix to plot

# Configure plot type: 'speedup', 'flops_per_cycle', or 'binary_comparison'
PLOT_TYPE = 'binary_comparison'  # Options: 'speedup', 'flops_per_cycle', 'binary_comparison'

# For binary_comparison: specify single implementation to analyze (set to None to include all)
BINARY_COMPARISON_IMPLEMENTATION = 'v10'  # Specify single implementation for binary comparison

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
    })

    if PLOT_TYPE == 'binary_comparison':
        # For binary comparison, we need all binary suffixes
        if 'base' not in df_agg['binary_suffix'].unique():
            print("Error: 'base' binary suffix not found in data (required for binary comparison)")
            print(f"Available suffixes: {df_agg['binary_suffix'].unique()}")
            sys.exit(1)

        binary_suffixes = df_agg['binary_suffix'].unique()
        implementations = df_agg['implementation'].unique()
        print(f"Processing binary comparison with baseline 'base'")
        print(f"Available binary suffixes: {binary_suffixes}")
    else:
        # Filter data for the specified binary suffix
        if BINARY_SUFFIX not in df_agg['binary_suffix'].unique():
            print(f"Error: Binary suffix '{BINARY_SUFFIX}' not found in data")
            print(f"Available suffixes: {df_agg['binary_suffix'].unique()}")
            sys.exit(1)

        df_suffix = df_agg[df_agg['binary_suffix'] == BINARY_SUFFIX]
        implementations = df_suffix['implementation'].unique()
        print(f"Processing binary suffix: {BINARY_SUFFIX}")

    if PLOT_TYPE != 'binary_comparison':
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
    else:
        # For binary comparison, filter implementations if specified
        if BINARY_COMPARISON_IMPLEMENTATION is not None:
            if BINARY_COMPARISON_IMPLEMENTATION not in implementations:
                print(f"Error: Implementation '{BINARY_COMPARISON_IMPLEMENTATION}' not found")
                print(f"Available implementations: {implementations}")
                sys.exit(1)
            implementations = [BINARY_COMPARISON_IMPLEMENTATION]
            print(f"Binary comparison mode: analyzing only implementation '{BINARY_COMPARISON_IMPLEMENTATION}'")
        elif INCLUDE_IMPLEMENTATIONS is not None:
            available_impls = set(implementations)
            requested_impls = set(INCLUDE_IMPLEMENTATIONS)
            implementations = [impl for impl in implementations if impl in requested_impls]

            if not implementations:
                print("Error: None of the specified implementations found")
                sys.exit(1)

        # Get unique body counts from all data
        body_counts = sorted(df_agg['n_bodies'].unique())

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

    elif PLOT_TYPE == 'binary_comparison':
        # Calculate average speedup for each binary suffix relative to 'base'
        # Use fallback strategy when 'base' data is missing for some n_bodies
        plot_data = []

        print(f"Available implementations: {implementations}")
        print(f"Available body counts: {body_counts}")
        print(f"Available binary suffixes: {binary_suffixes}")

        # First, find all n_bodies values where 'base' suffix has data
        base_n_bodies = set()
        for n_bodies in body_counts:
            base_data_exists = any(len(df_agg[(df_agg['n_bodies'] == n_bodies) &
                                            (df_agg['implementation'] == impl) &
                                            (df_agg['binary_suffix'] == 'base')]) > 0
                                 for impl in implementations)
            if base_data_exists:
                base_n_bodies.add(n_bodies)

        print(f"N_bodies values with 'base' data: {sorted(base_n_bodies)}")

        for n_bodies in body_counts:
            print(f"\nProcessing n_bodies = {n_bodies}")

            # Check if we have baseline data for this n_bodies
            has_baseline = n_bodies in base_n_bodies

            for suffix in binary_suffixes:
                if suffix == 'base':
                    continue  # Skip baseline

                speedups_for_suffix = []
                valid_impls_for_suffix = 0

                # Strategy: if 'base' data is missing for this n_bodies,
                # use the closest available n_bodies with 'base' data
                baseline_n_bodies = n_bodies
                if not has_baseline and base_n_bodies:
                    # Find closest n_bodies value with base data
                    sorted_base_n_bodies = sorted(base_n_bodies)
                    # Find the closest value (prefer smaller if tie)
                    closest = min(sorted_base_n_bodies, key=lambda x: (abs(x - n_bodies), x))
                    baseline_n_bodies = closest
                    print(f"  Using baseline n_bodies={baseline_n_bodies} for comparison (original: {n_bodies})")

                if baseline_n_bodies is None:
                    print(f"  No baseline data available for suffix '{suffix}' at n_bodies={n_bodies}")
                    continue

                for impl in implementations:
                    # Get baseline ('base') cycles for this implementation
                    base_data = df_agg[(df_agg['n_bodies'] == baseline_n_bodies) &
                                     (df_agg['implementation'] == impl) &
                                     (df_agg['binary_suffix'] == 'base')]

                    # Get suffix cycles for this implementation and body count
                    suffix_data = df_agg[(df_agg['n_bodies'] == n_bodies) &
                                       (df_agg['implementation'] == impl) &
                                       (df_agg['binary_suffix'] == suffix)]

                    if len(base_data) > 0 and len(suffix_data) > 0:
                        base_cycles = base_data['avg_cycles'].iloc[0]
                        suffix_cycles = suffix_data['avg_cycles'].iloc[0]
                        # Scale baseline if using different n_bodies (rough approximation)
                        if baseline_n_bodies != n_bodies:
                            # Assume cycles scale quadratically with n_bodies for n-body simulation
                            scale_factor = (n_bodies / baseline_n_bodies) ** 2
                            base_cycles *= scale_factor
                        speedup = base_cycles / suffix_cycles if suffix_cycles > 0 else 0
                        speedups_for_suffix.append(speedup)
                        valid_impls_for_suffix += 1

                print(f"  Suffix '{suffix}': {valid_impls_for_suffix} valid implementations out of {len(implementations)}")

                if speedups_for_suffix:
                    # Calculate average speedup across implementations for this suffix
                    avg_speedup = np.mean(speedups_for_suffix)
                    plot_data.append((suffix, n_bodies, avg_speedup))
                    baseline_info = f" (scaled from {baseline_n_bodies})" if baseline_n_bodies != n_bodies else ""
                    print(f"    Average speedup: {avg_speedup:.3f}{baseline_info}")

    # Group plot data by first element (implementation or binary suffix)
    series_data_dict = {}
    for series_name, n_bodies, value in plot_data:
        if series_name not in series_data_dict:
            series_data_dict[series_name] = {'sizes': [], 'values': []}
        series_data_dict[series_name]['sizes'].append(n_bodies)
        series_data_dict[series_name]['values'].append(value)

    if len(series_data_dict) == 0:
        if PLOT_TYPE == 'binary_comparison':
            print("Error: No data to plot for binary comparison")
        else:
            print(f"Error: No data to plot for suffix {BINARY_SUFFIX}")
        sys.exit(1)

    if len(series_data_dict) > len(COLORS):
        if PLOT_TYPE == 'binary_comparison':
            print(f"Error: can only plot up to {len(COLORS)} binary suffixes at once")
        else:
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
    elif PLOT_TYPE == 'flops_per_cycle':
        title = f'Implementation FLOPs/Cycle ({CPU_NAME}) - {BINARY_SUFFIX}'
        ylabel = '[FLOPs per cycle]'
        filename_prefix = f'implementations_flops_per_cycle_{BINARY_SUFFIX}'
    else:  # binary_comparison
        # Add horizontal line at y=1 (no speedup)
        ax.axhline(y=1, color='gray', linestyle='--', alpha=0.7, zorder=1)
        if BINARY_COMPARISON_IMPLEMENTATION is not None:
            title = f'Binary Suffix Speedup vs base for {BINARY_COMPARISON_IMPLEMENTATION} ({CPU_NAME})'
        else:
            title = f'Binary Suffix Speedup vs base ({CPU_NAME})'
        ylabel = '[speedup factor]'
        if BINARY_COMPARISON_IMPLEMENTATION is not None:
            filename_prefix = f'binary_comparison_speedup_{BINARY_COMPARISON_IMPLEMENTATION}'
        else:
            filename_prefix = f'binary_comparison_speedup'

    # plot each series (implementation or binary suffix)
    for idx, (series_name, data) in enumerate(series_data_dict.items()):
        ax.plot(
            data['sizes'],
            data['values'],
            marker=MARKERS[idx],
            linewidth=2.2,
            color=COLORS[idx],
            label=series_name,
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
    if PLOT_TYPE == 'binary_comparison':
        legend_title = 'Binary Suffix'
    else:
        legend_title = 'Implementation'
    ax.legend(title=legend_title, loc='upper left', bbox_to_anchor=(1, 1))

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
