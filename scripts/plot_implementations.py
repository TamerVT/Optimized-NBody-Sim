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

# Configure implementations with custom names and binary suffixes
# Each entry is a dictionary with:
# - 'impl': the implementation name as it appears in the CSV
# - 'name': display name for the plot (optional, defaults to impl name)
# - 'suffix': binary suffix for this implementation (optional, defaults to BINARY_SUFFIX)
IMPLEMENTATION_CONFIG = [
    {'impl': 'v2', 'name': 'Blocked Traversal', 'suffix': 'opt_flop'},
    # {'impl': 'v7', 'name': 'v7', 'suffix': 'max'},
    # {'impl': 'v2', 'name': 'v2', 'suffix': 'max'},
    # {'impl': 'v6', 'name': 'v6', 'suffix': 'opt'},
    {'impl': 'v7', 'name': 'v7', 'suffix': 'opt_flop'},
    {'impl': 'v8', 'name': 'Best', 'suffix': 'max_flop'},
    {'impl': 'v9', 'name': 'Best Scalar', 'suffix': 'opt_flop'},
    {'impl': 'flops_opt', 'name': 'FLOP reduction', 'suffix': 'opt_flop'},
    # {'impl': 'base', 'name': 'Baseline', 'suffix': 'opt'},
]

# Set to None to include all configured implementations
INCLUDE_IMPLEMENTATIONS = None

CPU_NAME = "Intel i5 10500T"

# Default binary suffix (used when not specified in IMPLEMENTATION_CONFIG)
BINARY_SUFFIX = 'max'

# Configure plot type: 'speedup', 'flops_per_cycle', or 'binary_comparison'
PLOT_TYPE = 'flops_per_cycle'  # Options: 'speedup', 'flops_per_cycle', 'binary_comparison'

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
        'avg_instructions': 'mean',
        'avg_flops': 'mean'
    })

    # Process implementation configuration
    impl_configs = []
    if INCLUDE_IMPLEMENTATIONS is not None:
        # Filter to only included implementations
        included_set = set(INCLUDE_IMPLEMENTATIONS)
        for config in IMPLEMENTATION_CONFIG:
            if config['impl'] in included_set:
                impl_configs.append(config)
    else:
        impl_configs = IMPLEMENTATION_CONFIG.copy()

    # Validate that all configured implementations exist in data
    available_impls = set(df_agg['implementation'].unique())
    valid_configs = []
    for config in impl_configs:
        impl_name = config['impl']
        suffix = config.get('suffix', BINARY_SUFFIX)

        # Check if this implementation+suffix combination exists
        impl_suffix_data = df_agg[(df_agg['implementation'] == impl_name) &
                                  (df_agg['binary_suffix'] == suffix)]
        if len(impl_suffix_data) > 0:
            valid_configs.append(config)
        else:
            print(f"Warning: Implementation '{impl_name}' with suffix '{suffix}' not found in data")

    impl_configs = valid_configs
    if not impl_configs:
        print("Error: No valid implementation configurations found")
        sys.exit(1)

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
        # Get unique body counts from all configured implementation data
        all_data_frames = []
        for config in impl_configs:
            impl_name = config['impl']
            suffix = config.get('suffix', BINARY_SUFFIX)
            impl_data = df_agg[(df_agg['implementation'] == impl_name) &
                              (df_agg['binary_suffix'] == suffix)]
            if len(impl_data) > 0:
                all_data_frames.append(impl_data)

        if not all_data_frames:
            print("Error: No data found for configured implementations")
            sys.exit(1)

        df_combined = pd.concat(all_data_frames, ignore_index=True)
        print(f"Processing {len(impl_configs)} configured implementations")

    if PLOT_TYPE != 'binary_comparison':
        # Find baseline implementation (prefer 'base', otherwise use first configured)
        baseline_config = None
        for config in impl_configs:
            if config['impl'] == 'base':
                baseline_config = config
                break
        if baseline_config is None:
            baseline_config = impl_configs[0]

        baseline_impl = baseline_config['impl']
        baseline_suffix = baseline_config.get('suffix', BINARY_SUFFIX)

        # Get unique body counts from combined data
        body_counts = sorted(df_combined['n_bodies'].unique())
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
            baseline_data = df_agg[(df_agg['n_bodies'] == n_bodies) &
                                  (df_agg['implementation'] == baseline_impl) &
                                  (df_agg['binary_suffix'] == baseline_suffix)]
            if len(baseline_data) == 0:
                continue

            baseline_cycles = baseline_data['avg_cycles'].iloc[0]

            # Calculate speedup for each configured implementation
            for config in impl_configs:
                impl_name = config['impl']
                display_name = config.get('name', impl_name)
                suffix = config.get('suffix', BINARY_SUFFIX)

                if impl_name == baseline_impl:
                    continue  # Skip baseline in speedup plot

                impl_data = df_agg[(df_agg['n_bodies'] == n_bodies) &
                                  (df_agg['implementation'] == impl_name) &
                                  (df_agg['binary_suffix'] == suffix)]
                if len(impl_data) == 0:
                    continue

                impl_cycles = impl_data['avg_cycles'].iloc[0]
                speedup = baseline_cycles / impl_cycles  # Speedup factor
                plot_data.append((display_name, n_bodies, speedup))

    elif PLOT_TYPE == 'flops_per_cycle':
        # Calculate FLOPs per cycle for each configured implementation
        plot_data = []

        for n_bodies in body_counts:
            for config in impl_configs:
                impl_name = config['impl']
                display_name = config.get('name', impl_name)
                suffix = config.get('suffix', BINARY_SUFFIX)

                impl_data = df_agg[(df_agg['n_bodies'] == n_bodies) &
                                  (df_agg['implementation'] == impl_name) &
                                  (df_agg['binary_suffix'] == suffix)]
                if len(impl_data) == 0:
                    continue

                cycles = impl_data['avg_cycles'].iloc[0]
                instructions = impl_data['avg_instructions'].iloc[0]
                # Estimate FLOPs as instructions (rough approximation)
                flops = impl_data['avg_flops'].iloc[0] # This line now works correctly
                flops_per_cycle = flops / cycles
                plot_data.append((display_name, n_bodies, flops_per_cycle))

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
        baseline_display = baseline_config.get('name', baseline_impl)
        ax.axhline(y=1, color='gray', linestyle='--', alpha=0.7, zorder=1,
                  label=f'{baseline_display}')
        title = f'Implementation Speedup vs {baseline_display} ({CPU_NAME})'
        ylabel = '[speedup factor]'
        filename_prefix = f'implementations_speedup'
    elif PLOT_TYPE == 'flops_per_cycle':
        title = f'Implementation FLOPs/Cycle ({CPU_NAME})'
        ylabel = '[FLOPs per cycle]'
        filename_prefix = f'implementations_flops_per_cycle'
    else:  # binary_comparison
        # Add horizontal line at y=1 (no speedup)
        ax.axhline(y=1, color='gray', linestyle='--', alpha=0.7, zorder=1,
                  label='base')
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
        out_png = plot_dir / f"{filename_prefix}_{idx:02d}.pdf"
        if not out_png.exists():
            break
        idx += 1
    plt.savefig(out_png, dpi=300)
    print(f"\nPlot saved to {out_png}")
    plt.show()


if __name__ == '__main__':
    main()
