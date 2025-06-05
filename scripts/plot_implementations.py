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
    df_agg = df.groupby(['n_bodies', 'implementation'], as_index=False)['avg_cycles'].mean()

    implementations = df_agg['implementation'].unique()

    # Find baseline implementation (prefer 'base', otherwise use first)
    if 'base' in implementations:
        baseline_impl = 'base'
    else:
        baseline_impl = implementations[0]

    # Get unique body counts
    body_counts = sorted(df_agg['n_bodies'].unique())

    # Calculate speedup relative to baseline for each body count
    speedup_data = []

    for n_bodies in body_counts:
        # Get baseline time for this body count
        baseline_data = df_agg[(df_agg['n_bodies'] == n_bodies) &
                              (df_agg['implementation'] == baseline_impl)]
        if len(baseline_data) == 0:
            continue

        baseline_cycles = baseline_data['avg_cycles'].iloc[0]

        # Calculate speedup for each implementation
        for impl in implementations:
            if impl == baseline_impl:
                continue  # Skip baseline in speedup plot

            impl_data = df_agg[(df_agg['n_bodies'] == n_bodies) &
                              (df_agg['implementation'] == impl)]
            if len(impl_data) == 0:
                continue

            impl_cycles = impl_data['avg_cycles'].iloc[0]
            speedup = baseline_cycles / impl_cycles  # Speedup factor
            speedup_data.append((impl, n_bodies, speedup))

    # Group speedup data by implementation
    impl_speedups = {}
    for impl, n_bodies, speedup in speedup_data:
        if impl not in impl_speedups:
            impl_speedups[impl] = {'sizes': [], 'speedups': []}
        impl_speedups[impl]['sizes'].append(n_bodies)
        impl_speedups[impl]['speedups'].append(speedup)

    if len(impl_speedups) > len(COLORS):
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

    # Add horizontal line at y=1 (no speedup)
    ax.axhline(y=1, color='gray', linestyle='--', alpha=0.7, zorder=1)

    # plot each implementation's speedup
    for idx, (impl, data) in enumerate(impl_speedups.items()):
        ax.plot(
            data['sizes'],
            data['speedups'],
            marker=MARKERS[idx],
            linewidth=2.2,
            color=COLORS[idx],
            label=impl,
            zorder=2,
            markersize=6
        )

    ax.set_title(
        f'Implementation Speedup vs {baseline_impl}',
        loc='left',
        fontweight='bold',
        pad=12
    )
    ax.set_ylabel('[speedup factor]', rotation=0, labelpad=55, ha='left', va='center')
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
        out_png = plot_dir / f"implementations_speedup_{idx:02d}.png"
        if not out_png.exists():
            break
        idx += 1
    plt.savefig(out_png, dpi=300)
    print(f"\nPlot saved to {out_png}")
    plt.show()


if __name__ == '__main__':
    main()
