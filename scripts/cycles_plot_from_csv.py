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

# default styles for up to 10 files
COLORS = ['#b22222', '#1f77b4', '#2ca02c', '#ff7f0e', '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']
MARKERS = ['o', 's', '^', 'D', 'v', 'P', 'H', 'X', 'd', 'p']


def main():
    # get CSV file paths from command-line
    if len(sys.argv) < 2:
        print("Usage: python plot_multiple_csv.py <file1.csv> [file2.csv] [file3.csv]")
        sys.exit(1)

    csv_files = [Path(p) for p in sys.argv[1:]]
    if len(csv_files) > len(COLORS):
        print(f"Error: can only plot up to {len(COLORS)} files at once")
        sys.exit(1)

    # read each CSV and extract cycles
    data_list = []
    for path in csv_files:
        df = pd.read_csv(path)
        sizes = df['n_bodies'].to_numpy()
        cycles = df['cycles'].to_numpy()
        data_list.append((path.stem, sizes, cycles))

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

    # background stripes based on cycles
    all_vals = np.concatenate([vals for _, _, vals in data_list])
    y_min, y_max = 0, all_vals.max() * 1.05
    y_step = (y_max - y_min) / 10  # adjust stripe height
    band_color = '#f5f5f5'
    for y in np.arange(y_min, y_max, y_step * 2):
        ax.axhspan(y, y + y_step, facecolor=band_color, zorder=0)
    ax.set_ylim(y_min, y_max)

    # plot each dataset
    for idx, (label, sizes, vals) in enumerate(data_list):
        ax.plot(
            sizes,
            vals,
            marker=MARKERS[idx],
            linewidth=2.2,
            color=COLORS[idx],
            label=label,
            zorder=2
        )

    ax.set_title(
        'Performance of Barnes–Hut force kernel',
        loc='left',
        fontweight='bold',
        pad=12
    )
    ax.set_ylabel('cycles', rotation=0, labelpad=55, ha='left', va='center')
    ax.yaxis.set_label_coords(0, 1.02)
    ax.set_xlabel('input size n')
    ax.tick_params(axis='y', length=0)
    ax.grid(axis='y', color='white', linewidth=1)
    ax.set_axisbelow(True)

    # legend
    ax.legend(title='Dataset', loc='upper left', bbox_to_anchor=(1, 1))

    plt.tight_layout()

    # save
    plot_dir = ensure_plot_dir()
    idx = 0
    while True:
        out_png = plot_dir / f"cycles_vs_size_multi_{idx:02d}.png"
        if not out_png.exists():
            break
        idx += 1
    plt.savefig(out_png, dpi=300)
    print(f"\nPlot saved to {out_png}")
    plt.show()


if __name__ == '__main__':
    main()
