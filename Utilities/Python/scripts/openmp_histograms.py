"""Compare OpenMP routine timings for one and eight threads.

Run from fds/Utilities/Python with:
    python scripts/openmp_histograms.py

Read the single-rank timing CSVs in Verification/Timing_Benchmarks and save
the two PDFs in Manuals/FDS_User_Guide/SCRIPT_FIGURES. Bar heights are times
in seconds; annotations give the speedup T(1 thread) / T(8 threads).
"""

from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Load the repository's plotting style when running this script directly.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import fdsplotlib


ROUTINES = ['DIVG', 'MASS', 'VELO', 'PRES', 'WALL', 'DUMP', 'RADI']
FDS_DIR = Path(__file__).resolve().parents[3]
INPUT_DIR = FDS_DIR / 'Verification' / 'Timing_Benchmarks'
OUTPUT_DIR = FDS_DIR / 'Manuals' / 'FDS_User_Guide' / 'SCRIPT_FIGURES'
PLOT_STYLE = fdsplotlib.get_plot_style('fds')


def read_timings(path):
    """Read routine times from a single-rank benchmark."""
    data = pd.read_csv(path, skipinitialspace=True)
    data.columns = data.columns.str.strip()
    if len(data) != 1:
        raise ValueError(f'{path}: expected one MPI rank, found {len(data)} rows')
    timings = data.loc[:, ROUTINES].iloc[0].to_numpy(dtype=float)
    if not np.all(np.isfinite(timings)) or np.any(timings < 0):
        raise ValueError(f'{path}: routine times must be finite and nonnegative')
    return timings


def plot_timings(size):
    one_thread = read_timings(INPUT_DIR / f'openmp_test{size}a_cpu.csv')
    eight_threads = read_timings(INPUT_DIR / f'openmp_test{size}h_cpu.csv')

    x = np.arange(len(ROUTINES))
    width = 0.36
    paper_width = PLOT_STYLE['Paper_Width']
    paper_height = PLOT_STYLE['Paper_Height']
    fig = plt.figure(figsize=(paper_width, paper_height))
    ax = fig.add_axes([PLOT_STYLE['Plot_X'] / paper_width,
                       PLOT_STYLE['Plot_Y'] / paper_height,
                       PLOT_STYLE['Plot_Width'] / paper_width,
                       PLOT_STYLE['Plot_Height'] / paper_height])
    ax.bar(x - width / 2, one_thread, width, label='1 OpenMP thread',
           color='blue', edgecolor='blue', linewidth=0.5)
    ax.bar(x + width / 2, eight_threads, width, label='8 OpenMP threads',
           color='red', edgecolor='red', linewidth=0.5)

    for i, (single, threaded) in enumerate(zip(one_thread, eight_threads)):
        label = f'{single / threaded:.2f}' + r'$\times$' if threaded > 0 else 'N/A'
        ax.annotate(label, (i, max(single, threaded)), xytext=(0, 5),
                    textcoords='offset points', ha='center',
                    fontsize=PLOT_STYLE['Key_Font_Size'])

    ax.set_xticks(x, ROUTINES)
    ax.set_ylabel('Time (s)', fontsize=PLOT_STYLE['Label_Font_Size'])
    ax.text(0.45, 0.95, rf'${size}^3$ cells', transform=ax.transAxes,
            ha='center', va='top', fontsize=PLOT_STYLE['Key_Font_Size'])
    ax.tick_params(labelsize=PLOT_STYLE['Label_Font_Size'], direction='in',
                   top=True, right=True, width=0.5)
    ax.tick_params(axis='x', labelsize=PLOT_STYLE['Scat_Label_Font_Size'])
    for spine in ax.spines.values():
        spine.set_linewidth(0.5)
    ax.set_ylim(0, max(one_thread.max(), eight_threads.max(), 1.0) * 1.20)
    ax.grid(False)
    ax.legend(loc='upper right', fontsize=PLOT_STYLE['Key_Font_Size'], framealpha=1)

    output = OUTPUT_DIR / f'openmp_histogram_{size}.pdf'
    fig.savefig(output)
    plt.close(fig)


def main():
    fdsplotlib.configure_fds_fonts()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    for size in (64, 128):
        plot_timings(size)


if __name__ == '__main__':
    main()
