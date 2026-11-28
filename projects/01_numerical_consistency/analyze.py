# 前四周练习稿。
"""基础练习：用两种网格步长检查前三个谐振子能级。"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'code'))

import numpy as np
from helpers import plt, save_plot
from week01_harmonic_oscillator import lowest_states


def main():
    levels = np.arange(3)
    analytic = levels + 0.5
    fig, ax = plt.subplots()
    for intervals in (200, 400):
        _, energies, _ = lowest_states(intervals)
        # 理论值来自 n+1/2。比较步长减半后能级误差的变化。
        ax.semilogy(levels, np.abs(energies - analytic), 'o-', label=f'{intervals} intervals')
    ax.set(xlabel='n', ylabel='Absolute energy error', xticks=levels)
    ax.legend()
    save_plot(fig, 'representation_convergence.svg')


if __name__ == '__main__':
    main()
