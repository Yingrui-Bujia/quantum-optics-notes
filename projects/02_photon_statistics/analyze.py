# 前四周练习稿。
"""基础练习：对比平均光子数同为 3 的三个量子态。"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'code'))

import numpy as np
import qutip as qt
from helpers import photon_moments, photon_probabilities, plt, save_plot


def main():
    dimension, mean = 60, 3
    number = np.arange(dimension)
    states = [qt.basis(dimension, mean).proj(),
              qt.coherent(dimension, np.sqrt(mean)).proj(),
              qt.thermal_dm(dimension, mean)]
    fig, ax = plt.subplots()
    for label, state in zip(('Fock', 'coherent', 'thermal'), states):
        weights = photon_probabilities(state)
        # 同一个均值可能来自形状完全不同的光子数分布。
        measured_mean, variance = photon_moments(weights)
        print(f'{label}: mean={measured_mean:.5f}, variance={variance:.5f}')
        ax.plot(number[:16], weights[:16], 'o-', label=label)
    ax.set(xlabel='n', ylabel='P(n)')
    ax.legend()
    save_plot(fig, 'photon_statistics.svg')


if __name__ == '__main__':
    main()
