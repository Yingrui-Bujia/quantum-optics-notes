# 前四周练习稿。
"""第 1 周：用二阶差分算一维量子谐振子的前三个定态。"""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import eval_hermite, factorial
from helpers import align_phase, normalize_wavefunction, plt, save_plot


def lowest_states(intervals):
    """在 [-8, 8] 上计算三个态，单位取 hbar = m = omega = 1。"""
    grid = np.linspace(-8, 8, intervals + 1)
    step = grid[1] - grid[0]
    x = grid[1:-1]  # 两端取 psi = 0，只对内部点求本征解。
    # -1/2 d²/dx² + x²/2 的三对角表示。
    diagonal = 1 / step**2 + x**2 / 2
    off_diagonal = np.full(x.size - 1, -0.5 / step**2)
    energy, states = eigh_tridiagonal(diagonal, off_diagonal, select='i', select_range=(0, 2))
    # scipy 返回欧氏范数为 1 的列向量。连续归一化要补上网格权重。
    states = np.column_stack([normalize_wavefunction(state, step) for state in states.T])
    return x, energy, states


def main():
    x, energies, states = lowest_states(400)
    fig, axes = plt.subplots(3, 1, sharex=True, layout='constrained')
    for n, ax in enumerate(axes):
        normalization = np.pi**(-0.25) / np.sqrt(2**n * factorial(n))
        exact = normalization * eval_hermite(n, x) * np.exp(-x**2 / 2)
        # 本征向量可以整体变号，先把符号对齐再比较曲线。
        trial = align_phase(states[:, n], exact)
        ax.plot(x, trial, label='numerical')
        ax.plot(x, exact, '--', label='analytic')
        ax.set_ylabel(f'n={n}')
    axes[0].legend()
    axes[-1].set_xlabel('x')
    print('数值能级：', energies, '解析能级：', np.arange(3) + 0.5)
    save_plot(fig, 'eigenfunctions.svg')


if __name__ == '__main__':
    main()
