# 前四周练习稿。
"""第 4 周：光子数分布、相空间图、经典极限及教材图 3.1 和 3.2。"""
import numpy as np
import qutip as qt
from scipy.stats import poisson
from helpers import photon_probabilities, plt, save_plot


def main():
    dimension = 50
    number = np.arange(25)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.4), layout='constrained')
    # Gerry & Knight (2005)，印刷页 47，图 3.1：均值 2 和 10。
    for mean, ax in zip((2, 10), axes):
        state = qt.coherent(dimension, np.sqrt(mean))
        probability = photon_probabilities(state)
        ax.bar(number, probability[:number.size], label='QuTiP')
        ax.plot(number, poisson.pmf(number, mean), 'o', fillstyle='none', label='Poisson')
        ax.set(xlabel='n', ylabel='P(n)', title=f'Mean n = {mean}')
        ax.legend()
    save_plot(fig, 'gk_fig3_1_photon_distribution.svg')

    # 印刷页 48，图 3.2。实线用式 (3.29) 的高斯近似，虚线用 (3.27) 的有限求和。
    phase = np.linspace(-2, 2, 401)
    fig, ax = plt.subplots()
    for mean in (2, 10):
        alpha = qt.coherent(dimension, np.sqrt(mean), method='analytic')
        coefficients = alpha.full()[:, 0]
        phases = np.exp(1j * np.outer(phase, np.arange(dimension)))
        exact = abs(phases @ coefficients)**2 / (2 * np.pi)
        gaussian = np.sqrt(2 * mean / np.pi) * np.exp(-2 * mean * phase**2)
        curve, = ax.plot(phase, gaussian, label=f'Gaussian, mean {mean}')
        ax.plot(phase, exact, '--', color=curve.get_color(), label=f'Sum, mean {mean}')
    ax.set(xlabel='Phase (rad)', ylabel='Phase density')
    ax.legend()
    save_plot(fig, 'gk_fig3_2_phase_distribution.svg')

    state = qt.coherent(dimension, 1.5 + 0.5j)
    axis = np.linspace(-4, 4, 101)
    wigner = qt.wigner(state, axis, axis, g=np.sqrt(2))
    fig, ax = plt.subplots()
    contour = ax.contourf(axis, axis, wigner, levels=24)
    fig.colorbar(contour, ax=ax)
    ax.set(xlabel='X', ylabel='P', aspect='equal')
    save_plot(fig, 'coherent_phase_space.svg')

    # 泊松分布的标准差是 sqrt(mean)，相对涨落随均值增大而变小。
    mean = np.arange(1, 101)
    fig, ax = plt.subplots()
    ax.plot(mean, 1 / np.sqrt(mean))
    ax.set(xlabel='Mean photon number', ylabel='Relative photon-number fluctuation')
    save_plot(fig, 'classical_limit.svg')


if __name__ == '__main__':
    main()
