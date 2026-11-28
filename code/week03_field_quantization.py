# 前四周练习稿。
"""第 3 周：对易关系、Fock 态 Wigner 函数与热态光子数分布。"""
import numpy as np
import qutip as qt
from helpers import max_abs_error, photon_probabilities, plt, save_plot


def main():
    dimension = 40
    a, adag = qt.destroy(dimension), qt.create(dimension)
    commutator = qt.commutator(a, adag).full()
    # 截断后最后一个对角项为 1-N。低能子空间仍满足 [a,a†]=I。
    print('低能子空间最大误差：', max_abs_error(commutator[:-1, :-1], np.eye(dimension - 1)))
    print('最高态对角元：', commutator[-1, -1])
    mode_a = qt.tensor(a, qt.qeye(3))
    mode_b = qt.tensor(qt.qeye(dimension), qt.destroy(3))
    print('不同模式 [a, b†] 的范数：', qt.commutator(mode_a, mode_b.dag()).norm())

    axis = np.linspace(-3, 3, 81)
    fig, axes = plt.subplots(1, 3, figsize=(9, 3.2), layout='constrained')
    levels = np.linspace(-1 / np.pi, 1 / np.pi, 25)
    for n, ax in enumerate(axes):
        wigner = qt.wigner(qt.basis(dimension, n), axis, axis, g=np.sqrt(2))
        ax.contourf(axis, axis, wigner, levels=levels, cmap='RdBu_r', extend='both')
        ax.set(xlabel='X', ylabel='P', title=f'n={n}', aspect='equal')
    save_plot(fig, 'fock_wigner.svg')

    mean = 2.0
    n = np.arange(16)
    probabilities = photon_probabilities(qt.thermal_dm(dimension, mean))[n]
    exact = (mean / (1 + mean))**n / (1 + mean)
    fig, ax = plt.subplots()
    ax.bar(n, probabilities, label='thermal_dm')
    ax.plot(n, exact, 'o', fillstyle='none', label='geometric formula')
    ax.set(xlabel='n', ylabel='P(n)')
    ax.legend()
    save_plot(fig, 'thermal_distribution.svg')


if __name__ == '__main__':
    main()
