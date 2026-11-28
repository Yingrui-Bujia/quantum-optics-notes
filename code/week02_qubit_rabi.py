# 前四周练习稿。
"""第 2 周：共振 Rabi 振荡、升降算符的平方期望值及热态。"""
import numpy as np
import qutip as qt
from helpers import photon_probabilities, plt, save_plot


def main():
    times = np.linspace(0, 2 * np.pi, 201)
    ket0, ket1 = qt.basis(2, 0), qt.basis(2, 1)
    hamiltonian = qt.sigmax() / 2  # 旋转系、共振、Ω=1。
    # e_ops 是要记录的观测量。用投影算符取出 |1> 的布居。
    result = qt.sesolve(hamiltonian, ket0, times, e_ops=[ket1.proj()])
    analytic_p1 = np.sin(times / 2)**2
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), layout='constrained')
    axes[0].plot(times, result.expect[0], label='sesolve')
    axes[0].plot(times, analytic_p1, '--', label='analytic')
    axes[0].set(xlabel='t', ylabel='P(1)')
    axes[0].legend()

    dimension = 30
    a, adag = qt.destroy(dimension), qt.create(dimension)
    for n in range(4):
        # 只用低能级检验，最高态受有限维截断影响。
        actual = qt.expect((a + adag)**2, qt.basis(dimension, n))
        print(f'n={n}: (a+a†)² = {actual:.6g}, 2n+1 = {2*n+1}')
    probabilities = photon_probabilities(qt.thermal_dm(dimension, 1.0))
    axes[1].bar(np.arange(12), probabilities[:12])
    axes[1].set(xlabel='n', ylabel='P(n)', title='Thermal state, mean n = 1')
    save_plot(fig, 'rabi.svg')


if __name__ == '__main__':
    main()
