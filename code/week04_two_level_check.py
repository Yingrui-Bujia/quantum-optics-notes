# 前四周练习稿。
"""第 4 周二能级跟做练习。目前复算了一个常量模型，独立闭卷验收待做。"""
import numpy as np
import qutip as qt
from helpers import plt, save_plot


def main():
    times = np.linspace(0, 12, 241)
    ket0, ket1 = qt.basis(2, 0), qt.basis(2, 1)
    hamiltonian = (qt.sigmax() + 0.4 * qt.sigmaz()) / 2
    probability_1 = ket1.proj()
    closed = qt.sesolve(hamiltonian, ket0, times, e_ops=[probability_1])
    # 在这里把 |0> 当作弛豫目标。|0><1| 把 |1> 转移到 |0>。
    relaxation = np.sqrt(0.25) * ket0 * ket1.dag()
    opened = qt.mesolve(hamiltonian, ket0.proj(), times, c_ops=[relaxation], e_ops=[probability_1])
    fig, ax = plt.subplots()
    ax.plot(times, closed.expect[0], label='sesolve: closed')
    ax.plot(times, opened.expect[0], label='mesolve: relaxation')
    ax.set(xlabel='t', ylabel='P(1)')
    ax.legend()
    save_plot(fig, 'two_level_check.svg')


if __name__ == '__main__':
    main()
