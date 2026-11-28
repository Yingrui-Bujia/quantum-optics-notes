# 前四周练习稿。
"""第 1 周矩阵指数小测的参考练习，记录有辅助的复算。"""
import numpy as np
from scipy.linalg import expm
from helpers import max_abs_error, plt, save_plot


def main():
    hamiltonian = np.array([[0., 0.5], [0.5, 0.]])
    initial_state = np.array([1., 0.])
    times = np.linspace(0, 2 * np.pi, 101)
    p1 = []
    for time in times:
        # ħ=1 时 U(t)=exp(-iHt)。复振幅取模平方后才是布居概率。
        state = expm(-1j * hamiltonian * time) @ initial_state
        p1.append(abs(state[1])**2)
    analytic = np.sin(times / 2)**2
    print('P1 解析对照最大误差：', max_abs_error(p1, analytic))
    fig, ax = plt.subplots()
    ax.plot(times, p1, label='expm')
    ax.plot(times, analytic, '--', label='sin²(t/2)')
    ax.set(xlabel='t', ylabel='P(1)')
    ax.legend()
    save_plot(fig, 'matrix_exponential.svg')


if __name__ == '__main__':
    main()
