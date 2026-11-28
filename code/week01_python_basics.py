# 前四周练习稿。
"""第 1 周：广播、厄米矩阵、数值积分和经典谐振子。"""
import numpy as np
from scipy.integrate import simpson, solve_ivp
from helpers import max_abs_error, plt, save_plot


def oscillator_rhs(time, state):
    # 由 x'' = -x 得到两个一阶方程：x' = v，v' = -x。
    x, velocity = state
    return [velocity, -x]


def main():
    column = np.array([[1], [2]])
    row = np.array([10, 20, 30])
    print('广播后的数组：', column + row)

    matrix = np.array([[0., 1.], [1., 0.]])
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    print('矩阵本征值：', eigenvalues)
    print('本征方程最大残差：', max_abs_error(matrix @ eigenvectors, eigenvectors * eigenvalues))

    grid = np.linspace(0, 1, 101)
    print('x² 在 [0, 1] 上的积分：', simpson(grid**2, x=grid))
    times = np.linspace(0, 2 * np.pi, 201)
    result = solve_ivp(oscillator_rhs, (times[0], times[-1]), [1., 0.], t_eval=times,
                       rtol=1e-8, atol=1e-10)
    if not result.success:
        raise RuntimeError(result.message)
    fig, ax = plt.subplots()
    ax.plot(times, result.y[0], label='solve_ivp')
    ax.plot(times, np.cos(times), '--', label='cos(t)')
    ax.set(xlabel='t', ylabel='x(t)')
    ax.legend()
    save_plot(fig, 'classical_oscillator.svg')


if __name__ == '__main__':
    main()
