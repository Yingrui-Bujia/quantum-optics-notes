
"""第 2 周：跟做 QuTiP 官方 Time Evolution 001、002、003 的基础例子。

来源：https://github.com/qutip/qutip-tutorials/tree/7217130281b9f431fa74090bdc89b01b7e1a5e6d/tutorials-v5/time-evolution
"""
import numpy as np
import qutip as qt
from helpers import plt, save_plot


def main():
    times = np.linspace(0, 10, 401)
    # 001：同一个时间依赖算符，分别用函数、字符串和采样数组表示 cos(t)。
    a = qt.destroy(4)
    interaction = a + a.dag()
    def coefficient(time):
        return np.cos(time)

    h_function = qt.QobjEvo([a.dag() * a, [interaction, coefficient]])
    # 使用解释模式，复跑无需本机额外的编译器。
    from qutip.core.coefficient import CompilationOptions
    options = CompilationOptions(use_cython=False)
    h_string = qt.QobjEvo([a.dag() * a, [interaction, qt.coefficient('cos(t)', compile_opt=options)]])
    h_array = qt.QobjEvo([a.dag() * a, [interaction, np.cos(times)]], tlist=times)
    print('函数与字符串构造之差：', (h_function(0.83) - h_string(0.83)).norm())
    print('函数与采样数组构造之差：', (h_function(0.83) - h_array(0.83)).norm())

    # 002：绕 z 轴进动。H=σz 时，对 Bloch 向量的角频率为 2。
    ket0, ket1 = qt.basis(2, 0), qt.basis(2, 1)
    state = (2 * ket0 + ket1).unit()
    larmor = qt.sesolve(qt.sigmaz(), state, times, e_ops=[qt.sigmax(), qt.sigmay()])
    fig, ax = plt.subplots()
    ax.plot(times, larmor.expect[0], label='X')
    ax.plot(times, larmor.expect[1], label='Y')
    ax.set(xlabel='t', ylabel='Bloch component')
    ax.legend()
    save_plot(fig, 'tutorial002_larmor.svg')

    # 003：在驱动下加入纯退相干。塌缩算符的系数用速率的平方根。
    drive = qt.sigmax() / 2
    collapse = np.sqrt(0.15) * qt.sigmaz()
    open_result = qt.mesolve(drive, ket0, times, c_ops=[collapse], e_ops=[qt.sigmaz()])
    fig, ax = plt.subplots()
    ax.plot(times, np.cos(times), '--', label='no dephasing')
    ax.plot(times, open_result.expect[0], label='with dephasing')
    ax.set(xlabel='t', ylabel='Z')
    ax.legend()
    save_plot(fig, 'tutorial003_dephasing.svg')


if __name__ == '__main__':
    main()
