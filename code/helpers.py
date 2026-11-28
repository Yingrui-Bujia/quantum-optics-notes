# 前四周练习稿。
"""周练习共用的数值比较、波函数处理、光子数统计和绘图函数。"""
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use('Agg')
import matplotlib.pyplot as plt


def max_abs_error(numerical, reference):
    """给出对应元素的最大绝对误差，实数和复数结果都可比较。"""
    numerical = np.asarray(numerical)
    reference = np.asarray(reference)
    # 对照计算应逐项比较。预先检查形状，避免 NumPy 广播出另一张表。
    if numerical.shape != reference.shape or numerical.size == 0:
        raise ValueError('两组数据必须非空且形状相同')
    return float(np.max(np.abs(numerical - reference)))


def normalize_wavefunction(samples, step):
    """在等距网格上按 Σ|ψ(x)|² Δx = 1 归一化一列波函数样本。"""
    samples = np.asarray(samples)
    if samples.ndim != 1 or not np.isfinite(step) or step <= 0:
        raise ValueError('需要一列波函数样本和正的有限网格间距')
    # vdot 对第一个参数取复共轭，因此也适用于含相位的波函数。
    norm_squared = float(np.vdot(samples, samples).real) * step
    if not np.isfinite(norm_squared) or norm_squared <= 0:
        raise ValueError('波函数的范数必须为正且有限')
    return samples / np.sqrt(norm_squared)


def align_phase(samples, reference):
    """按参考波函数对齐整体相位。实波函数的相位差只表现为整体正负号。"""
    samples = np.asarray(samples)
    reference = np.asarray(reference)
    if samples.ndim != 1 or samples.shape != reference.shape:
        raise ValueError('需要两列长度相同的波函数样本')
    overlap = np.vdot(samples, reference)
    if overlap == 0:
        return samples  # 正交时无法用重叠确定整体相位。
    return samples * (overlap / abs(overlap))


def photon_probabilities(state):
    """取 Fock 基底中的光子数分布，输入为 QuTiP 态矢或密度矩阵。"""
    if state.isket:
        # 态矢存放的是 c_n。P(n) 取每项振幅的模平方。
        return np.abs(state.full()[:, 0])**2
    if state.isoper and state.isherm:
        # 混态或纯态投影的 P(n) 都是密度矩阵的第 n 个对角元。
        return state.diag().real
    raise ValueError('请传入 Fock 基底下的态矢或密度矩阵')


def photon_moments(probabilities):
    """对 n=0,1,… 的归一化概率求平均光子数和方差。"""
    weights = np.asarray(probabilities, dtype=float)
    if weights.ndim != 1 or np.any(weights < 0):
        raise ValueError('概率必须是一列非负数')
    total = weights.sum()
    if not np.isclose(total, 1, rtol=0, atol=1e-8):
        raise ValueError('概率之和应为 1，请检查态归一化或截断维数')
    weights = weights / total  # 仅消除浮点计算带来的微小归一化偏差。
    n = np.arange(weights.size)
    mean = np.dot(n, weights)
    variance = np.dot((n - mean)**2, weights)
    return float(mean), float(variance)


def save_plot(figure, filename):
    """把图保存到当前工作目录的 outputs 中。复跑会更新同名图。"""
    output_dir = Path('outputs')
    output_dir.mkdir(exist_ok=True)
    output_path = output_dir / filename
    figure.savefig(output_path, bbox_inches='tight')
    plt.close(figure)
    print(output_path.resolve())
