# Mini Quantum Control（迷你量子控制）

**从零开始、零依赖的 C 语言实现**，涵盖大学级量子控制理论。每个模块对应 MIT（及其他顶尖大学）的一门或多门课程，将量子动力学方程转化为可运行的 C 代码，实现理论与实践的桥接。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|-----------|--------|-------------|
| [mini-lindblad-master-equation](mini-lindblad-master-equation/) | GKSL 主方程、CPTP 半群、耗散通道（退相位、弛豫、热化）、时间演化（RK4、Trotter-Suzuki、矩阵指数）、稳态求解器 | MIT 5.74, MIT 8.422 |
| [mini-open-quantum-system](mini-open-quantum-system/) | 退相干与耗散、谱密度函数（Ohmic/sub-Ohmic/super-Ohmic）、自旋-玻色子模型、量子通道（振幅阻尼、相位阻尼）、非酉演化 | MIT 5.74, MIT 8.422, Caltech Ph 219 |
| [mini-quantum-error-correction](mini-quantum-error-correction/) | 稳定子码（Gottesman 形式理论）、Pauli 群与辛表示、错误综合征测量与解码、Shor/Steane/表面码、容错量子计算、环面码 | MIT 6.841, MIT 18.435J, Caltech Ph 219 |
| [mini-quantum-feedback](mini-quantum-feedback/) | Markov/Bayesian/相干反馈控制、量子测量理论、量子滤波（随机主方程）、Bayesian 状态估计、Kraus 算子与 POVM | MIT 5.74, MIT 6.241J, MIT 6.841 |
| [mini-quantum-gate-synthesis](mini-quantum-gate-synthesis/) | Solovay-Kitaev 算法、酉矩阵分解（Cartan、QR、Cosine-Sine）、门集普适性、最优门序列、SU(2ⁿ) 上的逼近理论 | MIT 6.841, MIT 18.435J, Stanford CS358 |
| [mini-quantum-lyapunov-control](mini-quantum-lyapunov-control/) | 量子系统的 Lyapunov 函数、LaSalle 不变性原理、收敛性保证、控制场设计（GRAPE、Krotov、CRAB）、闭环量子控制 | MIT 5.74, MIT 6.241J, Caltech CS 154 |
| [mini-quantum-optimal-control](mini-quantum-optimal-control/) | Pontryagin 极大值原理、基于梯度的脉冲工程（GRAPE）、Krotov 单调收敛法、量子最速降线（brachistochrone）、时间最优控制、伴随灵敏度 | MIT 5.74, MIT 6.241J, MIT 8.422 |
| [mini-quantum-state-manipulation](mini-quantum-state-manipulation/) | 纯态/混合态制备、复合脉冲（BB1、CORPSE）、绝热演化（STIRAP、绝热通道）、酉动力学与量子通道（CPTP）、Bloch 球控制 | MIT 8.06, MIT 6.841, MIT 5.74 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明
- **实用演示程序** — 量子模拟器、脉冲优化器、纠错码解码器、反馈控制器等

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-lindblad-master-equation
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-quantum-control/
├── mini-lindblad-master-equation/   # GKSL 主方程、CPTP 演化、稳态求解器
├── mini-open-quantum-system/        # 退相干、耗散、谱密度浴、量子通道
├── mini-quantum-error-correction/   # 稳定子码、错误综合征解码、容错量子纠错
├── mini-quantum-feedback/           # 基于测量的反馈、量子滤波、Bayesian 控制
├── mini-quantum-gate-synthesis/     # Solovay-Kitaev 算法、酉分解、门优化
├── mini-quantum-lyapunov-control/   # Lyapunov 稳定性、收敛保证、控制场设计
├── mini-quantum-optimal-control/    # GRAPE、Krotov 方法、Pontryagin 原理、时间最优量子控制
└── mini-quantum-state-manipulation/ # 复合脉冲、绝热通道、量子态制备
```

## 许可证

MIT
