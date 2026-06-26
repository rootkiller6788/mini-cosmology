# Mini Cosmology（迷你宇宙学）

**从零开始、零依赖的 C 语言实现**，涵盖物理宇宙学的核心内容——从 Friedmann 方程和原初核合成，到 CMB 物理、暴胀、暗能量、大尺度结构以及观测探针。每个模块对应 MIT（及其他顶尖大学）的一门或多门课程，将教科书中的宇宙学公式转化为可运行的 C 代码。

## 子模块

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-cmb](mini-cmb/) | CMB 黑体能谱、温度、宇宙学距离、E/B 模偏振、TE 交叉功率谱、再电离 | MIT 8.942, Caltech Ph 217 |
| [mini-cosmic-microwave](mini-cosmic-microwave/) | 完整 CMB 物理：温度各向异性（Sachs-Wolfe、声学峰、Silk 阻尼）、Thomson/Compton 散射、复合、透镜、SZ 效应 | MIT 8.942, Stanford PHYSICS 362 |
| [mini-dark-energy](mini-dark-energy/) | 暗能量状态方程、wCDM、精质模型、宇宙学常数、CPL 参数化 | MIT 8.942, Cambridge Part III Cosmology |
| [mini-friedmann-model](mini-friedmann-model/) | Friedmann 方程、宇宙学参数（Ω_m、Ω_Λ、H₀）、密度演化、宇宙距离阶梯（共动、光度、角直径距离） | MIT 8.942, Caltech Ph 217 |
| [mini-inflation](mini-inflation/) | 慢滚暴胀、原初标量/张量扰动、功率谱观测量（n_s、r、A_s）、重加热 | MIT 8.942, Stanford PHYSICS 364 |
| [mini-large-scale-structure](mini-large-scale-structure/) | 星系关联函数、物质功率谱、晕模型（质量函数、偏袒）、红移空间畸变、重子声学振荡 | MIT 8.942, Princeton PHY 525 |
| [mini-observational-cosmo](mini-observational-cosmo/) | 宇宙距离阶梯（视差、造父变星、Ia 型超新星）、引力透镜（强/弱）、SZ 星系团巡天、MCMC 参数估计、哈勃危机 | MIT 8.942, Caltech Ph 217 |
| [mini-primordial-nucleo](mini-primordial-nucleo/) | 原初核合成：轻元素丰度（D、³He、⁴He、⁷Li）、中子-质子比冻结、中微子退耦、重子-光子比 η | MIT 8.942, UChicago ASTR 442 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个头文件包含课程级标注（L1–L9）、参考文献（Dodelson & Schmidt、Weinberg、Peebles）以及物理出处
- **可观测量优先设计** — 模块输出具有物理意义的产物：功率谱、距离模数、元素丰度、各向异性图

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-cmb
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-cosmology/
├── mini-cmb/                    # CMB 核心：黑体能谱、宇宙学距离、偏振
├── mini-cosmic-microwave/       # CMB 完整物理：各向异性、散射、复合、透镜、SZ 效应
├── mini-dark-energy/            # 暗能量模型：wCDM、精质、CPL 参数化
├── mini-friedmann-model/        # Friedmann 方程与宇宙距离阶梯
├── mini-inflation/              # 宇宙暴胀：慢滚参数、扰动、观测量
├── mini-large-scale-structure/  # 大尺度结构：关联函数、功率谱、晕模型
├── mini-observational-cosmo/    # 观测宇宙学：距离阶梯、透镜、SZ 效应、MCMC 参数估计
└── mini-primordial-nucleo/      # 原初核合成：轻元素丰度、中微子物理

```

## 许可证

MIT
