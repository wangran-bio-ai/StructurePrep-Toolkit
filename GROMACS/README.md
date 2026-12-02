<div align="center">

# GROMACS · 蛋白–多肽复合物 MD 全流程

**结构准备 → 配体参数化 → 体系搭建 → 平衡与生产 → 界面分析**

[![GROMACS](https://img.shields.io/badge/GROMACS-2024.4-orange.svg)](https://www.gromacs.org/)
[![force field](https://img.shields.io/badge/ff-amber99sb--ildn%20%7C%20GAFF2-3c8d3c.svg)]()
[![python](https://img.shields.io/badge/python-3.10%2B-3776ab.svg)](https://www.python.org/)
[![license](https://img.shields.io/badge/license-see%20LICENSING-lightgrey.svg)](../LICENSING.md)

</div>

---

## 它解决什么问题

做蛋白–多肽 MD，真正卡住人的往往不是 `gmx mdrun`，而是下面三件事：

1. **配体参数化**：共价修饰的肽（如生物素化赖氨酸）拆成"蛋白 + 小分子"就再也连不回去；ACPYPE 也不会替你猜键级。
2. **体系与环境的坑**：盒子选立方盒白装 40% 的水；换台机器 `gmx` 直接 `Illegal instruction`；`-nsteps` 续跑是累加而非绝对值。
3. **结果怎么读**：接触数掉了 17% 到底算"结合变弱"还是"换了个姿态"？MM/GBSA 给出 −2 kcal/mol 能不能写进论文？

本工具把这三件事拆成**有明确通过判据的阶段**，并且把"什么能说、什么不能说"写进文档。

---

## 仓库里有什么

| 文件 | 说明 |
|---|---|
| [`notebooks/Y262A生物素化多肽_MD参数化_ACPYPE.ipynb`](notebooks/Y262A生物素化多肽_MD参数化_ACPYPE.ipynb) | E0–E4：环境自检 → 共轭物 GAFF2/AM1-BCC 参数化 → 复合物组装 → 拓扑自检 |
| [`notebooks/M3-M8_MD体系搭建接续_通用.ipynb`](notebooks/M3-M8_MD体系搭建接续_通用.ipynb) | M3 溶剂化 → M4 离子 → M5 EM → M6 NVT → M7 NPT → M8 生产 tpr |
| [`notebooks/RUN.md`](notebooks/RUN.md) | 两段的逐步命令、mdp 实际参数、每步判据、续跑与排错 |
| [`requirements.txt`](requirements.txt) | Python 依赖（GROMACS / AmberTools 需自行安装） |

结构文件、轨迹、逐变体结果**不在仓库里**（未发表数据）。

---

## 快速开始

```bash
# 环境（CPU 版够跑通；要 GPU 加速按官方文档编译 CUDA 版）
micromamba create -p ./env -c conda-forge python=3.11 numpy pandas matplotlib \
    gromacs=2024.4 ambertools acpype openbabel
micromamba activate ./env

# 参数化 → 建体系 → 跑 MD
jupyter lab notebooks/Y262A生物素化多肽_MD参数化_ACPYPE.ipynb
jupyter lab notebooks/M3-M8_MD体系搭建接续_通用.ipynb
```

**具体命令、mdp 参数、每步判据看 [`notebooks/RUN.md`](notebooks/RUN.md)。**

---

## 方法：五个阶段与通过判据

| 阶段 | 做什么 | 通过判据 | 入口 |
|---|---|---|---|
| 01 结构准备 | 拆链、去水、断点/缺原子检查、突变体建模 | 0 断点、0 缺原子、非标准残基清单明确 | `notebooks/RUN.md` §A |
| 02 配体参数化 | GAFF2 + AM1-BCC；共价修饰肽**整体**参数化 | 原子数 / 电荷和 = 净电荷 / 残基名一致 | `notebooks/Y262A生物素化多肽_MD参数化_ACPYPE.ipynb` |
| 03 体系搭建 | pdb2gmx → 拼 itp → 盒子 → 溶剂化 → 离子 | `Total charge` 对账；水数×3+溶质 = gro 原子数 | `notebooks/M3-M8_MD体系搭建接续_通用.ipynb` |
| 04 平衡与生产 | EM → NVT(100 ps) → NPT(100 ps) → 100 ns | EM `Fmax<1000`；NVT ±5 K；NPT 密度 ≈1000 kg/m³ | `notebooks/RUN.md` §B（M5–M8） |
| 05 界面分析 | 结构指标 → 逐残基接触 → MM/GBSA | 见下节"三条判读边界" | 分析 notebook（整理中） |

**这类体系的默认选择**（都是实测对比后定的，不是照抄教程）：

| 项 | 默认 | 理由 |
|---|---|---|
| 盒子 | `-bt cubic -d 1.2` | 跨变体比较必须用同一种盒子 |
| 力场 | `amber99sb-ildn` + `tip3p` | 与 GAFF2 的 comb-rule/fudge 匹配 |
| 离子 | `-neutral -conc 0.15` | 跨变体必须同浓度，否则静电屏蔽不可比 |
| 线程 | `-ntmpi 1 -ntomp <N>` 显式给 | 容器里 `nproc` 常返回宿主核数 |

---

## 三条判读边界（踩过的坑）

1. **接触占时比 100% ≠ 结合强**
   五肽的 off-rate 对应 ms 级驻留，50 ns 短了 4–6 个数量级。看不到解离是必然的。

2. **结构指标分不出高低时，别继续换定义**
   界面完整性只差 0.8 个百分点——这已经是噪声，继续调阈值只是过拟合。

3. **平均值会被周期性边界跳变污染**
   肽位移出现 8–12 nm 尖峰的帧占 27–70%，必须用中位数；MM/GBSA 的轨迹还必须先 `-pbc nojump`，
   否则配体被成像到盒子另一侧，ΔG 直接变 ≈0。

另外两个纯工程坑：

- `-nsteps` 在续跑时是**累加**：cpt 在 5,000,000 步时给 `-nsteps 25000000`，终点是 30,000,000。
- 编译时若不固定 `-DGMX_SIMD=AVX2_256`，换一台 CPU 就 `Illegal instruction`。

---

## 验证与自检清单

每个阶段跑完都该过一遍：

- [ ] `gmx pdb2gmx` 打印的 `Total charge` 与手工估算一致（HIS 质子化态是常见偏差源）
- [ ] `solv.gro` 第二行原子数 = 溶质原子 + 3×水分子数
- [ ] EM 收敛且 `Maximum force < 1000 kJ/mol/nm`
- [ ] NVT 平均温度在 ±5 K 内；NPT 密度 1000 ± 10 kg/m³
- [ ] 轨迹的 `Last frame time` = 预期时长（**别拿 mdrun 末尾的 `Core t` 当模拟时间**）
- [ ] 分析前确认各变体的**盒子 / 力场 / 时间窗口**一致

---

## 局限与不适用场景

- **不能预测亲和力**：普通 MD + MM/GBSA 只能给结构证据与 ΔΔG 方向。
- **强依赖起始结构**：起始姿态错，后面全错；建议先用对接/实验结构交叉验证。
- **隐式溶剂 MM/GBSA 对带电界面误差大**（±3–5 kcal/mol），绝对值不可引用。
- **短肽柔性大**：取向角这类指标受内部柔性支配，自身涨落可达 ±35°。

---

## 许可与商业使用

本仓库为**评估版**：可自由用于学术研究与非商业验证。
**商业使用、二次分发、或以本工具提供服务需另行授权**——详见 [`LICENSING.md`](../LICENSING.md)。

上游许可证约束（属法律强制，与是否开源无关）：

| 依赖 | 许可证 | 对商业分发的影响 |
|---|---|---|
| GROMACS | LGPL-2.1 | 可动态链接分发，需保留许可证与源码获取方式 |
| AmberTools（antechamber/sqm/MMPBSA） | GPL | **不可**并入闭源产品；应要求用户自行安装 |
| ACPYPE / OpenBabel | GPL | 同上 |

因此本工具**不打包**上述 GPL 组件，只调用用户环境中的安装。

---

## 引用

```bibtex
@software{StructurePrepToolkit,
  title  = {StructurePrep-Toolkit: protein-peptide MD preparation and interface analysis},
  author = {Wang, Ran},
  year   = {2026},
  url    = {https://github.com/wangran-bio-ai/StructurePrep-Toolkit}
}
```

底层工具：

- **GROMACS** — Abraham et al., *SoftwareX* 1 (2015) 19–25.
- **AmberTools / MMPBSA.py** — Miller et al., *J. Chem. Theory Comput.* 8 (2012) 3314.
- **ACPYPE** — Sousa da Silva & Vranken, *BMC Res. Notes* 5 (2012) 367.
- **GAFF2** — Wang et al., *J. Comput. Chem.* 25 (2004) 1157; He et al., *J. Comput. Chem.* 41 (2020) 1045.
- **AM1-BCC** — Jakalian et al., *J. Comput. Chem.* 23 (2002) 1623.
- **MM/GBSA 综述** — Genheden & Ryde, *Expert Opin. Drug Discov.* 10 (2015) 449.

---

## 数据可用性

晶体结构、MD 轨迹与拓扑（约 100 GB）**未包含在本仓库**，待相关论文发表后按仓库根 `.gitignore` 的白名单逐条放行。
