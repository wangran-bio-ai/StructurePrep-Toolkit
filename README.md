# StructurePrep-Toolkit

**结构生物学 / 分子模拟的计算工具集**：一组界面扫描的 FoldX / Rosetta notebook，一条分子动力学的完整流水线。

两个子项目各自独立，共用同一套数据纪律——**代码进仓库，未发表数据不进**。

---

## 两个子项目

| 目录 | 做什么 | 一句话 |
|---|---|---|
| **[ALASCAN/](ALASCAN/)** | 界面扫描（FoldX + Rosetta） | 四个可复跑的 notebook，专门处理"含配体"这件事 |
| **[GROMACS/](GROMACS/)** | 蛋白–多肽复合物的 MD 全流程 | 从晶体结构到界面分析，五阶段、每阶段有通过判据 |

---

## ALASCAN/ — 界面扫描（FoldX + Rosetta）

界面扫描的常见陷阱是：初筛出来的"最佳候选"，换成含配体的慢方法后方向就翻了。

ALASCAN 现在是四个实际跑过的 notebook，按顺序用：

```
配体参数化（BTN）→ FoldX BuildModel 复算 ΔΔG_bind（含配体）→ Rosetta InterfaceAnalyzer（独立第二意见）
                                                      ↳ 支线：FoldX 造 Y262A / W282A 突变体，喂给 GROMACS
```

| Notebook | 做什么 |
|---|---|
| [FoldX Ligand Parameterizing](ALASCAN/FoldX%20Ligand%20Parameterizing.ipynb) | 给生物素（BTN）生成 FoldX 力场参数 |
| [Foldx_bind_rank](ALASCAN/Foldx_bind_rank.ipynb) | 复合物注回 BTN、游离蛋白不注，算 ΔΔG_bind |
| [Rosetta](ALASCAN/Rosetta.ipynb) | FastRelax + InterfaceAnalyzer，独立第二意见 |
| [Foldx生成Y262A_W282A突变体](ALASCAN/Foldx生成Y262A_W282A突变体.ipynb) | 造突变体结构，喂给 GROMACS 模板 |

**核心主张**：只跑一种方法、只看它的排序，会把最危险的候选送上实验台。两个独立引擎方向不一致时，那正是需要实验裁决的信号。

**[→ 进入 ALASCAN/](ALASCAN/)**

---

## GROMACS/ — 分子动力学全流程

```
01 结构准备 → 02 配体参数化 → 03 体系搭建 → 04 平衡与生产 → 05 界面分析
```

解决的是做蛋白–多肽 MD 时真正卡人的三件事：

1. **配体参数化**：共价修饰的肽（如生物素化赖氨酸）拆成"蛋白 + 小分子"就再也连不回去；ACPYPE 也不会替你猜键级。
2. **体系与环境的坑**：盒子选错白装 40% 的水；换台机器 `gmx` 直接 `Illegal instruction`；续跑时 `-nsteps` 是累加而非绝对值。
3. **结果怎么读**：接触数掉了 17% 到底算"结合变弱"还是"换了个姿态"？MM/GBSA 给出 −2 kcal/mol 能不能写进论文？

每个阶段都有明确的通过判据，并且把"什么能说、什么不能说"写进文档。

**[→ 进入 GROMACS/](GROMACS/)**

---

## 数据纪律

| | 是否入库 |
|---|---|
| 代码、脚本、notebook、文档 | ✅ |
| 汇总表与图（MD 的 50–100 ns 指标） | ✅ 白名单逐个放行 |
| 晶体结构坐标、MD 轨迹、力场拓扑 | ❌ |
| 界面扫描的逐突变结果 | ❌（未发表，论文接收后公开） |

规则写在 [`.gitignore`](.gitignore) 里，白名单机制，默认拒绝。
结构数据一旦入库就收不回来，所以宁可每次显式放行。

---

## 环境

两个子项目依赖不同，各自目录下有 `requirements.txt`：

- [ALASCAN/requirements.txt](ALASCAN/requirements.txt) — pandas / numpy / matplotlib + FoldX + Rosetta + pyfoldx
- [GROMACS/requirements.txt](GROMACS/requirements.txt) — numpy / pandas / matplotlib + GROMACS + AmberTools

FoldX 与 Rosetta 的许可证各自独立，本仓库**不打包**任何二进制。

---

## 许可

见 [LICENSE](LICENSE) 与 [LICENSING.md](LICENSING.md)。

底层工具：GROMACS（LGPL-2.1）、AmberTools（GPL）、ACPYPE / OpenBabel（GPL）、FoldX、Rosetta。
本仓库只调用这些用户环境中的安装，不分发它们。

---

## 引用

- FoldX — Schymkowitz et al., *Nucleic Acids Res.* 2005
- Rosetta — Leman et al., *Nat Methods* 2020
- GROMACS — Abraham et al., *SoftwareX* 2015
- ACPYPE — Sousa da Silva & Vranken, *BMC Res. Notes* 2012
