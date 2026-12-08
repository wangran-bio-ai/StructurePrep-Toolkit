# ALASCAN · 界面扫描（FoldX + Rosetta）

针对蛋白–配体/多肽复合物的界面：**哪些残基是真正的热点？换成别的氨基酸，结合会变强还是变弱？**

本目录以前是一条命令行流水线（`alascan_wsl.py` + 演示 notebook），现已移除。
现在只保留**三个实际跑过的 Jupyter notebook**，按下面的顺序用。

> ⚠️ 本目录只含方法与代码，不含结构坐标与逐突变定量结果（未发表）。

---

## 三个 notebook

| 顺序 | 文件 | 做什么 | 耗时 |
|---|---|---|---|
| 1 | [FoldX Ligand Parameterizing.ipynb](notebooks/FoldX%20Ligand%20Parameterizing.ipynb) | 给生物素（BTN）生成 FoldX 力场参数，否则 FoldX 不认这个配体 | 分钟级 |
| 2 | [Foldx_bind_rank.ipynb](notebooks/Foldx_bind_rank.ipynb) | FoldX `BuildModel` 复算界面突变：复合物（`_cx`）注回 **15 原子 BTN**，游离蛋白（`_pr`）不注，得到 ΔΔG_bind；每次检查 C11–NZ 酰胺键 | 每个突变几分钟 |
| 3 | [Rosetta.ipynb](notebooks/Rosetta.ipynb) | Rosetta 独立第二意见：relax 产物 → 挑 WT 基准 → `MutateResidue` + 邻域重排 → `InterfaceAnalyzer` → ΔΔG 汇总 | 每个突变十几分钟 |

三步是一条链：第 1 步产出的 `BTN.params` 是第 2、3 步的输入；第 2 步筛出的候选交给第 3 步复核。

逐步命令、突变写法、ΔΔG 公式与判定阈值见 **[RUN.md](notebooks/RUN.md)**（丙氨酸扫描）。

---

## v2 修正：共价配体（BTN-Lys）

`Foldx_bind_rank.ipynb` 与 `notebooks/RUN.md` 已替换为修正版：15 原子酰胺型 BTN、显式 `inject_btn`、
每次 `BuildModel` 后检查 C11–NZ 酰胺键；漏斗按**四个结构信号**分类，并纳入**第二层 5–8 Å**。

- **[PIPELINE.md](PIPELINE.md)**：五段流水线、四信号分类、逐层漏斗、已知坑与边界
- **[notebooks/RUN.md](notebooks/RUN.md)**：v2 运行手册
- **[tables/](tables/)**：界面距离、FoldX/Rosetta 参考 ΔΔG、漏斗汇总
- **[figures/render_interface.pml](figures/render_interface.pml)**：PyMOL 一键出界面图
- **[PPT_OUTLINE.md](PPT_OUTLINE.md)**：9 页 PPT 提纲

> 修正版只做“粗筛/排除”，不用于定量排序；定量排序请走 MD（共价拓扑 + WT 对照 + 重复）。

---

## 判读边界（写进论文前先读）

1. **`pyfoldx` 的饱和扫描只能初筛**：它的 `mutate` 会丢 HETATM，配体从复合物里消失，ΔΔG 里少了配体那一份。要引用数值必须看第 2 步的 FoldX 复算（含 BTN）。
2. **FoldX 的 ΔΔG_bind = ΔΔG_complex − ΔΔG_protein 是双突变环近似**：方向可信，绝对值不可信（±1–2 kcal/mol），不含熵、不含显式水。
3. **Rosetta 的 `dG_separated` 与 FoldX 量纲不同**：只比方向，不比大小。
4. **两个引擎方向不一致时不要挑一个报**，那是需要实验裁决的信号。
5. 本流程**不预测亲和力**；要数值走 FEP 或伞形采样。

---

## 环境

见 [requirements.txt](requirements.txt)。FoldX 与 Rosetta 不是 pip 包，需自行安装并在 notebook 的配置区填路径；两者许可证独立，本仓库不分发任何二进制。