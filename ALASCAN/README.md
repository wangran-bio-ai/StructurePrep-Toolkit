# alascan · 界面扫描智能体（全程可不用GPU）

把蛋白–配体复合物的界面扫描，从散落在几个 Jupyter 单元里的手工操作，变成一条**可复现、可断点续跑、带判读边界**的命令行流水线。

针对的是这类问题：**哪些界面残基是真正的热点？把它们换掉，结合会变强还是变弱？**

> ⚠️ 本目录只含方法，不含任何实验数据。结构坐标与定量结果未发表。

---

## 为什么需要它

做一次界面扫描，真正卡住人的不是某一条命令，而是这四件事：

1. **扫描出来的数不算数**——`pyfoldx` 的饱和扫描很方便，但它的 `mutate` 会丢掉 HETATM，配体从复合物里消失，ΔΔG 里少了配体那一份。
2. **慢方法贵，不能全跑**——FoldX `BuildModel` + `Stability` 才对得起"含配体"三个字，但每个突变要跑好几次，几百个突变跑不完。
3. **单一方法不可信**——FoldX 与 Rosetta 用的是完全不同的物理模型，两者给出相反结论时，那正是最该小心的地方。
4. **结论容易被过度解读**——ΔΔG 是双突变环近似，方向可信、绝对值不可信；写进论文前必须知道这一点。

所以本工具把流程拆成**四道有明确判据的关卡**，每道关卡只放它能负责的那部分信息过去。

---

## 流水线

```
复合物结构
   │
   ├─[1] 几何判据（重原子 < 5 Å）──────────► 界面残基清单        秒级
   │
   ├─[2] pyfoldx 饱和扫描（复合物 − 游离）──► 全位点突变排序      分钟级
   │      ⚠️ 不含配体，只能初筛
   │
   ├─[3] FoldX BuildModel + Stability ─────► 含配体的 ΔΔG_bind   十几分钟
   │      （从源结构把 HETATM 嫁接回去）
   │
   ├─[4] Rosetta FastRelax + InterfaceAnalyzer ► dG_separated    分钟~小时级
   │      独立第二意见
   │
   └─[5] 三证据合并 ─────────────────────► 判定 + 图 + 报告
```

**候选不是全跑的。** 第 2 步用漏斗条件筛出少量候选，只把这些交给第 3、4 步：

```python
cand = rank[(rank.ddG_bind < -0.5) &        # 亲和力可能提升
            (rank.ddG_protein < 0.5) &      # 但别把蛋白本身弄散
            (rank.ddG_complex < 0.5)]
```

---

## 快速开始

```bash
cd /path/to/your/workdir
python3 alascan_wsl.py --init-config     # 写出配置模板，改路径
python3 alascan_wsl.py --plan            # 只找界面残基，不计算
python3 alascan_wsl.py --scan            # 饱和扫描（初筛）
python3 alascan_wsl.py --verify --top 4  # 含配体复算 top 4
python3 alascan_wsl.py --rosetta --top 4 # Rosetta 独立验证
python3 alascan_wsl.py --report          # 三证据合并
```

每一步都可以单独跑，`--reuse` 会跳过已有结果，中断了重跑不会重算。

---

## 原始人工 notebook（实测跑通）

`notebooks/` 下是这套体系**真正跑过**的两个手工 notebook，也是下面「复现性验证」一节的对照基准：

| notebook | 负责的环节 | 里面踩过并修掉的坑 |
|---|---|---|
| `Foldx_bind_rank.ipynb` | 界面残基（重原子 < 5 Å）→ 复合物 / 游离受体双份饱和扫描 → ΔΔG_bind 排序 → BuildModel 含配体复算 → 突变体复合物 PDB 导出 | `pyfoldx.mutate` 丢 HETATM，配体从复合物里消失；`BuildModel` 输出会丢 BTN，必须从源结构嫁接回去 |
| `Rosetta.ipynb` | relax 产物挑 WT 基准 → `MutateResidue` + 邻域重排 → `InterfaceAnalyzer` → ΔΔG 汇总 → 三证据合并 | 新旧两种 `.sc` 分数格式的解析；断点续跑；WT 基线必须固定 |

两个本子**不含任何输出**——没有结构坐标，也没有定量结果，只有方法与判据。

`alascan_agent_demo.ipynb` 是面向读者的展示版：它直接 `read_csv` 读 `scan_output/` 下算好的结果来做合并与出图，本身一条计算也不发起。所以它**不能单独跑**，要先由上面两个手工本子（或 `alascan_wsl.py` 的四段流水线）产出那些 CSV，再打开它。

运行前只需改每个本子第一格的路径：`WORK_DIR` / `ROSETTA_BIN` / `FOLDX_BINARY`，以及 `yeats2_BTN_fixed.pdb`、`BTN.params` 的位置。

---

## 复现性验证

在一套真实的蛋白–生物素化多肽体系（受体 1000+ 原子 + 五肽 + 小分子配体）上，与 `notebooks/` 里人工 notebook 的原始结果逐项对照：

| 环节 | 验证方式 | 结果 |
|---|---|---|
| 界面残基识别 | 与人工选定的界面集合比对 | ✅ 集合完全相同 |
| 饱和扫描排序 | 全位点 × 19 种氨基酸逐一比对 | ✅ 逐行一致 |
| FoldX 含配体复算 | 4 个候选的 ΔΔG_bind | ✅ 数值完全相同 |
| Rosetta 独立验证 | 4 个候选的 dG_separated 与 ΔΔG | ✅ 数值完全相同 |
| 候选自动筛选 | 漏斗条件是否挑出人工手选的同一批 | ✅ 同一批 |

**筛选是自动的**：从全部饱和突变里按上述漏斗条件挑，挑出来的正是人工逐个判断选中的那几个候选——说明漏斗条件本身是可以被信任的。

> 具体数值随论文发表后公开。

---

## 这套流程真正有价值的地方

在一个位点上，三个方法给出了**三个方向**：

- 初筛（无配体）说它是全场提升最多的
- FoldX（含配体）说提升很小
- Rosetta 说它其实是变差的

这不是 bug，是信号。它说明该位点的效应强烈依赖构象细节（典型如电荷–去溶剂化抵消），近似方法分辨不了，只能靠实验裁决。

**如果只跑一种方法、只看它的排序，你会把最危险的那个候选送上实验台。**

所以第 5 步的判定表不是装饰，它是这套流程的主要产出：

| 条件 | 判定 |
|---|---|
| 方向一致 且 Rosetta < −1 | ✅ 强候选 |
| 方向一致 且 Rosetta < −0.5 | 🟡 候选 |
| 方向一致 | ⚪ 中性/淘汰 |
| 方向相反 | 🔴 分歧（需实验裁决） |

---

## 判读边界（写论文前必读）

1. `--scan` 扫的是**去掉配体的蛋白**，只能初筛，数值不可引用。
2. FoldX 的 `ΔΔG_bind = ΔΔG_complex − ΔΔG_protein` 是双突变环近似：**方向可信，绝对值 ±1–2 kcal/mol**。
3. Rosetta `dG_separated` 与 FoldX 量纲不同，**只比方向，不比大小**。
4. 🔴 分歧不是 bug，是需要实验裁决的信号。
5. **WT 基线必须固定**：换一个弛豫后的 WT 模型，所有 ΔΔG 会整体平移约 0.1 kcal/mol，而这个量级与部分突变本身的效应同阶。方法学部分务必写明用的是哪一个 WT 模型。
6. 本流程**不预测亲和力**。要拿到能与 ITC 对话的数值，得走 FEP 或伞形采样。

---

## 目录

```
ALASCAN/
├── alascan_wsl.py             主程序（四段流水线）
├── alascan_agent_demo.ipynb   展示版 notebook（读 scan_output/ 的 CSV，本身不计算）
├── notebooks/
│   ├── Foldx_bind_rank.ipynb  手工 notebook：饱和扫描 + BuildModel 含配体复算
│   └── Rosetta.ipynb          手工 notebook：Rosetta 界面 ΔΔG 复算
├── selftest.py                不依赖 FoldX/Rosetta 的自检（合成数据）
├── requirements.txt
└── README.md
```

## 依赖

- Python 3.10+，`pandas`、`numpy`、`matplotlib`
- [FoldX 5](https://foldxsuite.crg.eu/)（`foldx` 可执行文件 + `molecules/`）
- Rosetta `rosetta_scripts`（只需 `MutateResidue` / `FastRelax` / `InterfaceAnalyzerMover`）
- `pyfoldx`（饱和扫描用）

FoldX 与 Rosetta 的许可证各自独立，本仓库**不打包**任何二进制。

## 自检

```bash
python3 selftest.py     # 不装 FoldX/Rosetta 也能跑，用合成数据验证汇总与判定逻辑
```

## 引用

底层工具：FoldX（Schymkowitz et al., *NAR* 2005）、Rosetta（Leman et al., *Nat Methods* 2020）、pyfoldx（Polanska et al., 2024）。
