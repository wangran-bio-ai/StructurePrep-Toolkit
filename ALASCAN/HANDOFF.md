# ALASCAN 交接文档：YEATS2–Kbio（组蛋白生物素化 reader）

> 目标：对 YEATS2 的 Kbio（生物素化赖氨酸）结合口袋做亲和力成熟。
> 粗筛用 Kbio 小分子模型；定量用**完整多肽 + BTN** 的 MD。
> 本文档自包含：结论、数据、命令、坑、待办。

---

## 0. 一句话结论

> 主筛是 **19 AA 饱和突变扫描**（第一层 12 位点 × 19 = 228 个突变），目标是 ΔΔG_bind < −0.5 的增强突变；
> Ala 扫描只是饱和表里的一列（X→A），用于识别锚点/热点，不是主筛。

- 第一层 12 个残基里，**π–π 锚（W282/Y262）与 Arg 静电锚（R279/R280）是硬排除**；
- **H259、F285** 贴 Lys 侧链，是 Lys 亚位点的结构残基（不是 BTN π–π 锚），能评替换都不增强；
- **S230 太紧**（CB 周围仅 4% 方向开放，V/M 撞 BTN）；
- **S261 方向性开放（22%）**，S261E 的无冲突 rotamer 与 BTN 脲环成 3.2 Å 氢键，是 rotamer 依赖候选；
- **E284P** 界面强（FoldX −1.12 / Rosetta −2.25），但 Pro 的 φ 应变需用带主链最小化的 ddg_monomer 复核；
- **D228** 的 apo 稳定性（D228S +2.88）可能被 holo 骨架高估，D228N +0.85 更可信；
- 最终排序必须用**带多肽的 MD + WT 对照 + 重复 + MM-PBSA**。

---

## 1. 体系与结构约定

- 原始文件 `YEATS2_BTN_Raw.pdb` 有两套拷贝：A/C/BTN-D1 与 B/E/BTN-D2 + SO4。
- 只用第一套：**链 A = YEATS2（204–330）**，链 C = 肽 L10–G14，链 D = BTN。
- `LINK NZ LYS C 12 – C11 BTN D 1 = 1.486 Å`（生物素化赖氨酸，共价）。
- **BTN 是 15 原子**（无 O11）；旧 `yeats2_BTN_fixed.pdb` 里的 O11 距 NZ 0.285 Å，已弃用。
- 干净结构：`/home/hkl/yeats2_work/BTN_scan_20261208/complex_clean.pdb`。

---

## 2. 第一层（≤5 Å，12 个）

### 2.1 按 Kbio 亚位点

| 残基 | 最近 Kbio 原子 | 距离 | 亚位点 | Ala ΔΔG | 状态 | 角色 |
|---|---|---|---|---|---|---|
| D228 | BTN C4 | 4.99 | BTN | +0.25 | valid | 与 R280 2.72 Å 盐桥 |
| S230 | BTN C4 | 4.06 | BTN | −0.32 | valid | 位点紧（4% 开放），V/M 撞 BTN |
| H259 | Lys CE | 3.29 | Lys | n/a | 配体漂 | 芳香/刚性；能评替换中性或变差 |
| S261 | BTN C10 / Lys NZ | 3.24 | both | n/a | 配体漂 | 22% 开放；S261E rotamer 依赖 |
| Y262 | BTN C7 | 3.29 | BTN | **+1.79** | valid **HOTSPOT** | π–π 锚；不要突变 |
| R279 | BTN O3 | 4.08 | BTN | 0.00 | valid | 长程静电；被 N265 钉住 |
| R280 | BTN N2 | 3.09 | BTN | +0.50 | valid | 被 D228 2.72 Å 钉住 |
| G281 | BTN O12 | 3.75 | BTN | +0.31 | valid | 主链；无空腔 |
| W282 | BTN O12 / Lys NZ | 3.12 | both | n/a | 配体漂 | π–π 锚；FoldX 低估 π–π，靠结构判定 |
| G283 | BTN O12 / Lys NZ | 3.67 | both | n/a | 配体漂 | 主链；无空腔 |
| E284 | Lys CB | 3.44 | Lys | −0.32 | valid | 极性/盐桥；φ=−96.7° |
| F285 | Lys CD | 4.04 | Lys | n/a | 配体漂 | Lys 侧疏水包装（不是 BTN π–π） |

> **Ala 列只有 7 个可用**：D228、S230、Y262、R279、R280、G281、E284。
> H259、S261、W282、G283、F285 的 Ala 突变会把 Lys12 推走、酰胺键断（`ligand_ok=NO`），
> 不能用 Ala 数判定；这些位点靠结构分析（π–π、Lys 接触、无空腔）判定。

### 2.2 四信号分类

| 信号 | 残基 | 数据 |
|---|---|---|
| 边缘接触 4–5 Å | D228、S230 | D228–R280 2.72 Å；S230 距 R280 CB 4.21 Å，但 V/M 撞 BTN |
| 小残基旁空腔 | G281、G283 | 无封闭空腔（9.3 Å³）；G281A 蛋白 +1.74 |
| 极性未满足 | S261、H259、E284 | S261 22% 开放；E284 φ=−96.7° |
| 同号电荷/胍基 | R279、R280 | 电荷锚 |
| π–π（BTN 环） | W282、Y262 | 生物素脲环底板；F285 不算 |

---

## 3. 第二层（5–8 Å，13 个）

| 残基 | 到 Kbio | 亚位点 | Ala ΔΔG | 备注 |
|---|---|---|---|---|
| T278 | 5.42 | BTN | 0.00 | 近 R279 |
| W234 | 5.53 | BTN | 0.28 | 芳香 |
| **N265** | 6.19 | BTN | **−0.33** | 钉住 R279 3.20 Å；N265Q FoldX −1.10 / Rosetta −0.05 |
| P260 | 6.40 | Lys | 0.24 | — |
| L307 | 6.71 | BTN | 0.08 | — |
| L309 | 6.83 | BTN | −0.01 | — |
| K263 | 6.88 | BTN | −0.05 | — |
| T231 | 7.04 | BTN | 0.10 | — |
| Q229 | 7.15 | BTN | 0.29 | — |
| P286 | 7.28 | Lys | 0.06 | — |
| L258 | 7.39 | BTN | −0.19 | — |
| H232 | 7.57 | BTN | 0.04 | — |
| P264 | 7.63 | BTN | −0.01 | — |

> 第二层单点全部落在 FoldX 噪声带（±1 kcal/mol）内：**无单点热点**，价值在组合/预组织。

---

## 4. 最新漏斗（饱和扫描优先）

| 层 | 操作 | 剩余 |
|---|---|---|
| L0 | 第一层 12 位点 × 19 AA = 228 个饱和突变 | 228 |
| L1 | 每位点取 ΔΔG_bind 最低且酰胺键完整的替换 | 12 个位点 |
| L2 | 候选：ΔΔG_bind < −0.5 且 ΔΔG_protein < +0.5 | S230V、E284P、R280F、R279Y（D228N 边缘） |
| L3 | 稳定性/构象：D228S、F285W 淘汰；E284P 的 Pro φ 待 ddg_monomer | S230V、E284P、R280F、R279Y |
| L4 | Rosetta 方向 + MD 复核（R279Y/R280F 电荷→芳香） | E284P、S230V（+ R280F/R279Y） |
| L5 | 送 MD | WT + E284P、S230V（R280F/R279Y 待 Rosetta） |

> 主筛是**饱和扫描**；Ala 只是 19 行中的一行。S261、W282、F285、H259、G283 的 Ala 突变会把 Lys12 推走（`ligand_ok=NO`），不能用 Ala 数判定，需靠结构或 MD。

---

## 5. 阈值体系

```
噪声带：|ΔΔG| < 1 kcal/mol   → 不下结论（FoldX 误差 ±1–2）
热点：  ΔΔG > +1 ~ +2         → Ala 扫描的热点/锚点
候选：  ΔΔG < −0.5            → 成熟候选（需 MD/FEP + 重复）
强候选：ΔΔG < −1.0            → 且双引擎同号
```

> 0.35 是早期误用的“噪声下限”，不是标准阈值；第二层的 −0.33…+0.29 应表述为“落在噪声带内”。

---

## 6. 参考数据

- `tables/interface_5A.csv`：第一层距离/亚位点/B-factor
- `tables/second_shell_5_8A.csv`：第二层距离/Ala ΔΔG
- `tables/foldx_reference.csv`：FoldX 参考 ΔΔG（含 S261E 作废说明）
- `tables/rosetta_reference.csv`：Rosetta 晶体姿态 ΔΔG
- `tables/funnel_summary.csv`：逐层漏斗

---

## 7. 下一步命令

### 7.1 Kbio-only 粗筛（可选，洗掉共价干扰）

目标：链 A + Kbio（BTN + Lys 侧链，CB 甲基封端），无多肽。

- Rosetta 参数：`_split/PLG.params`（Kbio 小分子，20 重原子）
- 复合物：`_split/complex_split.pdb` 去掉链 C 的 10/11/13/14
- FoldX：给 Kbio 做 molecule JSON，或先用 Rosetta 的 InterfaceAnalyzer 排序

```bash
rosetta_scripts -s complex_kbio.pdb -parser:protocol iface.xml \
  -extra_res_fa PLG.params -out:file:scorefile kbio.sc -overwrite
```

### 7.2 ddg_monomer（E284P / D228N，带主链最小化）

```xml
<ROSETTASCRIPTS>
  <SCOREFXNS><ScoreFunction name="ref15" weights="ref2015"/></SCOREFXNS>
  <MOVERS><MutateResidue name="mut" target="284A" new_res="PRO"/></MOVERS>
  <PROTOCOLS><Add mover="mut"/></PROTOCOLS>
</ROSETTASCRIPTS>
```

```bash
rosetta_scripts -s chainA.pdb -parser:protocol ddg.xml \
  -ddg:minimize_backbone true -ddg:repack_rounds 8 \
  -out:file:scorefile ddg.sc -overwrite
```

判据：Pro 的主链应变代价 < 1 kcal/mol → E284P 保留；> 2–3 → 降级。

### 7.3 MD（完整多肽 + BTN，共价）

1. 拓扑：链 A（ff19SB）+ 肽 C + BTN D；C11–NZ 用 GAFF2/CHARMM 手工加键。
2. 体系：WT + E284P + S261E（+ N265Q）；TIP3P + 0.15 M NaCl。
3. 采样：3 条 × 100 ns；取后 50 ns。
4. MM-PBSA：受体 = 链 A；配体 = 链 C + D 整体（共价，不能拆）。

```bash
gmx_MMPBSA -O -i mmpbsa.in -cs complex.tpr -ci index.ndx \
           -cg 1 13 -ct prod.xtc -cp topol.top
```

分析：Kbio 的 H-bond 占据、多肽接触、per-residue decomposition、口袋体积/水占据。

---

## 8. 已知坑

| 坑 | 现象 | 处理 |
|---|---|---|
| 伪 O11 | 旧 fixed 里 O11 距 NZ 0.285 Å | 用 15 原子 clean 结构 |
| BuildModel 丢配体 | 有/无 BTN 的 Dif 相同 | 回补 BTN 再 Stability |
| 小写突变码 | `SA261a` 被当修饰残基 | 用大写 `SA261A` |
| 配体被推走 | NZ–C11 漂到 2.5–3.3 Å | 该突变作废 |
| Rosetta relax 拆配体 | 整条肽 RMSD 5–19 Å | 不能当 ΔΔG；需 BTL 或 MD |
| FoldX 只 repack 侧链 | 配体/主链不动 | “撞配体”的位点交 MD |

---

## 9. PPT 要点

1. 体系：YEATS2 是组蛋白生物素化（Kbio）reader；配体 = Kbio + 肽段上下文。
2. 结构：LINK 1.486、15 原子 BTN、无 O11。
3. 界面图：第一层 5 Å 青、第二层 5–8 Å 浅蓝，配体黄/橙。
4. 四信号分类 + π–π 锚（W282/Y262）。
5. FoldX/Rosetta 参考值（只信方向）。
6. 漏斗：25 → 7 → 4 → 5 → 2 → MD。
7. MD 短名单：WT + E284P、S261E、N265Q。
8. 边界：计算只做排除/排序，实验是最终裁判。
