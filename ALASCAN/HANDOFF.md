# ALASCAN 交接文档：YEATS2–Kbio（组蛋白生物素化 reader）

> 目标：对 YEATS2 的 Kbio（生物素化赖氨酸）结合口袋做亲和力成熟。
> 粗筛用 Kbio 小分子模型；定量用**完整多肽 + BTN** 的 MD。
> 本文档自包含：结论、数据、命令、坑、待办。

---

## 0. 一句话结论

- 第一壳 12 个残基里，**π–π 锚（W282/Y262/F285）与 Arg 静电锚（R279/R280）是硬排除**；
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

## 2. 第一壳 / 第二壳

### 第一壳（≤5 Å，12 个）

| 残基 | 到 BTN | 到 Lys | 侧链 B/均值 | 角色 |
|---|---|---|---|---|
| D228 | 4.99 | 10.80 | 1.47× | 与 R280 2.72 Å 盐桥 |
| S230 | 4.06 | 8.57 | 1.23× | 位点紧（4% 开放），V/M 撞 BTN |
| H259 | 5.35 | 3.29 | 0.72× | 芳香网络；贴 Lys CE |
| S261 | 3.24 | 3.10 | 0.83× | 22% 开放；S261E rotamer 依赖 |
| Y262 | 3.29 | 5.15 | 0.95× | π–π 锚 |
| R279 | 3.74 | 9.72 | 1.57× | NH1–O3 4.08 Å；被 N265 钉住 |
| R280 | 3.09 | 7.17 | 1.15× | 被 D228 2.72 Å 钉住 |
| G281 | 3.75 | 6.04 | — | 主链；无空腔 |
| W282 | 3.12 | 3.17 | 1.48× | π–π 锚（12 原子贴 BTN） |
| G283 | 3.67 | 3.93 | — | 主链；无空腔 |
| E284 | 6.10 | 3.44 | 0.78× | 极性/盐桥；φ=−96.7° |
| F285 | 5.40 | 4.04 | 0.71× | π–π/疏水锚 |

### 第二壳（5–8 Å，13 个）

T278、W234、N265、P260、L307、L309、K263、T231、Q229、P286、L258、H232、P264。

Ala 扫描：全部 |ΔΔG_bind| < 0.35（N265A −0.33 最大）。
N265 饱和：N265Q FoldX −1.10；Rosetta 晶体姿态 −0.05（未证实）。

---

## 3. 最新漏斗

| 层 | 操作 | 剩余 |
|---|---|---|
| L0 | 第一壳 12 + 第二壳 13 | 25 |
| L1 | 硬排除 π–π 锚（W282/Y262/F285）与电荷锚（R279/R280）、H259 芳香网络 | 7：D228, S230, S261, G281, G283, E284 |
| L2 | 低优先：G281/G283（无空腔） | 5：D228, S230, S261, E284 |
| L3 | **不判死**：S230（4% 开放）、S261E（rotamer 依赖）、E284P（φ 需 ddg_monomer）、D228（apo 需复核） | 全部保留待 relax/MD |
| L4 | 送 MD（按预算） | WT + E284P、S261E、N265Q（+ S230V/M 可选） |

> 注意：FoldX 只 repack 侧链、不移动配体；所以“撞配体”的位点（S230、S261E）是 **FoldX 测不了**，不是“物理上不可能”。

---

## 4. 参考数据

- `tables/interface_5A.csv`：第一壳距离、B-factor、角色
- `tables/second_shell_5_8A.csv`：第二壳距离、Ala ΔΔG
- `tables/foldx_reference.csv`：FoldX 参考 ΔΔG（含 S261E 作废说明）
- `tables/rosetta_reference.csv`：Rosetta 晶体姿态 ΔΔG
- `tables/funnel_summary.csv`：逐层漏斗

---

## 5. 下一步命令

### 5.1 Kbio-only 粗筛（可选，洗掉共价干扰）

目标：链 A + Kbio（BTN + Lys 侧链，CB 甲基封端），无多肽。

- Rosetta 参数：`_split/PLG.params`（Kbio 小分子，20 重原子）
- 复合物：`_split/complex_split.pdb` 去掉链 C 的 10/11/13/14（保留 Gly12 或全删）
- FoldX：给 Kbio 做 molecule JSON，或先用 Rosetta 的 InterfaceAnalyzer 排序

```bash
# 只看 Kbio 与链 A 的界面
rosetta_scripts -s complex_kbio.pdb -parser:protocol iface.xml \
  -extra_res_fa PLG.params -out:file:scorefile kbio.sc -overwrite
```

### 5.2 ddg_monomer（E284P / D228N，带主链最小化）

```xml
<ROSETTASCRIPTS>
  <SCOREFXNS><ScoreFunction name="ref15" weights="ref2015"/></SCOREFXNS>
  <MOVERS>
    <MutateResidue name="mut" target="284A" new_res="PRO"/>
  </MOVERS>
  <PROTOCOLS><Add mover="mut"/></PROTOCOLS>
</ROSETTASCRIPTS>
```

```bash
rosetta_scripts -s chainA.pdb -parser:protocol ddg.xml \
  -ddg:minimize_backbone true -ddg:repack_rounds 8 \
  -out:file:scorefile ddg.sc -overwrite
```

判据：Pro 的主链应变代价 < 1 kcal/mol → E284P 保留；> 2–3 → 降级。

### 5.3 MD（完整多肽 + BTN，共价）

1. **拓扑**：链 A（ff19SB）+ 肽 C + BTN D；C11–NZ 用 GAFF2/CHARMM 手工加键。
2. **体系**：WT + E284P + S261E（+ N265Q）；TIP3P + 0.15 M NaCl。
3. **采样**：3 条 × 100 ns；取后 50 ns。
4. **MM-PBSA**：受体 = 链 A；配体 = **链 C + D 整体**（共价，不能拆）。

```bash
gmx_MMPBSA -O -i mmpbsa.in -cs complex.tpr -ci index.ndx \
           -cg 1 13 -ct prod.xtc -cp topol.top
```

分析：
- Kbio 的 H-bond 占据（W282–O12、R279–O3、S261–NZ）；
- 多肽接触（L10/G11/G13/G14）；
- per-residue decomposition：突变改善的是 Kbio 还是多肽；
- 口袋体积/水占据（解释“呼吸”）。

---

## 6. 已知坑

| 坑 | 现象 | 处理 |
|---|---|---|
| 伪 O11 | 旧 fixed 里 O11 距 NZ 0.285 Å | 用 15 原子 clean 结构 |
| BuildModel 丢配体 | 有/无 BTN 的 Dif 相同 | 回补 BTN 再 Stability |
| 小写突变码 | `SA261a` 被当修饰残基 | 用大写 `SA261A` |
| 配体被推走 | NZ–C11 漂到 2.5–3.3 Å | 该突变作废 |
| Rosetta relax 拆配体 | 整条肽 RMSD 5–19 Å | 不能当 ΔΔG；需 BTL 或 MD |
| FoldX 只 repack 侧链 | 配体/主链不动 | “撞配体”的位点交 MD |

---

## 7. PPT 要点

1. 体系：YEATS2 是组蛋白生物素化（Kbio）reader；配体 = Kbio + 肽段上下文。
2. 结构：LINK 1.486、15 原子 BTN、无 O11。
3. 界面图：两层（5 Å 青、5–8 Å 浅蓝），配体黄/橙。
4. 四信号分类 + π–π 锚（额外）。
5. FoldX/Rosetta 参考值（只信方向）。
6. 漏斗：25 → 7 → 5 → MD。
7. MD 短名单：WT + E284P、S261E、N265Q。
8. 边界：计算只做排除/排序，实验是最终裁判。
