# ALASCAN 运行手册（v2：饱和突变扫描 + 共价配体）

目标：对 YEATS2–Kbio 界面做**亲和力成熟的饱和突变扫描（19 AA）**，找 ΔΔG_bind < −0.5 的增强突变；
再用 Rosetta 做方向复核、MD 做定量排序。

> **Ala 扫描不是主筛**：它只是饱和表里的一列（X→A），用来识别“删掉会掉”的锚点/热点。
> 第一层 12 位点已做 19 AA 饱和（228 个突变）；第二层仅 N265 做了饱和，T278/W234 待补。

与 v1 的区别：

1. 输入结构改为 **15 原子酰胺型 BTN**（删除伪 O11）；
2. 每次 `BuildModel` 后检查 **C11–NZ**（酰胺键），断键的突变作废；
3. 漏斗按**四个结构信号**分类，并把**第二层 5–8 Å** 纳入。

---

## 0 · 前置

| 工具 | 本机路径 | 用途 |
|---|---|---|
| FoldX 5 | `~/foldx5/foldx`（同级 `molecules/`、`rotabase.txt`） | `BuildModel` / `Stability` |
| Rosetta | `.../rosetta_scripts.default.linuxgccrelease` | `InterfaceAnalyzer` |
| pyfoldx | `~/miniconda3/bin/python` | 参数化、读结构 |
| 配体参数 | 工作目录 `molecules/BTN.json`、`BTN_amide.params` | 15 原子酰胺型 |

**结构约定**：`yeats2_BTN_clean.pdb` —— 链 **A** = YEATS2（204–329），链 **C** = 肽 L10–G14，链 **D** = BTN（15 原子）；
`LINK NZ LYS C 12 – C11 BTN D 1 = 1.486 Å`。

---

## 1 · 结构准备（一次性）

```python
# 1) 只取单拷贝：链 A + 链 C + BTN D1；丢弃 B/E/D2/SO4
# 2) 删除伪 O11（v1 用 C11→O12 与 C11→C10 的角平分线补出来的，距 NZ 0.285 Å）
# 3) 保留 LINK
```

**判据**：
- BTN 恰好 **15** 个原子，原子名 `N1 S1 C2 N2 C3 O3 C4 C5 C6 C7 C8 C9 C10 C11 O12`；
- 无 `O11`；
- `NZ–C11 = 1.486 Å`。

---

## 2 · 配体参数化（15 原子）

- **FoldX**：`pyfoldx.paramx.parameterize` → `molecules/BTN.json`；O12 按羰基配型（acceptor=2, donor=0, −0.6）。
- **Rosetta**：`BTN_amide.params`（15 原子，`NAME BTN`）。

**判据**：FoldX `Stability` 含 BTN 时 `nres=132`；去掉 BTN 时 `nres=131`，且两者 `Total` 不同。

> v1 的 `BTN.params` 是 16 原子（含 O11），会把 O11 放在 NZ 上，已弃用。

---

## 3 · 界面残基与第二层

### 第一层（5 Å，12 个）

```
D228  S230  H259  S261  Y262  R279  R280  G281  W282  G283  E284  F285
```

### 第二层（5–8 Å，13 个）

```
T278  W234  N265  P260  L307  L309  K263  T231  Q229  P286  L258  H232  P264
```

判据：受体链 A 任一重原子到配体（链 C+D）的最小距离。

---

## 4 · 四个结构信号分类

| 信号 | 残基 | 数据 |
|---|---|---|
| **边缘接触 4.0–5.0 Å** | **D228**（4.99 Å）、**S230**（4.06 Å） | D228 与 R280 胍基 2.72 Å 盐桥；S230 距 R280 CB 4.21 Å |
| **小残基旁空腔（G/A/S）** | **G281**（3.75 Å）、**G283**（3.67 Å） | 空腔扫描：无封闭空腔（9.3 Å³）；G281A 蛋白去稳定 +1.74 |
| **极性未满足/去溶剂化** | **S261**（3.24/3.10 Å）、**H259**（3.29 Å 到 Lys CE）、**E284**（3.44 Å 到 Lys CB） | S261：22% 方向开放；S261E 无冲突 rotamer 的 OE–BTN 3.2 Å、OE–NZ 4.2 Å；E284 φ=−96.7° |
| **同号电荷/胍基贴羰基** | **R279**（NH1–O3 4.08 Å）、**R280**（被 D228 钉住） | 均为电荷锚点 |
| **π–π 堆积（BTN 环）** | **W282**（3.12/3.17 Å）、**Y262**（3.29 Å） | 生物素脲环的芳香底板；F285 不算（它贴 Lys CD） |

> **X→A 列的可用性**：只有 D228（+0.25）、S230（−0.32）、Y262（**+1.79，HOTSPOT**）、R279（0.00）、R280（+0.50）、G281（+0.31）、E284（−0.32）是干净的；
> H259、S261、W282、G283、F285 的 Ala 突变会把 Lys12 推走、酰胺键断（`ligand_ok=NO`），不能用 Ala 数判定，需靠结构分析。

### 第二层的 Ala 扫描结果

| 位点 | ΔΔG_bind(Ala) | 说明 |
|---|---|---|
| N265A | −0.33 | 第二层里唯一有信号的（钉住 R279，3.20 Å） |
| L258A | −0.19 | — |
| 其余 11 个 | −0.01 … +0.29 | 无热点 |

N265 饱和：FoldX N265Q **−1.10**；Rosetta 晶体姿态 −0.05（未证实）。

---

## 5 · FoldX 扫描（BuildModel + 回补 BTN + Stability）

```bash
# 复合物侧
echo 'SA261A;' > individual_list.txt
~/foldx5/foldx --command=BuildModel --pdb=tmp.pdb --mutant-file=individual_list.txt \
    --numberOfRuns=1 --output-dir=.
# 把 15 原子 BTN 插到 END 之前，再算 Stability
~/foldx5/foldx --command=Stability --pdb=tmp.pdb --output-dir=.
```

突变写法：**大写**新残基（`SA261A;`），小写会被 FoldX 当修饰残基（HYP/TPO/PTR）。

ΔΔG 算法：

```
ΔΔG_bind = (E_mut,复合物 − E_wt,复合物) − (E_mut,游离 − E_wt,游离)
```

**每次必须检查**：回补后 `NZ–C11` 是否仍在 **1.20–1.75 Å**；否则该突变的酰胺键已断，ΔΔG 作废。

---

## 6 · Rosetta 方向复核

```bash
./rosetta_scripts... -s complex_clean.pdb -parser:protocol iface.xml \
  -extra_res_fa BTN_amide.params -ex1 -ex2 \
  -out:file:scorefile iface.sc -overwrite
```

XML：`MutateResidue` + `InterfaceAnalyzerMover(interface="A_CD", pack_input=0, pack_separated=0)`。

**判据**：突变侧链–配体最近重原子 ≥ 2.8 Å 才可评分；`dG_separated` 只比方向。

---

## 7 · 漏斗（逐层）

| 层 | 操作 | 剩余 |
|---|---|---|
| L0 | 第一层 12 + 第二层 13 | **25** |
| L1 | 硬排除 W282/Y262（BTN π–π）、R279/R280（电荷锚）；H259/F285 归 Lys 亚位点结构残基 | 7：D228, S230, S261, G281, G283, E284 + N265 |
| L2 | 排除 S230（4% 开放，V/M 撞环）、G281/G283（无空腔） | 4：D228, S261, E284 + N265 |
| L3 | D228 淘汰；S261E rotamer 依赖（OE–BTN 3.2 Å） | 5：S261E、E284P/K/R、N265Q |
| L4 | Rosetta 方向：E284K 分歧、E284R/N265Q 中性 | E284P、S261E |
| L5 | 送 MD | **WT + E284P、S261E、N265Q** |

---

## 8 · 已知坑

| 现象 | 原因 | 处理 |
|---|---|---|
| 旧结果里 W282A 是“增强” | 16 原子 BTN 的伪 O11 假排斥 + 配体被推走 | 用 15 原子模型重算 |
| BuildModel 后复合物里没有 BTN | BuildModel 丢 HETATM | 回补 BTN 再 Stability |
| `SA261a;` 报修饰残基 | 小写被当修饰码 | 改大写 |
| 回补后 NZ–C11 > 1.75 Å | 酰胺键已断 | 该突变作废 |
| Rosetta 无 relax 时突变侧链撞配体 | 晶体姿态太紧 | 标记“不可评分”，交 MD |
| 整条肽当配体做 relax | 配体 RMSD 5.6–19.3 Å | 不能用；需 BTL 或 MD |

---

## 9 · 边界

- 本流程只做**排除**，不做定量排序；FoldX 绝对值 ±1–2 kcal/mol，Rosetta 只比方向。
- Rosetta 的**弛豫态**排序需要 BTL 共价残基（未完成的手工参数化），本仓库不提供。
- 定量排序走 **MD**：共价拓扑 + WT 对照 + ≥3 重复 + MM-PBSA。
