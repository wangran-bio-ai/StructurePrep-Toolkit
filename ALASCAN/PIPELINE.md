# ALASCAN 流水线 v2：共价配体（BTN-Lys）的粗筛

> v1 的流程能跑通，但在**共价配体**上会给出不可用的 ΔΔG。本文记录修正方法、四信号分类与逐层漏斗。
> 逐突变定量数据不入库（未发表）。

---

## 0 · 这个体系特殊在哪

- 配体不是游离生物素，而是**生物素化赖氨酸**：`LINK NZ LYS C 12 – C11 BTN D 1 = 1.486 Å`。
- FoldX / Rosetta 的配体 ΔΔG 默认假设**非共价**；它们没有 C11–NZ 这一项。
- 一旦 BuildModel / FastRelax 想缓解这个 1.486 Å 的“非键排斥”，只能把 Lys12 或 BTN 推开——配体就散了。

所以这套流水线的定位是：**粗筛（排除法）**，不是定量排序。

---

## 1 · 五段流水线

| 段 | 做什么 | 关键检查 | 产出 |
|---|---|---|---|
| 1 结构对账 | 从 Raw 取单拷贝（A + 肽 C + BTN D1） | LINK 存在；HETATM 15 原子；无伪 O11 | `complex_clean.pdb` |
| 2 配体参数化 | 15 原子酰胺型 BTN → `BTN.json` / `BTN_amide.params` | FoldX Stability 含 BTN（nres 132） | 参数文件 |
| 3 界面识别 | 第一层 ≤5 Å；第二层 5–8 Å | 位点数与人工核对一致 | 25 个残基 |
| 4 FoldX 粗筛 | 第一层 12 × 19 AA；BuildModel → 回补 BTN → Stability | **C11–NZ 是否仍 ≈1.486 Å** | ΔΔG_bind / ΔΔG_protein |
| 5 Rosetta 复核 | 晶体姿态 `InterfaceAnalyzer`（no relax），只比方向 | 突变侧链–配体 ≥2.8 Å 才可评分 | dG_separated |

---

## 2 · 四信号分类（第一层 5 Å，12 个）

| 信号 | 残基 | 数据 |
|---|---|---|
| **边缘接触 4.0–5.0 Å** | D228（4.99 Å）、S230（4.06 Å） | D228 与 R280 胍基 2.72 Å 盐桥；S230 距 R280 CB 4.21 Å，但**位点太紧：V/M 侧链均与 BTN 环冲突** |
| **小残基旁空腔（G/A/S）** | G281（3.75 Å）、G283（3.67 Å） | 空腔扫描：无封闭空腔（9.3 Å³）；G281A 蛋白去稳定 +1.74 |
| **极性未满足/去溶剂化** | S261（3.24/3.10 Å）、H259（3.29 Å 到 Lys CE）、E284（3.44 Å 到 Lys CB） | S261：**22% 方向开放**；S261E 无冲突 rotamer 的 OE–BTN 3.2 Å、OE–NZ 4.2 Å；E284 φ=−96.7° |
| **同号电荷/胍基贴羰基** | R279（NH1–O3 4.08 Å）、R280（被 D228 钉住） | 电荷锚点 |
| **π–π 堆积（额外）** | W282（3.12/3.17 Å）、Y262（3.29 Å）、F285（4.04 Å） | 生物素脲环的芳香底板 |

### 第二层（5–8 Å，13 个）

```
T278  W234  N265  P260  L307  L309  K263  T231  Q229  P286  L258  H232  P264
```

Ala 扫描：全部 |ΔΔG_bind| < 0.35（N265A −0.33 最大）；N265 饱和里 N265Q **−1.10**（FoldX），Rosetta 晶体姿态 −0.05（未证实）。

---

## 3 · 逐层漏斗

| 层 | 操作 | 剩余 |
|---|---|---|
| **L0** | 第一层 12 + 第二层 13 | **25** |
| **L1** | 四信号分类；排除 π–π 锚（W282/Y262/F285）与电荷锚（R279/R280） | 7：D228, S230, H259, S261, G281, G283, E284 |
| **L2** | 排除无改造空间：**S230（仅 4% 方向开放，V/M 侧链撞 BTN 环）**、G281/G283（无空腔）、H259（芳香网络） | 4：D228, S261, E284 + N265 |
| **L3** | FoldX 稳定性：D228 淘汰；**S261E 为 rotamer 依赖**（无冲突 rotamer：OE–BTN 3.2 Å、OE–NZ 4.2 Å） | S261E、E284P/K/R、N265Q |
| **L4** | Rosetta 方向：E284K 分歧、E284R/N265Q 中性 | E284P、S261E |
| **L5** | 送 MD | **WT + E284P、S261E、N265Q** |

### 各层依据

- **L1**：锚点突变只会掉亲和力（W282A +0.25、Y262A +1.79 都是热点方向），不是成熟靶点。
- **L2**：S230 的 CB 周围只有 4% 方向开放，V/M 侧链必然撞 BTN 环；G281/G283 无空腔可填；H259 属芳香网络。**S261 不在此层排除**：它有 22% 方向开放，S261E 的无冲突 rotamer 指向 BTN 环而不是 Lys。
- **L3**：D228 的“释放 R280”假设需要断掉 2.72 Å 盐桥，代价是蛋白去稳定（D228S prot +2.88）。
- **L4**：E284P 晶体姿态 −2.25 最强，但 φ=−96.7° 超出 Pro 允许区；E284K 与 FoldX 反号。
- **L5**：S261E 是 rotamer 依赖候选（OE–BTN 3.2 Å 氢键，无 Lys 盐桥）；E284P 有 Pro 构象风险；N265Q 是第二壳，仅 FoldX 信号。

---

## 4 · 已知坑

| 坑 | 现象 | 处理 |
|---|---|---|
| **伪 O11** | 旧 `yeats2_BTN_fixed.pdb` 里 O11 距 Lys NZ **0.285 Å** | 删除，用 15 原子结构 |
| **BuildModel 丢配体** | 输入有/无 BTN 的 `Dif` 能量逐位相同 | 回补 BTN 再 Stability |
| **小写突变码** | `SA261a;` 被当修饰残基（HYP/TPO/PTR） | 新残基用**大写** |
| **配体被推走** | NZ–C11 漂到 2.5–3.3 Å | 该突变作废 |
| **整条肽当配体** | 弛豫后配体 RMSD 5.6–19.3 Å | 不能用；需 BTL 或 MD |
| **BTL 自动参数化** | ICOOR 残缺/原子顺序不合法 | 需手工建参数（1–2 天） |

---

## 5 · 参考数据与图

| 文件 | 内容 |
|---|---|
| [`tables/interface_5A.csv`](tables/interface_5A.csv) | 第一层 12 残基：到 BTN/Lys 距离、四信号分类 |
| [`tables/second_shell_5_8A.csv`](tables/second_shell_5_8A.csv) | 第二层 13 残基：距离、Ala 扫描 ΔΔG |
| [`tables/foldx_reference.csv`](tables/foldx_reference.csv) | FoldX 参考 ΔΔG（6 候选 + 2 锚点对照） |
| [`tables/rosetta_reference.csv`](tables/rosetta_reference.csv) | Rosetta 晶体姿态 ΔΔG |
| [`tables/funnel_summary.csv`](tables/funnel_summary.csv) | 逐层漏斗（L0–L5） |
| [`figures/render_interface.pml`](figures/render_interface.pml) | PyMOL 一键出界面图 |
| [`PPT_OUTLINE.md`](PPT_OUTLINE.md) | 9 页 PPT 提纲 |

> 表是**粗筛参考值**，不是发表级定量结果；判读边界见 [`tables/README.md`](tables/README.md)。

---

## 6 · 边界

- 本流水线只做**排除**，不做定量排序；FoldX 绝对值 ±1–2 kcal/mol，Rosetta 只比方向。
- Rosetta 的**弛豫态**排序需要 BTL 共价残基（未完成的手工参数化）。
- 定量排序走 **MD**：共价拓扑 + WT 对照 + ≥3 重复 + MM-PBSA。
