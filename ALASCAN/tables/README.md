# 参考数据表

这些表是**粗筛阶段的参考值**，用于 PPT / 讨论，不是发表级定量结果。

| 文件 | 内容 | 用法 |
|---|---|---|
| `interface_5A.csv` | 第一层 12 个残基：到 BTN/Lys 距离、四信号分类、备注 | 界面图配色、四信号表 |
| `second_shell_5_8A.csv` | 第二层 13 个残基：距离、**X→A（Ala）ΔΔG** | 第二层饱和仅 N265 完成，T278/W234 待补 |
| `foldx_reference.csv` | 6 个候选 + 2 个锚点对照的 FoldX ΔΔG_bind / ΔΔG_protein / 酰胺键检查 | FoldX 参考值 |
| `rosetta_reference.csv` | 同一批候选的 Rosetta 晶体姿态 ΔΔG | Rosetta 方向参考 |
| `funnel_summary.csv` | 逐层漏斗：L0 25 → L1 7 → L2 4 → L3 6 → L4 3 → L5 6 | 漏斗图/表 |

## 判读边界

1. FoldX 的 ΔΔG_bind 是双突变环近似，**方向可信、绝对值 ±1–2 kcal/mol**；
2. Rosetta 的 `dG_separated` 与 FoldX 量纲不同，**只比方向**；
3. 表中 `amide_ok=yes` 表示回补 BTN 后 C11–NZ 仍在 1.20–1.75 Å；`no` 的 ΔΔG 不可用；
4. `WA282A` / `YA262A` 是锚点对照（热点方向），来自另一批参数，仅作方向参考；
5. 定量排序请走 MD（共价拓扑 + WT 对照 + ≥3 重复 + MM-PBSA）。
