# 界面图（PyMOL）

## 一键出图

1. 把 `complex_clean.pdb`（15 原子 BTN 的复合物）放到本目录，或修改 `render_interface.pml` 第一行 `load` 的路径；
2. PyMOL → **File → Run Script...** → 选 `render_interface.pml`；
   或命令行：`pymol render_interface.pml`；
3. 同目录生成 `interface_map.png`（1600×1200，300 dpi）。

> 不需要手动选残基/着色/量距离，脚本已经写好。

## 颜色约定

| 颜色 | 含义 | 残基 |
|---|---|---|
| 蓝 | 边缘接触 4–5 Å | D228、S230 |
| 绿 | 小残基旁空腔（G/A/S） | G281、G283 |
| 橙 | 极性未满足/去溶剂化 | H259、S261、E284 |
| 红 | 同号电荷/胍基贴羰基 | R279、R280 |
| 黄 | π–π 堆积 | Y262、W282、F285 |
| 黄（sticks） | 配体 BTN | — |
| 品红 | Lys12 | — |

## 标注的距离

| 标签 | 原子对 | 距离 |
|---|---|---|
| d_228_280 | D228 OD2 – R280 NH2 | 2.72 Å（盐桥） |
| d_261_nz | S261 OG – Lys12 NZ | 3.10 Å |
| d_282_o12 | W282 CZ2 – BTN O12 | 3.12 Å |
| d_280_o3 | R280 NH2 – BTN O3 | 4.08 Å（长程） |

## 如果只想展示界面残基

在 PyMOL 命令栏执行：

```
hide sticks, all
show sticks, edge or cavity or polar or charge or pipi
```

或者把 `render_interface.pml` 里的 `show sticks` 行改成只显示某几类。
