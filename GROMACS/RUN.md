# GROMACS 运行手册：配体参数化 + MD

分两段，各自对应一个 notebook。**动手前先读一遍"判据"那列**——每一步都有不过即停的检查点。

| 段 | notebook | 输入 | 产出 |
|---|---|---|---|
| **A 配体参数化**（E0–E4） | [`Y262A生物素化多肽_MD参数化_ACPYPE.ipynb`](notebooks/Y262A生物素化多肽_MD参数化_ACPYPE.ipynb) | 复合物 PDB + 共轭物 mol2 | `out_biop_<VAR>/` 下的 `complex.gro`、`topol.top`、`check.tpr` |
| **B 体系搭建 + MD**（M3–M8） | [`M3-M8_MD体系搭建接续_通用.ipynb`](notebooks/M3-M8_MD体系搭建接续_通用.ipynb) | A 段的 `complex.gro` + `topol.top` | `solv_ions.gro`、`md.tpr`、`md_*.xtc` |

---

## 0 · 前置与环境

```bash
# GPU 版 gromacs
export PATH=/root/gromacs_cuda/bin:$PATH
# AmberTools（acpype / antechamber / parmchk2）
export PATH=/root/mm/envs/amber/bin:$PATH
export AMBERHOME=/root/mm/envs/amber
gmx --version | head -3
```

**目录约定**（两个 notebook 都按这个走，切变体只改 `VARIANT`）：

```
/root/autodl-tmp/GROMACS/<VARIANT>/          # WT / Y262A / W282A …
├── input/              复合物 PDB（crystal 编号，如 204–329）
├── out_biop[_VARIANT]/ complex.gro  topol.top  PEPB.acpype/  em.gro nvt.gro npt.gro md.*
├── mdp/                em / ions / nvt / npt / md 五个 mdp
└── logs_md/            每步 stdout+stderr，失败先看这里
```

> `VARIANT = "WT"` → `out_biop`；其他变体 → `out_biop_<VARIANT>`。

---

## A · 配体参数化（E0 → E4）

**要解决的事**：共价修饰肽（LEU10–GLY14 + 生物素，biocytin 型连接）不能被拆成"蛋白 + 小分子"，必须**整体**参数化；而且共轭物不随变体改变，可以直接复用，不必每次重跑 `sqm`。

| 步骤 | 做什么 | 通过判据 |
|---|---|---|
| **E0** 环境自检 | `gmx` / `acpype` / `antechamber` 是否在 PATH；新建实例必跑 | 三个命令都有版本输出 |
| **CONFIG** | 设 `VARIANT`；`COMPLEX = <WORK>/input/<VARIANT>.pdb`（找不到就显式写死） | 打印出的 `COMPLEX` 存在，262 位残基名与变体名一致 |
| **复用共轭物参数** | 从同机已有产物或参数包 `共轭物参数包_*.tar.gz` 拷 `PEPB.acpype/`，跳过 bcc/sqm | `PEPB.acpype/PEPB_GMX.itp` 存在 |
| **E1** 定位酰胺键 + 净电荷 | 找 BTN 与肽之间的成键原子；估算共轭物净电荷；核对突变位点 | 位点残基名 = 变体名（Y262A 应打印 ALA） |
| **E2** 参数自检 + 坐标刷新 | 校验 `PEPB_GMX.itp` 原子数/电荷；用新坐标刷新共轭物 `gro`（防止肽被摆回 WT 位置） | 原子数一致、电荷和 = 净电荷 |
| **E3** 蛋白单独 `pdb2gmx` | 只取蛋白链（`amber99sb-ildn` + `tip3p`，`-ignh`） | 生成 `protein.gro` + `topol_protein.top`，无断点/缺原子告警 |
| **E4** 合并 + 补丁 + 关卡 | 蛋白 + 共轭物坐标合并，`topol.top` 补 `#include` 与 `[ molecules ]`，跑一次 `grompp` | `check.tpr` 生成成功；`[molecules]` 计数与 `complex.gro` 一致 |

对应命令（notebook 里是幂等封装，这里是等价 CLI）：

```bash
# E3
gmx pdb2gmx -f protein_only.pdb -o protein.gro -p topol_protein.top \
            -ff amber99sb-ildn -water tip3p -ignh

# E4 关卡：能过 grompp 就说明拓扑和坐标对得上
gmx grompp -f mdp/ions.mdp -c complex.gro -p topol.top -o check.tpr -maxwarn 2
```

> `-maxwarn 2` 是给"非标准残基 / 电荷"告警留的口子，**别写 `-maxwarn 99`**，那等于关掉所有检查。

---

## B · 体系搭建 + MD（M3 → M8）

### M3 溶剂化

```bash
gmx editconf -f complex.gro -o boxed.gro -c -d 1.2 -bt cubic
gmx solvate  -cp boxed.gro -cs spc216.gro -o solv.gro -p topol.top
```

**判据**：水分子数 > 1000；`topol.top` 里 `SOL` 数 = `solv.gro` 里 SOL 数 ÷ 3；总原子数 < 100000（超了多半是坐标单位错）。

> 幂等坑：`solvate` 会往 `topol.top` 追加 `SOL`。重跑前必须把 topol 恢复成未溶剂化版本（notebook 用 `topol.top.clean` 快照），否则水会叠加两次。

### M4 离子（中和 + 0.15 M NaCl）

```bash
gmx grompp -f mdp/ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 2
echo SOL | gmx genion -s ions.tpr -o solv_ions.gro -p topol.top \
          -pname NA -nname CL -neutral -conc 0.15
```

**判据**：`solv_ions.gro` 里 NA/CL 数与 `topol.top` 一致；对加完离子的体系再 `grompp` 一次，`Total charge` 应为 0。

> 跨变体比较必须用**同一浓度**（0.15 M）和**同一种盒子**，否则静电屏蔽不可比。

### M5 能量最小化（EM）

```bash
gmx grompp -f mdp/em.mdp -c solv_ions.gro -p topol.top -o em.tpr
gmx mdrun  -deffnm em -ntmpi 1 -ntomp <N> -nb gpu      # 没 GPU 去掉 -nb gpu
```

**判据**：`Maximum force < 1000 kJ/mol/nm`（`gmx energy -f em.edr` 选 `Potential`/`Maximum force`）。

### M6 NVT（100 ps，位置限制不需要）

```bash
gmx grompp -f mdp/nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun  -deffnm nvt -ntmpi 1 -ntomp <N> -nb gpu -pme gpu
```

**判据**：平均温度 300 ± 5 K。

### M7 NPT（100 ps）

```bash
gmx grompp -f mdp/npt.mdp -c nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun  -deffnm npt -ntmpi 1 -ntomp <N> -nb gpu -pme gpu
```

**判据**：密度 1000 ± 10 kg/m³（`gmx energy` 选 `Density`）。

### M8 生产（100 ns）

```bash
gmx grompp -f mdp/md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun  -deffnm md -ntmpi 1 -ntomp <N> -nb gpu -pme gpu -cpi md.cpt -append
```

**判据**：`Last frame time` = 100000 ps；`xtc` 帧数 ≈ 10000（10 ps/帧）。

### mdp 关键参数（实际用的值）

| 项 | em | nvt | npt | md |
|---|---|---|---|---|
| integrator | steep | md | md | md |
| dt | – | 0.002 | 0.002 | 0.002 |
| nsteps | 50000 | 50000（100 ps） | 50000（100 ps） | 50,000,000（100 ns） |
| tcoupl | – | V-rescale 300 K | V-rescale 300 K | V-rescale 300 K |
| pcoupl | – | no | C-rescale 1 bar | C-rescale 1 bar |
| 非键 | Verlet/PME，1.0 nm | 同 | 同 | 同 |
| DispCorr | – | EnerPres | EnerPres | EnerPres |
| 输出 | – | – | – | 10 ps/帧，nstenergy=5000 |

---

## 并行与线程（踩过的坑）

- `OMP_NUM_THREADS` 必须是 **≥1 的整数**；空串或 0 会让 mdrun 直接崩。notebook 里会自己纠正成 `min(8, nproc-1)`。
- 显式写 `-ntmpi 1 -ntomp N`，别依赖环境变量。
- GPU 初始化失败（驱动/编译不匹配）时，去掉 `-nb gpu -pme gpu` 退回 CPU 重跑，结果一样，只是慢。

## 断点续跑

```bash
gmx mdrun -deffnm md -cpi md.cpt -append
```

> `-nsteps` 在续跑时是**累加**：cpt 里已跑 5,000,000 步，再给 `-nsteps 25000000`，终点是 30,000,000 而不是 25,000,000。

## 常见失败对照

| 现象 | 原因 / 处理 |
|---|---|
| `gmx: command not found` | 没把 `/root/gromacs_cuda/bin` 加进 PATH |
| `acpype` 报 `sqm` 失败 | 共轭物净电荷估错；先用 AmberTools `antechamber -c bcc` 单跑一次对账 |
| `grompp` 报 `atom name not found` | 共轭物 itp 与 gro 顺序不一致（E4 合并时列顺序错） |
| 水数翻倍 / 原子数异常 | `solvate` 重复追加；用 `topol.top.clean` 快照恢复后重来 |
| `Illegal instruction` | GROMACS 编译未固定 `-DGMX_SIMD=AVX2_256`，换机器就会炸 |
| 续跑后总时长不对 | 见上面 `-nsteps` 累加 |
| NPT 密度 800 多 | 多半是 EM 没收敛或离子没中和，别急着往下跑 |

## 产物清单

```
out_biop_<VAR>/
├── complex.gro  topol.top  check.tpr      # A 段产物（未溶剂化，可直接重跑 M3）
├── boxed.gro  solv.gro  solv_ions.gro     # M3 / M4
├── em.gro  em.edr  em.log                 # M5
├── nvt.gro nvt.cpt  npt.gro npt.cpt       # M6 / M7
└── md.tpr  md.xtc  md.edr  md.cpt  md.log # M8 生产
```
