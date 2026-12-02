# ALASCAN 运行手册：丙氨酸扫描（FoldX + Rosetta）

目标：把界面残基逐个突变成 **ALA**，判断哪个位点真正在"扛"结合——换掉它，ΔΔG_bind 掉得最多的就是热点。

和饱和扫描的区别：**每个位点只算一个突变（→ALA）**，位点数 = 计算量，12 个位点就是 12 组，不是 19×12。

| 段 | 对应 notebook | 产出 |
|---|---|---|
| 配体参数化 | [`FoldX Ligand Parameterizing.ipynb`](FoldX%20Ligand%20Parameterizing.ipynb) | `BTN.params` |
| FoldX 复算 | [`Foldx_bind_rank.ipynb`](Foldx_bind_rank.ipynb) | `scan_output/ddG_withBTN.csv` |
| Rosetta 复核 | [`Rosetta.ipynb`](Rosetta.ipynb) | `scan_output/ddG_rosetta_final.csv` |

---

## 0 · 前置

| 工具 | 本机路径 | 用途 |
|---|---|---|
| FoldX 5 | `~/foldx5/foldx`（同级有 `molecules/`、`rotabase.txt`） | `BuildModel` / `Stability` |
| Rosetta | `.../rosetta_scripts.default.linuxgccrelease` | `FastRelax` + `InterfaceAnalyzer` |
| pyfoldx | base 环境（`~/miniconda3/bin/python`） | 读结构、接口能量、初筛 |
| BTN 参数 | 工作目录下 `BTN.params` | 没它 FoldX/Rosetta 都不认生物素 |

```bash
cd ~/yeats2_work/FoldX+Rosetta
export PATH=$PATH:~/foldx5
```

**结构约定**：`yeats2_BTN_fixed.pdb` —— 链 **A** = YEATS2（晶体编号，如 204–329），链 **C** = 肽，链 **D** = BTN。

---

## 1 · 给 BTN 做 FoldX 参数（只需一次）

跑 [`FoldX Ligand Parameterizing.ipynb`](FoldX%20Ligand%20Parameterizing.ipynb)，产出 `BTN.params`。

**判据**：`BTN.params` 里 ATOM 行的原子名，与复合物里 BTN 的 HETATM 原子名一一对上（缺一个后面 Stability 就会算错）。

---

## 2 · 找界面残基（不做计算，秒级）

判据：受体（链 A）任一重原子到配体（链 C+D）的距离 < **5.0 Å**。

```python
# 直接读 PDB，不依赖任何工具
def interface_positions(pdb, rec="A", lig="CD", cutoff=5.0):
    ra, la = [], []
    for l in open(pdb):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        ch = l[21]
        xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if ch == rec:
            ra.append((int(l[22:26]), xyz))
        elif ch in lig:
            la.append(xyz)
    cut2 = cutoff ** 2
    hit = {}
    for resi, (x, y, z) in ra:
        for (lx, ly, lz) in la:
            if (x-lx)**2 + (y-ly)**2 + (z-lz)**2 <= cut2:
                hit[resi] = True
                break
    return sorted(hit)
```

本机实测（`yeats2_BTN_fixed.pdb`，5 Å）得到 12 个位点：

```
A228 A230 A259 A261 A262 A279 A280 A281 A282 A283 A284 A285
```

---

## 3 · 生成丙氨酸突变列表

FoldX 的突变写法是 **`<野生型><链><残基号><新残基>`**，一个突变占一行、以 `;` 结尾：

```text
KA282A;
```

注意是 `KA282A` 不是 `K282A`——**链号不能省**，省了 FoldX 会报 `Could not find residue`。

生成列表（跳过本身就是 ALA 的位点）：

```python
THREE2ONE = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
             "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
             "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}

def make_ala_list(pdb, positions, chain="A"):
    wt = {}
    for l in open(pdb):
        if l.startswith("ATOM") and l[21] == chain:
            wt[int(l[22:26])] = l[17:20].strip()
    out = []
    for p in positions:
        w3 = wt.get(p)
        if w3 is None or w3 == "ALA":
            continue
        out.append("%s%s%dA" % (THREE2ONE[w3], chain, p))
    return out
```

**判据**：打印出来的列表长度 ≈ 位点数（本身是 ALA 的位点会被跳过），每个字符串形如 `KA282A`。

---

## 4 · FoldX 复算（BuildModel + Stability，含 BTN）

关键点：**`BuildModel` 会把 HETATM 丢掉**，BTN 从复合物里消失，所以复合物那侧要把 BTN 从源结构注回去；游离蛋白那侧本来就不该有 BTN。

```bash
# 复合物（_cx）：把 BTN 注回后再算
mkdir -p bm_KA282A_cx && cp yeats2_BTN_fixed.pdb bm_KA282A_cx/tmp.pdb && cp -r molecules bm_KA282A_cx/
echo 'KA282A;' > bm_KA282A_cx/individual_list.txt
(cd bm_KA282A_cx && ~/foldx5/foldx --command=BuildModel --pdb=tmp.pdb \
    --mutant-file=individual_list.txt --numberOfRuns=1 --output-dir=.)

# 游离 YEATS2（_pr）：只有 A 链，不注 BTN
(cd bm_KA282A_pr && ~/foldx5/foldx --command=BuildModel --pdb=tmp.pdb \
    --mutant-file=individual_list.txt --numberOfRuns=1 --output-dir=.)

# 四个结构各跑一次 Stability，取 Total energy
~/foldx5/foldx --command=Stability --pdb=tmp.pdb --output-dir=.
```

ΔΔG 的算法（双突变环近似）：

```
ΔΔG_bind = (E_mut,复合物 − E_wt,复合物) − (E_mut,游离 − E_wt,游离)
```

**判据**：
- 每个 `bm_*_cx` 里同时有 `WT_*.pdb` 和突变体 `*.pdb`；
- 复合物侧的 `tmp.pdb` 含 BTN（`grep -c 'HETATM.*BTN'` 与源文件一致）；
- `Stability` 能解析出 `Total`，否则看 `.fxout`。

---

## 5 · Rosetta 复核（独立第二意见）

```bash
# 1) 从 relax 结果里挑总能量最低的模型当 WT 基准
#    （notebook 里 pick_best_model 干这件事，产物 wt_ref.pdb）
# 2) 每个位点生成一份 XML：MutateResidue → FastRelax → InterfaceAnalyzer
./rosetta_scripts.default.linuxgccrelease \
    -s wt_ref.pdb -in:file:native wt_ref.pdb \
    -parser:protocol ddg_KA282A.xml \
    -extra_res_fa BTN.params -ex1 -ex2 \
    -out:file:scorefile score_KA282A.sc -overwrite
```

XML 的骨架（notebook 里由 `build_mutant_xml` 生成）：

```xml
<ROSETTASCRIPTS>
  <SCOREFXNS>
    <ScoreFunction name="ref15" weights="ref2015"/>
    <ScoreFunction name="ref15_cst" weights="ref2015">
      <Reweight scoretype="coordinate_constraint" weight="1.0"/>
    </ScoreFunction>
  </SCOREFXNS>
  <MOVERS>
    <AddConstraints name="add_csts">
      <CoordinateConstraintGenerator name="cst" sd="0.5" native="yes"/>
    </AddConstraints>
    <MutateResidue name="mut" target="282A" new_res="ALA"/>
    <FastRelax name="relax" scorefxn="ref15_cst"/>
    <InterfaceAnalyzerMover name="iface" scorefxn="ref15" pack_input="0" pack_separated="0" interface="A_CD"/>
  </MOVERS>
  <PROTOCOLS>
    <Add mover="add_csts"/>
    <Add mover="mut"/>
    <Add mover="relax"/>
    <Add mover="iface"/>
  </PROTOCOLS>
</ROSETTASCRIPTS>
```

ΔΔG 的算法：

```
ΔΔG_Rosetta = dG_separated(突变体) − dG_separated(WT)
```

**判据**：`score_<tag>.sc` 里能读到 `dG_separated` 列；`-extra_res_fa BTN.params` 漏了会直接报 `Cannot find residue type BTN`。

---

## 6 · 合并与判定

| 条件 | 结论 |
|---|---|
| 两引擎同向且 Rosetta ΔΔG < −1.0 | ✅ 强候选（该位点确实是热点） |
| 两引擎同向且 Rosetta ΔΔG < −0.5 | 🟡 候选 |
| 两引擎同向但接近 0 | ⚪ 中性/淘汰 |
| 两引擎**方向相反** | 🔴 分歧——不要挑一个报，这是要实验裁决的信号 |

> 丙氨酸扫描的常规解读：ΔΔG_bind **越正**说明该残基越重要（换成 ALA 后结合变差）。
> 负值不要直接说成"增强亲和力"，多半是 ALA 消除了空间冲突或者换来了新的疏水接触。

---

## 7 · 判读边界

1. **FoldX 的 ΔΔG_bind 是双突变环近似**：方向可信，绝对值 ±1–2 kcal/mol，不含熵、不含显式水。
2. **Rosetta 的 `dG_separated` 与 FoldX 量纲不同**：只比方向，不比大小。
3. **pyfoldx 的饱和扫描不能当最终数值**：它的 `mutate` 丢 HETATM，只配做初筛。
4. **两引擎不一致不是 bug**，是需要实验（ITC / 突变体结合实验）裁决的地方。
5. 本流程**不预测亲和力**；要数值走 FEP 或伞形采样。

---

## 8 · 排错

| 现象 | 原因 / 处理 |
|---|---|
| `Could not find residue 282A` | 突变串漏了链号，应为 `KA282A` |
| `BuildModel` 成功但复合物里没有 BTN | 正常，需要 `inject_btn` 从源结构把 HETATM 注回 |
| `Stability` 报 `Total` 解析失败 | 看同目录 `*.fxout`，有的版本把 Total 写文件不写 stdout |
| Rosetta 报 `Cannot find residue type BTN` | 少 `-extra_res_fa BTN.params` |
| Rosetta `dG_separated` 列找不到 | 分数文件表头解析错位，检查 `SCORE:` 前缀处理 |
| 结果里出现正的 ΔΔG_bind 还被标成"提升" | 排序符号搞反：**ΔΔG_bind 越正 = 该位点越重要** |

---

## 9 · 产物与入库

```
scan_output/                 # 汇总表（被 .gitignore 排除，不入库）
ddG_withBTN.csv              # FoldX 含 BTN 的 ΔΔG_bind
ddG_rosetta_final.csv        # Rosetta 的 ΔΔG
bm_<mut>_cx/ bm_<mut>_pr/    # BuildModel 输出（排除）
stab_<mut>_*/                # Stability 输出（排除）
ddg_<tag>.xml  score_<tag>.sc# Rosetta 中间件（排除）
```

未发表数据（结构、逐突变结果）**默认不入库**，见仓库根目录 `.gitignore`。
