# 环境与安装

这份文件回答一个问题：**想把这几个 notebook 跑起来，机器上得装什么、什么版本、怎么装。**

版本号不是抄教程，是在两台实际跑过的机器上查出来的（2026-12-02 实测）。

---

## 0 · 两个环境，别混用

| 环境 | 干什么 | 实测配置 |
|---|---|---|
| **WSL Ubuntu** | ALASCAN 三个 notebook（FoldX + Rosetta），写 notebook、跑短任务 | Ubuntu 24.04.1 LTS / 8 核 / **3 GB RAM** |
| **GPU 服务器**（AutoDL 类） | GROMACS 两个 notebook（M3–M8，100 ns 生产） | Ubuntu / GROMACS 2024.4 CUDA / 大内存 |

> WSL 那 3 GB 内存跑 MM/GBSA、Rosetta relax 会很难受，长时间 MD 更不可能——**生产只在服务器上做**。

---

## 1 · 软件清单（实测版本）

### 计算类

| 软件 | 实测版本 | 装在哪 | 谁需要它 |
|---|---|---|---|
| **GROMACS** | 2024.4（CUDA 版，`skylake-avx512`）<br>2024.4-conda_forge（WSL，mixed precision） | 服务器 `/root/gromacs_cuda/bin`<br>WSL `conda env gmx` | GROMACS 两个 notebook |
| **AmberTools**（antechamber / sqm / parmchk2 / MMPBSA.py） | parmed 4.3.1 | 服务器 `/root/mm/envs/amber` | 配体参数化、MM/GBSA |
| **ACPYPE** | 随 AmberTools 环境 | 同上 | 共轭物 GAFF2 参数化 |
| **Open Babel** | 3.1.1 | WSL `/usr/bin/obabel` | 格式转换（ACPYPE 依赖） |
| **FoldX** | **5** | WSL `~/foldx5/foldx`（同级有 `molecules/`、`rotabase.txt`） | ALASCAN 第 2 步 |
| **Rosetta** | source release **408** | WSL `~/rosetta.source.release-408` | ALASCAN 第 3 步 |
| **pyfoldx** | 已装（无 version 属性） | WSL conda base | ALASCAN 第 1、2 步 |

### Python 环境

| | WSL（base） | 服务器（`/root/autodl-tmp/miniconda3`） |
|---|---|---|
| conda | 26.10.0 | – |
| Python | **3.14.7** | **3.10.14** |
| numpy | 2.5.4 | 1.26.4 |
| pandas | 3.1.1 | 2.3.3 |
| scipy | 1.18.0 | 1.13.1 |
| matplotlib | **未装** | 3.10.9 |
| rdkit | 2026.09.2 | 2026.09.2 |
| MDAnalysis | 未装 | 2.9.0 |
| openpyxl | 未装 | 3.1.5 |
| JupyterLab | 4.6.6 | 4.6.6 |
| nbformat | 5.11.1 | – |

各 notebook 实际 import 的东西：

| notebook | import |
|---|---|
| `ALASCAN/notebooks/FoldX Ligand Parameterizing.ipynb` | numpy、pyfoldx |
| `ALASCAN/notebooks/Foldx_bind_rank.ipynb` | pandas、numpy、pyfoldx |
| `ALASCAN/notebooks/Rosetta.ipynb` | pandas |
| `GROMACS/notebooks/Y262A生物素化多肽_MD参数化_ACPYPE.ipynb` | numpy、rdkit |
| `GROMACS/notebooks/M3-M8_MD体系搭建接续_通用.ipynb` | 只用标准库（全部走 `subprocess` 调 gmx） |

---

## 2 · 安装：WSL（跑 ALASCAN）

```bash
# 1) Python 侧
~/miniconda3/bin/pip install numpy pandas matplotlib openpyxl
~/miniconda3/bin/pip install pyfoldx

# 2) Open Babel
sudo apt install -y openbabel

# 3) FoldX 5（需自己在官网申请 license，仓库不提供）
#    下载 foldx_202xxxxx.tar.gz → 解压到 ~/foldx5
ls ~/foldx5/foldx ~/foldx5/molecules ~/foldx5/rotabase.txt

# 4) Rosetta（release-408；要么下预编译版，要么自己编译）
#    装好后把路径填进 Rosetta.ipynb 的 ROSETTA_BIN
```

`pyfoldx` 靠环境变量找 FoldX：

```bash
export FOLDX_BINARY=~/foldx5/foldx
```

> 现有 `~/.bashrc` 里那行 `FOLDX_BINARY=/home/hk1/foldx_20270131/foldx` 把 `hkl` 打成了 `hk1`，是坏的路径。notebook 内部会自己覆盖，但在别处直接用 pyfoldx 会失败——建议改掉。

---

## 3 · 安装：GPU 服务器（跑 GROMACS）

```bash
# 1) 一站式环境：GROMACS + AmberTools + ACPYPE
mamba create -n md -c conda-forge \
    gromacs=2024.4 ambertools acpype openbabel python=3.10 -y
mamba activate md

# 2) 分析要用到的 Python 包
mamba install -c conda-forge rdkit MDAnalysis openpyxl matplotlib scipy pandas -y

# 3) 校验
gmx --version | head -3          # 应有 GROMACS version: 2024.4
acpype -h | head -3
antechamber -h 2>&1 | head -2
```

**想要 CUDA 加速**：conda-forge 的 `gromacs` 是 CPU 版，GPU 版得自己编译（`-DGMX_GPU=CUDA -DGMX_SIMD=AVX2_256`），或者用发行版/官方提供的 CUDA 包。编译时**必须固定 `-DGMX_SIMD`**，否则换台机器就 `Illegal instruction`。

---

## 4 · 一条命令自查

复制到任意一台机器上跑，缺什么一眼能看出来：

```bash
echo "== 二进制 =="
for c in gmx acpype antechamber parmchk2 obabel foldx; do
  printf "%-12s " "$c"; command -v "$c" || echo "（缺失）"
done
[ -x ~/foldx5/foldx ] && echo "foldx(path)  ~/foldx5/foldx"
[ -d ~/rosetta.source.release-408 ] && echo "rosetta      ~/rosetta.source.release-408"

echo "== Python =="
python - <<'PY'
import importlib, sys
print("python", sys.version.split()[0])
for m in ["numpy","pandas","scipy","matplotlib","rdkit","MDAnalysis","openpyxl","pyfoldx","jupyterlab"]:
    try:
        mod = importlib.import_module(m)
        print(f"  {m:12s} {getattr(mod,'__version__','?')}")
    except Exception:
        print(f"  {m:12s} 缺失")
PY

echo "== 版本 =="
gmx --version 2>/dev/null | grep -m1 "GROMACS version"
foldx --version 2>/dev/null | sed -n '3p'
```

---

## 5 · 已知差异与坑

| 现象 | 说明 |
|---|---|
| WSL 只有 3 GB 内存 | ALASCAN 够用；GROMACS 生产必须上服务器 |
| WSL base 没装 matplotlib / openpyxl / MDAnalysis | 现在三个 notebook 用不到；**要做数据分析出图就补上** |
| 服务器 `obabel` 不在 PATH | ACPYPE 某些步骤会调它，缺了就在服务器上手动装一份 |
| Python 3.14（WSL）vs 3.10（服务器） | 同一条 notebook 代码两边都能跑，但 `pyfoldx` 只在 WSL 装过；服务器上跑 ALASCAN 需要另装 |
| GROMACS 编译 | 不固定 `-DGMX_SIMD=AVX2_256` → 换机器 `Illegal instruction` |
| 续跑 | `-nsteps` 是累加，不是绝对值（见 `GROMACS/notebooks/RUN.md`） |

---

## 6 · 许可证（必须知道）

| 软件 | 许可 | 影响 |
|---|---|---|
| GROMACS | LGPL-2.1 | 可分发，需保留许可证与源码获取方式 |
| AmberTools / ACPYPE / OpenBabel | GPL | **不可**并入闭源产品；让用户自己装 |
| FoldX | 学术免费，需申请 | **不打包、不转发**二进制 |
| Rosetta | 学术免费，需申请 | 同上 |

本仓库**不含任何二进制**，只记录版本与安装方法。
