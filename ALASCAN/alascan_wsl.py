#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""alascan_wsl.py — 界面扫描智能体（移植自 Foldx_bind_rank.ipynb + Rosetta.ipynb）

跑在 WSL 里，用你真实的 FoldX / Rosetta / pyfoldx，不重写物理，只把散在
两个 notebook 里的步骤串成一条可复现、可断点续跑、有判读边界的流水线。

四段，各自可单独跑、可 --reuse：

  --plan      找界面残基，列出将扫描的位置（不做计算，秒级）
  --scan      pyfoldx 饱和扫描：复合物 vs 游离蛋白 → ΔΔG_bind
  --verify    直接调 FoldX BuildModel + Stability（保留 BTN）复算 top 候选
  --rosetta   Rosetta FastRelax + InterfaceAnalyzer → dG_separated
  --report    三证据合并，出 CSV / xlsx / 判定

典型用法：
  python3 alascan_wsl.py --plan
  python3 alascan_wsl.py --scan --positions 259,262,279,280,282
  python3 alascan_wsl.py --verify --top 4
  python3 alascan_wsl.py --rosetta --top 4
  python3 alascan_wsl.py --report
  python3 alascan_wsl.py --all --positions 259,262,282 --top 3

判读边界（写进论文前先读）：
  1. pyfoldx 扫描扫的是**去掉 BTN 的蛋白**（它的 mutate 会丢 HETATM），
     所以 --scan 的 ΔΔG_bind 只能做初筛；要引用数值必须看 --verify（含 BTN）。
  2. FoldX ΔΔG_bind = ΔΔG_complex − ΔΔG_protein 是双突变环近似，
     不含熵、不含显式水，方向可信、绝对值不可信（±1–2 kcal/mol）。
  3. Rosetta 的 dG_separated 与 FoldX 量纲不同，**只比方向，不比大小**。
  4. 两个引擎方向不一致（🔴）时，不要挑一个报，那是需要实验裁决的信号。
  5. 本流程不预测亲和力；要数值走 FEP 或伞形采样。
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

# ---------------------------------------------------------------- 配置

DEFAULTS = {
    "workdir": "/home/hkl/yeats2_work/FoldX+Rosetta",
    "foldx": "/home/hkl/foldx5/foldx",
    "foldx_molecules": "/home/hkl/foldx5/molecules",
    "rosetta": ("/home/hkl/rosetta.source.release-408/main/source/build/src/release/"
                "linux/6.18/64/x86/gcc/13/default/rosetta_scripts.default.linuxgccrelease"),
    "structure": "yeats2_BTN_fixed.pdb",
    "receptor_chain": "A",
    "ligand_chains": "CD",
    "cutoff": 5.0,          # Å，和他们 notebook 一致
    "params": "BTN.params",
    "outdir": "scan_output",
}

AA1 = "ARNDCQEGHILKMFPSTWYV"
THREE2ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def log(msg=""):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def cfgpath(wd: Path) -> Path:
    return wd / "alascan_cfg.json"


def load_cfg(wd: Path) -> dict:
    cfg = dict(DEFAULTS)
    cfg["workdir"] = str(wd)
    p = cfgpath(wd)
    if p.exists():
        cfg.update(json.loads(p.read_text(encoding="utf-8")))
        log(f"读到配置 {p}")
    return cfg


# ---------------------------------------------------------------- 结构工具

def read_pdb_lines(p):
    return [l.rstrip("\n") for l in open(p, encoding="utf-8", errors="replace")
            if l.startswith(("ATOM", "HETATM", "TER", "END"))]


def interface_positions(pdb, rec, lig, cutoff):
    """受体侧界面残基：任一侧链/主链重原子到配体 < cutoff。"""
    ra, la = [], []
    for l in open(pdb, encoding="utf-8", errors="replace"):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        ch = l[21]
        if ch == rec:
            ra.append((int(l[22:26]), float(l[30:38]), float(l[38:46]), float(l[46:54]),
                       l[17:20].strip()))
        elif ch in lig:
            la.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    cut2 = cutoff * cutoff
    hit = {}
    for resi, x, y, z, resn in ra:
        for (lx, ly, lz) in la:
            if (x - lx) ** 2 + (y - ly) ** 2 + (z - lz) ** 2 <= cut2:
                hit[resi] = resn
                break
    return sorted(hit.items())


def ensure_btn(pdb, ref_pdb, out):
    """BuildModel 输出可能丢 BTN；从参考结构把 BTN 原子嫁接回去。"""
    lines = read_pdb_lines(pdb)
    if any(l.startswith("HETATM") and "BTN" in l[17:20] for l in lines):
        shutil.copy(pdb, out)
        return out, True
    btn = [l for l in read_pdb_lines(ref_pdb)
           if l.startswith("HETATM") and "BTN" in l[17:20]]
    if not btn:
        shutil.copy(pdb, out)
        return out, False
    body = [l for l in lines if not l.startswith("END")]
    Path(out).write_text("\n".join(body + btn + ["END"]) + "\n", encoding="utf-8")
    return out, True


# ---------------------------------------------------------------- ① 界面

def do_plan(cfg, args):
    wd = Path(cfg["workdir"])
    pdb = wd / cfg["structure"]
    if not pdb.exists():
        sys.exit(f"[fatal] 找不到 {pdb}")
    res = interface_positions(pdb, cfg["receptor_chain"], set(cfg["ligand_chains"]),
                              cfg["cutoff"])
    if args.positions:
        want = {int(x) for x in args.positions.split(",") if x.strip()}
        res = [(r, n) for r, n in res if r in want]
    log(f"界面残基 {len(res)} 个（链 {cfg['receptor_chain']}，"
        f"配体 {cfg['ligand_chains']}，{cfg['cutoff']} Å）")
    print(f"\n{'位点':<10}{'野生型':<10}")
    for resi, resn in res:
        print(f"A{resi:<9}{resn}")
    out = wd / cfg["outdir"] / "interface_residues.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("chain,resi,wt\n" + "".join(
        f"A,{r},{n}\n" for r, n in res), encoding="utf-8")
    log(f"写到 {out}")
    return res


# ---------------------------------------------------------------- ② pyfoldx 扫描

def do_scan(cfg, args, targets=None):
    wd = Path(cfg["workdir"])
    os.chdir(wd)
    os.environ["FOLDX_BINARY"] = cfg["foldx"]
    try:
        from pyfoldx.structure import Structure
        import pandas as pd
    except Exception as e:
        sys.exit(f"[fatal] pyfoldx 不可用: {e}")

    outdir = wd / cfg["outdir"]
    outdir.mkdir(exist_ok=True)
    if not (wd / "molecules").exists() and os.path.isdir(cfg["foldx_molecules"]):
        shutil.copytree(cfg["foldx_molecules"], wd / "molecules")
        log("已复制 molecules/")

    if targets is None:
        targets = do_plan(cfg, args)
    positions = [r for r, _ in targets]

    log("Repair 复合物结构 …")
    st = Structure("complex", cfg["structure"])
    st.repair()

    # 游离受体
    prot_pdb = outdir / "protein_alone.pdb"
    if not prot_pdb.exists():
        lines = [l for l in read_pdb_lines(wd / cfg["structure"])
                 if l.startswith(("ATOM", "HETATM")) and l[21] == cfg["receptor_chain"]]
        prot_pdb.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
        log(f"游离受体 → {prot_pdb}")
    prot = Structure("protein", str(prot_pdb))

    rows = []
    for pos in positions:
        cfile = outdir / f"complex_A{pos}.csv"
        pfile = outdir / f"prot_A{pos}.csv"
        try:
            if cfile.exists() and pfile.exists() and args.reuse:
                c = pd.read_csv(cfile, index_col=0).iloc[:, 0]
                p = pd.read_csv(pfile, index_col=0).iloc[:, 0]
                log(f"A{pos} 复用")
            else:
                c = st.positionScan([pos], cfg["receptor_chain"]).iloc[:, 0]
                c.to_frame().to_csv(cfile)
                p = prot.positionScan([pos], cfg["receptor_chain"]).iloc[:, 0]
                p.to_frame().to_csv(pfile)
                log(f"A{pos} 扫描完成")
        except Exception as e:
            log(f"A{pos} 失败: {e}")
            continue

        wt = THREE2ONE[st.data[cfg["receptor_chain"]][pos].code]
        for aa in AA1:
            if aa in c.index and aa in p.index and aa != wt:
                rows.append({
                    "mutation": f"{wt}A{pos}{aa}",
                    "ddG_complex": round(float(c[aa]), 3),
                    "ddG_protein": round(float(p[aa]), 3),
                    "ddG_bind": round(float(c[aa]) - float(p[aa]), 3),
                })

    df = pd.DataFrame(rows).sort_values("ddG_bind").reset_index(drop=True)
    df.to_csv(outdir / "ddG_bind_ranking_protein.csv", index=False)
    log(f"扫描 {len(df)} 个突变 → {outdir/'ddG_bind_ranking_protein.csv'}")
    print("\n== ΔΔG_bind 最负的前 15（负 = 亲和力提升）==")
    print(df.head(15).to_string(index=False))
    print("\n⚠️ 本轮扫描**不含 BTN**，只作初筛；数值请以 --verify 为准。")
    return df


# ---------------------------------------------------------------- ③ FoldX 含 BTN 复算

def foldx_stability(foldx, pdb, wd, molecules=None):
    """直接调 FoldX Stability，读 Total energy。保留 HETATM。"""
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    shutil.copy(pdb, wd / "tmp.pdb")
    if molecules and Path(molecules).is_dir():
        shutil.copytree(molecules, wd / "molecules", dirs_exist_ok=True)
    r = subprocess.run([foldx, "--command=Stability", "--pdb=tmp.pdb", "--output-dir=."],
                       cwd=wd, capture_output=True, text=True)
    m = re.search(r"Total\s*[:=]?\s*(-?\d+\.\d+)", r.stdout)
    if not m:
        # 有的版本把 Total 写进 .fxout
        fx = list(wd.glob("*_0.fxout")) + list(wd.glob("*.fxout"))
        for f in fx:
            txt = Path(f).read_text(errors="replace")
            m2 = re.search(r"Total\s+(-?\d+\.\d+)", txt)
            if m2:
                return float(m2.group(1))
        raise RuntimeError(f"Stability 解析失败：{r.stdout[-600:]}")
    return float(m.group(1))


def run_buildmodel(foldx, mutation, pdb_in, wd, molecules=None, nruns=1):
    wd = Path(wd)
    wd.mkdir(parents=True, exist_ok=True)
    shutil.copy(pdb_in, wd / "tmp.pdb")
    if molecules and Path(molecules).is_dir():
        shutil.copytree(molecules, wd / "molecules", dirs_exist_ok=True)
    (wd / "individual_list.txt").write_text(mutation + ";\n", encoding="utf-8")
    r = subprocess.run([foldx, "--command=BuildModel", "--pdb=tmp.pdb",
                        "--mutant-file=individual_list.txt",
                        f"--numberOfRuns={nruns}", "--output-dir=."],
                       cwd=wd, capture_output=True, text=True)
    if r.returncode != 0 or "successfully finished" not in r.stdout:
        raise RuntimeError(f"{mutation} BuildModel 失败：{r.stdout[-800:]}")
    wt = sorted(wd.glob("WT_*.pdb"))
    mut = [p for p in wd.glob("*.pdb")
           if p.name != "tmp.pdb" and not p.name.startswith("WT_")]
    if not wt or not mut:
        raise RuntimeError(f"{mutation} 输出 PDB 不全")
    return wt[0], mut[0]


def do_verify(cfg, args, candidates=None):
    wd = Path(cfg["workdir"])
    os.chdir(wd)
    outdir = wd / cfg["outdir"]
    outdir.mkdir(exist_ok=True)
    mols = wd / "molecules"

    if candidates is None:
        rank_csv = outdir / "ddG_bind_ranking_protein.csv"
        if not rank_csv.exists():
            sys.exit("[fatal] 没有扫描结果，先跑 --scan")
        import csv as _csv
        with open(rank_csv, encoding="utf-8") as fh:
            rows = list(_csv.DictReader(fh))
        # 只保留“提升且不损伤折叠”的候选，交给慢方法复算
        cand = [r for r in rows
                if float(r["ddG_bind"]) < -0.5
                and float(r["ddG_protein"]) < 0.5
                and float(r["ddG_complex"]) < 0.5][:args.top]
        candidates = [r["mutation"] for r in cand]
        log(f"从扫描结果挑出 {len(candidates)} 个候选：{candidates}")

    prot_pdb = outdir / "protein_alone.pdb"
    rows = []
    for mut in candidates:
        try:
            tag = mut.replace(",", "_")
            wt_c, mut_c = run_buildmodel(cfg["foldx"], mut, cfg["structure"],
                                         wd / f"bm_{tag}_cx", mols)
            wt_p, mut_p = run_buildmodel(cfg["foldx"], mut, str(prot_pdb),
                                         wd / f"bm_{tag}_pr", mols)
            # BuildModel 可能丢 BTN，从源结构嫁接
            wt_c_btn, _ = ensure_btn(wt_c, cfg["structure"], wd / f"bm_{tag}_cx" / "wt_btn.pdb")
            mut_c_btn, _ = ensure_btn(mut_c, cfg["structure"], wd / f"bm_{tag}_cx" / "mut_btn.pdb")

            e_wt_c = foldx_stability(cfg["foldx"], wt_c_btn, wd / f"stab_{tag}_wtcx", mols)
            e_mut_c = foldx_stability(cfg["foldx"], mut_c_btn, wd / f"stab_{tag}_mtcx", mols)
            e_wt_p = foldx_stability(cfg["foldx"], wt_p, wd / f"stab_{tag}_wtpr", mols)
            e_mut_p = foldx_stability(cfg["foldx"], mut_p, wd / f"stab_{tag}_mtpr", mols)

            d_cx, d_pr = e_mut_c - e_wt_c, e_mut_p - e_wt_p
            log(f"{mut}: 复合物 {d_cx:+.2f}  蛋白 {d_pr:+.2f}  ΔΔG_bind {d_cx-d_pr:+.2f}")
            rows.append({"mutation": mut, "ddG_complex": round(d_cx, 3),
                         "ddG_protein": round(d_pr, 3),
                         "ddG_bind_withBTN": round(d_cx - d_pr, 3)})
        except Exception as e:
            log(f"{mut} 失败: {e}")

    if rows:
        import pandas as pd
        df = pd.DataFrame(rows).sort_values("ddG_bind_withBTN")
        df.to_csv(outdir / "ddG_withBTN.csv", index=False)
        log(f"→ {outdir/'ddG_withBTN.csv'}")
        print(df.to_string(index=False))
    return rows


# ---------------------------------------------------------------- ④ Rosetta

ROSETTA_XML = """<ROSETTASCRIPTS>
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
__MUT__    <FastRelax name="relax" scorefxn="ref15_cst"/>
    <InterfaceAnalyzerMover name="iface" scorefxn="ref15" pack_input="0" pack_separated="0" interface="{iface}"/>
  </MOVERS>
  <PROTOCOLS>
    <Add mover="add_csts"/>
__A__    <Add mover="relax"/>
    <Add mover="iface"/>
  </PROTOCOLS>
</ROSETTASCRIPTS>
"""


def read_rosetta_score(fn):
    """兼容 SCORE: 前缀与新旧格式。"""
    import pandas as pd
    lines = open(fn, encoding="utf-8", errors="replace").read().splitlines()
    hdr_i = next((i for i, l in enumerate(lines) if "total_score" in l), None)
    if hdr_i is None:
        return None
    header = lines[hdr_i].split()
    if header and header[0] == "SCORE:":
        header = header[1:]
    rows = []
    for l in lines[hdr_i + 1:]:
        if not l.strip():
            continue
        p = l.split()
        if p and p[0] == "SCORE:":
            p = p[1:]
        if len(p) == len(header):
            rows.append(p)
    if not rows:
        return None
    df = pd.DataFrame(rows, columns=header)
    for c in df.columns:
        if c != "description":
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def rosetta_dg(cfg, tag, pos, chain, new3, wt_pdb, outdir, resume=True):
    # 分数文件可能在 scan_output/，也可能在工作目录根下（老流程把 WT 基线放在根下）。
    # WT 是固定基线，优先用根目录那份原始文件，避免用到中途中断留下的半成品。
    root_sc = Path(cfg["workdir"]) / f"score_{tag}.sc"
    sc = outdir / f"score_{tag}.sc"
    if tag == "WT" and root_sc.exists():
        sc = root_sc
    elif not sc.exists() and root_sc.exists():
        sc = root_sc
    if resume and sc.exists():
        log(f"[{tag}] 复用 {sc}")
    else:
        xml = ROSETTA_XML.format(iface=f"{cfg['receptor_chain']}_{cfg['ligand_chains']}")
        if new3:
            mut = (f'    <MutateResidue name="mut" target="{pos}{chain}" '
                   f'new_res="{new3}"/>\n')
            xml = xml.replace("__MUT__", mut).replace("__A__", '    <Add mover="mut"/>\n')
        else:
            xml = xml.replace("__MUT__", "").replace("__A__", "")
        (outdir / f"ddg_{tag}.xml").write_text(xml, encoding="utf-8")
        r = subprocess.run([cfg["rosetta"], "-s", wt_pdb, "-in:file:native", wt_pdb,
                            "-parser:protocol", str(outdir / f"ddg_{tag}.xml"),
                            "-extra_res_fa", cfg["params"], "-ex1", "-ex2",
                            "-out:file:scorefile", str(sc), "-overwrite"],
                           cwd=cfg["workdir"], capture_output=True, text=True)
        if "reported success" not in r.stdout:
            log(f"[{tag}] Rosetta 失败：{r.stdout[-500:]}")
            return None
        log(f"[{tag}] Rosetta 完成")
    df = read_rosetta_score(sc)
    if df is None:
        return None
    col = next((c for c in df.columns if "dG" in c and "separated" in c.lower()), None)
    return None if col is None else float(df[col].iloc[0])


def do_rosetta(cfg, args, candidates=None):
    wd = Path(cfg["workdir"])
    os.chdir(wd)
    outdir = wd / cfg["outdir"]

    if not Path(cfg["rosetta"]).exists():
        sys.exit(f"[fatal] 找不到 Rosetta: {cfg['rosetta']}")
    if not (wd / cfg["params"]).exists():
        sys.exit(f"[fatal] 找不到参数文件 {cfg['params']}")

    # WT 参考模型
    cands = sorted(glob.glob("*_000*.pdb"))
    if cands:
        import pandas as pd
        wt_pdb = cands[0]
        scs = [f for f in glob.glob("*.sc") if "score_" not in os.path.basename(f)]
        if scs:
            df = read_rosetta_score(sorted(scs)[-1])
            if df is not None and "description" in df.columns:
                sub = df[df["description"].astype(str).str.startswith("wt_complex_clean")]
                if len(sub):
                    wt_pdb = str(sub.sort_values("total_score").iloc[0]["description"]) + ".pdb"
        log(f"WT 参考模型：{wt_pdb}")
    else:
        wt_pdb = cfg["structure"]
        log(f"没有 relax 输出，退化用 {wt_pdb}")

    if candidates is None:
        import csv as _csv
        rows = []
        f = outdir / "ddG_withBTN.csv"
        if f.exists():
            with open(f, encoding="utf-8") as fh:
                rows = list(_csv.DictReader(fh))
        if not rows:
            f = outdir / "ddG_bind_ranking_protein.csv"
            if not f.exists():
                sys.exit("[fatal] 没有候选，先跑 --scan 或 --verify")
            with open(f, encoding="utf-8") as fh:
                rows = list(_csv.DictReader(fh))[:args.top]
        candidates = [r["mutation"] for r in rows[:args.top]]

    log(f"Rosetta 候选：{candidates}")
    dg_wt = rosetta_dg(cfg, "WT", None, None, None, wt_pdb, outdir, args.reuse)
    if dg_wt is None:
        sys.exit("[fatal] WT Rosetta 失败，无法算 ΔΔG")
    log(f"WT dG_separated = {dg_wt:.2f}")

    rows = []
    for mut in candidates:
        m = re.match(r"([A-Z])([A-Z])(\d+)([A-Z])$", mut)
        if not m:
            log(f"跳过无法解析的突变名 {mut}")
            continue
        _, chain, pos, new1 = m.groups()
        new3 = next(k for k, v in THREE2ONE.items() if v == new1)
        dg = rosetta_dg(cfg, mut, pos, chain, new3, wt_pdb, outdir, args.reuse)
        if dg is None:
            continue
        rows.append({"mutation": mut, "dG_mut": round(dg, 2),
                     "ddG_Rosetta": round(dg - dg_wt, 2)})
        log(f"{mut}: dG {dg:.2f}  ΔΔG {dg-dg_wt:+.2f}")

    if rows:
        import pandas as pd
        df = pd.DataFrame(rows).sort_values("ddG_Rosetta")
        df.to_csv(outdir / "ddG_rosetta_final.csv", index=False)
        log(f"→ {outdir/'ddG_rosetta_final.csv'}")
    return rows


# ---------------------------------------------------------------- ⑤ 报告

def verdict(r):
    fx, ro = r.get("ddG_FoldX"), r.get("ddG_Rosetta")
    if fx is None or ro is None or (fx != fx) or (ro != ro):
        return "数据不全"
    agree = fx * ro > 0
    if agree and ro < -1:
        return "✅ 强候选（双引擎一致且显著）"
    if agree and ro < -0.5:
        return "🟡 候选（方向一致）"
    if agree:
        return "⚪ 中性/淘汰"
    return "🔴 分歧（需实验裁决）"


def do_report(cfg, args):
    import pandas as pd
    wd = Path(cfg["workdir"])
    outdir = wd / cfg["outdir"]
    files = {
        "scan": outdir / "ddG_bind_ranking_protein.csv",
        "foldx": outdir / "ddG_withBTN.csv",
        "ros": outdir / "ddG_rosetta_final.csv",
    }
    for k, v in files.items():
        log(f"{k}: {'✓' if v.exists() else '✗'} {v.name}")
    if not files["foldx"].exists() and not files["ros"].exists():
        sys.exit("[fatal] 没有可汇总的结果")

    # 以“被慢方法验证过的候选”为基准，而不是 228 行扫描表；
    # 否则汇总会被没验证过的突变淹没。
    merged = None
    if files["foldx"].exists():
        f = pd.read_csv(files["foldx"])[["mutation", "ddG_bind_withBTN"]]
        merged = f.rename(columns={"ddG_bind_withBTN": "ddG_FoldX"})
    if files["ros"].exists():
        r = pd.read_csv(files["ros"])[["mutation", "ddG_Rosetta"]]
        merged = r if merged is None else merged.merge(r, on="mutation", how="outer")
    if merged is None:
        merged = pd.read_csv(files["scan"])[["mutation", "ddG_bind"]].rename(
            columns={"ddG_bind": "ddG_Scan(无BTN)"})
        log("⚠️ 没有任何慢方法结果，汇总只含无 BTN 的初筛值")
    elif files["scan"].exists():
        s = pd.read_csv(files["scan"])[["mutation", "ddG_bind"]]
        s = s.rename(columns={"ddG_bind": "ddG_Scan(无BTN)"})
        merged = merged.merge(s, on="mutation", how="left")

    merged["最终判定"] = merged.apply(verdict, axis=1)
    if "ddG_Rosetta" in merged:
        merged = merged.sort_values("ddG_Rosetta")
    out_csv = outdir / "FINAL_three_evidence.csv"
    if out_csv.exists() and not args.force:
        out_csv = outdir / "FINAL_three_evidence_new.csv"
        log("原 FINAL_three_evidence.csv 已存在，改写 _new 版本；要覆盖加 --force")
    merged.to_csv(out_csv, index=False)
    log(f"→ {out_csv}")

    print("\n" + "=" * 78)
    print("三证据总表（Scan 无BTN / FoldX 含BTN / Rosetta FastRelax）")
    print("=" * 78)
    print(merged.to_string(index=False))

    md = outdir / "REPORT.md"
    md.write_text(
        "# 界面扫描报告\n\n"
        "## 判读边界\n\n"
        "1. `ddG_Scan(无BTN)` 是去掉 BTN 的 pyfoldx 扫描，**只作初筛**。\n"
        "2. `ddG_FoldX` 是 BuildModel + Stability（含 BTN）的双突变环近似，"
        "方向可信、绝对值 ±1–2 kcal/mol。\n"
        "3. `ddG_Rosetta` 与 FoldX 量纲不同，**只比方向**。\n"
        "4. 🔴 分歧不是错误，是需要实验裁决的信号。\n"
        "5. 本流程不预测亲和力。\n\n"
        "## 结果\n\n```\n" + merged.to_string(index=False) + "\n```\n",
        encoding="utf-8")
    log(f"→ {md}")
    return merged


# ---------------------------------------------------------------- 入口

def main():
    ap = argparse.ArgumentParser(description="界面扫描智能体（FoldX + Rosetta）")
    ap.add_argument("--workdir", default=DEFAULTS["workdir"])
    ap.add_argument("--positions", default="", help="只扫这些残基号，逗号分隔")
    ap.add_argument("--top", type=int, default=4, help="交给慢方法复算的候选数")
    ap.add_argument("--reuse", action="store_true")
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--rosetta", action="store_true")
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--force", action="store_true", help="允许覆盖已有汇总文件")
    ap.add_argument("--init-config", action="store_true", help="把默认配置写到工作目录")
    args = ap.parse_args()

    wd = Path(args.workdir).expanduser().resolve()
    if not wd.is_dir():
        sys.exit(f"[fatal] 工作目录不存在: {wd}")

    if args.init_config:
        p = cfgpath(wd)
        p.write_text(json.dumps(DEFAULTS, indent=2, ensure_ascii=False), encoding="utf-8")
        log(f"已写 {p}")
        return 0

    cfg = load_cfg(wd)
    if not (args.plan or args.scan or args.verify or args.rosetta or args.report or args.all):
        ap.print_help()
        return 2

    if args.plan:
        do_plan(cfg, args)
        return 0
    if args.scan:
        do_scan(cfg, args)
    if args.verify or args.all:
        do_verify(cfg, args)
    if args.rosetta or args.all:
        do_rosetta(cfg, args)
    if args.report or args.all:
        do_report(cfg, args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

