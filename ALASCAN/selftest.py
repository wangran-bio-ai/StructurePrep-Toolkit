#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""alascan_agent 的自检：不依赖 FoldX/Rosetta，用假结果验证汇总与判读链路。

跑法:
  python selftest.py
"""
import csv
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.join(HERE, "alascan_agent.py")

PDB = """\
ATOM      1  N   TRP A 282      10.000  10.000  10.000  1.00 20.00           N
ATOM      2  CA  TRP A 282      11.400  10.000  10.000  1.00 20.00           C
ATOM      3  CB  TRP A 282      12.000  11.400  10.000  1.00 20.00           C
ATOM      4  CG  TRP A 282      13.400  11.400  10.000  1.00 20.00           C
ATOM      5  N   TYR A 262       8.000  10.000  10.000  1.00 20.00           N
ATOM      6  CA  TYR A 262       9.400  10.000  10.000  1.00 20.00           C
ATOM      7  CB  TYR A 262      10.000  11.400  10.000  1.00 20.00           C
ATOM      8  OH  TYR A 262      11.400  11.400  10.000  1.00 20.00           O
ATOM      9  N   LYS C  12      14.000  10.000  10.000  1.00 20.00           N
ATOM     10  CA  LYS C  12      15.400  10.000  10.000  1.00 20.00           C
ATOM     11  CB  LYS C  12      16.000  11.400  10.000  1.00 20.00           C
HETATM   12  C1  BTN D   1      10.500  10.500  10.000  1.00 20.00           C
END
"""

FXOUT = """\
# FoldX Interaction output
Pdb\tInteraction Energy\tBackbone Hbond\tSidechain Hbond
{name}\t{ie}\t-2.0\t-3.0
"""

SCORE = """\
SCORE: total_score dG_bind description
SCORE: -100.0 {dg} {name}
"""


def touch(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)


def main():
    tmp = os.path.join(HERE, ".selftest_tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp, exist_ok=True)
    try:
        pdb = os.path.join(tmp, "complex.pdb")
        touch(pdb, PDB)

        # 1) --plan 必须认出 W282 / Y262 为界面残基
        r = subprocess.run([sys.executable, AGENT, "--pdb", pdb, "--receptor", "A",
                            "--ligand", "C,D", "--plan"],
                           capture_output=True, text=True, encoding="utf-8", errors="replace", cwd=tmp)
        assert r.returncode == 0, r.stdout + r.stderr
        out = r.stdout
        assert "AW282A" in out, "没认出 W282 是界面残基\n" + out
        assert "AY262A" in out, "没认出 Y262 是界面残基\n" + out
        print("[ok] --plan 识别界面残基")

        # 2) 造假的能量结果，模拟 FoldX/Rosetta 已跑完
        outdir = os.path.join(tmp, "ALASCAN", "complex")
        en = os.path.join(outdir, "energy")
        mut = os.path.join(outdir, "mutants")
        os.makedirs(en, exist_ok=True)
        os.makedirs(mut, exist_ok=True)
        shutil.copy2(pdb, os.path.join(mut, "complex.pdb"))

        touch(os.path.join(en, "Interaction_WT_complex.pdb.fxout"), FXOUT.format(name="WT", ie="-40.0"))
        touch(os.path.join(en, "Interaction_AW282A_1.fxout"), FXOUT.format(name="AW282A_1", ie="-28.0"))
        touch(os.path.join(en, "Interaction_AY262A_1.fxout"), FXOUT.format(name="AY262A_1", ie="-39.0"))
        touch(os.path.join(en, "wt.sc"), SCORE.format(dg="-9.00", name="wt"))
        touch(os.path.join(en, "AW282A.sc"), SCORE.format(dg="-5.50", name="AW282A"))
        touch(os.path.join(en, "AY262A.sc"), SCORE.format(dg="-8.80", name="AY262A"))

        expc = os.path.join(tmp, "exp.csv")
        touch(expc, "mutant,ddg_exp\nAW282A,3.5\nAY262A,0.6\n")

        # 3) --reuse 汇总
        r = subprocess.run([sys.executable, AGENT, "--pdb", pdb, "--receptor", "A",
                            "--ligand", "C,D", "--reuse", "--exp", expc,
                            "--cfg", os.path.join(tmp, "none.json")],
                           capture_output=True, text=True, encoding="utf-8", errors="replace", cwd=tmp)
        assert r.returncode == 0, r.stdout + r.stderr

        csvp = os.path.join(outdir, "summary.csv")
        assert os.path.exists(csvp), "没写出 summary.csv"
        rows = {row["label"]: row for row in csv.DictReader(open(csvp, encoding="utf-8-sig"))}

        assert set(rows) == {"AW282A", "AY262A"}, f"行数不对: {list(rows)}"
        w = rows["AW282A"]
        assert abs(float(w["ddg_foldx"]) - 12.0) < 1e-6, w["ddg_foldx"]
        assert abs(float(w["ddg_rosetta"]) - 3.5) < 1e-6, w["ddg_rosetta"]
        assert w["call"] == "热点", f"W282A 应为热点，得到 {w['call']}"
        assert rows["AY262A"]["call"] == "中性", rows["AY262A"]["call"]
        print("[ok] ΔΔG 计算 + 三档分类")

        md = open(os.path.join(outdir, "README.md"), encoding="utf-8").read()
        assert "与实验对照" in md, "报告里没有与实验的对照段"
        assert "判读边界" in md, "报告里没有判读边界"
        print("[ok] 报告含判读边界与实验对照")

        print("\n全部通过。样例输出：", outdir)
        return 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())


