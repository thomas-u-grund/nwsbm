#!/usr/bin/env python3
"""Command-assembly test of the nwsbm dialogs: runs the PROGRAM command of a dialog in the real dialog engine (Stata -e, batch) after setting
controls, replaces the command by a stub that prints the string, and compares it with the expected command. The engine silently aborts a program
whose `if` condition it cannot evaluate; this test sees that. Usage:  python3 tools/dlg_assembly_test.py --nwcore <core dir> [--stata <StataBE>] [--work <dir>]
"""

import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
STATA = "/Applications/Stata 17.0/StataBE.app/Contents/MacOS/StataBE"

# dialog -> [(case id, setup statements, expected command)]; the expected text is compared after collapsing blanks
CASES = {
    "nwsbm": [
        ("default", ['call main.cb_net.setvalue "w1"'], "nwsbm w1,"),
        ("node covariates", ['call main.cb_net.setvalue "w1"', 'call main.ed_nc.setvalue "age income"', 'call main.ed_nc2.setvalue "z"', 'call main.cx_noc.seton'],
         "nwsbm w1, nodecovariates(age income) nodecovariates2(z) noconstant"),
        ("multipartite", ['call main.cb_net.setvalue "w1"', 'call main.ed_more.setvalue "w2 w3"', 'call main.ed_grp.setvalue "a/b a/c a"', 'call main.ed_maxb.setvalue "3"'],
         "nwsbm w1 w2 w3, maxblocks(3) groups(a/b a/c a)"),
    ],
    "nwsbmplot": [
        ("default", [], "nwsbmplot,"),
        ("graph options", ['call main.cb_type.setvalue "expected"', 'call main.ed_name.setvalue "g1"', 'call main.fi_save.setvalue "g1"', 'call main.fi_exp.setvalue "g1.png"'],
         "nwsbmplot, type(expected) name(g1) saving(g1) export(g1.png)"),
    ],
}


def build(dlgname, setup, outdir):
    s = open(os.path.join(ROOT, dlgname + ".dlg"), encoding="utf-8").read()
    i = s.index("PROGRAM command\nBEGIN\n")
    j = s.index("\nEND", i)
    body = s[i + len("PROGRAM command\nBEGIN\n"):j].rstrip("\n")
    body = re.sub(r"(?m)^(\s*)stata\s*$", r"\1stata hidden immediate", body)
    assert "stata hidden immediate" in body, dlgname + ": PROGRAM command has no stata statement"
    run = "PROGRAM zzrun\nBEGIN\n" + "".join("\t%s\n" % x for x in setup) + '\tput "nwdlgcap "\n' + body + "\nEND\n\n"
    if "SCRIPT POSTINIT\nBEGIN\n" in s:
        s = s.replace("SCRIPT POSTINIT\nBEGIN\n", "SCRIPT POSTINIT\nBEGIN\n\tprogram zzrun\n", 1)
    else:
        k = s.index("\nDIALOG ") + 1
        s = s[:k] + "SCRIPT POSTINIT\nBEGIN\n\tprogram zzrun\nEND\n\n" + s[k:]
    s = s.replace("PROGRAM command\nBEGIN", "PROGRAM command_orig\nBEGIN", 1)
    os.makedirs(outdir, exist_ok=True)
    open(os.path.join(outdir, dlgname + ".dlg"), "w", encoding="utf-8").write(s + "\n" + run)


def main(argv):
    nwcore = None
    work = None
    stata = STATA
    i = 0
    while i < len(argv):
        if argv[i] == "--nwcore":
            nwcore = argv[i + 1]; i += 1
        elif argv[i] == "--work":
            work = argv[i + 1]; i += 1
        elif argv[i] == "--stata":
            stata = argv[i + 1]; i += 1
        i += 1
    if not nwcore:
        print("usage: cmd_assembly_test.py --nwcore <core dir> [--work <dir>] [--stata <StataBE>]")
        return 2
    work = work or tempfile.mkdtemp(prefix="dlg_cmdasm_")
    os.makedirs(os.path.join(work, "plus"), exist_ok=True)
    os.makedirs(os.path.join(work, "stub"), exist_ok=True)
    open(os.path.join(work, "stub", "nwdlgcap.ado"), "w").write('program nwdlgcap\n\tdi "CAP|$CASE|`0\'"\nend\n')
    pkg_lib = os.path.join(ROOT, "lib")
    bad = 0
    todo = [d for d in CASES if os.path.exists(os.path.join(ROOT, d + ".dlg"))]
    do = ["capture program drop nwinstall", "clear all", "set linesize 250", 'sysdir set PLUS "%s/plus"' % work,
          'adopath ++ "%s"' % nwcore, 'adopath ++ "%s/lib"' % nwcore, 'adopath ++ "%s"' % ROOT, 'adopath ++ "%s"' % pkg_lib,
          'adopath ++ "%s/stub"' % work, "nwclear",
          "nwrandom 8, prob(.3) name(w1)", "nwrandom 8, prob(.3) name(w2)", "nwrandom 8, prob(.3) name(w3)"]
    # a minimal fit is not needed: the stub replaces the command
    ids = []
    for d in todo:
        for k, (cid, setup, exp) in enumerate(CASES[d]):
            dd = os.path.join(work, "t_%s_%d" % (d, k))
            build(d, setup, dd)
            ids.append((d, cid, exp))
            do += ['global CASE "%s|%s"' % (d, cid), 'adopath ++ "%s"' % dd, "discard", "capture noisily db %s" % d]
    open(os.path.join(work, "run.do"), "w").write("\n".join(do) + "\n")
    subprocess.run(["perl", "-e", "alarm 600; exec @ARGV", stata, "-e", "do", "run.do"], cwd=work,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    log = open(os.path.join(work, "run.log"), encoding="utf-8", errors="replace").read() if os.path.exists(os.path.join(work, "run.log")) else ""
    got = {}
    for m in re.finditer(r"^CAP\|([^|]*)\|([^|]*)\|(.*)$", log, re.M):
        got[(m.group(1), m.group(2))] = " ".join(m.group(3).split())
    for d, cid, exp in ids:
        g = got.get((d, cid))
        if g is None:
            print("FAIL %-18s %-20s no command was built (the engine aborted silently?)" % (d, cid)); bad += 1
        elif g != exp:
            print("FAIL %-18s %-20s got %r, expected %r" % (d, cid, g, exp)); bad += 1
        else:
            print("ok   %-18s %-20s %s" % (d, cid, g))
    print("%d case(s), %d failed" % (len(ids), bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
