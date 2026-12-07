#!/usr/bin/env python3
"""check_version.py - verify that every version display matches VERSION (same as set_version.py --check), and that every native
source file is listed in nwsbm.pkg. The Mata library of nwsbm does not use the core Mata library, so there is no core hash."""
import os, sys
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import set_version
rc = set_version.main(['--check'])
# every source file of the native plugin must be in nwsbm.pkg (net install and nwinstall's buildplugin copy exactly these files)
import glob
pkg = open(os.path.join(root, "nwsbm.pkg")).read().split("\n")
listed = set(l.split(None, 1)[1].strip() for l in pkg if l.startswith("f ") and len(l.split(None, 1)) == 2)
for f in sorted(glob.glob(os.path.join(root, "native", "*.c")) + glob.glob(os.path.join(root, "native", "*.h")) + glob.glob(os.path.join(root, "native", "*.inc")) + glob.glob(os.path.join(root, "native", "spi", "*"))):
    rel = os.path.relpath(f, root)
    if rel not in listed:
        print("native source " + rel + " is not in nwsbm.pkg"); rc = 1
sys.exit(rc)
