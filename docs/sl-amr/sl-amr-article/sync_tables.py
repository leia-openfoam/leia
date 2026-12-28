#!/usr/bin/env python3
"""Refresh the generated tables inside ms.tex (the pre-print is one file).

    python3 sync_tables.py            replace every block
                                          % BEGIN GENERATED TABLE <name> (data/tables/<name>.tex)
                                          ...
                                          % END GENERATED TABLE <name>
                                      by the present content of data/tables/<name>.tex
    python3 sync_tables.py --check    report the blocks that differ from their file; exit 1 if any

The table files are written by workflow/scripts/make_sl_amr_tables.py from the study data, so a
number in ms.tex has a committed source. Run from this folder or give the path of ms.tex.
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
check = "--check" in sys.argv
args = [a for a in sys.argv[1:] if a != "--check"]
ms = args[0] if args else os.path.join(HERE, "ms.tex")
base = os.path.dirname(os.path.abspath(ms))
text = open(ms).read()
pat = re.compile(r"(% BEGIN GENERATED TABLE (\S+) \((\S+)\)\n)(.*?)(\n% END GENERATED TABLE \2)", re.S)
changed, missing = [], []


def repl(m):
    path = os.path.join(base, m.group(3))
    if not os.path.isfile(path):
        missing.append(m.group(3))
        return m.group(0)
    body = open(path).read().rstrip("\n")
    if body != m.group(4):
        changed.append(m.group(2))
    return m.group(1) + body + m.group(5)


new = pat.sub(repl, text)
n = len(pat.findall(text))
if text.count("% BEGIN GENERATED TABLE ") != n:   # e.g. BEGIN directly followed by END, without a line between them
    sys.exit("sync_tables: %d BEGIN lines but %d complete blocks" % (text.count("% BEGIN GENERATED TABLE "), n))
if check:
    print("sync_tables: %d blocks, %d differ from their file%s%s" % (
        n, len(changed), (": " + " ".join(changed)) if changed else "",
        ("; missing files: " + " ".join(missing)) if missing else ""))
    sys.exit(1 if changed or missing else 0)
if new != text:
    open(ms, "w").write(new)
print("sync_tables: %d blocks, %d refreshed%s" % (n, len(changed), ("; missing files: " + " ".join(missing)) if missing else ""))
