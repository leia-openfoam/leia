#!/usr/bin/env python3
"""The translating droplet of item 88: the six walls of the box become left (inflow), right (outflow) and four slip
patches, with the boundary conditions of cases/translatingDroplet3D. Usage: translating_patches.py <case>"""
import re, sys, os
c = sys.argv[1]
p = os.path.join(c, "system/blockMeshDict")
s = open(p).read()
i = s.index("boundary\n"); j = s.index("mergePatchPairs")
faces = dict(left="0 4 7 3", right="2 6 5 1", front="1 5 4 0", back="3 7 6 2", bottom="0 3 2 1", top="4 5 6 7")
b = "boundary\n(\n" + "".join("    %s { type %s; faces ( (%s) ); }\n" % (k, "patch" if k in ("left", "right") else "wall", v)
                              for k, v in faces.items()) + ");\n\n"
open(p, "w").write(s[:i] + b + s[j:])
bc = {
    "U": ("type fixedValue; value uniform (0.05 0 0);", "type zeroGradient;", "type slip;"),
    "p_rgh": ("type zeroGradient;", "type fixedValue; value uniform 0;", "type zeroGradient;"),
    "psi": ("type zeroGradient;",)*3,
    "alpha.water": ("type fixedValue; value uniform 0;", "type zeroGradient;", "type zeroGradient;"),
}
for f, (l, r, w) in bc.items():
    p = os.path.join(c, "0.org", f)
    s = open(p).read()
    s = s[:s.index("boundaryField")] + "boundaryField\n{\n    left { %s }\n    right { %s }\n    \"(front|back|bottom|top)\" { %s }\n}\n" % (l, r, w)
    if f == "U":
        s = re.sub(r"internalField\s+uniform\s+\([^)]*\);", "internalField uniform (0.05 0 0);", s)
    open(p, "w").write(s)
