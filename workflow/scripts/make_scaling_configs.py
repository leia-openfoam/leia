#!/usr/bin/env python3
"""Configs of the scaling study under HPCToolkit (STATUS.md 11.49 item 154): short windows of the one method.

    make_scaling_configs.py      (writes config/slAmr/sc*.yaml from the fi* configs of item 148)
Only the name, the ranks, the end time and the write interval change."""
import re
def write(name, src, np, end):
    s = open(f"config/slAmr/{src}.yaml").read(); s = s[s.index("study_name:"):]
    for a, b in ((r"^study_name: .*$", f"study_name: {name}"), (r"^np: .*$", f"np: {np}"), (r"^  END_TIME: .*$", f"  END_TIME: ['{end}']"), (r"^  WRITE_INTERVAL: .*$", f"  WRITE_INTERVAL: ['{end}']")):
        s, n = re.subn(a, b, s, flags=re.M)
        if n == 0 and "INTERVAL" in a or n == 0 and "END" in a: s, n = re.subn(r"^axes_override:\s*$", "axes_override:\n" + b, s, flags=re.M)
        assert n == 1, (name, a)
    open(f"config/slAmr/{name}.yaml", "w").write(f"# SCALING (STATUS.md 11.49 item 154): a short window of {src} on {np} rank(s), run by workflow/hpctoolkit/run_container.sh. Read-out and predictions: item 154.\n" + s)
for p in (1, 2, 4, 8, 16, 24, 48): write(f"scOscN80Np{p}", "fiOsc10AmrN80", p, 0.00125)     # strong, about 41 steps
for p in (1, 16): write(f"scOscN80Np{p}Hw", "fiOsc10AmrN80", p, 0.00125)                      # hardware counters
write("scOscN80Np8Spread", "fiOsc10AmrN80", 8, 0.00125)                                       # 8 ranks over three L3 caches
write("scOscN60Np5", "fiOsc10AmrN60", 5, 0.0019)                                              # weak, about 13800 cells for each rank
write("scOscN80Np9", "fiOsc10AmrN80", 9, 0.00125)
write("scOscN104Np17", "omOsc10AmrN104", 17, 0.00084)
for p in (4, 8, 16, 24): write(f"scBubN64Np{p}", "fiBubbleAN64", p, 0.105)                    # strong, about 20 steps
