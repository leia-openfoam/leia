#!/usr/bin/env python3
"""The text of chats as evidence for the reviewers: chat_text.py <folder with the .jsonl transcripts> <private folder>

Writes one text file for each session, with the messages of the user and the assistant (no tool calls, no tool
results) under headers such as '## USER 2026-07-29T19:13', the form that KB_CHATS expects. The output is private:
write it outside every repository, and delete it after the round.
"""
import glob
import json
import os
import sys

src, dst = sys.argv[1:3]
os.makedirs(dst, mode=0o700, exist_ok=True)
for p in sorted(glob.glob(os.path.join(src, "*.jsonl"))):
    if os.path.basename(p).startswith("agent-"):
        continue
    out = []
    with open(p, encoding="utf-8", errors="replace") as f:
        for line in f:
            if '"type":"user"' not in line[:4000] and '"type":"assistant"' not in line:
                continue
            try:
                d = json.loads(line)
            except ValueError:
                continue
            if d.get("type") not in ("user", "assistant") or d.get("isSidechain"):
                continue
            c = (d.get("message") or {}).get("content")
            t = c if isinstance(c, str) else "\n".join(
                b.get("text", "") for b in c or [] if isinstance(b, dict) and b.get("type") == "text")
            if t.strip():
                out.append((d.get("timestamp", ""), d["type"], t.strip()))
    if out:
        name = os.path.join(dst, f"{out[0][0][:10]}_{os.path.basename(p)[:8]}.txt")
        with open(name, "w", encoding="utf-8") as f:
            f.write("\n\n".join(f"## {r.upper()} {ts[:16]}\n{t}" for ts, r, t in out) + "\n")
