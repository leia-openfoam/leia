#!/usr/bin/env python3
"""Query and extend the knowledge base of a numerical-methods project: notes, logs, claim graph.

The knowledge base is the memory that every session shares through git. Query it before you
propose a route. Write to it when you measure, decide, retract or fail. This file is
self-contained (standard library only). It works in any repository with the same folder layout:
copy it to <vault>/.quartz/kb.py, or name the vault with --vault <dir> or $KB_VAULT.

CLAIM GRAPH (start here; each answer has a hard limit of lines)
  kb.py state [<method>[/<part>]]     the present state: what holds, what failed, what is open
  kb.py route <words> [-n 8] [--full] failed routes: number, confidence, overturning test
  kb.py find <words> [--type T] [--part P] [--status S] [-n 8]    claims of every type
  kb.py why <id> [--depth 1]          one claim in full, and the claims connected to it
  kb.py src <id> [<id> ...] [<words>] [--full]   the claim in full, and the lines of its evidence that match the
                                      claim and the words, with file and line numbers
  kb.py num <words>                   measured numbers by quantity, case, N, configuration
  kb.py brief <topic> [--budget 3000] a brief for a sub-agent (budget in tokens)
  kb.py review [-n 30] [--counts]     ratings that the supervisor has not reviewed
  kb.py verify [<id> ...] [--unchecked]   claims whose number does not stand in the cited evidence
  kb.py stale                         claims older than the last change of a file that they name
  kb.py methods                       the methods, their parts, and the counts of claims
  Every one of these takes --method <method>. The mark after a type or a confidence: "?" nobody checked
  the claim after it was written, "*" an agent checked it against its evidence, no mark: the supervisor
  reviewed it.
WRITE
  kb.py add <draft.jsonl> [--dry]     validate and append claims, edges, links and updates
  kb.py rate <id> <confidence|keep> [--by supervisor]      record a review of a rating
  kb.py sample <round-NN> [-n 200] [--reviewers 5]         draw the claims of a review round
  kb.py renumber <git ref>            before a rebase: new ids for own claims whose id is taken there
  kb.py unconverted [negative|decision|retraction]         log lines without a claim id
  kb.py build                         write the state pages (state/*.md) from the claims
  kb.py check                         validate the graph (check_kb.py calls it too)
NOTES AND LOGS
  kb.py search <words...> [--kind K] [--status S] [--negative] [-n N]    notes, ranked
  kb.py show <note>                   frontmatter, verdict and log of one note
  kb.py negative|decisions|retractions [words...]          the lines of a log
  kb.py open [words...]               notes with status open or candidate
  kb.py since <YYYY-MM-DD>            every dated log entry since the date
Schema and rules: claims/README.md of the vault.
"""
import csv
import datetime
import difflib
import fcntl
import glob
import json
import math
import os
import random
import re
import sqlite3
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
VAULT = os.environ.get("KB_VAULT") or os.path.dirname(HERE)

TYPES = ("result", "negative", "decision", "mechanism", "open", "setting", "rule")
STATUS = ("holds", "retracted", "superseded")
EDGE_TYPES = ("supports", "contradicts", "depends_on", "confounded_by", "supersedes", "tested_by",
              "same_mechanism", "decided_by", "remedy_for", "limits")
RATED = ("agent", "main-session", "supervisor")
LOGS = ("negative-log", "decision-log", "retraction-log")
REQUIRED = ("id", "method", "part", "type", "text", "status", "evidence", "date", "rated_by", "reviewed")
OPTIONAL = ("confidence", "scope", "number", "confounders", "overturn", "note", "verified", "key_claim",
            "superseded_by", "token", "value", "code", "by", "checked", "history", "basis")
ORDER = ("id", "method", "part", "type", "text", "status", "superseded_by", "confidence", "basis", "key_claim", "by",
         "token", "value", "scope", "number", "confounders", "overturn", "evidence", "note", "code",
         "date", "verified", "rated_by", "reviewed", "checked", "history")
UNCHECKED = 100      # more unchecked claims than this: "kb.py check" asks for a review round
ROUND = re.compile(r"round-\d{2}$")
LEGEND = ("Mark: `?` nobody checked the claim after it was written, `*` an agent checked it against its evidence, "
          "no mark: the supervisor reviewed it.")
MAX_WORDS = 25
HOLD = 80            # a rated claim is shown under "holds" and "closed" from this confidence on
LINE = 420           # the longest printed line of a query
DATE = re.compile(r"\d{4}-\d{2}-\d{2}$")
NUM_COLS = ["quantity", "value", "unit", "case", "mesh", "config", "date", "source"]
ID_RE = re.compile(r"[a-z][a-z0-9]*(?:-[a-z0-9]+)*-\d{4}")


# ---------------------------------------------------------------- the claim graph: files
def vpath(*p):
    return os.path.join(VAULT, *p)


def repo_root():
    d = os.path.abspath(VAULT)
    while d != os.path.dirname(d):
        if os.path.exists(os.path.join(d, ".git")):
            return d
        d = os.path.dirname(d)
    return os.path.dirname(os.path.dirname(os.path.abspath(VAULT)))


def registry():
    p = vpath("claims", "methods.json")
    if not os.path.isfile(p):
        return {"methods": {}, "groups": {}}
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def read_jsonl(path, errors=None):
    out = []
    with open(path, encoding="utf-8") as f:
        for i, line in enumerate(f, 1):
            if not line.strip():
                continue
            try:
                out.append(json.loads(line))
            except ValueError as e:
                if errors is None:
                    raise SystemExit(f"{path}:{i}: not valid JSON ({e})")
                errors.append(f"{path}:{i}: not valid JSON ({e})")
    return out


def load_graph(errors=None):
    claims, edges = [], []
    for p in sorted(glob.glob(vpath("claims", "*", "*.jsonl"))):
        for c in read_jsonl(p, errors):
            c["_file"] = os.path.relpath(p, VAULT)
            claims.append(c)
    for p in sorted(glob.glob(vpath("edges", "*.jsonl"))):
        for e in read_jsonl(p, errors):
            e["_file"] = os.path.relpath(p, VAULT)
            edges.append(e)
    return claims, edges


def load_numbers():
    rows = []
    for p in sorted(glob.glob(vpath("numbers", "*.csv"))):
        with open(p, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                r["_file"] = os.path.relpath(p, VAULT)
                r["_method"] = os.path.basename(p)[:-4]
                rows.append(r)
    return rows


def words_of(s):
    s = re.sub(r"([a-z0-9])([A-Z])", r"\1 \2", str(s)) + " " + str(s)
    return re.findall(r"[a-z0-9]+", s.lower())


def flat(v):
    if isinstance(v, dict):
        return "; ".join(f"{k}: {flat(x)}" for k, x in v.items())
    if isinstance(v, (list, tuple)):
        return "; ".join(flat(x) for x in v)
    return "" if v is None else str(v)


# ---------------------------------------------------------------- the cache
def signature():
    files = sorted(glob.glob(vpath("claims", "*", "*.jsonl")) + glob.glob(vpath("edges", "*.jsonl")))
    files += [os.path.abspath(__file__)]
    return json.dumps([[os.path.relpath(p, VAULT), os.stat(p).st_mtime_ns, os.stat(p).st_size] for p in files])


def cache():
    """The sqlite cache with full-text search; rebuilt when a source file changed."""
    path = os.path.join(vpath(".quartz") if os.path.isdir(vpath(".quartz")) else VAULT, "kb.sqlite")
    sig = signature()
    try:
        db = sqlite3.connect(path)
        row = db.execute("select v from meta where k='sig'").fetchone()
        if row and row[0] == sig:
            return db
        db.close()
    except sqlite3.Error:
        pass
    claims, edges = load_graph()
    tmp = f"{path}.{os.getpid()}"
    try:
        db = sqlite3.connect(tmp)
        fill(db, claims, edges, sig)
        db.close()
        os.replace(tmp, path)
        return sqlite3.connect(path)
    except (sqlite3.Error, OSError):          # a read-only checkout: build in memory
        db = sqlite3.connect(":memory:")
        fill(db, claims, edges, sig)
        return db


def fill(db, claims, edges, sig):
    db.executescript("create table meta(k,v); create table claim(id primary key, method, part, type, status, js);"
                     "create table edge(src, dst, type, weight, js);"
                     "create index e1 on edge(src); create index e2 on edge(dst);"
                     "create virtual table ft using fts5(id unindexed, text, body, extra, tokenize='porter unicode61');")
    for c in claims:
        js = {k: v for k, v in c.items() if k != "_file"}
        db.execute("insert or replace into claim values(?,?,?,?,?,?)",
                   (c.get("id"), c.get("method"), c.get("part"), c.get("type"), c.get("status"), json.dumps(js)))
        body = " ".join(flat(c.get(k)) for k in ("scope", "number", "confounders", "overturn", "token", "value"))
        extra = " ".join([c.get("id", ""), c.get("part", ""), flat(c.get("evidence")), str(c.get("note") or "")])
        db.execute("insert into ft values(?,?,?,?)", (c.get("id"), " ".join(words_of(c.get("text", ""))),
                                                      " ".join(words_of(body)), " ".join(words_of(extra))))
    for e in edges:
        js = {k: v for k, v in e.items() if k != "_file"}
        db.execute("insert into edge values(?,?,?,?,?)",
                   (e.get("from"), e.get("to"), e.get("type"), e.get("weight", 0), json.dumps(js)))
    db.execute("insert into meta values('sig',?)", (sig,))
    db.commit()


STOP = set("a an the of in on at to for and or is are was were with by as it its which what how does do "
           "did not no be from that this we our".split())


def search_claims(db, words, method=None, types=None, part=None, status=None):
    """Claims ranked by the number of query words that they contain, then by bm25."""
    toks = []
    for w in words:
        for t in re.findall(r"[a-z0-9]+", re.sub(r"([a-z0-9])([A-Z])", r"\1 \2", w).lower()):
            if t not in STOP and t not in toks:
                toks.append(t)
    score = {}
    for t in toks:
        q = f'"{t}"*' if len(t) > 2 else f'"{t}"'
        for cid, r in db.execute("select id, bm25(ft, 0, 4.0, 1.0, 0.5) from ft where ft match ?", (q,)):
            n, s = score.get(cid, (0, 0.0))
            score[cid] = (n + 1, s + r)
    out, stems = [], [t[:6] for t in toks]
    rows = db.execute("select id, js from claim").fetchall()
    for cid, js in rows:
        if toks and cid not in score:
            continue
        c = json.loads(js)
        if method and c["method"] not in method or types and c["type"] not in types \
                or part and c["part"] != part or status and c["status"] != status:
            continue
        n, s = score.get(cid, (0, 0.0))
        if c.get("token"):          # a word in the name of a token counts two times
            n += sum(any(w.startswith(t) for w in words_of(c["token"])) for t in stems)
        out.append((-n, s - 1.5 * bool(c.get("key_claim")) + 100 * (c["status"] != "holds"), cid, c))
    out.sort(key=lambda r: r[:3])
    best = -out[0][0] if out else 0
    floor = max(1, -(-2 * best // 3)) if toks else 0     # at least two thirds of the best match
    hits = [r for r in out if -r[0] >= floor]
    if len(hits) < 5 and floor > 1:          # few full matches: add the next ones, the reader sees the words that they lack
        hits += [r for r in out if -r[0] == floor - 1][:5 - len(hits)]
    return [r[3] for r in hits]


# ---------------------------------------------------------------- printing
def mark(c):
    return "" if c.get("reviewed") else "*" if c.get("checked") else "?"


def conf(c):
    return "" if c.get("confidence") is None else f"{c['confidence']}%{mark(c)}"


def cut(s, n=LINE):
    s = " ".join(str(s).split())
    return s if len(s) <= n else s[:n - 3].rstrip() + "..."


def head(c, number=True, db=None):
    """One claim on one line. number: True in full, an int cuts the number to this length."""
    st = "" if c["status"] == "holds" else " " + c["status"].upper()
    if c.get("superseded_by"):
        st += f" by {c['superseded_by']}"
    elif c["status"] == "retracted" and db:
        r = db.execute("select src from edge where dst=? and type='contradicts' order by weight desc", (c["id"],)).fetchone()
        st += f" by {r[0]}" if r else ""
    n = ""
    if number and c.get("number"):
        n = f" [{c['number'] if number is True else cut(c['number'], number)}]"
    k = (f"{c['type']} {conf(c)}" if conf(c) else c["type"] + mark(c)) + (f" of the {c['by']}, {c['date']}" if c.get("by") else "")
    v = f"{c['token']} = {c.get('value', '')}: " if c.get("token") else ""
    return cut(f"{c['id']} ({k}{st}) {v}{c['text']}{n}")


def tail(shown, total, hint=""):
    if total > shown:
        print(f"-- {shown} of {total} shown{hint}")
    else:
        print(f"-- {total} claim(s)")


def details(c):
    out = []
    if c.get("scope"):
        out.append("scope: " + flat(c["scope"]))
    if c.get("confounders"):
        out.append("not removed: " + flat(c["confounders"]))
    if c.get("basis"):
        out.append("basis: " + c["basis"])
    if c.get("overturn"):
        out.append("overturn: " + c["overturn"])
    return out


def one_of(name, allowed):
    """A converter for an option with a closed vocabulary (a comma-separated list is allowed)."""
    def f(v):
        for x in v.split(","):
            if x not in allowed():
                raise SystemExit(f"--{name} {x}: choose from {', '.join(allowed())}")
        return v
    return f


def all_parts():
    return sorted({p for m in registry()["methods"].values() for p in m["parts"]})


T_TYPE, T_STATUS = one_of("type", lambda: TYPES), one_of("status", lambda: STATUS)
T_PART = one_of("part", all_parts)


def options(args, spec):
    opt, words, it = {}, [], iter(args)
    for a in it:
        if a in spec:
            if spec[a] is bool:
                opt[a] = True
            else:
                v = next(it, None)
                if v is None:
                    raise SystemExit(f"{a} needs a value")
                try:
                    opt[a] = spec[a](v)
                except ValueError:
                    raise SystemExit(f"{a}: '{v}' is not valid")
        elif a.startswith("--"):
            raise SystemExit(f"unknown option {a}; the options here: {' '.join(spec) or 'none'}")
        else:
            words += a.split()
    return opt, words


def methods_arg(m):
    """A method, or a group of methods, as a set; None without a filter."""
    if not m:
        return None
    reg = registry()
    if "," in m:
        return set().union(*(methods_arg(x) for x in m.split(",")))
    if m in reg.get("groups", {}):
        return set(reg["groups"][m]["methods"])
    if m not in reg["methods"]:
        raise SystemExit(f"no method '{m}'; the methods: {', '.join(reg['methods'])}; "
                         f"the groups: {', '.join(reg.get('groups', {}))}")
    return {m}


# ---------------------------------------------------------------- the queries
def cmd_state(args):
    opt, words = options(args, {"--method": str})
    reg = registry()
    name = "/".join(words)
    if opt.get("--method") and name != opt["--method"]:
        name = opt["--method"] + ("/" + name if name else "")
    if not name:
        return cmd_methods([])
    slug = name.replace("/", "-")
    p = vpath("state", slug + ".md")
    if not os.path.isfile(p):
        hits = [f"{m}/{q}" for m, x in reg["methods"].items() for q in x["parts"] if q == name]
        hits = [h for h in hits if os.path.isfile(vpath("state", h.replace("/", "-") + ".md"))]
        if len(hits) == 1:
            p = vpath("state", hits[0].replace("/", "-") + ".md")
        else:
            print(f"no state page '{name}'. " + (f"Choose: {', '.join(hits)}" if hits else "Try: kb.py methods"))
            return 1
    text = open(p, encoding="utf-8").read()
    if text.startswith("---\n"):
        text = text[text.find("\n---\n", 4) + 5:]
    print("\n".join(l for l in text.splitlines() if l.strip() and not l.startswith("[[index]]")))
    return 0


def lacking(words, c):
    have = words_of(flat({k: v for k, v in c.items() if k != "history"}))
    return [w for w in words if words_of(w) and words_of(w)[0] not in STOP and not any(x.startswith(words_of(w)[0][:5]) for x in have)]


def sisters(db, words, m, types):
    """The hits on the same words in the other methods, as one line."""
    n = {}
    for c in search_claims(db, words, None, types, None, "holds") if m and words else []:
        if c["method"] not in m:
            n[c["method"]] = n.get(c["method"], 0) + 1
    if n:
        print("-- other methods on these words: " + ", ".join(f"{a} {b}" for a, b in sorted(n.items(), key=lambda x: -x[1]))
              + " (leave --method out, or name another one)")


def thin(words, hits):
    """Says that the hits match only a part of the query."""
    toks = [t for w in words for t in words_of(w) if t not in STOP]
    db = cache()
    absent = [t for t in dict.fromkeys(toks) if len(t) > 2 and not db.execute(
        "select 1 from ft where ft match ? limit 1", (f'"{t}"*',)).fetchone()]
    if absent:
        print(f"-- NO CLAIM CONTAINS: {', '.join(absent)}" + ("; the lines below match the other words only" if hits else ""))
    if len(set(toks)) > 1 and hits:
        n = max(sum(any(x.startswith(t[:5]) for x in words_of(flat(c))) for t in set(toks)) for c in hits[:8])
        if n * 2 <= len(set(toks)):
            print(f"-- WEAK MATCH: no claim has more than {n} of the {len(set(toks))} words; the lines below can be off the topic")


def cmd_route(args):
    opt, words = options(args, {"--method": str, "-n": int, "--part": T_PART, "--full": bool})
    n = min(opt.get("-n", 8), 9 if opt.get("--full") else 30)
    db = cache()
    m = methods_arg(opt.get("--method"))
    hits = search_claims(db, words, m, ("negative",), opt.get("--part"))
    thin(words, hits)
    for c in hits[:n]:
        if opt.get("--full"):
            print(head(c))
            for d in details(c) + ["src: " + flat(c["evidence"])]:
                print("    " + cut(d, 300))
        else:
            print(head(c, 120))
            print("    overturn: " + cut(c["overturn"], 170))
        for (e, js) in db.execute("select e.js, c.js from edge e join claim c on c.id=e.src where e.dst=? and e.type='remedy_for' "
                                  "and c.status='holds' order by e.weight desc limit 2", (c["id"],)):
            x = json.loads(js)
            print(f"    CURED ({json.loads(e)['weight']:g}) by " + cut(f"{x['id']}: {x['text']}", 170))
    tail(min(n, len(hits)), len(hits), "; -n shows more, --full adds scope, confounders and source")
    sisters(db, words, m, ("negative",))
    opens = search_claims(db, words, m, ("open",), opt.get("--part"), "holds")
    if opens:
        print("open (no verdict):")
        for c in opens[:3]:
            print("  " + head(c, 60))
    return 0


def setting_line(c):
    sc = flat(c.get("scope") or {})
    return cut(f"{c['id']}{mark(c)} {c['token']} = {c.get('value', '')}" + (" (" + c["status"] + ")" if c["status"] != "holds" else "")
               + (f" [by the {c['by']}]" if c.get("by") else "") + f" | {cut(c['text'], 200)}"
               + (" | valid for: " + cut(sc, 180) if sc else ""), 460)


def cmd_find(args):
    opt, words = options(args, {"--method": str, "-n": int, "--type": T_TYPE, "--part": T_PART, "--status": T_STATUS})
    n, db = min(opt.get("-n", 8), 60), cache()
    hits = search_claims(db, words, methods_arg(opt.get("--method")),
                         set(opt["--type"].split(",")) if opt.get("--type") else None,
                         opt.get("--part"), opt.get("--status"))
    thin(words, hits)
    for c in hits[:n]:
        lack = [w for w in lacking(words, c)] if len(words) > 1 else []
        print((head(c, 120, db) if not c.get("token") else setting_line(c)) + (f" (lacks: {', '.join(lack)})" if lack else ""))
    tail(min(n, len(hits)), len(hits), "; -n shows more")
    return 0


def cmd_why(args):
    opt, words = options(args, {"--method": str, "--depth": int})
    if not words:
        print("usage: kb.py why <id> [--depth 1]")
        return 2
    db = cache()
    row = db.execute("select js from claim where id=?", (words[0],)).fetchone()
    if not row:
        print(f"no claim '{words[0]}'")
        return 1
    c = json.loads(row[0])
    print(head(c, True, db))
    for d in details(c) + ["evidence: " + flat(c["evidence"])] + (["note: " + c["note"]] if c.get("note") else []):
        print("    " + cut(d))
    print(f"    dated {c['date']}, verified {c.get('verified', c['date'])}, rated by {c['rated_by']}, "
          + ("reviewed" if c["reviewed"] else f"checked by an agent in {c['checked']}" if c.get("checked") else "not checked")
          + (f"; text or fields corrected {len(c['history'])} time(s), old text: kb.py src {c['id']}" if c.get("history") else ""))
    seen, lines, limit = {c["id"]}, [], 8 if opt.get("--depth", 1) < 2 else 24

    def walk(cid, depth, w0, ind):
        rows = [(e, dst, "") for dst, e in db.execute("select dst, js from edge where src=?", (cid,))]
        rows += [(e, src, "<-") for src, e in db.execute("select src, js from edge where dst=?", (cid,))]
        rows = sorted(((json.loads(e), o, d) for e, o, d in rows),
                      key=lambda r: (r[0]["type"] not in ("limits", "contradicts", "confounded_by"), r[0]["type"] != "remedy_for",
                                     -r[0]["weight"], r[1]))
        for e, other, d in rows:
            if other in seen:
                continue
            seen.add(other)
            r = db.execute("select js from claim where id=?", (other,)).fetchone()
            if not r:
                continue
            arrow = f"<-{e['type']}-" if d else f"-{e['type']}->"
            why = f" | resolved by {e['resolved_by']}" if e.get("resolved_by") else ""
            lines.append("  " * ind + cut(f"{arrow} {e['weight']:g} " + cut(head(json.loads(r[0]), 50), 250) + f" | because: {e['why']}" + why, 400))
            if depth > 1:
                walk(other, depth - 1, w0 * e["weight"], ind + 1)
    walk(c["id"], opt.get("--depth", 1), 1.0, 1)
    own = {w for w in re.findall(r"[A-Za-z_]{8,}", f"{c.get('value') or ''} {c['text']} {(c.get('scope') or {}).get('implementation', '')}"
                                 if isinstance(c.get("scope") or {}, dict) else c["text"]) if re.search(r"[a-z][A-Z]|_", w)}
    near = []
    for js, in db.execute("select js from claim where status='holds' and type in ('negative', 'open', 'mechanism')") if own else []:
        x = json.loads(js)
        if x["id"] not in seen and own & set(re.findall(r"[A-Za-z_]{8,}", x["text"] + " " + flat(x.get("scope")))):
            near.append(x)
    for x in sorted(near, key=lambda x: (x["type"] == "mechanism", not own & set(re.findall(r"[A-Za-z_]{8,}", x["text"])), x["id"]))[:3]:
        lines.append(cut("  no edge, the same class or token: " + head(x, 60), 300))
        limit += 1
    for l in lines[:limit]:
        print(l)
    print(f"-- {len(lines)} connected claim(s)" + (f", {limit} shown; --depth 2 shows more" if len(lines) > limit else ""))
    return 0


def passages(ev, repo):
    """The text that a pointer names, as [(file, first line, last line, text)]."""
    m = re.match(r"(STATUS|METHOD) (\S+)(.*)", ev)
    if not m:
        return []
    doc, key, rest = m.group(1) + ".md", m.group(2).rstrip(",;:"), m.group(3)
    p = os.path.join(repo, doc)
    ls = open(p, encoding="utf-8").read().split("\n") if os.path.isfile(p) else []
    heads = [(i, re.match(r"(#{2,5}) (\d+(?:\.\d+)*[a-z]?)\.? ", l)) for i, l in enumerate(ls)]
    heads = [(i, h.group(2)) for i, h in heads if h] + [(len(ls), "")]
    out = []
    for (a, k), (b, _) in zip(heads, heads[1:]):
        if k != key:
            continue
        part = re.match(r"\s+([A-Z])(\d+)?\b(?!\w)", rest)      # a lettered block: "U", "U8", "C item 1"
        if part:
            blocks = [(n, ls[n][2]) for n in range(a, b) if re.match(r"\*\*[A-Z]\. ", ls[n])] + [(b, "")]
            hit = [(x, y) for (x, l), (y, _) in zip(blocks, blocks[1:]) if l == part.group(1)]
            if not hit:          # blocks that were written behind the next heading (STATUS 11.47 O to U)
                end = next((x for x, _ in heads if x > b), len(ls))
                blocks = [(n, ls[n][2]) for n in range(b, end) if re.match(r"\*\*[A-Z]\. ", ls[n])] + [(end, "")]
                hit = [(x, y) for (x, l), (y, _) in zip(blocks, blocks[1:]) if l == part.group(1)]
            if not hit:
                continue
            a, b = hit[0]
            rest = f" item {part.group(2)}" if part.group(2) else rest
        row = re.search(r"\brow (\S+)", rest)
        i = re.search(r"\bitems? ([\d, -]+)", rest)
        if row:
            hits = [n for n in range(a, b) if ls[n].startswith("|") and row.group(1).strip("`") in ls[n]]
            out += [(doc, n + 1, n + 1, ls[n]) for n in hits]
        elif i:
            want = set()
            for x, y in re.findall(r"(\d+)(?:\s*-\s*(\d+))?", i.group(1)):
                want |= set(range(int(x), int(y or x) + 1))
            tops = [(n, int(re.match(r"\d+", ls[n]).group())) for n in range(a, b) if re.match(r"\d+\. ", ls[n])] + [(b, -1)]
            got = [(n, no, e) for (n, no), (e, _) in zip(tops, tops[1:]) if no in want]
            first = next((n for n in range(a, b) if re.match(r"\*\*[A-Z]\. ", ls[n])), b)
            free = {no for n, no, _ in got if n < first}         # items in front of the first lettered block win
            out += [(doc, n + 1, e, "\n".join(ls[n:e])) for n, no, e in got if n < first or no not in free]
        else:
            out.append((doc, a + 1, b, "\n".join(ls[a:b])))
    return out


def file_passage(ev, repo):
    """The part of a repository file that a pointer names: 'sec:label' (LaTeX), 'section 18.1' (Markdown),
    "slide '<title>'" (HTML), 'lines 10-20'; for a config its header comments; else the whole text."""
    path, _, rest = ev.partition(" ")
    p = os.path.join(repo, path.rstrip(",;"))
    if not os.path.isfile(p) or os.path.getsize(p) > 3_000_000 or p.endswith((".png", ".pdf", ".gif", ".mp4", ".vtk")):
        return []
    ls = open(p, encoding="utf-8", errors="replace").read().split("\n")
    a, b = 0, len(ls)
    lab = re.search(r"\b((?:sec|subsec|ssec|tab|fig|eq|app)[:.][\w:.-]+)", rest)
    sec = re.search(r"(?:\bsections?|\u00a7)\s*([A-Z]?\d+(?:\.\d+)*[a-z]?)\b", rest)
    sli = re.search(r"slide\s+['\"\u201c]?(.+?)['\"\u201d]?$", rest)
    lin = re.search(r"\b(?:lines?|L)\s*(\d+)(?:\s*-\s*L?(\d+))?", rest)
    if lab and p.endswith(".tex"):
        hit = next((i for i, l in enumerate(ls) if "\\label{" + lab.group(1) + "}" in l), None)
        if hit is not None:
            if lab.group(1).startswith(("sec", "sub", "ss", "app")):
                a = max((i for i in range(hit + 1) if re.match(r"\s*\\(sub)*section", ls[i])), default=hit)
                own = len(re.findall("sub", re.match(r"\s*\\((?:sub)*)section", ls[a]).group(1))) if "section" in ls[a] else 9
                b = next((i for i in range(hit + 1, len(ls)) if re.match(r"\s*\\(?:sub){0,%d}section" % own, ls[i])), len(ls))
            else:
                a = max((i for i in range(hit + 1) if "\\begin{" in ls[i]), default=hit)
                b = next((i + 1 for i in range(hit, len(ls)) if "\\end{" in ls[i]), len(ls))
    elif lin:
        a, b = int(lin.group(1)) - 1, int(lin.group(2) or lin.group(1))
    elif sec and sec.group(1) and p.endswith(".md"):
        h = re.compile(r"(#+)\s+(?:\W*)" + re.escape(sec.group(1)) + r"(?![\w.]*\d)")
        hit = next((i for i, l in enumerate(ls) if h.match(l)), None)
        if hit is not None:
            depth = len(h.match(ls[hit]).group(1))
            a = hit
            b = next((i for i in range(hit + 1, len(ls)) if re.match(r"#{1,%d}\s" % depth, ls[i])), len(ls))
    elif "section " in rest and p.endswith(".md"):
        want = words_of(rest.split("section ", 1)[1])[:6]
        hit = next((i for i, l in enumerate(ls) if l.startswith("#") and words_of(l)[:len(want)] == want
                    or l.startswith("#") and " ".join(want) in " ".join(words_of(l))), None)
        if hit is not None:
            depth = len(ls[hit]) - len(ls[hit].lstrip("#"))
            a = hit
            b = next((i for i in range(hit + 1, len(ls)) if re.match(r"#{1,%d}\s" % depth, ls[i])), len(ls))
    elif sli and ".html" in p:
        plain = lambda x: " ".join(words_of(re.sub(r"<[^>]+>|&\w+;", " ", x)))
        want = plain(sli.group(1))[:40]
        hit = next((i for i, l in enumerate(ls) if want and want in plain(l)), None)
        if hit is not None:
            a = max((i for i in range(hit + 1) if "<section" in ls[i]), default=hit)
            b = next((i + 1 for i in range(hit, len(ls)) if "</section" in ls[i]), len(ls))
    elif p.endswith((".yaml", ".yml")):
        b = max((i + 1 for i, l in enumerate(ls) if l.startswith("#")), default=len(ls))
    t = "\n".join(ls[a:b])
    if p.endswith(".html") or ".html" in p:
        t = "\n".join(x for x in (re.sub(r"<[^>]+>", " ", l).strip() for l in ls[a:b]) if x)
    return [(path, a + 1, b, t)]


def chat_passage(ev):
    """The messages of one day from the text files of the chats in $KB_CHATS (private, never in git), with
    headers such as '## USER 2026-07-29T19:13'. Without the folder: nothing, and a session cannot be checked."""
    d, day, out = os.environ.get("KB_CHATS", ""), ev.split()[1] if len(ev.split()) > 1 else "", []
    for p in sorted(glob.glob(os.path.join(d, "*.txt"))) if d else []:
        ls = open(p, encoding="utf-8", errors="replace").read().split("\n")
        heads = [i for i, l in enumerate(ls) if re.match(r"## \w+ \d{4}-\d{2}-\d{2}T", l)] + [len(ls)]
        got = [(a, b) for a, b in zip(heads, heads[1:]) if f" {day}T" in ls[a]]
        if got:
            out.append((os.path.basename(p), got[0][0] + 1, got[-1][1], "\n".join(ls[got[0][0]:got[-1][1]])))
    return out


def excerpt(text, c, limit, more=()):
    """The lines of a long passage that carry the numbers and the words of the claim, in their order."""
    if len(text) <= limit:
        return text.rstrip(), False
    own = f"{c['text']} {c.get('number') or ''} {c.get('token') or ''} {c.get('value') or ''}"
    nums = {x for x in re.findall(r"\d+(?:\.\d+)?(?:e[+-]?\d+)?", own) if len(x) > 2}
    words = {w for w in words_of(own) if len(w) > 3 and w not in STOP and not w.isdigit()}
    more = {w for x in more for w in words_of(x)}
    parts, head_ = [], None
    for l in text.split("\n"):
        if l.lstrip().startswith("|"):
            head_ = head_ if head_ is not None else len(parts)
            parts.append((l, head_))
            continue
        head_ = None
        parts += [(x, None) for x in (re.split(r"(?<=[.;:]) (?=[A-Z(`*])", l) if len(l) > 400 else [l])]
    score = []
    for i, (l, _) in enumerate(parts):
        have = set(re.findall(r"\d+(?:\.\d+)?(?:e[+-]?\d+)?", l))
        sc = 3 * len(nums & have) + len(words & set(words_of(l))) + 6 * len(more & set(words_of(l)))
        sc += 1.5 * bool(re.search(r"RETRACT|CORRECT|VOID|WRONG|FALSIF|RESULT|DECIDED", l))
        score.append((-sc / (1 + len(l) / 600), i))
    keep, used = {0}, len(parts[0][0][:300])
    for sc, i in sorted(score):
        new = {i}
        if parts[i][1] is not None:          # a row of a table: the whole table if it is short, else its header and the row
            t = [j for j in range(len(parts)) if parts[j][1] == parts[i][1]]
            new |= set(t) if sum(len(parts[j][0]) for j in t) < limit * 0.6 else {parts[i][1]}
        size = sum(min(len(parts[j][0]), 600) + 1 for j in new - keep)
        if sc >= 0 or used + size > limit:
            continue
        keep |= new
        used += size
    out, last = [], -1
    for i in sorted(keep):
        if i > last + 1:
            out.append("[...]")
        out.append(cut(parts[i][0], 300 if i == 0 else 600))
        last = i
    return "\n".join(out), True


NUMBER = re.compile(r"(?<![\w.])-?\d+(?:\.\d+)?(?:e[+-]?\d+)?(?![\w.]*\d)")


def evidence_text(c, repo, cache_={}):
    """All text that the pointers of a claim name; None if a pointer names something that cannot be read here."""
    out = []
    for ev in c["evidence"]:
        k = (repo, ev, c["id"] if ev.split()[0] in LOGS else "")
        if k not in cache_:
            w = ev.split()
            if w[0] in LOGS:
                t = "\n".join(l for l in open(vpath(w[0] + ".md"), encoding="utf-8") if c["id"] in l)
            elif w[0] == "session":
                t = "\n".join(g[3] for g in chat_passage(ev)) or None
            elif w[0] == "commit":
                t = subprocess.run(["git", "-C", repo, "show", "-s", "--format=%B", w[1]], capture_output=True, text=True).stdout
            elif w[0] in ("note", "skill"):
                f = vpath(w[-1] + ".md") if w[0] == "note" else os.path.expanduser(os.path.join("~/skills/claude", w[-1]))
                t = open(f, encoding="utf-8").read() if os.path.isfile(f) else None
            else:
                got = passages(ev, repo) or file_passage(ev, repo)
                t = "\n".join(g[3] for g in got) if got else None
                p = os.path.join(repo, w[0])
                if t is not None and p.endswith((".yaml", ".yml", ".csv")):
                    t = open(p, encoding="utf-8", errors="replace").read()
            cache_[k] = t
        out.append(cache_[k])
    return None if None in out else "\n".join(out)


def missing_numbers(c, repo):
    """The numbers of a claim that its cited evidence does not contain (as printed, or rounded to the same digits)."""
    text = evidence_text(c, repo)
    if text is None or not c.get("number"):
        return []
    text = re.sub(r"(\d)[ ,](\d{3})\b", r"\1\2", text.replace("\u2212", "-").replace("\\,", "").replace("$", ""))
    text = re.sub(r"\\[a-zA-Z]+|&\w+;|\.\.", " ", text.replace("\\times", "x").replace("\\cdot", "x").replace("&minus;", "-"))
    text = re.sub(r"\s*(?:\\times|\\cdot|x)\s*10\^\{?(-?\d+)\}?", r"e\1", text)
    have = [abs(float(x)) for x in set(NUMBER.findall(text))]
    out = []
    for x in dict.fromkeys(NUMBER.findall(re.sub(r"(\d)[ ,](\d{3})\b", r"\1\2", str(c["number"])))):
        v, digits = abs(float(x)), len(re.sub(r"e.*|\D", "", x).lstrip("0"))
        if digits < 2 or re.search(rf"N(?:_f)?\s*=[^;:]*\b{re.escape(x)}\b", str(c["number"])):
            continue
        tol = 0.6 * 10.0 ** (math.floor(math.log10(v)) - digits + 1) if v else 0
        if not any(abs(v * k - h) <= tol * k for h in have for k in (1, 0.01, 100, 0.001, 1000)):
            out.append(x)
    return out


def cmd_verify(args):
    """Claims whose number does not stand in the cited evidence: a wrong pointer, a wrong number, or a derived value."""
    opt, words = options(args, {"--method": str, "--part": T_PART, "--unchecked": bool, "-n": int})
    m, repo, hits, k = methods_arg(opt.get("--method")), repo_root(), [], 0
    for c in load_graph()[0]:
        if words and c["id"] not in words or m and c["method"] not in m or opt.get("--part") not in (None, c["part"]) \
                or opt.get("--unchecked") and c.get("checked"):
            continue
        k += 1
        miss = missing_numbers(c, repo)
        if miss:
            hits.append((c, miss))
    blind = sum(evidence_text(c, repo) is None for c in load_graph()[0] if words and c["id"] in words)
    if blind:
        print(f"{blind} claim(s) cannot be compared: a pointer is a chat without $KB_CHATS, or a file that has no text")
    for c, miss in hits[:opt.get("-n", 40)]:
        print(cut(f"{c['id']}{mark(c)} not in the evidence: {', '.join(miss)} | number: {c['number']} | {'; '.join(c['evidence'])}", 330))
    print(f"-- {len(hits)} of {k} claim(s) have a number that the cited evidence does not contain")
    return 0


def cmd_src(args):
    opt, words = options(args, {"--method": str, "--full": bool})
    more = [w for w in words if not ID_RE.fullmatch(w)]
    words = [w for w in words if ID_RE.fullmatch(w)]
    if not words:
        print("usage: kb.py src <id> [<id> ...] [<words that the lines must show>] [--full]")
        return 2
    claims, edges = load_graph()
    by, repo, limit, shown = {c["id"]: c for c in claims}, repo_root(), 20000 if opt.get("--full") else 2600, {}
    for cid in words:
        c = by.get(cid)
        if not c:
            print(f"no claim '{cid}'")
            continue
        print(f"=== {cid}")
        print("\n".join(f"  {k}: {flat(c[k]) if k != 'history' else json.dumps(c[k], ensure_ascii=False)}"
                        for k in ORDER if k in c and k not in ("id", "method", "part", "rated_by", "reviewed", "key_claim")))
        for e in edges:
            if cid in (e["from"], e["to"]):
                o = by.get(e["to"] if e["from"] == cid else e["from"], {})
                print(cut(f"  edge: {e['from']} {e['type']} {e['to']} ({e['weight']:g}): {e['why']} | {o.get('text', '')}", 300))
        for ev in c["evidence"]:
            w = ev.split()
            if w[0] in LOGS:
                got = [(w[0] + ".md", n, n, l) for n, l in enumerate(open(vpath(w[0] + ".md"), encoding="utf-8"), 1)
                       if cid in ID_RE.findall(l.rsplit("· claim ", 1)[1] if "· claim " in l else "")]
            elif w[0] == "session":
                got = chat_passage(ev)
            elif w[0] == "commit":
                t = subprocess.run(["git", "-C", repo, "show", "-s", "--format=%h %cs %B", w[1]], capture_output=True, text=True).stdout
                got = [(f"commit {w[1]}", 1, t.count("\n") + 1, t)] if t else []
            elif w[0] in ("note", "skill"):
                f = {"note": vpath(w[-1] + ".md"), "skill": os.path.expanduser(os.path.join("~/skills/claude", w[-1]))}.get(w[0], "")
                t = open(f, encoding="utf-8").read() if os.path.isfile(f) else ""
                got = [(os.path.relpath(f, repo) if w[0] == "note" else f.replace(os.path.expanduser("~"), "~"),
                        1, t.count("\n") + 1, t)] if t else []
            else:
                got = passages(ev, repo) or file_passage(ev, repo)
            if not got:
                hint = {"note": f"read {os.path.relpath(vpath(w[-1]), repo)}.md", "commit": f"git show {w[-1]}",
                        "session": "a chat; not in git. The folder of the chat texts goes into $KB_CHATS"}.get(w[0], "open it")
                print(f"--- {ev} ({hint})")
            for f, a, b, t in got:
                if (f, a, b) in shown and shown[f, a, b] == cid:
                    continue
                if (f, a) in shown and len(t) <= limit:
                    print(f"--- {ev} = {f}:{a}-{b}, printed above for {shown[f, a]}")
                    continue
                shown[f, a] = shown[f, a, b] = cid
                broad = w[0] == "session" or b - a > 400       # a day of chats, a whole file: only the best lines
                t_, short = excerpt(t, c, min(limit, 1400) if broad else limit, more)
                print(f"--- {ev} = {f}:{a}-{b}" + (f" (the lines that match the claim, {len(t_)} of {len(t)} characters; "
                      f"the rest: sed -n '{a},{b}p')" if short else "") + "\n" + t_)
    return 0


def cmd_sample(args):
    """The claims of a review round: random, stratified by part and type; negatives, mechanisms and
    settings at twice the rate. Claims of one source stay together, so that a reviewer reads it once."""
    opt, words = options(args, {"--method": str, "-n": int, "--part": T_PART, "--type": T_TYPE, "--reviewers": int,
                                "--again": bool, "--whole": str, "--recheck": int})
    if len(words) != 1 or not ROUND.match(words[0]):
        print("usage: kb.py sample round-NN [-n 200] [--reviewers 5] [--method M] [--part P] [--type T] [--again] [--whole <part or type>,...]\n"
              "--again draws from the checked claims too; --whole takes every claim of a part or a type first (a weak group);\n"
              "--recheck 40 adds one reviewer with claims that an earlier round checked: what does a check leave behind?")
        return 2
    n, k, m = opt.get("-n", 200), max(1, opt.get("--reviewers", 5)), methods_arg(opt.get("--method"))
    d = vpath(".quartz", "review", words[0])
    if os.path.exists(os.path.join(d, "sample.txt")):
        print(f"{words[0]} has a sample; take the next number")
        return 1
    pool = {}
    for c in load_graph()[0]:
        if (opt.get("--again") or not c.get("checked")) and (not m or c["method"] in m) \
                and opt.get("--part") in (None, c["part"]) and (not opt.get("--type") or c["type"] in opt["--type"].split(",")):
            pool.setdefault((c["method"], c["part"], c["type"]), []).append(c)
    rnd = random.Random(words[0])
    rate = lambda key: 2 if key[2] in ("negative", "mechanism", "setting") else 1
    order_ = []
    for key, cs in sorted(pool.items()):
        rnd.shuffle(cs)
        order_ += [((i + rnd.random()) / len(cs) / rate(key), rnd.random(), c) for i, c in enumerate(cs)]
    # the position in the shuffled stratum, divided by the rate: the first n are proportional to size and rate
    whole = set((opt.get("--whole") or "").split(",")) - {""}
    ranked = [c for _, _, c in sorted(order_, key=lambda x: x[:2])]
    first = [c for c in ranked if whole & {c["part"], c["type"]}]
    take = first + [c for c in ranked if c not in first][:max(0, n - len(first))]
    take.sort(key=lambda c: (c["method"], str(next((e for e in c["evidence"] if e[:6] in ("STATUS", "METHOD")), c["evidence"][0])), c["id"]))
    os.makedirs(d, exist_ok=True)
    size = -(-len(take) // k) if take else 1
    with open(os.path.join(d, "sample.txt"), "w", encoding="utf-8") as f:
        for i in range(0, len(take), size):
            f.write(f"reviewer-{i // size + 1}: " + " ".join(c["id"] for c in take[i:i + size]) + "\n")
        old = sorted(c["id"] for c in load_graph()[0] if c.get("checked") and c["status"] == "holds" and (not m or c["method"] in m))
        if opt.get("--recheck"):
            f.write(f"reviewer-{-(-len(take) // size) + 1}: " + " ".join(rnd.sample(old, min(len(old), opt["--recheck"]))) + "\n")
    print(f"-- {len(take)} of {sum(map(len, pool.values()))} claims for {words[0]}: {os.path.relpath(d)}/sample.txt")
    return 0


def cmd_num(args):
    opt, words = options(args, {"--method": str, "-n": int})
    n = min(opt.get("-n", 8), 40)
    m = methods_arg(opt.get("--method"))
    toks = [t for t in (w.lower().strip(",") for w in words) if t not in STOP or len(t) == 1 and t != "a"]
    groups = {}
    for r in load_numbers():
        if m and r["_method"] not in m:
            continue
        g = tuple(r[k] for k in ("quantity", "unit", "case", "config", "source", "date"))
        groups.setdefault(g, []).append(r)
    found = []
    for g, rows in groups.items():
        hay = " ".join(g).lower()
        cells = set(re.findall(r"[^\s,;=()/]+", hay))
        # one letter or a number must be a word of the row; a number can also be the mesh
        ok = sum((t in cells) if len(t) == 1 or re.fullmatch(r"[\d.e+-]+", t) else (t in hay) for t in toks)
        mesh = [r for r in rows if any(t in r["mesh"].lower().split() for t in toks if re.fullmatch(r"[\d.]+", t))]
        if mesh:
            ok, rows = ok + 1, mesh
        if ok or not toks:
            found.append((ok, g, rows))
    best = max((f[0] for f in found), default=0)
    # the closest quantity first: "shape error" before "order of the shape error"
    found = sorted((f for f in found if f[0] == best), 
                   key=lambda f: (-sum(t in f[1][0].lower() for t in toks), len(f[1][0])))
    if toks and best < len(toks):
        miss = [t for t in toks if not any(t in (" ".join(f[1]) + " " + " ".join(r["mesh"] for r in f[2])).lower() for f in found)]
        print(f"NO ROW HAS ALL {len(toks)} WORDS; the best rows have {best}"
              + (f" and lack: {', '.join(miss)}" if miss else ", each lacks another word") + ". They do not answer the question as asked.")
        near = [c for c in search_claims(cache(), words, m) if c.get("number")][:3]
        if near:
            print("claims with a number on these words:")
            print("\n".join("  " + head(c, 160) for c in near))
    found = [] if toks and best * 2 < len(toks) else found[:3] if toks and best < len(toks) else found
    seen = None
    for _, (q, u, case, cfg, src, date), rows in found[:n]:
        print(cut(f"{q} [{u}] | {case} | {cfg}: " + ", ".join(
            f"{r['mesh']}: {r['value']}" if i == 0 or not r["mesh"].startswith("N ") else f"{r['mesh'][2:]}: {r['value']}"
            for i, r in enumerate(rows)) + (f" | src: {src}" if src != seen else "")))
        seen = src
    print(f"-- {len(found)} series" + (f", {n} shown; add words or -n" if len(found) > n else ""))
    if not found:
        q = sorted({g[0] for g in groups})
        print(cut("quantities: " + "; ".join(q), 400))
    return 0


def cmd_review(args):
    opt, words = options(args, {"--method": str, "-n": int, "--counts": bool, "--part": T_PART})
    db, n = cache(), min(opt.get("-n", 30), 100)
    hits = [c for c in search_claims(db, words, methods_arg(opt.get("--method")), None, opt.get("--part"))
            if not c["reviewed"] and c.get("confidence") is not None and c["status"] == "holds"]
    if opt.get("--counts"):
        count = {}
        for c in hits:
            count[(c["method"], c["part"])] = count.get((c["method"], c["part"]), 0) + 1
        for (a, b), k in sorted(count.items()):
            print(f"{a}/{b}: {k}")
        print(f"-- {len(hits)} rating(s) not reviewed")
        return 0
    # the ratings that steer work come first: key claims, then the lowest confidence
    hits.sort(key=lambda c: (not c.get("key_claim"), c["confidence"], c["id"]))
    for c in hits[:n]:
        print(cut(head(c, False) + (f" | overturn: {c['overturn']}" if c.get("overturn") else ""), 330))
    print(f"-- {len(hits)} rating(s) not reviewed" + (f", {n} shown" if len(hits) > n else "")
          + "; record a review: kb.py rate <id> <confidence|keep> --by supervisor")
    return 0


def cmd_stale(args):
    opt, _ = options(args, {"--method": str, "-n": int})
    m, n = methods_arg(opt.get("--method")), min(opt.get("-n", 30), 100)
    claims, _ = load_graph()
    r = subprocess.run(["git", "-C", repo_root(), "log", "--format=%x00%cs", "--name-only"],
                       capture_output=True, text=True)
    last = {}
    for block in r.stdout.split("\0")[1:]:
        ls = block.split("\n")
        for f in ls[1:]:
            if f:
                last.setdefault(f, ls[0])
    out = []
    for c in claims:
        if c["status"] != "holds" or m and c["method"] not in m:
            continue
        seen = c.get("verified") or c["date"]
        for p in list(c.get("code") or []) + [e.split()[0] for e in c["evidence"] if "/" in e.split()[0]
                                          and not e.startswith("docs/")]:     # a document changes often; code decides
            hits = [f for f in last if f == p or f.startswith(p.rstrip("/") + "/")] if "*" not in p else []
            newest = max((last[f] for f in hits), default="")
            if newest > seen:
                out.append((newest, c, p))
                break
    out.sort(key=lambda x: (x[0], x[1]["id"]), reverse=True)
    for d, c, p in out[:n]:
        print(cut(f"{c['id']} verified {c.get('verified') or c['date']}, {p} changed {d}: {c['text']}", 300))
    print(f"-- {len(out)} claim(s) to verify again" + (f", {n} shown" if len(out) > n else ""))
    return 0


def cmd_brief(args):
    opt, words = options(args, {"--method": str, "--budget": int})
    if not words:
        print("usage: kb.py brief <topic words> [--method M] [--budget 3000]")
        return 2
    m = methods_arg(opt.get("--method"))
    budget, used, db = 4 * opt.get("--budget", 3000), 0, cache()
    scope = (m | {"common"}) if m else None

    def section(title, claims, share, full=False):
        nonlocal used
        room, first = min(budget - used, int(share * budget)), True
        for c in claims:
            lines = [setting_line(c) if c["type"] == "setting" else head(c)] + (["    " + cut(d, 260) for d in details(c)[1:]] if full else [])
            size = sum(len(l) + 1 for l in lines) + (len(title) + 4 if first else 0)
            if size > room:
                break
            if first:
                print("## " + title)
                first = False
            print("\n".join(lines))
            room -= size
            used += size
    print(f"# Brief: {' '.join(words)}" + (f" (method {opt['--method']})" if m else ""))
    print("Generated from the claim graph. " + LEGEND)
    used += 210
    rules = [c for c in search_claims(db, [], scope, ("rule",), None, "holds") if c.get("key_claim")]
    section("Rules that bind every task", rules, 0.2)
    seen = {c["id"] for c in rules}

    def pick(types, k):
        out = [c for c in search_claims(db, words, m, types, None, "holds") if c["id"] not in seen][:k]
        seen.update(c["id"] for c in out)
        return out
    near = [c["part"] for c in search_claims(db, words, m, None, None, "holds")[:12]]
    part = max(sorted(set(near)), key=near.count) if near else None

    def rest(types, k):
        """The claims of the part that the topic belongs to, also without a word of the query."""
        out = [c for c in search_claims(db, [], m, types, part, "holds") if c["id"] not in seen][:k] if part else []
        seen.update(c["id"] for c in out)
        return out
    top = {c["id"] for c in search_claims(db, words, m, None, None, "holds")[:15]}
    adj = {}
    for a, b, t, w in db.execute("select src, dst, type, weight from edge"):
        for x, y in ((a, b), (b, a)):
            if x in top and y not in top:
                adj[y] = max(adj.get(y, 0), w)

    def linked(types, k):
        """Claims that an edge connects with the best matches; the words of the topic need not be in them."""
        out = [json.loads(js) for i in sorted(adj, key=lambda i: (-adj[i], i))
               for js, in db.execute("select js from claim where id=? and status='holds'", (i,))]
        out = [c for c in out if c["type"] in types and c["id"] not in seen and (not m or c["method"] in scope)][:k]
        seen.update(c["id"] for c in out)
        return out
    section(f"Rules of the topic (part {part})", pick(("rule",), 4) + rest(("rule",), 6), 0.15)
    section("Settings", pick(("setting",), 6) + linked(("setting",), 4) + rest(("setting",), 2), 0.15)
    section("Decisions", pick(("decision",), 4) + linked(("decision",), 3), 0.13)
    section("What is known", pick(("result", "mechanism"), 10) + linked(("result", "mechanism"), 4), 0.25)
    cure = [(json.loads(a), json.loads(b)) for a, b in db.execute(
        "select a.js, b.js from edge e join claim a on a.id=e.src join claim b on b.id=e.dst where e.type='remedy_for' "
        "and a.status='holds' order by e.weight desc") if json.loads(b)["id"] in top | seen]
    if cure:
        print("## Remedies that exist (check the setting: not every remedy is in the method)")
        for a, b in cure[:5]:
            l = cut(f"{a['id']}: {a['text']} | cures {b['id']}: {b['text']}", 300)
            used += len(l) + 1
            print(l)
    failed = pick(("negative",), 10)
    if part and failed and not any(c["part"] == part for c in failed):
        failed = failed[:3]
        print(f"No failed route of the part {part} matches; the routes below come from other parts.")
    section("Routes that failed (closed only at 80 % or more with a mechanism; below that 'failed as built': run the overturning test)",
            failed, 0.32, True)
    sisters(db, words, m, ("negative",))
    section(f"Open (the topic, then the part {part})", pick(("open",), 5) + rest(("open",), 5), 0.15)
    print("## Pointers\nMore: kb.py why <id> | route <words> | find <words> | num <words>. "
          "Write each result as a claim (claims/README.md) in the commit of the result.")
    return 0


def cmd_methods(args):
    reg = registry()
    claims, edges = load_graph()
    for m, x in reg["methods"].items():
        n = {}
        for c in claims:
            if c["method"] == m:
                n[c["part"]] = n.get(c["part"], 0) + 1
        parts = ", ".join(f"{p} {n.get(p, 0)}" for p in x["parts"])
        print(cut(f"{m}: {x['title']} | {parts}" if n else f"{m}: {x['title']} | no claims yet", 400))
    for g, x in reg.get("groups", {}).items():
        print(f"{g} (group): {', '.join(x['methods'])}")
    print(f"-- {len(claims)} claims, {len(edges)} edges. Next: kb.py state <method> or <method>/<part>")
    return 0


# ---------------------------------------------------------------- the generated state pages
def order(c):
    return (not c.get("key_claim"), tuple(-int(x) for x in c["date"].split("-")), c["id"])


def section_lines(title, claims, k, fmt, hint):
    """A section with at most k claims, and the query that prints the rest."""
    if not claims:
        return []
    out = ["", f"## {title}", ""] + ["- " + fmt(c) for c in claims[:k]]
    if len(claims) > k:
        out.append(f"- {len(claims) - k} more: `{hint}`")
    return out


def settings_lines(claims):
    """The settings as running text: about five on a line."""
    if not claims:
        return []
    out, line = ["", "## Settings", ""], ""
    for c in claims:
        x = f"`{c['token']}` `{c.get('value', '')}` ({c['id'].split('-', 1)[1]})"
        if line and len(line) + len(x) > 300:
            out.append("- " + line)
            line = ""
        line += ("; " if line else "") + x
    return out + ["- " + line]


def st_line(c):
    n = f" [{c['number']}]" if c.get("number") and len(c["number"]) <= 60 else ""
    return cut(f"{c['text']}{n} ({' '.join(x for x in (c['id'], conf(c)) if x)})", 230)


def st_dec(c):
    return cut(f"{c['date']} {c['text']} ({c['id']})", 210)


def st_neg(c):
    return cut(f"{conf(c)} {c['text']} ({c['id']})", 210)


def frontmatter(title, desc, date):
    return ["---", f'title: "{title}"', f'description: "{desc}"', "kind: index", "status: settled", "part: all",
            "tags: [index, generated]", f"date: {date}", "---", f"# {title}", "", "[[index]] <- back", "",
            "GENERATED by `kb.py build` from `claims/`. Do not edit. " + LEGEND]


def groups_of(cs):
    live = sorted((c for c in cs if c["status"] == "holds"), key=order)
    neg = sorted((c for c in live if c["type"] == "negative"),
                 key=lambda c: (not c.get("key_claim"), -c.get("confidence", 0), c["id"]))
    return {"setting": [c for c in live if c["type"] == "setting"],
            "holds": [c for c in live if c["type"] in ("result", "mechanism", "rule")
                      and (c.get("confidence") is None or c["confidence"] >= HOLD)],
            "weak": [c for c in live if c["type"] in ("result", "mechanism", "rule")
                     and c.get("confidence") is not None and c["confidence"] < HOLD],
            "negative": neg, "open": [c for c in live if c["type"] == "open"],
            "decision": [c for c in live if c["type"] == "decision"],
            "gone": sorted((c for c in cs if c["status"] == "retracted"), key=order)}


def render(claims, edges):
    """{relative path: text} of every state page."""
    reg, pages = registry(), {}
    for m, x in reg["methods"].items():
        mine = [c for c in claims if c["method"] == m]
        if not mine:
            continue
        date = max(c["date"] for c in mine)
        for p, ptitle in x["parts"].items():
            cs = [c for c in mine if c["part"] == p]
            if not cs:
                continue
            g, h = groups_of(cs), f"--method {m} --part {p}"
            t = frontmatter(f"State: {x['title']}, {ptitle}", f"Generated state of {m}/{p}", date)
            t += settings_lines(g["setting"])
            t += section_lines("What holds", g["holds"], 7, st_line, f"kb.py find --type result,mechanism,rule {h}")
            t += section_lines("Below 80 %", g["weak"], 2, st_line, f"kb.py find --type mechanism {h}")
            t += section_lines("What failed (the overturning tests: `kb.py route`)", g["negative"], 8, st_neg, f"kb.py route {h}")
            t += section_lines("Retracted", g["gone"], 2, st_line, f"kb.py find --status retracted {h}")
            t += section_lines("Open", g["open"], 4, st_line, f"kb.py find --type open {h}")
            t += section_lines("Last decisions", g["decision"], 3, st_dec, f"kb.py find --type decision {h}")
            # the limit of 60 lines counts the text lines; blank lines carry nothing
            pages[f"state/{m}-{p}.md"] = "\n".join(t) + "\n"
        g = groups_of(mine)
        t = frontmatter(f"State: {x['title']}", f"Generated entry page of the method {m}", date)
        t += ["", *x.get("about", [])]
        key = lambda cs: [c for c in cs if c.get("key_claim")]
        t += settings_lines(key(g["setting"]))
        t += section_lines("What holds", key(g["holds"]), 9, st_line, f"kb.py find --method {m}")
        t += section_lines("What failed (the overturning tests: `kb.py route`)", key(g["negative"]), 9, st_neg, f"kb.py route <words> --method {m}")
        t += section_lines("Open", key(g["open"]), 6, st_line, f"kb.py find --type open --method {m}")
        t += section_lines("Last decisions", g["decision"], 4, st_dec, f"kb.py find --type decision --method {m}")
        t += ["", "## Parts", "", "- " + ", ".join(
            f"[[state/{m}-{p}|{p}]] ({sum(c['part'] == p for c in mine)})" for p in x["parts"]
            if any(c["part"] == p for c in mine)) + f": `kb.py state {m}/<part>`"]
        pages[f"state/{m}.md"] = "\n".join(t) + "\n"
    by = {c["id"]: c for c in claims}
    for name, x in reg.get("groups", {}).items():
        have = [m for m in x["methods"] if any(c["method"] == m for c in claims)]
        if not have or not x.get("page", True):
            continue
        date = max(c["date"] for c in claims if c["method"] in have)
        t = frontmatter(f"State: {x['title']}", f"Generated page across the methods of the group {name}", date)
        t += ["", *x.get("about", [])]
        for m in x["methods"]:
            r = reg["methods"][m]
            if m not in have:
                t += ["", f"## {r['title']} (`{m}`)", "", "- No claims yet. " + " ".join(r.get("about", []))]
                continue
            g = groups_of([c for c in claims if c["method"] == m])
            t += ["", f"## {r['title']} (`kb.py state {m}`)", "", f"- For: {r.get('role', '')}"]
            t += ["- Holds: " + st_line(c) for c in g["holds"][:3] if c.get("key_claim")]
            t += ["- Failed: " + st_neg(c) for c in g["negative"][:3] if c.get("key_claim")]
            t += ["- Open: " + st_line(c) for c in g["open"][:2] if c.get("key_claim")]
        cross = [e for e in edges if e["from"] in by and e["to"] in by
                 and by[e["from"]]["method"] != by[e["to"]]["method"]
                 and by[e["from"]]["method"] in have and by[e["to"]]["method"] in have]
        # links between two interface methods first; most links to `common` are rules
        cross.sort(key=lambda e: ("common" in (by[e["from"]]["method"], by[e["to"]]["method"]),
                                  -e["weight"], e["from"], e["to"]))
        if cross:
            t += ["", "## Connections between the methods", ""]
            t += [cut(f"- {e['from']} -{e['type']}-> {e['to']} ({e['weight']:g}): {e.get('why', '')}", 260)
                  for e in cross[:12]]
            if len(cross) > 12:
                t.append(f"- {len(cross) - 12} more in `edges/`")
        pages[f"state/{name}.md"] = "\n".join(t) + "\n"
    return pages


def cmd_build(args):
    claims, edges = load_graph()
    pages = render(claims, edges)
    os.makedirs(vpath("state"), exist_ok=True)
    for rel, text in pages.items():
        with open(vpath(rel), "w", encoding="utf-8") as f:
            f.write(text)
    for p in glob.glob(vpath("state", "*.md")):
        if os.path.relpath(p, VAULT).replace(os.sep, "/") not in pages:
            print(f"{p}: no source claims for this page; remove it")
    print(f"-- {len(pages)} state page(s) written")
    return 0


# ---------------------------------------------------------------- the validator
class Evidence:
    """Checks that a pointer to evidence resolves. Forms: 'STATUS 11.57 items 3-10', 'METHOD 8.1 ...',
    '<log>-log', 'note <vault path>', 'commit <hash>', 'session <date>', 'skill <path>', or a
    repository path (a glob is allowed) followed by free text."""

    def __init__(self):
        self.repo = repo_root()
        self.docs, self.logs, self.commits, self.paths = {}, {}, {}, {}
        self.shallow = os.path.isfile(os.path.join(self.repo, ".git", "shallow"))

    def sections(self, doc):
        if doc not in self.docs:
            out, p = {}, os.path.join(self.repo, doc + ".md")
            if os.path.isfile(p):
                key = None
                for line in open(p, encoding="utf-8"):
                    h = re.match(r"#{2,5} (\d+(?:\.\d+)*[a-z]?)\.? ", line)
                    if h:
                        key = h.group(1)
                        out.setdefault(key, set())
                    i = re.match(r"(\d+)\. ", line)
                    if i and key:
                        out[key].add(int(i.group(1)))
            self.docs[doc] = out
        return self.docs[doc]

    def lettered(self, key, item, ev):
        """True if the item number stands in more than one lettered block of the section."""
        texts = passages(re.sub(r" items? .*", "", ev) + f" item {item}", self.repo)
        return len(texts) > 1 and bool(passages(re.sub(r" items? .*", "", ev) + " A", self.repo)) and any(
            re.search(r"^\*\*A\. ", t[3], re.M) for t in passages(re.sub(r" items? .*", "", ev), self.repo))

    def log(self, name):
        if name not in self.logs:
            p = vpath(name + ".md")
            self.logs[name] = open(p, encoding="utf-8").read() if os.path.isfile(p) else ""
        return self.logs[name]

    def error(self, ev, cid):
        if not isinstance(ev, str) or not ev.strip():
            return "an empty pointer"
        m = re.match(r"(STATUS|METHOD) (\S+)(.*)", ev)
        if m:
            secs = self.sections(m.group(1))
            key = m.group(2).rstrip(",;:")
            if key not in secs:
                return f"{m.group(1)}.md has no section {key}"
            i = re.search(r"\bitems? ([\d, -]+)", m.group(3))
            if i:
                wanted = []
                for a, b in re.findall(r"(\d+)(?:\s*-\s*(\d+))?", i.group(1)):
                    wanted += [int(a), int(b or a)]
                bad = [] if re.match(r"\s+[A-Z]\b", m.group(3)) else [w for w in wanted if w not in secs[key]]
                if bad:
                    return f"{m.group(1)} {key} has no item {bad[0]}"
                if not re.match(r"\s+[A-Z]\d*\b", m.group(3)) and self.lettered(key, wanted[0], ev):
                    return f"the items of {m.group(1)} {key} stand in lettered blocks; name the block, for example '{m.group(1)} {key} K item {wanted[0]}'"
            if re.match(r"\s+[A-Z]\d*\b(?!\w)", m.group(3)) and not passages(ev, self.repo):
                return f"{m.group(1)} {key} has no block or item '{m.group(3).strip()}'"
            if m.group(3).strip() and not i and re.match(r"\s+row ", m.group(3)) and not passages(ev, self.repo):
                return f"{m.group(1)} {key} has no '{m.group(3).strip()}'"
            return None
        w = ev.split()
        if w[0] in LOGS:
            return None if cid in ID_RE.findall(self.log(w[0])) else f"no line of {w[0]}.md carries this id"
        if w[0] == "note":
            return None if len(w) > 1 and os.path.isfile(vpath(w[1] + ".md")) else f"the note does not exist: {ev}"
        if w[0] == "session":
            return None if len(w) > 1 and DATE.match(w[1]) else "write 'session YYYY-MM-DD'"
        if w[0] == "skill":
            return None if len(w) > 1 else "name the file of the skill"
        if w[0] == "commit":
            h = w[1] if len(w) > 1 else ""
            if not re.fullmatch(r"[0-9a-f]{7,40}", h):
                return "write 'commit <hash>'"
            if h not in self.commits:
                r = None if self.shallow else subprocess.run(
                    ["git", "-C", self.repo, "cat-file", "-e", h + "^{commit}"], capture_output=True)
                self.commits[h] = r is None or r.returncode == 0
            return None if self.commits[h] else f"no commit {h} in this repository"
        p = w[0].rstrip(",;")
        if p not in self.paths:
            full = os.path.join(self.repo, p)
            self.paths[p] = os.path.exists(full) or bool(glob.glob(full))
        lab = re.search(r"\bsec:[\w:.-]+", ev)
        if self.paths[p] and lab and p.endswith(".tex"):
            with open(os.path.join(self.repo, p), encoding="utf-8", errors="replace") as f:
                if "\\label{" + lab.group(0) + "}" not in f.read():
                    return f"{p} has no label {lab.group(0)}"
        return None if self.paths[p] else f"no file '{p}' (forms: STATUS n item k, METHOD n, a log, note, commit, session, path)"


def claim_errors(c, reg, ev):
    out, t = [], c.get("type")
    for k in REQUIRED:
        if k not in c or c[k] in ("", None, []):
            out.append(f"field '{k}' is missing or empty")
    for k in c:
        if k not in REQUIRED + OPTIONAL and k != "_file":
            out.append(f"unknown field '{k}'")
    if out:
        return out
    meth = reg["methods"].get(c["method"])
    if not meth:
        out.append(f"method '{c['method']}' is not in claims/methods.json")
    elif c["part"] not in meth["parts"]:
        out.append(f"part '{c['part']}' is not a part of {c['method']} ({', '.join(meth['parts'])})")
    if t not in TYPES:
        out.append(f"type '{t}' is not one of {', '.join(TYPES)}")
    if c["status"] not in STATUS:
        out.append(f"status '{c['status']}' is not one of {', '.join(STATUS)}")
    n = len(c["text"].split())
    if n > MAX_WORDS:
        out.append(f"the text has {n} words, the limit is {MAX_WORDS}")
    v = c.get("confidence")
    if t in ("negative", "mechanism") and v is None:
        out.append(f"a {t} needs a confidence")
    if v is not None and (isinstance(v, bool) or not isinstance(v, int) or not 0 <= v <= 100):
        out.append("confidence is a whole number from 0 to 100")
    elif t == "negative" and v is not None and v < 40:
        out.append("a negative below 40 % is a hypothesis: write it as 'open'")
    if t == "negative":
        for k in ("scope", "overturn"):
            if not c.get(k):
                out.append(f"a negative needs '{k}'")
        if not isinstance(c.get("confounders"), list):
            out.append("a negative needs the list 'confounders' (empty only if every known one had its own arm)")
    if t == "setting" and not c.get("token"):
        out.append("a setting needs 'token' and 'value'")
    if c["rated_by"] not in RATED:
        out.append(f"rated_by '{c['rated_by']}' is not one of {', '.join(RATED)}")
    if not isinstance(c["reviewed"], bool):
        out.append("reviewed is true or false")
    elif c["reviewed"] and c["rated_by"] != "supervisor":
        out.append("reviewed: true needs rated_by: supervisor (kb.py rate)")
    if c.get("checked") and not ROUND.match(str(c["checked"])):
        out.append("checked names a review round: round-NN")
    for k in ("date", "verified"):
        if c.get(k) and not DATE.match(str(c[k])):
            out.append(f"{k} is not YYYY-MM-DD")
    if not isinstance(c["evidence"], list):
        out.append("evidence is a list")
    else:
        for e in c["evidence"]:
            x = ev.error(e, c["id"])
            if x:
                out.append(f"evidence '{e}': {x}")
    if c.get("note") and not os.path.isfile(vpath(c["note"] + ".md")):
        out.append(f"the note {c['note']} does not exist")
    return out


def edge_errors(e, ids):
    out = []
    for k in ("from", "to", "type", "weight", "why"):
        if e.get(k) in (None, ""):
            out.append(f"field '{k}' is missing")
    if out:
        return out
    if e["type"] not in EDGE_TYPES:
        out.append(f"type '{e['type']}' is not one of {', '.join(EDGE_TYPES)}")
    if isinstance(e["weight"], bool) or not isinstance(e["weight"], (int, float)) or not 0 < e["weight"] <= 1:
        out.append("weight is above 0 and at most 1")
    if e["from"] == e["to"]:
        out.append("an edge from a claim to itself")
    for k in ("from", "to", "resolved_by"):
        if e.get(k) and e[k] not in ids:
            out.append(f"dangling edge: {k} '{e[k]}' does not exist")
    return out


def check_graph(pages=True):
    """Every problem of the claim graph, as '<file>: <message>'."""
    errors = []
    if not os.path.isdir(vpath("claims")):
        return errors
    claims, edges = load_graph(errors)
    reg, ev, ids = registry(), Evidence(), {}
    for c in claims:
        cid, where = c.get("id", "?"), c["_file"]
        if cid in ids:
            errors.append(f"{where}: the id {cid} is used two times")
        ids[cid] = c
        errors += [f"{where}: {cid}: {x}" for x in claim_errors(c, reg, ev)]
        if where.replace(os.sep, "/") != f"claims/{c.get('method')}/{c.get('part')}.jsonl":
            errors.append(f"{where}: {cid}: belongs in claims/{c.get('method')}/{c.get('part')}.jsonl")
    seen = set()
    for e in edges:
        tag = f"{e['_file']}: {e.get('from')} -> {e.get('to')}"
        errors += [f"{tag}: {x}" for x in edge_errors(e, ids)]
        k = (e.get("from"), e.get("to"), e.get("type"))
        if k in seen:
            errors.append(f"{tag}: the edge is there two times")
        seen.add(k)
        if e.get("type") == "supersedes" and ids.get(e.get("to"), {}).get("status") == "holds":
            errors.append(f"{tag}: 'supersedes', but the older claim has the status 'holds'; set its status to superseded, "
                          "or use remedy_for or contradicts if it still holds for its own scope")
        if e.get("from") in ids and e["_file"].replace(os.sep, "/") != f"edges/{ids[e['from']]['method']}.jsonl":
            errors.append(f"{tag}: belongs in edges/{ids[e['from']]['method']}.jsonl")
    for c in ids.values():
        s = c.get("superseded_by")
        if s and s not in ids:
            errors.append(f"{c['_file']}: {c['id']}: superseded_by '{s}' does not exist")
        if c.get("status") == "superseded" and not s:
            errors.append(f"{c['_file']}: {c['id']}: a superseded claim names its successor (superseded_by)")
        walk, hops = c, 0
        while walk and walk.get("status") == "superseded" and hops <= len(ids):
            walk, hops = ids.get(walk.get("superseded_by")), hops + 1
        if hops > len(ids):
            errors.append(f"{c['_file']}: {c['id']}: the chain superseded_by is a circle")
    for log in LOGS:
        for i, line in enumerate(ev.log(log).splitlines(), 1):
            m = re.search(r"· claim ([a-z0-9, -]+)$", line)
            for cid in ID_RE.findall(m.group(1)) if m else []:
                if cid not in ids:
                    errors.append(f"{log}.md:{i}: the claim {cid} does not exist")
                elif log not in [x.split()[0] for x in ids[cid].get("evidence", []) if x.strip()]:
                    errors.append(f"{log}.md:{i}: the claim {cid} does not name {log} as evidence")
    for p in sorted(glob.glob(vpath("numbers", "*.csv"))):
        rel = os.path.relpath(p, VAULT)
        with open(p, encoding="utf-8", newline="") as f:
            rd = csv.DictReader(f)
            if rd.fieldnames != NUM_COLS:
                errors.append(f"{rel}: the columns are {','.join(NUM_COLS)}")
                continue
            for i, r in enumerate(rd, 2):
                try:
                    float(r["value"])
                except (TypeError, ValueError):
                    errors.append(f"{rel}:{i}: the value '{r['value']}' is not a number")
                x = ev.error(r["source"] or "", "")
                if x:
                    errors.append(f"{rel}:{i}: source '{r['source']}': {x}")
    if pages and not errors:
        want = render(claims, edges)
        have = {os.path.relpath(p, VAULT).replace(os.sep, "/") for p in glob.glob(vpath("state", "*.md"))}
        for rel, text in want.items():
            n = sum(1 for x in text.split("\n---\n", 1)[1].splitlines() if x.strip())
            limit = 60 if rel.count("-") and rel[6:-3] not in list(reg["methods"]) + list(reg.get("groups", {})) else 80
            if n > limit:
                errors.append(f"{rel}: {n} lines, the limit is {limit}")
            if rel not in have or open(vpath(rel), encoding="utf-8").read() != text:
                errors.append(f"{rel}: differs from its source; run kb.py build")
        errors += [f"{rel}: a state page without source claims" for rel in sorted(have - set(want))]
    return errors


def warn_unchecked(claims):
    n = sum(not c.get("checked") and not c.get("reviewed") for c in claims)
    if n > UNCHECKED:
        print(f"WARNING: {n} claims were never checked against their evidence (limit {UNCHECKED}). Start a review round: "
              "skill method-knowledge-graph, section 'Review rounds'.")


def cmd_check(args):
    errors = check_graph()
    for e in errors:
        print(e)
    claims, edges = load_graph([])
    print(f"claim graph: {len(claims)} claims, {len(edges)} edges, {len(load_numbers())} numbers, "
          f"{len(errors)} problem(s)")
    warn_unchecked(claims)
    return 1 if errors else 0


# ---------------------------------------------------------------- writing
def dump(d, keys=None):
    keys = [k for k in (keys or ORDER) if k in d] + [k for k in d if k not in (keys or ORDER) and k != "_file"]
    return json.dumps({k: d[k] for k in keys}, ensure_ascii=False)


def write_jsonl(rel, rows):
    os.makedirs(os.path.dirname(vpath(rel)), exist_ok=True)
    tmp = vpath(rel) + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write("".join(dump(r) + "\n" for r in rows))
    os.replace(tmp, vpath(rel))


def record(c, new, why=None, round_=None):
    """Set the fields of a claim; the old values of the changed fields stay in 'history'."""
    old = {k: c.get(k) for k, v in new.items() if c.get(k) != v}
    if old:
        h = {"date": datetime.date.today().isoformat(), "old": old}
        h.update({k: v for k, v in (("why", why), ("round", round_)) if v})
        c["history"] = (c.get("history") or []) + [h]
    for k, v in new.items():
        if v is None:
            c.pop(k, None)
        else:
            c[k] = v
    if round_:
        c["checked"] = round_


def cmd_add(args):
    """Draft lines: a claim ('key' = a local name in place of 'id'; 'log_refs': ["negative-log:207"]), an
    edge ('from'/'to' = a key or an id), {"link": id, "log_refs": [...]}, or
    {"update": id, "set": {...}, "why": "...", "round": "round-NN"}: the old values go to 'history'; null removes a
    field. {"checked": [ids], "round": "round-NN"} records a check without a change. {"edge": [from, to, type],
    "set": {...} or null, "why": "..."} changes or removes an edge. Everything is validated first; on one error
    nothing is written."""
    opt, files = {"--dry": "--dry" in args}, [a for a in args if a != "--dry"]
    if len(files) != 1:
        print("usage: kb.py add <draft.jsonl> [--dry]")
        return 2
    lock = open(vpath("claims", ".lock"), "w")
    fcntl.flock(lock, fcntl.LOCK_EX)
    errors, reg = [], registry()
    draft = read_jsonl(files[0], errors)
    claims, edges = load_graph(errors)
    if errors:
        print("\n".join(errors))
        return 1
    ids = {c["id"]: c for c in claims}
    top = {}
    for cid in ids:
        a, n = cid.rsplit("-", 1)
        top[a] = max(top.get(a, 0), int(n))
    ev, keys, new, refs = Evidence(), {}, [], []
    memo = files[0] + ".ids.json"
    if os.path.isfile(memo):
        print(f"{memo} exists: this draft was added before; use a new file for new lines")
        return 1
    for i, d in enumerate(draft, 1):
        if any(k in d for k in ("from", "link", "update", "checked", "edge")):
            continue
        key = d.pop("key", None)
        x = reg["methods"].get(d.get("method"), {}).get("parts", {})
        if d.get("part") not in x:
            errors.append(f"line {i} ({key}): method '{d.get('method')}' or part '{d.get('part')}' is unknown")
            continue
        if "id" in d:
            errors.append(f"line {i}: the tool gives the id; use 'key'")
            continue
        a = f"{reg['methods'][d['method']].get('prefix', d['method'])}-{reg.get('abbr', {}).get(d['part'], d['part'])}"
        top[a] = top.get(a, 0) + 1
        d["id"] = f"{a}-{top[a]:04d}"
        if key:
            if key in keys:
                errors.append(f"line {i}: the key '{key}' is used two times")
            keys[key] = d["id"]
        d.setdefault("status", "holds")
        d.setdefault("rated_by", "agent")
        d.setdefault("reviewed", False)
        d["evidence"] = list(d.get("evidence") or [])
        for r in d.pop("log_refs", []):
            refs.append((i, r, d["id"]))
            if r.split(":")[0] not in d["evidence"]:
                d["evidence"].insert(0, r.split(":")[0])
        new.append((i, key, d))
        ids[d["id"]] = d
    ref = lambda v: keys.get(v, v)
    changed = {}
    for i, d in enumerate(draft, 1):
        cid = ref(d.get("link") or d.get("update") or "")
        if not cid:
            continue
        if cid not in ids:
            errors.append(f"line {i}: no claim '{cid}'")
            continue
        c = ids[cid]
        for r in d.get("log_refs", []):
            refs.append((i, r, cid))
            if r.split(":")[0] not in c["evidence"]:
                c["evidence"].append(r.split(":")[0])
        new_ = {k: ref(v) if k == "superseded_by" else v for k, v in (d.get("set") or {}).items()}
        bad = set(new_) & {"id", "history", "checked", "reviewed", "method", "part"}
        if bad:
            errors.append(f"line {i} ({cid}): the update cannot set {', '.join(sorted(bad))}")
            continue
        if "text" in new_ and new_["text"] != c["text"] and not d.get("why"):
            errors.append(f"line {i} ({cid}): a change of the text needs 'why'")
        record(c, new_, d.get("why"), d.get("round"))
        changed[cid] = i
    for i, d in enumerate(draft, 1):
        for cid in d.get("checked", []):
            if cid not in ids:
                errors.append(f"line {i}: no claim '{cid}'")
            else:
                ids[cid]["checked"] = d.get("round")
                changed[cid] = i
    logs = {}
    for i, r, cid in refs:
        name, _, no = r.partition(":")
        if name not in LOGS or not no.isdigit():
            errors.append(f"line {i}: log_refs has the form 'negative-log:207', not '{r}'")
            continue
        ls = logs.setdefault(name, ev.log(name).split("\n"))
        k = int(no) - 1
        if not 0 <= k < len(ls) or not ls[k].startswith("- "):
            errors.append(f"line {i}: {r} is not a log line")
            continue
        if cid not in ID_RE.findall(ls[k].rsplit("· claim ", 1)[1] if "· claim " in ls[k] else ""):
            ls[k] = ls[k].rstrip() + (", " if re.search(r"· claim [a-z0-9, -]+$", ls[k]) else " · claim ") + cid
    for name, ls in logs.items():
        ev.logs[name] = "\n".join(ls)
    for i, key, d in new:
        if d.get("superseded_by"):
            d["superseded_by"] = ref(d["superseded_by"])
        errors += [f"line {i} ({key}): {x}" for x in claim_errors(d, reg, ev)]
        if d.get("type") in ("negative", "mechanism") and (d.get("confidence") or 0) >= HOLD and not d.get("basis"):
            errors.append(f"line {i} ({key}): a confidence of {HOLD} or more needs 'basis': the meshes, the implementations, the "
                          "flows, and how the mechanism was measured (if you cannot name three meshes and a measurement, go lower)")
    for cid, i in changed.items():
        errors += [f"line {i} ({cid}): {x}" for x in claim_errors(ids[cid], reg, ev)]
    drop = []
    for i, d in enumerate(draft, 1):
        if "edge" not in d:
            continue
        e = next((e for e in edges if [e["from"], e["to"], e["type"]] == [ref(x) for x in d["edge"]]), None)
        if not e:
            errors.append(f"line {i}: no edge {d['edge']}")
        elif d.get("set") is None:
            drop.append(e)
        else:
            e.update(d["set"])
            errors += [f"line {i} (edge): {x}" for x in edge_errors(e, ids)]
            drop.append(None)
    edges = [e for e in edges if not any(e is x for x in drop)]
    have, newe = {(e["from"], e["to"], e["type"]) for e in edges}, []
    for i, d in enumerate(draft, 1):
        if "from" not in d:
            continue
        d["from"], d["to"] = ref(d["from"]), ref(d.get("to"))
        if d.get("resolved_by"):
            d["resolved_by"] = ref(d["resolved_by"])
        errors += [f"line {i} (edge): {x}" for x in edge_errors(d, ids)]
        if (d["from"], d["to"], d.get("type")) in have:
            errors.append(f"line {i} (edge): the edge exists")
        have.add((d["from"], d["to"], d.get("type")))
        newe.append(d)
    for c in ids.values():
        if c["status"] == "superseded" and c.get("superseded_by") not in ids:
            errors.append(f"{c['id']}: superseded, but superseded_by names no claim")
    if errors:
        print("\n".join(errors))
        print(f"-- {len(errors)} problem(s); nothing is written")
        return 1
    old = [(set(words_of(c["text"])), c) for c in claims]
    for i, key, d in new:
        w = set(words_of(d["text"]))
        for v, c in old:
            if len(w & v) > 0.7 * len(w | v):
                print(f"line {i} ({key}): near duplicate of {c['id']}: {c['text']}")
    for i, key, d in new:
        miss = missing_numbers(d, repo_root())
        if miss:
            print(f"line {i} ({key}): the cited evidence does not contain {', '.join(miss)}; check the number and the pointer")
    if opt.get("--dry"):
        print(f"-- valid: {len(new)} claim(s), {len(newe)} edge(s); nothing is written (--dry)")
        return 0
    allc = claims + [d for _, _, d in new]
    for f in sorted({(d["method"], d["part"]) for _, _, d in new}
                    | {(ids[c]["method"], ids[c]["part"]) for c in changed}):
        write_jsonl(f"claims/{f[0]}/{f[1]}.jsonl", [c for c in allc if (c["method"], c["part"]) == f])
    for m in sorted({ids[e["from"]]["method"] for e in (edges if drop else newe)} | {ids[e["from"]]["method"] for e in drop if e}):
        write_jsonl(f"edges/{m}.jsonl", [e for e in edges + newe if ids[e["from"]]["method"] == m])
    for name in logs:
        with open(vpath(name + ".md"), "w", encoding="utf-8") as f:
            f.write(ev.logs[name])
    with open(memo, "w", encoding="utf-8") as f:
        json.dump(keys, f, indent=1)
    for i, key, d in new:
        print(f"{key or i} -> {d['id']}")
    print(f"-- {len(new)} claim(s), {len(newe)} edge(s), {len(changed)} change(s), {len(refs)} log line(s). "
          "Before the commit: kb.py build")
    return 0


def cmd_rate(args):
    opt, w = options(args, {"--by": str, "--why": str})
    by = opt.get("--by", "supervisor")
    if len(w) != 2 or by not in RATED or not (w[1] == "keep" or w[1].isdigit() and int(w[1]) <= 100):
        print("usage: kb.py rate <id> <confidence|keep> [--by supervisor|main-session|agent] [--why <reason>]")
        return 2
    claims, _ = load_graph()
    c = next((c for c in claims if c["id"] == w[0]), None)
    if not c:
        print(f"no claim '{w[0]}'")
        return 1
    if w[1] != "keep":
        record(c, {"confidence": int(w[1])}, opt.get("--why"))
    c["rated_by"], c["reviewed"] = by, by == "supervisor"
    write_jsonl(c["_file"], [x for x in claims if x["_file"] == c["_file"]])
    print(head(c))
    return 0


def cmd_renumber(args):
    """Give new ids to own claims whose id another branch also gave to another claim (before a rebase)."""
    if len(args) != 1:
        print("usage: kb.py renumber <git ref, for example origin/main>")
        return 2
    repo = repo_root()
    rel = os.path.relpath(os.path.abspath(VAULT), repo).replace(os.sep, "/")
    git = lambda *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True).stdout
    base = git("merge-base", "HEAD", args[0]).strip()

    def at(ref):
        out = {}
        for f in git("ls-tree", "-r", "--name-only", ref, rel + "/claims").split("\n"):
            if f.endswith(".jsonl"):
                for line in git("show", f"{ref}:{f}").splitlines():
                    c = json.loads(line)
                    out[c["id"]] = c
        return out
    old, other = at(base), at(args[0])
    claims, _ = load_graph()
    top = {}
    for cid in list(other) + [c["id"] for c in claims]:
        a, n = cid.rsplit("-", 1)
        top[a] = max(top.get(a, 0), int(n))
    new = {}
    for c in claims:
        if c["id"] in other and c["id"] not in old and other[c["id"]]["text"] != c["text"]:
            a = c["id"].rsplit("-", 1)[0]
            top[a] += 1
            new[c["id"]] = f"{a}-{top[a]:04d}"
    if new:
        files = glob.glob(vpath("claims", "*", "*.jsonl")) + glob.glob(vpath("edges", "*.jsonl"))
        for p in files + [vpath(x + ".md") for x in LOGS if os.path.isfile(vpath(x + ".md"))]:
            text = open(p, encoding="utf-8").read()
            done = ID_RE.sub(lambda m: new.get(m.group(0), m.group(0)), text)
            if done != text:
                with open(p, "w", encoding="utf-8") as f:
                    f.write(done)
    for a, b in new.items():
        print(f"{a} -> {b}")
    print(f"-- {len(new)} id(s) changed" + ("; run kb.py build" if new else ""))
    return 0


def cmd_unconverted(args):
    total = 0
    for log in LOGS:
        if args and not log.startswith(args[0]):
            continue
        for i, l in enumerate(open(vpath(log + ".md"), encoding="utf-8"), 1):
            if re.match(r"- \d{4}-", l) and not re.search(r"· claim [a-z0-9, -]+$", l.rstrip()):
                total += 1
                if args and total <= 60:
                    print(cut(f"{log}:{i} {l}", 200))
    print(f"-- {total} log line(s) without a claim id")
    return 0


# ---------------------------------------------------------------- the notes and the logs
SKIP_DIRS = {".obsidian", ".quartz", "templates", "graph3d", "state", "claims", "edges", "numbers"}
LISTS = ("tags", "aliases", "code", "sources", "decided_by")


def frontmatter_of(text):
    if not text.startswith("---\n") or text.find("\n---\n", 4) < 0:
        return None, text
    end = text.find("\n---\n", 4)
    strip = lambda v: v[1:-1] if len(v) > 1 and v[0] == v[-1] and v[0] in "\"'" else v
    fm, key = {}, None
    for line in text[4:end].splitlines():
        m = re.match(r"^\s*-\s*(.*)$", line)
        if m and isinstance(fm.get(key), list):
            fm[key].append(strip(m.group(1).strip()))
            continue
        m = re.match(r"^([A-Za-z_]\w*):\s*(.*)$", line)
        if m:
            key, v = m.group(1), m.group(2).strip()
            if key in LISTS:
                inner = v[1:-1] if v.startswith("[") and v.endswith("]") else v
                fm[key] = [strip(x.strip()) for x in inner.split(",") if x.strip()]
            else:
                fm[key] = strip(v)
    return fm, text[end + 5:]


def load():
    notes, aliases = {}, {}
    for root, dirs, files in os.walk(VAULT):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS and not d.startswith(".")]
        for f in files:
            if not f.endswith(".md"):
                continue
            p = os.path.join(root, f)
            rel = os.path.relpath(p, VAULT)[:-3].replace(os.sep, "/")
            fm, body = frontmatter_of(open(p, encoding="utf-8").read())
            if fm:
                notes[rel] = {"fm": fm, "body": body, "path": p}
                for a in fm.get("aliases") or []:
                    aliases[str(a).lower()] = rel
    return notes, aliases


def text_of(x):
    fm = x["fm"]
    h = " ".join(str(fm.get(k, "")) for k in ("title", "description"))
    h += " " + " ".join(str(a) for a in (fm.get("aliases") or []))
    return h.lower(), x["body"].lower()


def summary(rel, x):
    fm = x["fm"]
    out = fm.get("outcome", "")
    tag = f"{fm.get('kind', '')}/{fm.get('status', '')}" + (f"/{out}" if out else "")
    return f"{rel}  [{tag}, {fm.get('date', '')}]\n    {fm.get('title', '')}\n    {fm.get('description', '')}"


def resolve(notes, aliases, name):
    name = name[:-3] if name.endswith(".md") else name
    if name in notes:
        return name
    hits = [r for r in notes if r.split("/")[-1] == name]
    if len(hits) == 1:
        return hits[0]
    return aliases.get(name.lower())


def cmd_search(args):
    kind = status = None
    negative = False
    n = 15
    words = []
    it = iter(args)
    for a in it:
        if a == "--kind":
            kind = next(it)
        elif a == "--status":
            status = next(it)
        elif a == "--negative":
            negative = True
        elif a == "-n":
            n = int(next(it))
        else:
            words.append(a.lower())
    notes, _ = load()
    ranked = []
    for rel, x in notes.items():
        fm = x["fm"]
        if kind and fm.get("kind") != kind:
            continue
        if status and fm.get("status") != status:
            continue
        if negative and fm.get("outcome") != "negative":
            continue
        head, body = text_of(x)
        if words and not all(w in head or w in body for w in words):
            continue
        score = sum(3 * head.count(w) + body.count(w) for w in words) if words else 0
        ranked.append((score, rel, x))
    ranked.sort(key=lambda r: (-r[0], r[1]))
    for score, rel, x in ranked[:n]:
        print(summary(rel, x))
    print(f"-- {len(ranked)} note(s) match" + (f", the first {n} shown" if len(ranked) > n else ""))


def cmd_show(args):
    notes, aliases = load()
    rel = resolve(notes, aliases, args[0]) if args else None
    if not rel:
        print(f"no note '{args[0] if args else ''}'; try: kb.py search <words>")
        return 1
    x = notes[rel]
    print(summary(rel, x))
    for k in ("decided_by", "date_settled", "code", "sources"):
        if x["fm"].get(k):
            print(f"    {k}: {x['fm'][k]}")
    body = x["body"]
    m = re.search(r"^(>.*(?:\n>.*)*)", body, re.M)
    verdict = m.group(1) if m else next((p for p in body.split("\n\n") if p.strip() and not p.startswith("#")), "")
    print("\nVERDICT\n" + verdict.strip())
    i = body.find("\n## Log")
    if i >= 0:
        print("\nLOG" + body[i + len("\n## Log"):].rstrip())
    print(f"\nfile: {os.path.relpath(x['path'])}")
    return 0


def cmd_log(name, args):
    notes, _ = load()
    body = notes.get(name, {}).get("body", "")
    words = [a.lower() for a in args]
    lines = [l for l in body.splitlines() if l.startswith("- ")]
    lines = [l for l in lines if all(w in l.lower() for w in words)]
    for l in lines:
        print(l)
    print(f"-- {len(lines)} line(s) in {name}.md")


def cmd_open(args):
    words = [a.lower() for a in args]
    notes, _ = load()
    hits = []
    for rel, x in sorted(notes.items()):
        if x["fm"].get("status") in ("open", "candidate") and x["fm"].get("kind") != "index":
            head, body = text_of(x)
            if all(w in head or w in body for w in words):
                hits.append(rel)
                print(summary(rel, x))
    print(f"-- {len(hits)} open or candidate note(s)")


def cmd_since(args):
    if not args or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", args[0]):
        print("usage: kb.py since YYYY-MM-DD")
        return 2
    since = args[0]
    notes, _ = load()
    rows = []
    for log in ("decision-log", "retraction-log", "negative-log"):
        for l in notes.get(log, {}).get("body", "").splitlines():
            m = re.match(r"- (\d{4}-\d{2}-\d{2})", l)
            if m and m.group(1) >= since:
                rows.append((m.group(1), log, l[2:]))
    for rel, x in notes.items():
        body = x["body"]
        i = body.find("\n## Log")
        if i < 0:
            continue
        for m in re.finditer(r"^### (\d{4}-\d{2}-\d{2})\s*\n(.*?)(?=^### |\Z)", body[i:], re.M | re.S):
            if m.group(1) >= since:
                text = " ".join(m.group(2).split())
                rows.append((m.group(1), rel, text[:240]))
    rows.sort()
    for d, where, text in rows:
        print(f"{d}  {where}: {text}")
    print(f"-- {len(rows)} entr(y/ies) since {since}")
    return 0


COMMANDS = {
    "src": cmd_src, "sample": cmd_sample, "state": cmd_state, "route": cmd_route, "find": cmd_find, "why": cmd_why, "num": cmd_num,
    "brief": cmd_brief, "review": cmd_review, "stale": cmd_stale, "verify": cmd_verify, "methods": cmd_methods,
    "add": cmd_add, "rate": cmd_rate, "unconverted": cmd_unconverted, "renumber": cmd_renumber, "build": cmd_build, "check": cmd_check,
    "search": cmd_search, "show": cmd_show, "open": cmd_open, "since": cmd_since,
    "negative": lambda a: cmd_log("negative-log", a), "decisions": lambda a: cmd_log("decision-log", a),
    "retractions": lambda a: cmd_log("retraction-log", a),
}


def main():
    global VAULT
    argv = sys.argv[1:]
    if "--vault" in argv:
        i = argv.index("--vault")
        VAULT = os.path.abspath(argv[i + 1])
        del argv[i:i + 2]
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    if argv[0] not in COMMANDS:
        near = difflib.get_close_matches(argv[0], COMMANDS, 3, 0.4)
        print(f"unknown command '{argv[0]}'" + (f"; do you mean {', '.join(near)}?" if near else "")
              + f" The commands: {', '.join(COMMANDS)}. Help: kb.py --help")
        return 2
    return COMMANDS[argv[0]](argv[1:])


if __name__ == "__main__":
    try:
        sys.exit(main() or 0)
    except BrokenPipeError:
        sys.exit(0)
