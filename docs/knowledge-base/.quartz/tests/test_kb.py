#!/usr/bin/env python3
"""Unit tests of the claim graph on a toy vault: python3 docs/knowledge-base/.quartz/tests/test_kb.py"""
import contextlib
import io
import json
import os
import sys
import tempfile
import time
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import kb  # noqa: E402


def neg(key, text, **kw):
    d = {"key": key, "method": "toy", "part": "advection", "type": "negative", "text": text, "confidence": 85, "basis": "three meshes",
         "scope": {"mesh": "N 32"}, "confounders": ["one implementation"], "overturn": "a one-sided stencil",
         "evidence": ["STATUS 1.2 items 1-2"], "date": "2026-01-02"}
    d.update(kw)
    return d


class Toy(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.old = kb.VAULT
        repo = self.tmp.name
        kb.VAULT = os.path.join(repo, "docs", "knowledge-base")
        for d in ("claims", ".quartz", "numbers"):
            os.makedirs(kb.vpath(d))
        os.makedirs(os.path.join(repo, ".git"))
        self.write("claims/methods.json", json.dumps({
            "abbr": {"advection": "adv"},
            "methods": {"toy": {"title": "Toy", "parts": {"advection": "transport", "cost": "cost"}},
                        "other": {"title": "Other", "parts": {"advection": "transport"}}},
            "groups": {"all": {"title": "All", "methods": ["toy", "other"]}}}))
        self.write("negative-log.md", "# log\n\n- 2026-01-02 · a route\n- 2026-01-03 · another route\n")
        self.write("../../STATUS.md", "## 1. Head\n### 1.2 Section\n\n1. one\n2. two\n")

    def tearDown(self):
        kb.VAULT = self.old
        self.tmp.cleanup()

    def write(self, rel, text):
        with open(kb.vpath(rel), "w", encoding="utf-8") as f:
            f.write(text)

    def run_cmd(self, f, *args):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = f(list(args))
        return rc, out.getvalue()

    def add(self, *rows, name="d.jsonl"):
        p = os.path.join(self.tmp.name, name)
        with open(p, "w", encoding="utf-8") as f:
            f.write("".join(json.dumps(r) + "\n" for r in rows))
        return self.run_cmd(kb.cmd_add, p)

    def good(self):
        return self.add(
            neg("a", "A harmonic far field loses the exact translation.", log_refs=["negative-log:3"], key_claim=True),
            neg("b", "A clip of psi raises the volume error.", confidence=60),
            {"key": "c", "method": "other", "part": "advection", "type": "result", "text": "The transport is exact in the translation.",
             "evidence": ["STATUS 1.2"], "date": "2026-01-02"},
            {"from": "a", "to": "c", "type": "contradicts", "weight": 0.5, "why": "the band edge"},
            {"from": "b", "to": "a", "type": "same_mechanism", "weight": 0.4, "why": "extrapolation"})

    def test_add_query_build(self):
        rc, out = self.good()
        self.assertEqual(rc, 0, out)
        self.assertIn("a -> toy-adv-0001", out)
        self.assertIn("a route · claim toy-adv-0001", open(kb.vpath("negative-log.md")).read())
        self.run_cmd(kb.cmd_build)
        self.assertEqual(kb.check_graph(), [])
        out = self.run_cmd(kb.cmd_route, "harmonic", "far", "field")[1]
        self.assertIn("85%?", out)
        self.assertIn("overturn: a one-sided stencil", out)
        self.assertNotIn("clip", out)
        self.assertNotIn("toy-adv", self.run_cmd(kb.cmd_route, "harmonic", "--method", "other")[1])
        out = self.run_cmd(kb.cmd_why, "other-adv-0001", "--depth", "2")[1]
        self.assertIn("<-contradicts- 0.5 toy-adv-0001", out)
        self.assertIn("same_mechanism", out)
        self.assertNotIn("same_mechanism", self.run_cmd(kb.cmd_why, "other-adv-0001", "--depth", "1")[1])
        self.assertIn("harmonic", self.run_cmd(kb.cmd_state, "toy")[1])
        self.assertIn("exact in the translation", self.run_cmd(kb.cmd_state, "all")[1] +
                      self.run_cmd(kb.cmd_state, "other/advection")[1])

    def test_generated_page_must_match(self):
        self.good()
        self.assertTrue(any("run kb.py build" in e for e in kb.check_graph()))

    def test_nothing_is_written_on_an_error(self):
        for bad in (dict(confidence=None), dict(basis=None), dict(confidence=30), dict(text="word " * 26), dict(overturn=""),
                    dict(evidence=["STATUS 9.9"]), dict(evidence=["STATUS 1.2 item 7"]), dict(evidence=["no/such.file"]),
                    dict(log_refs=["negative-log:1"]), dict(part="nope"), dict(reviewed=True), dict(colour="red")):
            rc, out = self.add(neg("a", "A route.", **bad) if "text" not in bad else neg("a", **bad))
            self.assertEqual(rc, 1, (bad, out))
            self.assertEqual(kb.load_graph()[0], [])

    def test_dangling_edge_and_duplicate(self):
        rc, out = self.add(neg("a", "A route."), {"from": "a", "to": "toy-adv-0099", "type": "supports", "weight": 1, "why": "x"})
        self.assertEqual(rc, 1)
        self.assertIn("dangling", out)
        self.good()
        p = kb.vpath("claims/toy/advection.jsonl")
        line = open(p).readline()
        with open(p, "a") as f:
            f.write(line)
        self.assertTrue(any("used two times" in e for e in kb.check_graph(False)))

    def test_update_supersedes(self):
        self.good()
        rc, out = self.add(neg("n", "A new form of the far field also fails."),
                           {"update": "toy-adv-0001", "set": {"status": "superseded", "superseded_by": "n"}},
                           {"link": "toy-adv-0002", "log_refs": ["negative-log:4"]}, name="e.jsonl")
        self.assertEqual(rc, 0, out)
        self.assertIn("SUPERSEDED by toy-adv-0003", self.run_cmd(kb.cmd_why, "toy-adv-0001")[1])
        self.assertIn("0 log line(s)", self.run_cmd(kb.cmd_unconverted, "negative")[1])

    def test_review(self):
        self.good()
        self.assertIn("2 rating(s)", self.run_cmd(kb.cmd_review)[1])
        self.run_cmd(kb.cmd_rate, "toy-adv-0001", "70")
        out = self.run_cmd(kb.cmd_review)[1]
        self.assertIn("1 rating(s)", out)
        self.assertEqual({c["id"]: c for c in kb.load_graph()[0]}["toy-adv-0001"]["confidence"], 70)

    def test_check_round(self):
        self.good()
        rc, out = self.add({"update": "toy-adv-0001", "set": {"text": "A harmonic far field loses the exact rotation.", "confidence": 60},
                            "why": "the source says rotation", "round": "round-01"},
                           {"checked": ["other-adv-0001"], "round": "round-01"},
                           {"edge": ["toy-adv-0002", "toy-adv-0001", "same_mechanism"], "set": None, "why": "not shown"},
                           {"edge": ["toy-adv-0001", "other-adv-0001", "contradicts"], "set": {"weight": 0.7}}, name="f.jsonl")
        self.assertEqual(rc, 0, out)
        claims, edges = kb.load_graph()
        c = {x["id"]: x for x in claims}
        self.assertEqual(c["toy-adv-0001"]["history"][0]["old"]["text"], "A harmonic far field loses the exact translation.")
        self.assertEqual([e["weight"] for e in edges], [0.7])
        self.run_cmd(kb.cmd_build)
        self.assertEqual(kb.check_graph(), [])
        out = self.run_cmd(kb.cmd_route, "harmonic")[1]
        self.assertIn("60%*", out)
        self.assertIn("(result*)", self.run_cmd(kb.cmd_find, "exact")[1])
        self.assertIn("60%?", self.run_cmd(kb.cmd_find, "clip")[1])
        rc, out = self.run_cmd(kb.cmd_sample, "round-02", "-n", "9", "--reviewers", "2", "--recheck", "1")
        self.assertIn("1 of 1 claims", out)
        rc, out = self.add({"from": "toy-adv-0002", "to": "toy-adv-0001", "type": "supersedes", "weight": 1, "why": "x"}, name="h.jsonl")
        self.assertTrue(any("still holds for its own scope" in e for e in kb.check_graph(False)))
        text = open(kb.vpath(".quartz/review/round-02/sample.txt")).read()
        self.assertIn("reviewer-1: toy-adv-0002\nreviewer-2: ", text)
        self.assertEqual(self.add({"update": "toy-adv-0002", "set": {"text": "Another fact."}}, name="g.jsonl")[0], 1)

    def test_src(self):
        self.good()
        out = self.run_cmd(kb.cmd_src, "toy-adv-0001")[1]
        self.assertIn("STATUS.md:4-4\n1. one", out)
        self.assertIn("negative-log.md:3-3", out)
        self.assertIn("scope: mesh: N 32", out)

    def test_file_passage(self):
        r = kb.repo_root()
        for f, t in (("a.tex", "\\section{A}\nx\n\\section{B}\\label{sec:b}\ny 12\n\\section{C}\nz"),
                     ("p.md", "## 1 A\nx\n### 1.2 B\ny 12\n## 2 C\nz"), ("s.html", "<section>\n<h2>A</h2>\n</section>\n<section>\n<h2>B b</h2>\ny 12\n</section>")):
            with open(os.path.join(r, f), "w") as h:
                h.write(t)
        for ev in ("a.tex sec:b", "p.md section 1.2", "s.html slide 'B b'"):
            (_, a, b, t), = kb.file_passage(ev, r)
            self.assertIn("y 12", t, ev)
            self.assertNotIn("x", t, ev)

    def test_verify(self):
        self.write("../../STATUS.md", "## 1. Head\n### 1.2 Section\n\n1. one 0.1234\n2. two 5.6 %\n")
        self.add(neg("a", "A route.", number="0.123 and 5.6 % at N = 64"), neg("b", "Another path.", number="0.77 of it"))
        out = self.run_cmd(kb.cmd_verify)[1]
        self.assertIn("toy-adv-0002? not in the evidence: 0.77", out)
        self.assertNotIn("toy-adv-0001", out)

    def test_num(self):
        self.write("numbers/toy.csv", ",".join(kb.NUM_COLS) + "\nshape error at T,1.5e-3,V0,shear,N 64,plain,2026-01-02,STATUS 1.2\n"
                   "shape error at T,1.5e-4,V0,shear,N 128,plain,2026-01-02,STATUS 1.2\n")
        out = self.run_cmd(kb.cmd_num, "shape", "shear", "64")[1]
        self.assertIn("N 64: 1.5e-3", out)
        self.assertNotIn("128", out)
        self.assertIn("N 64: 1.5e-3, 128: 1.5e-4", self.run_cmd(kb.cmd_num, "shape", "error", "at", "T")[1])
        self.assertEqual(kb.check_graph(False), [])
        self.write("numbers/toy.csv", ",".join(kb.NUM_COLS) + "\nx,abc,V0,shear,N 64,plain,2026-01-02,STATUS 1.2\n")
        self.assertEqual(len(kb.check_graph(False)), 1)

    def test_budget_and_limits(self):
        rows = [neg(f"k{i}", f"Route number {i} of the far field fails in the shear flow.") for i in range(900)]
        self.assertEqual(self.add(*rows)[0], 0)
        t = time.time()
        out = self.run_cmd(kb.cmd_brief, "far", "field", "--method", "toy", "--budget", "1000")[1]
        self.assertLess(time.time() - t, 5)
        self.assertLess(len(out), 4000)
        self.assertLessEqual(len(self.run_cmd(kb.cmd_route, "far", "field", "-n", "99")[1].splitlines()), 65)
        self.run_cmd(kb.cmd_build)
        self.assertEqual(kb.check_graph(), [])
        self.assertLessEqual(len(self.run_cmd(kb.cmd_state, "toy/advection")[1].splitlines()), 60)


if __name__ == "__main__":
    unittest.main(warnings="ignore")
