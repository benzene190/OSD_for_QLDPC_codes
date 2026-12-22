"""Quick regression checks for the public BB144 replication fixtures."""
import collections
import csv
from pathlib import Path
import sys
import unittest

BASE = Path(__file__).resolve().parents[1] / "replication"
DATA = BASE / "results"
sys.path.insert(0, str(BASE))
import bb144_compare as bb
import heuristics


def syndrome(e):
    return sum((bb.wt(e & check) % 2) << j for j, check in enumerate(bb.Z))


class TestBB144(unittest.TestCase):
    def test_quantum_code(self):
        self.assertEqual((len(bb.pX), len(bb.pZ), len(bb.logical)), (66, 66, 12))
        self.assertTrue(all(syndrome(g) == 0 for g in bb.X))
        self.assertTrue(all(syndrome(g) == 0 for g in bb.V))
        self.assertEqual(len(set(bb.V)), 3082)
        for g in bb.G:
            for stabilizer in bb.X[:2]:
                self.assertEqual(bb.red(g), bb.red(g ^ stabilizer))

    def test_published_structure(self):
        expected = [(899, 241, 823), (672, 635, 0), (899, 635, 0), (3082, 635, 0)]
        self.assertEqual([bb.coverage(x) for x in (bb.A, bb.F, bb.B, bb.C)], expected)
        self.assertEqual({bb.signature[i] for i in bb.B}, set(bb.signature))

    def test_six_lists_and_tie_order(self):
        expected = dict(A=bb.A, F=bb.F, B=bb.B, C=bb.C,
                        E_approx=heuristics.make_E(), E2_approx=heuristics.make_E2())
        saved = collections.defaultdict(list)
        with (DATA / "lists.csv").open(newline="") as f:
            for r in csv.DictReader(f):
                j = int(r["index"])
                saved[r["list"]].append(j)
                self.assertEqual(int(r["X_displacement_hex"], 16), bb.V[j])
                self.assertEqual(int(r["class_key_hex"], 16), bb.signature[j])
        self.assertEqual(dict(saved), expected)

    def test_samples_and_replay(self):
        # A few inputs from every split test both data generation and scoring.
        counts = collections.Counter()
        train = {12345: 2000}
        test = dict.fromkeys(range(7777, 7787), 5000)
        streams = {s: bb.shots(s, 8) for s in {**train, **test}}
        with (DATA / "simulated.csv").open(newline="") as f:
            for r in csv.DictReader(f):
                seed, trial = int(r["seed"]), int(r["trial"])
                self.assertEqual(r["split"], "train" if seed in train else "test")
                self.assertEqual(trial, counts[seed])
                counts[seed] += 1
                if trial >= 8:
                    continue
                error = int(r["x_error_hex"], 16)
                u, label = next(streams[seed])
                self.assertEqual(int(r["syndrome_hex"], 16), syndrome(error))
                self.assertEqual(syndrome(u), syndrome(error))
                self.assertEqual(bb.red(error ^ u), label)
                self.assertEqual(int(r["class_key_hex"], 16), label)
                scores = bb.score_vec(u)
                for L in (bb.A, bb.F, bb.B, bb.C):
                    correction = u ^ bb.V[min(L, key=scores.__getitem__)]
                    self.assertEqual(bb.red(error ^ correction) == 0,
                                     bb.choose(L, scores) == label)
        self.assertEqual(dict(counts), {**train, **test})

    def test_paired_counts(self):
        with (DATA / "main.csv").open(newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([r["seed"] for r in rows], [str(i) for i in range(7777, 7787)] + ["all"])
        for k in rows[-1]:
            if k != "seed":
                self.assertEqual(int(rows[-1][k]), sum(int(r[k]) for r in rows[:-1]))
        for r in rows:
            for name in "AFBC":
                self.assertEqual(int(r[name + "_wrong"]),
                                 int(r[name + "_miss"]) + int(r[name + "_sel"]))
            self.assertEqual(r["F_miss"], r["B_miss"])
            self.assertEqual(r["B_miss"], r["C_miss"])
            self.assertEqual(int(r["B_wrong"]) - int(r["C_wrong"]),
                             int(r["B_wrong_C_right"]) - int(r["B_right_C_wrong"]))
        self.assertEqual([int(rows[-1][k]) for k in ("N", "B_wrong", "C_wrong")],
                         [50000, 5663, 1778])
        with (DATA / "heuristics.csv").open(newline="") as f:
            variants = list(csv.DictReader(f))
        self.assertEqual([r["list"] for r in variants], ["B", "E_approx", "E2_approx"])
        for r in variants:
            self.assertEqual(int(rows[0]["B_wrong"]) - int(r["wrong"]),
                             int(r["B_wrong_list_right"]) - int(r["B_right_list_wrong"]))


if __name__ == "__main__":
    unittest.main()
