"""Kleine Regressionstests für die Normierung der beiden Zählvektoren."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix

from v22_dualitaet import kempe, solve, weights
from v22_staerker import counts, fillings, save_result


class Dualitaet(unittest.TestCase):
    def test_teilrechnung_und_fehler_erhalten_vergleichsdatei(self):
        with tempfile.TemporaryDirectory() as folder, patch("v22_staerker.RESULTS", Path(folder)):
            original = Path(folder) / "zahlen.json"
            original.write_text("[]")
            save_result("zahlen", (6, 6), [1])
            self.assertTrue((Path(folder) / "zahlen_6_6.json").is_file())
            with self.assertRaises(ValueError):
                save_result("zahlen", (7, 7), [float("nan")])
            self.assertEqual(original.read_text(), "[]")
            save_result("zahlen", (7, 7), {})
            self.assertEqual(original.read_text(), "{}")

    def test_zweiter_block_nach_hilfsvariablen(self):
        # Ein Typ und eine Blockvariable, gekoppelt durch n = z.
        # min 2a - b unter 3(a + b) = 1 hat die Lösung a=0, b=1/3.
        matrix = csr_matrix([[1., -1.]])
        value, status = solve(5, matrix, 1, 1, np.array([3.]),
                              np.array([1.]), [], 4, "frei")
        self.assertEqual(status, 0)
        self.assertAlmostEqual(value, -1 / 3)

    def test_fuenferrad(self):
        k = 5
        edges = [(i, (i + 1) % k) for i in range(k)] + [(i, k) for i in range(k)]
        target = counts(k, 1, edges)[0]
        gens = list(fillings(k, 0)[0].values())
        for d, denominator in ((4, 140), (5, 130)):
            with self.subTest(d=d):
                value, status = solve(k, *kempe(k), weights(k)[0], target, gens, d, "frei")
                self.assertEqual(status, 0)
                self.assertAlmostEqual(value, -1 / denominator)


if __name__ == "__main__":
    unittest.main()
