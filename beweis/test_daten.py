"""Kleine Tests der Datenformate ausserhalb des eigenständigen Prüfpakets."""
import io
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import deckung
import vorbereiten as V


class Regeln(unittest.TestCase):
    def test_lese_raw_und_archiv(self):
        raw = b"1 5 6\n"
        template = b"Kopf\n" + V.MARKER + b"Zusatz\n"
        expected = b"Kopf\n1 5 6\nZusatz\n"
        stream = io.BytesIO()
        with tarfile.open(fileobj=stream, mode="w:gz") as archive:
            item = tarfile.TarInfo("./anc/L_42")
            item.size = len(raw)
            archive.addfile(item, io.BytesIO(raw))
        with patch.object(V, "BASE_SHA", V.digest(raw)), patch.object(V, "RULES_SHA", V.digest(expected)):
            self.assertEqual(V.combine(raw.replace(b"\n", b"\r\n"), template), expected)
            self.assertEqual(V.combine(stream.getvalue(), template), expected)
            with self.assertRaises(ValueError):
                V.combine(raw, template + V.MARKER)
            with self.assertRaises(ValueError):
                V.combine(raw, template + b"falsch")

    def test_bestehende_fremde_regeln(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "regeln"
            path.write_bytes(b"abweichend")
            with self.assertRaisesRegex(ValueError, "bleibt unverändert"):
                V.check_rules(path)
            self.assertEqual(path.read_bytes(), b"abweichend")


class HistorischeDaten(unittest.TestCase):
    def test_doppelte_nummer(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test.jobs"
            path.write_text("7 0 0 0\n7 0 0 0\n")
            with self.assertRaisesRegex(ValueError, "doppelter"):
                deckung.read_jobs(path)

    def test_zuordnung(self):
        jobs = deckung.read_jobs(deckung.WORK / "p797.jobs")
        rows = deckung.read_res(deckung.WORK / "p797.res")
        params = {797: [797, 12, 468, 24, 620, 40911, 80304726, 124542, 3433, 5448]}
        deckung.validate("p797", jobs, rows, params)
        for field in ("id", "ring", "steps", "damping", "reps", "orbits", "expected", "total"):
            with self.subTest(field=field), self.assertRaises(ValueError):
                deckung.validate("p797", jobs, [{**rows[0], field: -1}], params)
        with self.assertRaises(ValueError):
            deckung.validate("p797", jobs, [], params)


if __name__ == "__main__":
    unittest.main()
