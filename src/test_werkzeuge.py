"""Kleine Gegenproben für die Veröffentlichung. Keine Prozesse werden beendet."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from gradlisten import groups, reference_lists
import speicherwache as watch
from v23_paket import archive


class Pruefpakete(unittest.TestCase):
    def test_lizenzen_und_anleitungen(self):
        with tempfile.TemporaryDirectory() as folder:
            target = Path(folder) / "paket.zip"
            for only in (True, False):
                with self.subTest(nur_pruefer=only), ZipFile(archive(target, only)) as z:
                    files = {n.removeprefix("Vierfarbenbeweis/") for n in z.namelist()}
                    self.assertTrue({"LICENSE", "LICENSE-CONTENT.md", "README.md", "LESEN.md"} <= files)
                    self.assertEqual("Vierfarbenbeweis.pdf" in files, not only)
                    self.assertEqual("third-party/DejaVu.txt" in files, not only)
                    self.assertFalse({"daten/regeln", "L_42"} & files)


class Gradlisten(unittest.TestCase):
    def test_teilmengen(self):
        parts = reference_lists()
        self.assertEqual(len(parts), 8)
        for degree, subset in parts.items():
            with self.subTest(degree=degree):
                blocks = subset.strip().split("\n\n")
                for i, block in enumerate(blocks, 1):
                    number, header, _ = block.split("\n", 2)
                    self.assertEqual(int(number), i)
                    self.assertEqual(header.split()[2:], ["0", "0"])

    def test_unvollstaendig(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "gradlisten.json"
            path.write_text('{"5": [1]}')
            with self.assertRaises(ValueError):
                groups([1], path)
        with self.assertRaises(ValueError):
            groups([1])


class Speicherwache(unittest.TestCase):
    def test_verzeichnisgrenzen(self):
        root = watch.PROJECT
        self.assertTrue(watch.in_project(str(root / "src")))
        self.assertFalse(watch.in_project(str(root) + "-alt"))
        self.assertFalse(watch.in_project(str(root / ".." / "anderes-projekt")))
        self.assertFalse(watch.in_project(""))

    def test_verzeichnis_erneut_pruefen(self):
        rows = [(123, 3.0, "python3 beispiel.py")]
        with (patch.object(watch, "python_processes", return_value=rows),
              patch.object(watch, "cwd_of", side_effect=[str(watch.PROJECT), ""]),
              patch.object(watch, "log"), patch.object(watch.time, "sleep"),
              patch.object(watch.os, "kill") as kill):
            watch.stop(rows, "Test")
            kill.assert_called_once_with(123, watch.signal.SIGTERM)


if __name__ == "__main__":
    unittest.main()
