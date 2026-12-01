import csv
import tempfile
import unittest
from pathlib import Path

from src.dev.spectral_lib_matcher import main


def spectrum(scan, precursor_mass):
    return (
        f"BEGIN IONS\nSCANS={scan}\nPEPMASS={precursor_mass}\nCHARGE=1+\n"
        "20 100\n30 100\n40 100\n50 100\n60 100\n70 100\n80 100\nEND IONS\n"
    )


class SpectralLibraryMatcherTest(unittest.TestCase):
    def test_reports_matches_regardless_of_query_and_library_positions(self):
        with tempfile.TemporaryDirectory() as directory:
            query = Path(directory, "query.mgf")
            library = Path(directory, "library.mgf")
            output = Path(directory, "matches.tsv")
            query.write_text(spectrum(17, 200) + spectrum(42, 200))
            library.write_text(spectrum(1, 200) + spectrum(2, 200) + spectrum(3, 300))

            main(str(query), str(library), 0.01, 0.01, 0.2, 6, str(output))

            with output.open() as table:
                pairs = [(int(row["feature_id"]), int(row["reference_id"]))
                         for row in csv.DictReader(table, delimiter="\t")]
            self.assertCountEqual(pairs, [(17, 1), (17, 2), (42, 1), (42, 2)])
