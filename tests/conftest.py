"""Synthetic MCMS-style export with a pedigree whose answers are known by hand.

No real colony data is used in the tests.

Pedigree (line TEST unless stated):

    TEST1.1a  M  Cre:Het, no recorded parents, born 2019 (transgenic founder)
    M00000002 F  fresh WT C57BL/6J
    M00000003 F  fresh WT C57BL/6J
    TEST2.1a/b    = TEST1.1a x M00000002          F=0      drift 1
    TEST3.1a/b    = TEST2.1a x TEST2.1b (sibs)    F=0.25   drift 2
    TEST4.1a/b    = TEST3.1a x TEST3.1b (sibs)    F=0.375  drift 3
    TEST5.1a      = TEST4.1a x TEST4.1b (sibs)    F=0.5    drift 4
    TEST6.1a      = TEST4.1a x M00000003 (backcross)  F=0  drift 2.5
    TEST7.1a      = TEST2.1a x TEST3.1b (father x daughter; her mother is his sister)
                                                   F=0.375  drift 2.5
    TEST8.1a      = OTHR1.1a (not in export) x TEST2.1b  F=0  drift 1.5
    M00000009     GGCB stock colony WT (excluded colony)
"""
import csv
import pytest

COLUMNS = [
    "Animal Name", "Birth Date", "Arrival Date", "Created Date", "Death Date", "Sex",
    "Life Status", "Fate", "Genotype", "Father Name", "Mother Name", "Colony Prefix",
    "Colony Name", "Genetic Background", "Current Mating", "Current Mating Start Date", "Cage",
]

B6 = "C57BL/6J"
ROWS = [
    # name, dob, arrival, sex, status, genotype, father, mother, prefix, mating
    ("TEST1.1a", "01-Jan-2019", "", "Male", "Dead", "Cre:Het", "", "", "TEST", ""),
    ("M00000002", "01-Jan-2023", "01-Mar-2023", "Female", "Dead", "WT", "", "", "TEST", ""),
    ("M00000003", "01-Jan-2024", "01-Mar-2024", "Female", "Dead", "WT", "", "", "TEST", ""),
    ("TEST2.1a", "01-Jun-2023", "", "Male", "Dead", "Cre:Het", "TEST1.1a", "M00000002", "TEST", ""),
    ("TEST2.1b", "01-Jun-2023", "", "Female", "Dead", "Cre:Het", "TEST1.1a", "M00000002", "TEST", ""),
    ("TEST3.1a", "01-Oct-2023", "", "Male", "Dead", "Cre:Het", "TEST2.1a", "TEST2.1b", "TEST", ""),
    ("TEST3.1b", "01-Oct-2023", "", "Female", "Dead", "Cre:Het", "TEST2.1a", "TEST2.1b", "TEST", ""),
    ("TEST4.1a", "01-Feb-2024", "", "Male", "Dead", "Cre:Het", "TEST3.1a", "TEST3.1b", "TEST", ""),
    ("TEST4.1b", "01-Feb-2024", "", "Female", "Alive", "Cre:Het", "TEST3.1a", "TEST3.1b", "TEST", "TEST9"),
    ("TEST5.1a", "01-Jun-2024", "", "Male", "Alive", "Cre:Het", "TEST4.1a", "TEST4.1b", "TEST", "TEST9"),
    ("TEST6.1a", "01-Jul-2024", "", "Female", "Alive", "Cre:Het", "TEST4.1a", "M00000003", "TEST", ""),
    ("TEST7.1a", "01-Jul-2024", "", "Male", "Dead", "Cre:Het", "TEST2.1a", "TEST3.1b", "TEST", ""),
    ("TEST8.1a", "01-Jul-2024", "", "Female", "Dead", "Cre:Het", "OTHR1.1a", "TEST2.1b", "TEST", ""),
    ("M00000009", "01-Jan-2023", "01-Mar-2023", "Male", "Alive", "WT", "", "", "GGCB", ""),
]


@pytest.fixture
def export_csv(tmp_path):
    path = tmp_path / "download_RepAllMice_test.csv"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for name, dob, arr, sex, status, gt, fa, mo, prefix, mating in ROWS:
            w.writerow({
                "Animal Name": name, "Birth Date": dob, "Arrival Date": arr,
                "Created Date": dob, "Sex": sex, "Life Status": status,
                "Fate": "" if status == "Alive" else "Culled Surplus", "Genotype": gt,
                "Father Name": fa, "Mother Name": mo, "Colony Prefix": prefix,
                "Colony Name": "Test line" if prefix == "TEST" else "C57BL/6J stock",
                "Genetic Background": B6, "Current Mating": mating, "Cage": "C1",
            })
    return path
