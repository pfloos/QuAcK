"""End-to-end checks of STEOM-eB TDA and full response with the built QuAcK executable and PySCF."""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from pyscf import gto


ROOT = Path(__file__).resolve().parents[1]


def input_row(text, header, values):
    return re.sub(r"(?m)^(" + re.escape(header) + r"[^\n]*\n)[^\n]+",
                  lambda match: match[1] + values, text, count=1)


def run_case(directory, atoms, charge, references):
    (directory / "mol").mkdir(parents=True)
    (directory / "input").mkdir()
    (directory / "mol/system.xyz").write_text("2\n\n" + atoms + "\n")
    methods = (ROOT / "input/methods.default").read_text()
    methods = input_row(methods, "# RHF ", "T F F F F F F F F")
    (directory / "input/methods").write_text(input_row(methods, "# STEOM-eB", "T"))
    env = dict(os.environ, QUACK_ROOT=str(ROOT), OMP_NUM_THREADS="1")
    for davidson in ("F", "T"):
        for (model, tda), reference in references.items():
            options = input_row((ROOT / "input/options.default").read_text(), "# STEOM-eB:",
                                f"{tda} T T {davidson} 1 1.e-8 {model}")
            (directory / "input/options").write_text(options)
            if not (directory / "int").exists():
                command = [sys.executable, str(ROOT / "PyDuck.py"), "-x", "system", "-b",
                           str(Path(gto.__file__).parent / "basis/sto-3g.dat"), "-c", str(charge),
                           "--working_dir", str(directory)]
            else:
                command = [str(ROOT / "bin/QuAcK"), str(directory)]
            output = subprocess.check_output(command, env=env, stderr=subprocess.STDOUT, text=True)
            if davidson == "T":
                assert output.count("roots, iterations =") >= 2 and "switching to dense" not in output
            # QuAcK prints triplets first, then singlets.
            roots = re.findall(r"\|\s+1\s+\|\s+[.\d]+\s+\|\s+([.\d]+)\s+\|", output)
            np.testing.assert_allclose(np.array(roots, dtype=float), reference, atol=1.e-5, rtol=0)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run_case(Path(tmp)/"h2", "H 0 0 0\nH 0 0 .74", 0,
                 {("osCOT", "T"): [16.953569, 25.807466], ("osCOT", "F"): [16.491917, 25.506570],
                  ("jojo", "T"): [16.94707660, 24.80587921], ("jojo", "F"): [16.485242, 24.492682]})
        run_case(Path(tmp)/"heh", "He 0 0 0\nH 0 0 .8", 1,
                 {("osCOT", "T"): [20.358991, 27.519073], ("osCOT", "F"): [20.092474, 27.322488],
                  ("jojo", "T"): [20.376194, 26.943096], ("jojo", "F"): [20.109905, 26.742278]})
