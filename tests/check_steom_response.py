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
            assert f"STEOM-eB model = {str(model).split()[0]}\n" in output
            if davidson == "T":
                assert output.count("roots, iterations =") >= 2 and "switching to dense" not in output
            # QuAcK prints triplets first, then singlets.
            roots = re.findall(r"\|\s+1\s+\|\s+[.\d]+\s+\|\s+([.\d]+)\s+\|", output)
            np.testing.assert_allclose(np.array(roots, dtype=float), reference, atol=1.e-5, rtol=0)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run_case(Path(tmp)/"h2", "H 0 0 0\nH 0 0 .74", 0,
                 {(1, "T"): [16.94707660, 24.80587921], (1, "F"): [16.485242, 24.492682],
                  (2, "T"): [17.059865, 25.695474], (2, "F"): [16.608733, 25.398197],
                  ("1 0.0 2 2 2 2 T 0", "F"): [16.485242, 24.492682],
                  ("3 0.0 1 2 2 2 T", "T"): [17.05986518, 25.69547382],
                  ("3 0.0 3 2 2 2 F 1", "T"): [16.95356949, 19.31993781]})
        run_case(Path(tmp)/"heh", "He 0 0 0\nH 0 0 .8", 1,
                 {(1, "T"): [20.376194, 26.943096], (1, "F"): [20.109905, 26.742278],
                  (2, "T"): [20.428686, 27.541783], (2, "F"): [20.171619, 27.351651],
                  ("2 0.0 4 1 1 1 F 1", "T"): [20.428686, 27.541783],
                  ("3 0.0 2 2 2 2 T", "F"): [20.171619, 27.351651],
                  ("3 0.0 2 2 2 2 F", "F"): [20.092474, 27.322488],
                  ("3 0.0 1 1 1 1 F", "T"): [20.376194, 26.943096],
                  ("3 0.0 4 2 2 2 T 1", "F"): [20.50572239, 24.36922307],
                  ("3 0.0 1 2 2 1 T", "F"): [20.22239494, 26.85413584],
                  ("3 0.0 1 2 1 2 T", "F"): [20.85924996, 28.10872832]})
