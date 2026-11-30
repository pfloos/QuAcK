"""End-to-end checks of the finite STEOM-eB models with the built QuAcK executable and PySCF."""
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


def run_case(directory, atoms, charge, references, charged_residual):
    (directory / "mol").mkdir(parents=True)
    (directory / "input").mkdir()
    (directory / "mol/system.xyz").write_text("2\n\n" + atoms + "\n")
    methods = (ROOT / "input/methods.default").read_text()
    methods = input_row(methods, "# RHF ", "T F F F F F F F F")
    (directory / "input/methods").write_text(input_row(methods, "# STEOM-eB", "T"))
    env = dict(os.environ, QUACK_ROOT=str(ROOT), OMP_NUM_THREADS="1")
    for cap, davidson in [(5, "F"), (8, "T")]:
        for model, reference in references.items():
            options = input_row((ROOT / "input/options.default").read_text(), "# STEOM-eB:",
                                f"F T T {davidson} 1 1.e-8 {model} 0.0 {cap}")
            (directory / "input/options").write_text(options)
            if not (directory / "int").exists():
                command = [sys.executable, str(ROOT / "PyDuck.py"), "-x", "system", "-b",
                           str(Path(gto.__file__).parent / "basis/sto-3g.dat"), "-c", str(charge),
                           "--working_dir", str(directory)]
            else:
                command = [str(ROOT / "bin/QuAcK"), str(directory)]
            output = subprocess.check_output(command, env=env, stderr=subprocess.STDOUT, text=True)
            if model == "graphGW":
                match = re.search(r"norm of Y X\^\{-1\} - C =\s+(\S+)", output)
                assert match and float(match[1]) < 1.e-10, output
            else:
                match = re.search(r"Johannes projected charged QP residual \(Eh\) =\s+(\S+)", output)
                assert match, output
                np.testing.assert_allclose(float(match[1]), charged_residual, rtol=5.e-5)
            # QuAcK prints triplets first, then singlets.
            roots = re.findall(r"\|\s+1\s+\|\s+[.\d]+\s+\|\s+([.\d]+)\s+\|", output)
            np.testing.assert_allclose(np.array(roots, dtype=float), reference, atol=1.e-5, rtol=0)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run_case(Path(tmp)/"h2", "H 0 0 0\nH 0 0 .74", 0,
                 {"graphGW": [17.059772, 25.709731], "Johannes": [35.013993, 34.018899]},
                 0.0020278454)
        run_case(Path(tmp)/"heh", "He 0 0 0\nH 0 0 .8", 1,
                 {"graphGW": [20.422201, 27.550613], "Johannes": [38.273038, 37.650861]},
                 0.010458825)
