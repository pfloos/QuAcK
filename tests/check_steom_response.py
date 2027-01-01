"""End-to-end checks of STEOM-eB TDA and full response with the built QuAcK executable and PySCF."""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from pyscf import ao2mo, gto, scf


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


def check_static_qsgw(directory, atoms, charge):
    mol = gto.M(atom=atoms, basis="sto-3g", charge=charge, verbose=0)
    hf = scf.RHF(mol).run(conv_tol=1.e-13)
    eps = hf.mo_energy
    eri = ao2mo.restore(1, ao2mo.kernel(mol, hf.mo_coeff), 2)
    gap = eps[1] - eps[0]
    omega = np.sqrt(gap * (gap + 4 * eri[0, 1, 0, 1]))
    coupling = np.sqrt(2 * gap / omega) * eri[:, :, 0, 1]
    poles = eps + [-omega, omega]
    env = dict(os.environ, QUACK_ROOT=str(ROOT), OMP_NUM_THREADS="1")
    for flow, charged_row, tda, model in ((500.0, "2", "T", 1), (25.0, "2 25.0", "F", 2), (0.0, "2 0.0", "T", 2)):
        delta = eps[None, :] - poles[:, None]
        gap_squared = delta[:, :, None]**2 + delta[:, None, :]**2
        kernel = np.divide(-np.expm1(-flow * gap_squared), gap_squared,
                           out=np.full_like(gap_squared, flow), where=gap_squared != 0)
        sigma = np.einsum("mp,mq,mpq->pq", coupling.T, coupling.T, kernel * (delta[:, :, None] + delta[:, None, :]))
        expected, rotation = np.linalg.eigh(np.diag(eps) + sigma)
        delta = expected[None, :] - poles[:, None]
        diagonal_kernel = np.divide(-np.expm1(-2 * flow * delta**2), delta,
                                    out=np.zeros_like(delta), where=delta != 0)
        lifted = (coupling.T @ rotation) * diagonal_kernel
        weights = 1 / (1 + (lifted**2).sum(axis=0))
        order = np.argmax(rotation**2, axis=1)
        assert len(set(order)) == 2
        options = (ROOT / "input/options.default").read_text()
        options = input_row(options, "# STEOM-eB charged:", charged_row)
        options = input_row(options, "# STEOM-eB:", f"{tda} T T T 1 1.e-8 {model}")
        (directory / "input/options").write_text(options)
        output = subprocess.check_output([ROOT / "bin/QuAcK", directory], env=env, text=True)
        assert "STEOM-eB charged method = 2" in output and "GW-COT Davidson supermatrix" not in output
        assert output.count("roots, iterations =") >= 2 and "switching to dense" not in output
        table = output.split("Static SRG-qsGW roots:", 1)[1].splitlines()[1:3]
        roots = np.array([line.split()[1:] for line in table], dtype=float)
        np.testing.assert_allclose(roots, np.column_stack((expected[order], weights[order])), atol=2.e-6, rtol=0)


def check_creation_only(directory):
    """HeH+ has nonzero particle and hole scattering and a scalar neutral equation."""
    mol = gto.M(atom="He 0 0 0; H 0 0 .8", basis="sto-3g", charge=1, verbose=0)
    hf = scf.RHF(mol).run(conv_tol=1.e-13)
    eps = hf.mo_energy
    eri = ao2mo.restore(1, ao2mo.kernel(mol, hf.mo_coeff), 2)
    gap = eps[1] - eps[0]
    direct = eri[0, 1, 0, 1]
    omega = np.sqrt(gap * (gap + 4 * direct))
    m = np.sqrt(2 * gap / omega) * eri[:, :, 0, 1]
    poles = eps + [-omega, omega]
    env = dict(os.environ, QUACK_ROOT=str(ROOT), OMP_NUM_THREADS="1")
    for charged in (1, 2):
        if charged == 1:
            _, vec = np.linalg.eigh(np.block([[np.diag(eps), m], [m.T, np.diag(poles)]]))
            qp = vec[:, np.argmax(vec[:2] ** 2, axis=1)]
            graph = np.linalg.solve(qp[:2].T, qp[2:].T).T
        else:
            delta = eps[None, :] - poles[:, None]
            squared = delta[:, :, None]**2 + delta[:, None, :]**2
            kernel = -np.expm1(-500 * squared) / squared
            sigma = np.einsum("mp,mq,mpq->pq", m.T, m.T, kernel * (delta[:, :, None] + delta[:, None, :]))
            vals, rot = np.linalg.eigh(np.diag(eps) + sigma)
            delta = vals[None, :] - poles[:, None]
            graph = ((m.T @ rot) * (-np.expm1(-1000 * delta**2) / delta)) @ rot.T
        hole, particle = -graph[0, 0], graph[1, 1]
        for feedback in (False, True):
            # For one pair, all three quadratic tau terms cancel exactly.
            tau = -m[1, 0] / (omega + gap - feedback * (particle - hole) * (m[1, 1] - m[0, 0]))
            shift = m[1, 1] * particle + m[0, 0] * hole - 2 * tau * m[0, 1]
            if charged == 2:
                shift = sigma[1, 1] - sigma[0, 0]
            triplet = gap + shift - eri[0, 0, 1, 1] - m[1, 1] * hole - particle * m[0, 0]
            a = np.array([triplet, triplet + 2 * (direct + tau * m[0, 1])])
            for tda in ("T", "F"):
                ref = a if tda == "T" else np.sqrt(a**2 - direct * (direct + 2 * tau * m[0, 1]))
                for davidson in ("F", "T"):
                    options = (ROOT / "input/options.default").read_text()
                    options = input_row(options, "# STEOM-eB charged:", str(charged))
                    options = input_row(options, "# STEOM-eB amplitudes:", f"100 1e-10 8 {str(feedback)[0]}")
                    options = input_row(options, "# STEOM-eB:", f"{tda} T T {davidson} 1 1.e-8 4 0.0")
                    (directory / "input/options").write_text(options)
                    out = subprocess.check_output([ROOT / "bin/QuAcK", directory], env=env, text=True)
                    assert "neutral amplitude updates" in out and "switching to dense" not in out
                    roots = re.findall(r"\|\s+1\s+\|\s+[.\d]+\s+\|\s+([.\d]+)\s+\|", out)
                    np.testing.assert_allclose(np.array(roots, float), ref * 27.211386246, atol=1e-5, rtol=0)


def check_dressed(directory, model):
    """Independent scalar reduction for HeH+ with nonzero singles and boson residual."""
    from scipy.optimize import root

    mol = gto.M(atom="He 0 0 0; H 0 0 .8", basis="sto-3g", charge=1, verbose=0)
    hf = scf.RHF(mol).run(conv_tol=1.e-13)
    eps = hf.mo_energy
    eri = ao2mo.restore(1, ao2mo.kernel(mol, hf.mo_coeff), 2)
    gap = eps[1] - eps[0]
    direct = eri[0, 1, 0, 1]
    omega = np.sqrt(gap * (gap + 4 * direct))
    m = np.sqrt(2 * gap / omega) * eri[:, :, 0, 1]
    diff, g = m[1, 1] - m[0, 0], m[0, 1]

    # The scalar closed-shell T1 and T2 residuals simplify substantially.
    kernel = 2*direct - eri[0, 0, 1, 1] if model == 6 else 0.

    def displacement(t, tau):
        return -2*g*t/(omega+2*g*tau) if model == 6 else 0.

    def equations(x):
        t, tau = x
        z = displacement(t, tau)
        d = g + diff*t - g*t*t
        return [(gap+kernel)*t + diff*tau + z*d,
                d + (gap+omega+kernel+z*(diff-2*g*t))*tau]

    solution = root(equations, [0., -g/(gap+omega)])
    assert solution.success
    t, tau = solution.x
    assert abs(g*t) > 1.e-5
    p, q = m[0, 0] + g*t, m[1, 1] - g*t
    poles, weights, graph = [], [], []
    for sign, e, coupling in [(-1, eps[0], p-2*g*t), (1, eps[1], q+2*g*t)]:
        z = displacement(t, tau)
        vertex = p if sign == -1 else q
        e += z*vertex
        reverse = vertex-sign*tau*z*g if model == 6 else coupling
        vals, vec = np.linalg.eig([[e-sign*g*tau, coupling], [reverse, e+sign*omega]])
        k = np.argmax(vec[0]**2)
        poles.append(vals[k])
        weights.append(vec[0, k]**2)
        graph.append(vec[1, k]/vec[0, k])
    triplet = poles[1]-poles[0]-eri[0, 0, 1, 1]+q*graph[0]-p*graph[1]
    a = np.array([triplet, triplet+2*(direct+g*tau)])
    env = dict(os.environ, QUACK_ROOT=str(ROOT), OMP_NUM_THREADS="1")
    for davidson in ("F", "T"):
        for tda in ("F", "T"):
            options = (ROOT / "input/options.default").read_text()
            options = input_row(options, "# COT:", f"{davidson} F 1e-10 64 1e-6 5 0 F 500")
            options = input_row(options, "# STEOM-eB:", f"{tda} T T {davidson} 1 1e-8 {model}")
            (directory / "input/options").write_text(options)
            out = subprocess.check_output([ROOT / "bin/QuAcK", directory], env=env, text=True)
            assert "switching to dense" not in out
            table = out.split("Dressed IP/EA roots:", 1)[1].splitlines()[1:3]
            qp = np.array([line.split()[1:] for line in table], dtype=float)
            np.testing.assert_allclose(qp, np.column_stack((poles, weights)), atol=2.e-6, rtol=0)
            roots = re.findall(r"\|\s+1\s+\|\s+[.\d]+\s+\|\s+([.\d]+)\s+\|", out)
            d = g + diff*t - g*t*t
            ref = a if tda == "T" or model == 6 else np.sqrt(a**2 - direct*(direct + 2*d*tau))
            np.testing.assert_allclose(np.array(roots, float), ref * 27.211386246, atol=1e-5, rtol=0)


def check_model5_water(directory):
    """Multiple occupied and virtual orbitals exercise nonsymmetric relaxed vertices."""
    (directory / "mol").mkdir(parents=True)
    (directory / "input").mkdir()
    (directory / "mol/system.xyz").write_text(
        "3\n\nO 0 0 -0.06990253\nH 0 0.75753211 0.51843474\nH 0 -0.75753211 0.51843474\n")
    methods = input_row((ROOT / "input/methods.default").read_text(), "# RHF ", "T F F F F F F F F")
    (directory / "input/methods").write_text(input_row(methods, "# STEOM-eB", "T"))
    env = dict(os.environ, QUACK_ROOT=str(ROOT), OMP_NUM_THREADS="1")
    for tda in ("T", "F"):
        for davidson in ("F", "T"):
            options = input_row((ROOT / "input/options.default").read_text(), "# HF:",
                                "256 1.e-10 5 1 0.0 0.0 F F F F F F")
            options = input_row(options, "# COT:", f"{davidson} F 1e-10 64 1e-6 5 0 F 500")
            options = input_row(options, "# STEOM-eB:", f"{tda} T T {davidson} 8 1e-8 5 0.0")
            (directory / "input/options").write_text(options)
            command = [ROOT / "bin/QuAcK", directory]
            if not (directory / "int").exists():
                command = [sys.executable, ROOT / "PyDuck.py", "-x", "system", "-b",
                           ROOT / "basis/6-31g", "--working_dir", directory]
            out = subprocess.check_output(command, env=env, text=True, stderr=subprocess.STDOUT)
            assert "switching to dense" not in out
            table = out.split("Dressed IP/EA roots:", 1)[1].splitlines()[1:14]
            qp = np.array([line.split()[1:] for line in table], dtype=float)
            states = re.findall(r"\|\s+(\d+)\s+\|\s+[.\d]+\s+\|\s+([.\d]+)\s+\|", out)
            energies = [float(value) for index, value in states if int(index) <= 8]
            assert len(energies) == 16 and qp.shape == (13, 2)
            if davidson == "F":
                expected_qp, expected = qp, energies
            else:
                np.testing.assert_allclose(qp, expected_qp, atol=1e-7, rtol=0)
                np.testing.assert_allclose(energies, expected, atol=2e-6, rtol=0)


def check_model6_selection(directory):
    """Reuse the water integrals. A high cutoff exercises both rectangular projections."""
    env = dict(os.environ, QUACK_ROOT=str(ROOT), OMP_NUM_THREADS="1")
    template = (directory / "input/options").read_text()
    for cutoff, counts, expected in [
        ("", (5, 8), [7.602013, 8.433044]),
        ("0.0", (5, 8), [7.602013, 8.433044]),
        ("0.900", (3, 6), [7.604165, 8.433109]),
        ("1.0", (0, 0), [9.557215, 10.441048]),
    ]:
        for solver in ("F", "T"):
            options = input_row(template, "# COT:", f"{solver} F 1e-10 64 1e-6 5 0 F 500")
            options = input_row(options, "# STEOM-eB:", f"T T T {solver} 8 1e-8 6 {cutoff}")
            (directory / "input/options").write_text(options)
            out = subprocess.check_output([ROOT / "bin/QuAcK", directory], env=env, text=True)
            assert f"IP retained charged roots = {counts[0]} / 5" in out
            assert f"EA retained charged roots = {counts[1]} / 8" in out
            assert "neutral singles = 40" in out
            weight = float(re.search(r"Charged weight cutoff =\s+([.\d]+)", out)[1])
            assert weight == float(cutoff or "0.500")
            first = re.findall(r"\|\s+1\s+\|\s+[.\d]+\s+\|\s+([.\d]+)\s+\|", out)
            np.testing.assert_allclose(np.array(first, float), expected, atol=2.e-5, rtol=0)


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
        check_static_qsgw(Path(tmp)/"h2", "H 0 0 0; H 0 0 .74", 0)
        check_static_qsgw(Path(tmp)/"heh", "He 0 0 0; H 0 0 .8", 1)
        check_creation_only(Path(tmp)/"heh")
        for model in (5, 6):
            check_dressed(Path(tmp)/"heh", model)
        check_model5_water(Path(tmp)/"water")
        check_model6_selection(Path(tmp)/"water")
