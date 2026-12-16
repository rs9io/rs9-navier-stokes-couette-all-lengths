import argparse
import json
import os
import shutil
import subprocess
import sys
from hashlib import sha256
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory

import flint

root = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(root / "certificates"))
from energy import energy_edges
from model import N, Q, a, b, check, d, e, epsilon, kappa, m, nu0, nu1, tails
from sector import sectors
from spectrum import T, cover, drift, forms
from windows import (
    check_pair,
    costs_input,
    endpoint,
    gram_tables,
    lift,
    observation,
    positive,
    scaled,
    stress_matrix,
    stresses,
    verify_envelopes,
)

sources = ["figures/frequencies.tex", "paper.tex"]


def manifest():
    names = {"README.md", "PRIORITY.md", "VERIFICATION.md", "ALPHA_CLEARANCE.json", "replay.py"}
    for name in sources:
        names.update("manuscript/" + str(Path(name).with_suffix(ext)) for ext in (".tex", ".pdf"))
    names.update(
        "certificates/" + name
        for name in (
            "energy.py",
            "model.py",
            "sector.py",
            "spectrum.py",
            "windows.py",
            "profiles.json",
            "costs.csv",
        )
    )
    lines = (root / "SHA256SUMS").read_text().splitlines()
    for line in lines:
        digest, name = line.split("  ")
        names.remove(name)
        file = root / name
        check(file.resolve() == file and sha256(file.read_bytes()).hexdigest() == digest, name)
    check(not names, ("missing", names))
    return len(lines)


def controls(costs):
    tables = gram_tables()
    stress = stress_matrix(stresses(tables, m, 0), 1, 0)
    jensen = observation(False)
    V, U = islice(costs_input(), 54, 56)
    X = scaled(stress_matrix(stresses(tables, a, 1), 1, 1) * kappa * e / 2)
    Y = scaled(stress_matrix(stresses(tables, b, 1), 1, 1) * kappa * d / 2)
    L, R = lift(U), lift(V)
    k = Q(3787, 1000)
    energy = Q(1000, 177215) * forms(k)[1] - k * T
    flux = drift(Q(0), Q(0), costs, True)[0]
    flux[N, N] -= (nu0 - epsilon) / 3
    cases = {
        "stress": lambda: check_pair(X, Y, L, endpoint(V, -stress - jensen)),
        "Jensen": lambda: check_pair(X, Y, L, endpoint(V, stress - 2 * jensen)),
        "transpose": lambda: check_pair(scaled_transpose(X), scaled_transpose(Y), L, R),
        "penalty": lambda: check_pair(X, Y, R, L),
        "flux": lambda: positive(scaled(flux)),
        "energy": lambda: positive(scaled(energy)),
    }
    for name, test in cases.items():
        try:
            test()
        except ArithmeticError as err:
            check(err.args[0][0] == "pivot", (name, err))
            print("REJECT", name, err)
        else:
            raise ArithmeticError(("unexpected acceptance", name))
    return list(cases)


def scaled_transpose(A):
    return list(map(list, zip(*A)))


def verify():
    check(flint.__version__ == "0.9.0", "install python-flint 0.9.0")
    check((nu0, nu1, epsilon) == (Q(1, 202), Q(1, 177), Q(1, 100000)), "viscosity")
    for margin, M in [(epsilon, Q(9, 10)), (nu1 - Q(1000, 177214), Q(1, 2))]:
        check((margin - Q(1, 2000000)) * Q(98, 10) > M / 9900, "decay")
    edges = energy_edges()
    leaves = sectors()
    cap = tails()
    print("PASS energy edges, local inequalities, infinite tails and rates", flush=True)
    costs = verify_envelopes()
    check(len(costs) == 100, "window inventory")
    print("PASS 100 joint matrix tests", flush=True)
    pieces = cover(costs)
    print("PASS zero frequency with free flux and all positive frequencies", pieces, flush=True)
    return {
        "flint": flint.__FLINT_VERSION__,
        "edges": edges,
        "leaves": leaves,
        "stress_cap": cap,
        "window_costs": len(costs),
        "pieces": pieces,
        "rejected": controls(costs),
    }


def paper():
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        for src in sources:
            dest = tmp / src
            dest.parent.mkdir(exist_ok=True)
            shutil.copyfile(root / "manuscript" / src, dest)
            subprocess.run(
                ["tectonic", "--only-cached", dest.name],
                cwd=dest.parent,
                env=dict(os.environ, SOURCE_DATE_EPOCH="1797465600"),
                check=True,
            )
            pdf = Path(src).with_suffix(".pdf")
            check((tmp / pdf).read_bytes() == (root / "manuscript" / pdf).read_bytes(), str(pdf))
        print("PASS both PDFs rebuilt byte for byte")
    return [str(Path(s).with_suffix(".pdf")) for s in sources]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--paper", action="store_true")
    args = parser.parse_args()
    report = dict(manifest=manifest(), **verify())
    if args.paper:
        report["rebuilt"] = paper()
    print(json.dumps(report, sort_keys=True))
