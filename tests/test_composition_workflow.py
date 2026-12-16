"""Run the synthetic composition workflow against the just-built library.

SPDX-License-Identifier: GPL-3.0-or-later
"""
import csv
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def read_rows(prefix, name):
  with Path(f"{prefix}.{name}.tsv").open(newline="", encoding="utf-8") as source:
    return list(csv.DictReader(source, delimiter="\t"))


def main():
  library, root = (Path(arg).resolve() for arg in sys.argv[1:])
  environment = dict(os.environ, OBUINA_LIBRARY=str(library), PYTHONPATH=str(root / "python"))
  with TemporaryDirectory(prefix="composition-workflow-", dir=Path.cwd()) as directory:
    clr, ilr = (Path(directory) / method for method in ("clr", "ilr"))
    for prefix in (clr, ilr):
      subprocess.run([sys.executable, str(root / "examples/composition.py"), "--prefix", str(prefix),
                      "--transform", prefix.name, "--distances"],
                     check=True, cwd=root, env=environment)
    shares = read_rows(clr, "shares")
    assert len(shares) == 20
    assert all(0 <= float(row["p"]) <= float(row["q"]) <= 1 for row in shares)
    assert all(0 <= float(row["lambda_"]) <= 1 for row in shares)
    assert len(read_rows(clr, "order-signs")) == 4
    contrasts = read_rows(clr, "contrasts")
    assert len(contrasts) == 31 and len({row["node"] for row in contrasts}) == 31
    assert all(float(row["noise"]) > 0 and float(row["squared_norm"]) >= float(row["corrected"])
               for row in contrasts)
    fit = {row["term"]: row for row in read_rows(clr, "rate-fit")}
    assert set(("covariate", "difference", "log-variance")) <= fit.keys()
    assert int(fit["covariate"]["df"]) == int(fit["covariate"]["clusters"]) - 1
    assert int(fit["covariate"]["n"]) == sum(float(row["corrected"]) > 0 for row in contrasts)
    for name, key, count in (("contrasts", "squared_norm", 31), ("distances", "distance", 496)):
      left, right = (read_rows(prefix, name) for prefix in (clr, ilr))
      assert len(left) == len(right) == count
      assert all(math.isclose(float(a[key]), float(b[key]), rel_tol=1e-12, abs_tol=1e-13)
                 for a, b in zip(left, right))


if __name__ == "__main__":
  main()
