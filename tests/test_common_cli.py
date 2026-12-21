# SPDX-License-Identifier: MIT
"""Native models, comparisons, signal diagnostics and shared-input CLI batches."""
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile


executable = Path(sys.argv[1]).resolve()


def run(*args, success=True):
  result = subprocess.run([str(executable), *map(str, args)], capture_output=True, text=True)
  assert (result.returncode == 0) == success, (args, result.stdout, result.stderr)
  return result


def rows(text):
  records = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
  assert all(None not in row and all(value is not None for value in row.values()) for row in records), text
  return records


def output(prefix, suffix):
  return rows(Path(str(prefix) + suffix).read_text())


def summary(prefix):
  return {row["metric"]: row["value"] for row in output(prefix, ".summary.tsv")}


available = {row["method"]: row["cli_command"] for row in rows(run("methods").stdout)}
assert available["signal-d"] == "signal-d" and available["discrete-likelihoods"] == "library"

with tempfile.TemporaryDirectory(prefix="obuina-common-cli-") as directory:
  work = Path(directory)
  tree = work / "tree.nwk"
  tree.write_text("(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);")
  data = work / "traits.tsv"
  response = (1.0, 4.0, 2.0, 3.0, 4.0, 7.0, 3.0, 6.0)
  predictors = (2.0, 4.0, 0.0, 6.0, 5.0, 3.0, 2.0, 7.0)
  data.write_text("taxon\tvalue\tpredictor\tbinary\tpartial\n" + "".join(
    f"{name}\t{y}\t{x}\t{int(name >= 'E')}\t{'' if name == 'A' else x}\n"
    for name, y, x in zip("ABCDEFGH", response, predictors)
  ))
  shared = ("--tree", tree, "--data", data)
  for method in ('scoary', 'treewas-simultaneous', 'treewas-subsequent', 'phyc', 'evolink', 'goldfinder', 'simphyni',
                 'pgls-association', 'phylo-logistic', 'pagel-binary'):
    prefix = work / method
    trait = 'value' if method == 'pgls-association' else 'binary'
    predictor = 'predictor' if method in ('pgls-association', 'phylo-logistic') else 'binary'
    run(method, *shared, '--trait', trait, '--predictor', predictor, '--prefix', prefix)
    assert math.isfinite(float(summary(prefix)['score']))
  for method in ('binary-fit', 'simphyni-fit', 'signal-dispersion'):
    run(method, *shared, '--trait', 'binary', '--prefix', work / method)

  # An unequal-edge two-tip tree has weighted mean 3 and squared score
  # (2-3)^2 + (6-3)^2 = 10. Check the public command and output schema.
  tiny_tree, tiny_data = work / 'tiny.nwk', work / 'tiny.tsv'
  tiny_tree.write_text('(A:1,B:3);')
  tiny_data.write_text('taxon\tvalue\nA\t2\nB\t6\n')
  run('signal-squared', '--tree', tiny_tree, '--data', tiny_data, '--prefix', work / 'squared')
  assert float(summary(work / 'squared')['observed_score']) == 10
  tiny_tree.write_text('[&U](A:1,B:3);')
  prepared = run('signal-squared', '--tree', tiny_tree, '--data', tiny_data,
                 '--prefix', work / 'rooted-squared')
  assert 'minimum root-to-tip variance' in prepared.stderr and '[WARNING]' in prepared.stderr
  assert float(summary(work / 'rooted-squared')['observed_score']) == 8
  run('signal-squared', *shared, '--trait', 'partial', '--missing', 'estimate', success=False)
  run('signal-squared', *shared, '--simulations', '10', success=False)

  for method, flags in (
    ("brownian", ()), ("morley-bm", ()), ("ou", ("--alpha", ".4")),
    ("early-burst", ("--decay", ".2")), ("ehd", ("--alpha", ".4", "--decay", ".2")),
  ):
    prefix = work / method
    run(method, *shared, *flags, "--prefix", prefix)
    fit = summary(prefix)
    assert math.isfinite(float(fit["log_likelihood"])) and fit["used_tips"] == "8"
    assert len(output(prefix, ".nodes.tsv")) == 15
  brownian = summary(work / "brownian")
  morley = summary(work / "morley-bm")
  assert float(morley["sigma2"]) < float(morley["likelihood_sigma2"])
  assert math.isclose(float(morley["log_likelihood"]), float(brownian["log_likelihood"]))
  assert float(summary(work / "ehd")["peak_time"]) > 0.0

  nodes = rows(run("inspect", "--tree", tree).stdout)
  regimes = work / "regimes.tsv"
  regimes.write_text("node_id\toptimum\trate\n" + "".join(
    f"{node['node_id']}\t3\t1\n" for node in nodes if node["parent_id"]
  ))
  run("regime-ou", *shared, "--regimes", regimes, "--alpha", ".4", "--prefix", work / "regime")
  assert math.isfinite(float(summary(work / "regime")["log_likelihood"]))
  run("regime-ou", *shared, "--alpha", ".4", success=False)
  run("regime-ou", *shared, "--regimes", regimes, "--midpoint", success=False)
  regimes.write_text("node_id\toptimum\trate\n0\t3\t1\n")
  run("regime-ou", *shared, "--regimes", regimes, success=False)

  run("pgls", *shared, "--predictor", "predictor", "--prefix", work / "gls")
  run("pgls-lambda", *shared, "--predictor", "predictor", "--lambda", "1", "--prefix", work / "lambda")
  base = output(work / "gls", ".coefficients.tsv")
  fitted = output(work / "lambda", ".coefficients.tsv")
  assert [row["coefficient"] for row in base] == [row["coefficient"] for row in fitted]
  assert all(0.0 <= float(row["p_value"]) <= 1.0 for row in fitted)
  run("pgls-lambda", *shared, "--lambda", "1.1", success=False)

  comparison = rows(run("compare", *shared, "--models", "brownian,ou,pgls-lambda", "--alpha", ".4",
    "--predictor", "partial", "--missing", "estimate").stdout)
  assert [row["model"] for row in comparison] == ["brownian", "ou", "pgls-lambda"]
  assert all(row["tips"] == "7" and math.isfinite(float(row["aicc"])) for row in comparison)
  run("compare", *shared, "--models", "ou,discrete", success=False)
  run("compare", *shared, "--models", "ou,ou", success=False)
  run("compare", *shared, "--models", "brownian,ou", "--alpha", "-1", success=False)

  explicit = run("signal-d", *shared, "--trait", "binary", "--simulations", "57",
    "--seed", "18446744073709551615", "--keep-samples", "--prefix", work / "observed")
  assert "[INFO]" not in explicit.stderr
  signal = summary(work / "observed")
  assert signal["simulations"] == "57" and signal["seed"] == "18446744073709551615"
  assert len(output(work / "observed", ".simulations.tsv")) == 57
  assert 0.0 <= float(signal["random_p_score"]) <= 1.0
  default = run("signal-d", *shared, "--trait", "binary", "--prefix", work / "default")
  assert "[INFO]" in default.stderr and summary(work / "default")["simulations"] == "1000"
  zero_length = work / "zero-length.nwk"
  zero_length.write_text(tree.read_text().replace("(A:1,B:1):1", "(A:1,B:1):0"))
  failed_d = run("signal-d", "--tree", zero_length, "--data", data, "--trait", "binary", success=False)
  assert failed_d.stderr.count("[ERROR]") == 1 and "[ERROR] signal-d:" in failed_d.stderr
  for flags in (("--simulations", "0"), ("--seed", "18446744073709551616"), ("--keep-samples",)):
    run("signal-d", *shared, "--trait", "binary", *flags, success=False)
  run("brownian", *shared, "--seed", "1", success=False)

  run("shiva", *shared, "--alpha", ".4", "--optimum-penalty", "100", "--variance-penalty", "100",
    "--prefix", work / "shiva")
  assert len(output(work / "shiva", ".shifts.tsv")) == 14
  run("brownian", *shared, "--traits", "absent,value,partial", "--missing", "estimate",
    "--prefix", work / "batch", success=False)
  manifest = output(work / "batch", ".traits.tsv")
  assert [row["status"] for row in manifest] == ["error", "ok", "ok"]
  assert [summary(row["prefix"])["used_tips"] for row in manifest[1:]] == ["8", "7"]
print("Common CLI comparison, signal and batch checks passed")
