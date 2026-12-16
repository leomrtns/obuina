"""Analyse prepared compositions. Run PYTHONPATH=python python3 examples/composition.py --help.

The default data are synthetic. No third-party Python packages are required.
SPDX-License-Identifier: GPL-3.0-or-later
"""
import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from itertools import combinations
import math
from pathlib import Path
import random
import sys

from obuina import Tree, analyse


@dataclass
class Panel:
  labels: list
  measures: dict
  covariate: dict
  classes: dict
  orders: dict
  noise: dict = None
  squares: dict = None


def finite(value):
  number = float(value)
  if not math.isfinite(number):
    raise ValueError(f"expected a finite number, got {value!r}")
  return number


def read_panel(path, prefix):
  with path.open(newline="", encoding="utf-8") as source:
    rows = csv.DictReader(source, delimiter="," if path.suffix.lower() == ".csv" else "\t")
    fields = rows.fieldnames or []
    measure_fields = [name for name in fields if name.startswith(prefix)]
    minimum = 1 if prefix == "coord:" else 2
    if (not {"taxon", "covariate"} <= set(fields) or len(measure_fields) < minimum or
        len(set(fields)) != len(fields) or any(name == prefix for name in measure_fields)):
      raise ValueError(f"{path}: expected unique taxon, covariate and at least {minimum} named {prefix} columns")
    labels = [name[len(prefix):] for name in measure_fields]
    square_fields = ["weighted_square:" + name for name in labels]
    have_squares = any(name.startswith("weighted_square:") for name in fields)
    if have_squares and (set(square_fields) != {name for name in fields if name.startswith("weighted_square:")}
                         or "noise" in fields or prefix != "part:"):
      raise ValueError(f"{path}: weighted_square columns must match parts and cannot be combined with noise")
    panel = Panel(labels, {}, {}, {}, {}, {} if "noise" in fields else None, {} if have_squares else None)
    for row in rows:
      try:
        taxon = row["taxon"]
        if not taxon or taxon in panel.measures or None in row or None in row.values():
          raise ValueError("rows need unique taxon names and exactly the number of fields in the header")
        panel.measures[taxon] = [finite(row[name]) for name in measure_fields]
        panel.covariate[taxon] = finite(row["covariate"])
        panel.classes[taxon] = row.get("class") or None
        panel.orders[taxon] = row.get("order") or None
        if panel.noise is not None:
          panel.noise[taxon] = finite(row["noise"])
        if panel.squares is not None:
          panel.squares[taxon] = [finite(row[name]) for name in square_fields]
      except ValueError as exc:
        raise ValueError(f"{path}:{rows.line_num}: {exc}") from exc
  return panel


def synthetic():
  """A seeded 32-tip panel with nonconstant counts and independent branch lengths."""
  rng = random.Random(21764)
  panel = Panel(["red", "green", "blue", "yellow"], {}, {}, {}, {}, squares={})

  def binary_group(nodes):
    if len(nodes) == 1:
      return nodes[0]
    midpoint = len(nodes) // 2
    left, right = binary_group(nodes[:midpoint]), binary_group(nodes[midpoint:])
    return f"({left}:{rng.uniform(0.6, 2.5):.5f},{right}:{rng.uniform(0.6, 2.5):.5f})"

  groups = []
  for order in range(4):
    tips = []
    for i in range(8):
      label = f"T{order}_{i}"
      x = rng.uniform(-3.25, -1.8)
      counts = [round(1200 * math.exp(slope * (x + 2.5) + rng.gauss(0, 0.48)))
                for slope in (1.8, -1.25, 0.1, -0.7)]
      panel.measures[label] = panel.squares[label] = counts
      panel.covariate[label] = x
      panel.orders[label] = f"Order{order}"
      panel.classes[label] = f"Class{order // 2}"
      tips.append(label)
    groups.append(binary_group(tips))
  return binary_group(groups) + ";", panel


def bh(p_values):
  ranked = sorted(range(len(p_values)), key=p_values.__getitem__)
  q_values, previous = [0.0] * len(p_values), 1.0
  for rank, index in reversed(list(enumerate(ranked, start=1))):
    previous = min(previous, len(p_values) * p_values[index] / rank)
    q_values[index] = previous
  return q_values


def share_fits(tree, panel, minimum_order, fold_range):
  shares = {}
  for taxon, vector in panel.measures.items():
    if min(vector) < 0 or max(vector) <= 0:
      raise ValueError(f"{taxon}: shares need nonnegative parts with positive total")
    scaled = [value / max(vector) for value in vector]
    total = math.fsum(scaled)
    shares[taxon] = [value / total for value in scaled]
  orders = defaultdict(list)
  for taxon, order in panel.orders.items():
    if order is not None:
      orders[order].append(taxon)
  groups = [("all", "all", list(shares))]
  if minimum_order:
    groups.extend(("order", order, taxa) for order, taxa in sorted(orders.items()) if len(taxa) >= minimum_order)
  results, signs = [], defaultdict(list)
  for kind, group, taxa in groups:
    rows = []
    for i, label in enumerate(panel.labels):
      fit = tree.analyse("pgls-lambda", values={t: shares[t][i] for t in taxa},
                         predictors=[{t: panel.covariate[t] for t in taxa}],
                         lambda_=None, allow_missing=True)
      intercept, slope = fit["coefficients"]
      predicted_fold = ""
      if fold_range:
        low, high = (intercept + slope * x for x in fold_range)
        if min(low, high) > 0:
          predicted_fold = high / low
      t = fit["t_scores"][1]
      rows.append(dict(group_kind=kind, group=group, part=label, n=len(taxa), lambda_=fit["lambda"],
                       intercept=intercept, slope=slope, se=fit["standard_errors"][1], t=t,
                       p=fit["coefficient_p_values"][1], partial_r=t / math.hypot(t, math.sqrt(len(taxa) - 2)),
                       fold=predicted_fold))
      if kind == "order":
        signs[label].append(slope < 0)
    for row, q in zip(rows, bh([row["p"] for row in rows])):
      row["q"] = q
    results.extend(rows)
  sign_results = []
  for part, values in signs.items():
    n, negative = len(values), sum(values)
    tail = sum(math.comb(n, k) for k in range(min(negative, n - negative) + 1))
    sign_results.append(dict(part=part, orders=n, negative=negative, p=min(1.0, (2 * tail) / (1 << n))))
  return results, sign_results


def prepare_coordinates(panel, transform, reference):
  if panel.noise is not None and min(panel.noise.values()) < 0:
    raise ValueError("noise must be nonnegative")
  if panel.squares is not None and transform not in {"clr", "ilr"}:
    raise ValueError("weighted_square noise is a CLR/ILR trace. Supply a noise column for other coordinates.")
  if transform == "custom":
    return panel.measures, panel.noise
  index = panel.labels.index(reference) if reference is not None else 0
  matrix = {taxon: analyse("composition-transform", values=parts, transform=transform, reference=index)
            for taxon, parts in panel.measures.items()}
  noise = panel.noise
  if panel.squares is not None:
    noise = {taxon: analyse("composition-noise", values=parts, predictors=panel.squares[taxon])
             for taxon, parts in panel.measures.items()}
  return matrix, noise


def node_groups(tree, panel):
  nodes = tree.nodes
  children = defaultdict(list)
  for node in nodes:
    children[node["parent_id"]].append(node["node_id"])
  pending, stack, groups = [], list(children[None]), {}
  while stack:
    node = stack.pop()
    pending.append(node)
    stack.extend(children[node])
  for node in reversed(pending):
    kids = children[node]
    if not kids:
      name = nodes[node]["label"]
      groups[node] = (panel.classes[name], panel.orders[name], 1, False)
    else:
      descendants = [groups[kid] for kid in kids]
      unanimous = [next(iter(values)) if len(values) == 1 else None
                   for values in ({group[i] for group in descendants} for i in (0, 1))]
      groups[node] = (*unanimous, sum(group[2] for group in descendants),
                      len(descendants) == 2 and all(group[2] == 1 for group in descendants))
  return groups


def contrast_rows(tree, panel, matrix, noise):
  options = {"tip_noise": noise} if noise is not None else {}
  result = tree.analyse("composition-pic", matrix=matrix, covariate=panel.covariate, **options)
  groups = node_groups(tree, panel)
  rows = []
  for i, node in enumerate(result["node"]):
    cls, order, n, cherry = groups[node]
    raw = result["squared_norm"][i]
    correction = result["noise"][i] if noise is not None else 0
    rows.append(dict(node=node, n_tips=n, kind="cherry" if cherry else "deeper",
                     class_=cls, order=order, variance=result["variance"][i], squared_norm=raw,
                     noise=correction if noise is not None else "", corrected=raw - correction,
                     covariate=result["covariate"][i], difference=result["difference"][i]))
  return rows


def dot(left, right):
  return math.fsum(a * b for a, b in zip(left, right))


def column_qr(named_columns, required):
  """Modified Gram–Schmidt with a second orthogonalisation pass."""
  names, q, r = [], [], []
  for name, column in named_columns:
    rem = column[:]
    projections = [0.0] * len(q)
    for _ in range(2):
      for i, basis in enumerate(q):
        add = dot(rem, basis)
        projections[i] += add
        rem = [x - add * y for x, y in zip(rem, basis)]
    length = math.sqrt(dot(rem, rem))
    if length <= 1e-12 * max(1.0, math.sqrt(dot(column, column))):
      if name in required:
        raise ValueError(f"contrast regression lacks independent variation for {name}")
      continue
    for row, add in zip(r, projections):
      row.append(add)
    r.append([0.0] * len(q) + [length])
    q.append([x / length for x in rem])
    names.append(name)
  return names, q, r


def upper_solve(r, y):
  result = y[:]
  for i in range(len(result) - 1, -1, -1):
    result[i] = (result[i] - dot(r[i][i + 1:], result[i + 1:])) / r[i][i]
  return result


def beta_fraction(a, b, x):
  """Continued fraction for the incomplete beta function."""
  def away_from_zero(value):
    return value if abs(value) >= 1e-300 else math.copysign(1e-300, value)

  c = 1.0
  d = 1 / away_from_zero(1 - (a + b) * x / (a + 1))
  value = d
  for m in range(1, 201):
    num = m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m))
    d = 1 / away_from_zero(1 + num * d)
    c = away_from_zero(1 + num / c)
    value *= d * c
    num = -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))
    d = 1 / away_from_zero(1 + num * d)
    c = away_from_zero(1 + num / c)
    change = d * c
    value *= change
    if abs(change - 1) <= 1e-13:
      return value
  raise ValueError("Student t probability did not converge")


def t_pvalue(t, df):
  x = df / (df + t * t)
  if x <= 0 or x >= 1:
    return x
  a, b = df / 2, 0.5
  front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x))
  p = (front * beta_fraction(a, b, x) / a if x < (a + 1) / (a + b + 2)
       else 1 - front * beta_fraction(b, a, 1 - x) / b)
  return min(1.0, max(0.0, p))


def rate_fit(rows, subset, response, fixed_effects, clustered):
  rows = [row for row in rows if row[response] > 0 and (subset == "all" or row["kind"] == subset)]
  n = len(rows)
  if n < 5:
    raise ValueError(f"only {n} positive contrasts in {subset!r} subset; at least five required")
  y = [math.log10(row[response]) for row in rows]
  required = ("intercept", "covariate", "difference", "log-variance")
  columns = list(zip(required, [[1.0] * n, [row["covariate"] for row in rows],
                               [row["difference"] for row in rows], [math.log10(row["variance"]) for row in rows]]))
  for group in fixed_effects:
    values = [row[group] for row in rows]
    levels = Counter(value for value in values if value is not None)
    columns.extend((f"{group}:{level}", [float(value == level) for value in values])
                   for level in sorted(levels) if levels[level] >= 5)
  names, q, r = column_qr(columns, required)
  k = len(names)
  if n <= k:
    raise ValueError("contrast regression has no residual degrees of freedom")
  qty = [dot(column, y) for column in q]
  coefficients = upper_solve(r, qty)
  residuals = [y[i] - math.fsum(column[i] * z for column, z in zip(q, qty)) for i in range(n)]
  if clustered:
    groups = defaultdict(list)
    for i, row in enumerate(rows):
      if row["order"] is not None:
        group = ("order", row["order"])
      elif row["class_"] is not None:
        group = ("class", row["class_"])
      else:
        group = ("node", row["node"])
      groups[group].append(i)
    g = len(groups)
    if g < 2:
      raise ValueError("order-clustered errors need at least two clusters; use --unclustered for ordinary errors")
    scores = [upper_solve(r, [math.fsum(column[i] * residuals[i] for i in group) for column in q])
              for group in groups.values()]
    correction = g / (g - 1) * (n - 1) / (n - k)
    variances = [correction * dot(column, column) for column in zip(*scores)]
    df = g - 1
  else:
    sigma2 = dot(residuals, residuals) / (n - k)
    inverse = [upper_solve(r, [float(i == j) for i in range(k)]) for j in range(k)]
    variances = [sigma2 * dot(column, column) for column in zip(*inverse)]
    df, g = n - k, 0
  results = []
  for name, coefficient, variance in zip(names, coefficients, variances):
    se = math.sqrt(variance)
    t = coefficient / se if se > 0 else None
    results.append(dict(term=name, estimate=coefficient, se=se, t=t, p=t_pvalue(t, df) if t is not None else None,
                        n=n, clusters=g, df=df, subset=subset, response=response))
  return results


def table(prefix, name, rows):
  if not rows:
    return
  if prefix is None:
    print(f"# {name}")
    stream = sys.stdout
  else:
    stream = Path(f"{prefix}.{name}.tsv").open("w", newline="", encoding="utf-8")
  try:
    writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
  finally:
    if prefix is not None:
      stream.close()


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--tree", type=Path, help="rooted Newick for prepared data")
  parser.add_argument("--data", type=Path, help="prepared species TSV or CSV")
  parser.add_argument("--contrast-data", type=Path, help="separate panel for contrasts, e.g. full counts")
  parser.add_argument("--prefix", type=Path, help="write separate TSV files rather than printing to stdout")
  parser.add_argument("--analysis", choices=("both", "shares", "contrasts"), default="both")
  parser.add_argument("--transform", choices=("clr", "ilr", "alr", "custom"), default="clr")
  parser.add_argument("--reference", help="ALR denominator part (default first part)")
  parser.add_argument("--min-order-size", type=int, help="minimum tips for within-order shares (default 10, 0 skips)")
  parser.add_argument("--fold-range", type=finite, nargs=2, metavar=("LOW", "HIGH"))
  parser.add_argument("--subset", choices=("all", "cherry", "deeper"), default="all")
  parser.add_argument("--raw-rate", action="store_true", help="fit raw rather than noise-corrected contrast rates")
  parser.add_argument("--no-rate-fit", action="store_true", help="write contrast rows without fitting a rate model")
  parser.add_argument("--fixed-effects", choices=("class", "class-order", "none"), default="class")
  parser.add_argument("--unclustered", action="store_true")
  parser.add_argument("--distances", action="store_true", help="emit all Euclidean distances in the chosen coordinates")
  args = parser.parse_args()
  if bool(args.tree) != bool(args.data) or (args.contrast_data and not args.data):
    parser.error("--tree and --data must be supplied together")
  if args.min_order_size is not None and args.min_order_size != 0 and args.min_order_size < 3:
    parser.error("--min-order-size must be zero or at least three")
  if args.reference is not None and args.transform != "alr":
    parser.error("--reference requires --transform alr")
  if args.fold_range and args.fold_range[0] >= args.fold_range[1]:
    parser.error("--fold-range requires LOW < HIGH")
  if args.transform == "custom" and args.analysis != "shares" and args.data is None:
    parser.error("--transform custom requires prepared coord: columns")
  if args.distances and args.analysis == "shares":
    parser.error("--distances requires contrast coordinates")
  try:
    if args.data is None:
      newick, shares = synthetic()
      print("Using a synthetic composition panel.", file=sys.stderr)
    else:
      newick = args.tree.read_text(encoding="utf-8")
      shares = read_panel(args.data, "coord:" if args.analysis == "contrasts" and args.transform == "custom" else "part:")
    prefix = "coord:" if args.transform == "custom" else "part:"
    panel = read_panel(args.contrast_data, prefix) if args.contrast_data else shares
    if args.transform == "custom" and not args.contrast_data and args.analysis == "both":
      raise ValueError("use --contrast-data with coord: columns alongside the part: columns for share analysis")
    outputs = {}
    with Tree(newick.strip()) as tree:
      tips = {row["label"] for row in tree.nodes if row["is_tip"]}
      if args.analysis != "contrasts":
        if len(shares.measures) < 3 or not set(shares.measures) <= tips:
          raise ValueError("share regression needs at least three taxa named exactly as in the tree")
        minimum_order = args.min_order_size
        if minimum_order is None:
          minimum_order = 10 if args.data else 8
        outputs["shares"], outputs["order-signs"] = share_fits(tree, shares, minimum_order, args.fold_range)
      if args.analysis != "shares":
        if set(panel.measures) != tips:
          raise ValueError("vector contrasts require one composition row per tree tip, with matching labels")
        matrix, noise = prepare_coordinates(panel, args.transform, args.reference)
        outputs["contrasts"] = contrast_rows(tree, panel, matrix, noise)
        if not args.no_rate_fit:
          fixed = {"class": ["class_"], "class-order": ["class_", "order"], "none": []}[args.fixed_effects]
          response = "squared_norm" if args.raw_rate or noise is None else "corrected"
          outputs["rate-fit"] = rate_fit(outputs["contrasts"], args.subset, response, fixed, not args.unclustered)
        if args.distances:
          outputs["distances"] = [dict(first=a, second=b, distance=math.dist(matrix[a], matrix[b]))
                                   for a, b in combinations(matrix, 2)]
    for name, rows in outputs.items():
      table(args.prefix, name, rows)
  except (ValueError, OSError, RuntimeError, OverflowError) as exc:
    parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
  main()
