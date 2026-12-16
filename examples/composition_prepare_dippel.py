"""Prepare the primary Dippel–Harris panels from the authors' tabulated counts.

Requires the full and subsampled count tables from the study data release.
Run PYTHONPATH=python python3 examples/composition_prepare_dippel.py --help.
SPDX-License-Identifier: MIT
"""
import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import math
from pathlib import Path

from obuina import Tree


COMPLEMENT = str.maketrans("ACGT", "TGCA")


@lru_cache(maxsize=None)
def folded_label(triplet, mutation):
  if len(triplet) != 3 or set(triplet) - set("ACGT") or len(mutation) != 3 or mutation[:2] != triplet[1] + ">":
    raise ValueError(f"invalid strand-folded mutation channel {triplet!r}/{mutation!r}")
  alternate = triplet[0] + mutation[-1] + triplet[-1]
  if mutation[-1] not in "ACGT" or alternate == triplet:
    raise ValueError(f"invalid strand-folded mutation channel {triplet!r}/{mutation!r}")
  candidates = []
  for source, target in ((triplet, alternate), (alternate, triplet)):
    for first, second in ((source, target), (source.translate(COMPLEMENT)[::-1], target.translate(COMPLEMENT)[::-1])):
      reference, derived = first[1], second[1]
      if reference == "C" or (reference == "T" and derived == "A"):
        key = f"{first[0]}[{reference}>{derived}]{first[2]}"
        candidates.append(key)
  return min(candidates, key=lambda x: (x[2] != "C", x))


def read_tsv(path):
  with path.open(newline="", encoding="utf-8") as source:
    yield from csv.DictReader(source, delimiter="\t")


def study_panel(data, tips):
  chosen = {}
  for row in read_tsv(data / "genomes.tsv"):
    taxon = row["species"].replace(" ", "_")
    if row["exclude_reason"] or not row["theta"] or taxon not in tips:
      continue
    theta = float(row["theta"])
    if math.isfinite(theta) and theta >= 4e-4 and (taxon not in chosen or theta > float(chosen[taxon]["theta"])):
      chosen[taxon] = row
  if tips != set(chosen):
    raise ValueError(f"dated tree has {len(tips - set(chosen))} tips missing from the eligible genome panel")

  class_counts = defaultdict(Counter)
  for row in chosen.values():
    if row["class"]:
      class_counts[row["order"]][row["class"]] += 1
  modal_class = {order: min(counts, key=lambda cls: (-counts[cls], cls))
                 for order, counts in class_counts.items()}
  for taxon, row in sorted(chosen.items()):
    order = row["order"]
    cls = row["class"] or ("Testudines" if order == "Testudines" else modal_class.get(order, "?"))
    # Match the study's class labels (Dippel and Harris, mutspec/pairs.py at 99be53b).
    # Taxonomic mapping copyright (c) 2026 Kelley Harris, MIT licence.
    cls = {"Hyperoartia": "Cyclostomata", "Myxini": "Cyclostomata", "Cladistia": "?"}.get(cls, cls)
    yield taxon, row["biosample"], math.log10(float(row["theta"])), cls, order


def weighted_parts(path, reference):
  rows = list(read_tsv(path))
  targets = {}
  for row in rows:
    if row["category"] == "baseline":
      triplet, count = row["triplet"], float(row["targets"])
      if triplet in targets and targets[triplet] != count:
        raise ValueError(f"{path}: inconsistent baseline targets for {triplet}")
      targets[triplet] = count
  if set(targets) != set(reference) or any(not math.isfinite(value) or value <= 0 for value in targets.values()):
    raise ValueError(f"{path}: positive baseline targets must cover the reference triplets")
  factors = {triplet: value / targets[triplet] for triplet, value in reference.items()}
  parts, squares = defaultdict(list), defaultdict(list)
  for row in rows:
    triplet = row["triplet"]
    label = folded_label(triplet, row["mutation_type"])
    observed = int(row["observed"])
    if observed < 0:
      raise ValueError(f"{path}: negative observed count")
    factor = factors[triplet]
    parts[label].append(observed * factor)
    squares[label].append(observed * factor * factor)
  if len(parts) != 52:
    raise ValueError(f"{path}: expected the 52 folded classes, found {len(parts)}")
  return ({label: math.fsum(values) for label, values in parts.items()},
          {label: math.fsum(values) for label, values in squares.items()})


def panel_rows(data, count_kind, selected, reference):
  rows, labels = [], None
  for taxon, biosample, theta, cls, order in selected:
    parts, squares = weighted_parts(data / f"counts_{count_kind}" / f"{biosample}.tsv", reference)
    if labels is None:
      labels = sorted(parts)
    if set(parts) != set(labels):
      raise ValueError(f"{biosample}: folded class names differ between genomes")
    row = [taxon, theta, cls, order, *(parts[label] for label in labels)]
    if count_kind == "full":
      if min(parts.values()) <= 0:
        raise ValueError(f"{biosample}: empty full-count class cannot be transformed by CLR")
      row += [squares[label] for label in labels]
    rows.append(row)
  fields = ["taxon", "covariate", "class", "order", *("part:" + name for name in labels)]
  if count_kind == "full":
    fields += ["weighted_square:" + name for name in labels]
  return fields, rows


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("study_data", type=Path, help="authors' data directory, with both counts archives unpacked")
  parser.add_argument("--prefix", type=Path, required=True, help="output prefix for prepared TSVs")
  args = parser.parse_args()
  data = args.study_data
  try:
    newick = (data / "tree" / "dated.nwk").read_text(encoding="utf-8").strip()
    with Tree(newick) as tree:
      tips = {node["label"] for node in tree.nodes if node["is_tip"]}
    selected = list(study_panel(data, tips))
    if not selected:
      raise ValueError("no eligible taxa in the dated tree")
    missing = [data / f"counts_{kind}" / f"{biosample}.tsv" for _, biosample, *_ in selected
               for kind in ("sub", "full") if not (data / f"counts_{kind}" / f"{biosample}.tsv").is_file()]
    if missing:
      raise ValueError(f"{len(missing)} required count tables are missing, starting with {missing[0]}")
    with (data / "reference" / "hg38_triplet32.csv").open(newline="", encoding="utf-8") as source:
      reader = csv.reader(source)
      next(reader)
      reference = {triplet: float(targets) for triplet, targets in reader}
    if len(reference) != 32 or any(not math.isfinite(value) or value <= 0 for value in reference.values()):
      raise ValueError("reference table must contain 32 triplets with positive target counts")
    panels = {kind: panel_rows(data, kind, selected, reference) for kind in ("sub", "full")}
    for kind, (fields, rows) in panels.items():
      path = Path(f"{args.prefix}.{kind}.tsv")
      with path.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.writer(destination, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)
      print(f"Wrote {len(rows)} taxa to {path}")
  except (ValueError, OSError, RuntimeError, KeyError) as exc:
    parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
  main()
