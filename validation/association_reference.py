#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Optional maintainer comparison with an independently obtained treeWAS checkout.

No upstream source is copied into Obuina. Only the two published score functions
are evaluated, using supplied histories to separate scoring from reconstruction.
The output is one TSV; it does not replace the existing validation evidence.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--library', required=True, type=Path)
parser.add_argument('--treewas-source', required=True, type=Path)
parser.add_argument('--rscript', default='Rscript')
parser.add_argument('--output', required=True, type=Path)
args = parser.parse_args()
os.environ['OBUINA_LIBRARY'] = str(args.library.resolve())
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
from obuina import Tree

# These labelled node histories include reversals, anticorrelation and fractional
# ancestral states. Endpoints 0 and 1 keep treeWAS's phenotype rescaling neutral.
newick = '((A:1,B:2)AB:3,(C:4,D:5)CD:6)ROOT;'
labels = ['A', 'B', 'C', 'D', 'AB', 'CD', 'ROOT']
phenotypes, genotypes = [], []
for i in range(32):
  x = [0., 1., float(i & 1), float((i >> 1) & 1), (i % 5)/4, ((i+2) % 5)/4, .5]
  y = [float((i >> j) & 1) for j in range(4)] + [(i % 3)/2, ((i+1) % 3)/2, float(i % 2)]
  phenotypes.append(dict(zip(labels, x)))
  genotypes.append(dict(zip(labels, y)))

with tempfile.TemporaryDirectory(prefix='obuina-association-reference-') as temp:
  temp = Path(temp)
  (temp/'tree.nwk').write_text(newick)
  with (temp/'histories.tsv').open('w') as out:
    writer = csv.writer(out, delimiter='\t', lineterminator='\n'); writer.writerow(['case', 'label', 'x', 'y'])
    for i, (x, y) in enumerate(zip(phenotypes, genotypes)):
      for label in labels: writer.writerow([i, label, x[label], y[label]])
  script = temp/'reference.R'
  script.write_text('''args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(ape))
# Every supplied phenotype already spans exactly [0,1]. Check this contract
# explicitly; rescaling is the identity and needs no scales installation.
rescale <- function(x, to) { stopifnot(identical(range(x), c(0,1)), identical(to,c(0,1))); x }
source(file.path(args[1], "R", "simultaneous.test.R"))
source(file.path(args[1], "R", "subsequent.test.R"))
tree <- read.tree(file.path(args[2], "tree.nwk"))
histories <- read.delim(file.path(args[2], "histories.tsv"))
labels <- c(tree$tip.label, tree$node.label)
records <- list()
for (i in unique(histories$case)) {
  rows <- histories[histories$case == i, ]
  rows <- rows[match(labels, rows$label), ]
  y <- cbind(rows$y, rows$y)
  records[[length(records)+1]] <- data.frame(case=i, method="treewas-simultaneous",
    score=simultaneous.test(y, rows$x, tree)[1])
  records[[length(records)+1]] <- data.frame(case=i, method="treewas-subsequent",
    score=subsequent.test(y, rows$x, tree)[1])
}
write.table(do.call(rbind, records), file.path(args[2], "scores.tsv"), sep="\\t", row.names=FALSE, quote=FALSE)
''')
  subprocess.run([args.rscript, str(script), str(args.treewas_source.resolve()), str(temp)], check=True)
  rows = list(csv.DictReader((temp/'scores.tsv').open(), delimiter='\t'))
  records = []
  with Tree(newick) as tree:
    for row in rows:
      i, method, expected = int(row['case']), row['method'], float(row['score'])
      x = [phenotypes[i][node['label']] for node in tree.nodes]
      y = [genotypes[i][node['label']] for node in tree.nodes]
      actual = tree.analyse(method, x, predictors=[y], ancestral=True)['signed_score']
      error = abs(expected-actual)
      records.append((i, method, expected, actual, error))
      assert math.isclose(actual, expected, abs_tol=2e-12, rel_tol=2e-12), records[-1]
  args.output.parent.mkdir(parents=True, exist_ok=True)
  with args.output.open('w') as out:
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(['case', 'method', 'treewas_signed_score', 'obuina_signed_score', 'absolute_error'])
    writer.writerows(records)
  print(f'{len(records)} treeWAS score comparisons passed; largest absolute error {max(r[-1] for r in records):.3g}')
