#!/usr/bin/env python3
"""Choose an expression-PC count from a rare-variant enrichment table.

This is the 95% plateau rule in
https://github.com/AoU-Multiomics-Analysis/RareVariantEnrichment/blob/main/src/rare_variant_enrichment/pc_selection.py

For each variant class, take the median of log(odds ratio) across the
selection z thresholds. A PC count is eligible only when every selected z has
a positive finite odds ratio. The plateau is 95% of that class's peak median
odds ratio. Keep the smallest PC count on the plateau. The selected count is
the larger of those per-class minima.

TOPMed enrichment tables use columns
variant_class, cutoff, npcs_format, odds_ratio
where cutoff is the positive number in "z < -cutoff". The All of Us script
uses pc_count, z_threshold (negative), and carrier_definition. This script
accepts either layout.

The All of Us default thresholds are z < -3, -4, -5, and -6. A threshold that
is not in the table is dropped, and the script says so.

  export ENRICHMENT_TSV=/path/to/enrichment_or.tsv
  python3 scripts/pc_swap/select_pc_plateau.py
"""

import csv
import math
import os
import statistics
import sys
from collections import defaultdict

PLATEAU_FRACTION = 0.95
DEFAULT_Z = (-3.0, -4.0, -5.0, -6.0)


def _float(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(value):
        return None
    return value


def load_rows(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        names = set(reader.fieldnames or [])
        if {"variant_class", "cutoff", "npcs_format", "odds_ratio"} <= names:
            layout = "topmed"
        elif {"pc_count", "z_threshold", "carrier_definition", "odds_ratio"} <= names:
            layout = "aou"
        else:
            raise SystemExit(
                "TSV needs variant_class/cutoff/npcs_format/odds_ratio "
                "or pc_count/z_threshold/carrier_definition/odds_ratio"
            )
        rows = []
        for raw in reader:
            if layout == "topmed":
                z = _float(raw["cutoff"])
                if z is None:
                    continue
                z = -abs(z)
                pc = raw["npcs_format"]
                label = raw["variant_class"]
            else:
                z = _float(raw["z_threshold"])
                pc = raw["pc_count"]
                label = raw["carrier_definition"]
            odds = _float(raw["odds_ratio"])
            pc_count = _float(pc)
            if z is None or pc_count is None or odds is None or odds <= 0 or pc_count < 0:
                continue
            rows.append((label, int(pc_count), z, odds))
        return rows


def select(rows, requested_z):
    present = {z for _, _, z, _ in rows}
    missing = [z for z in requested_z if z not in present]
    thresholds = tuple(z for z in requested_z if z in present)
    if not thresholds:
        raise SystemExit("none of the selection z thresholds are in the table")
    grouped = defaultdict(dict)
    for label, pc, z, odds in rows:
        if z in thresholds:
            grouped[(label, pc)][z] = odds
    by_label = defaultdict(dict)
    for (label, pc), values in grouped.items():
        if set(values) != set(thresholds):
            continue
        logs = [math.log(values[z]) for z in thresholds]
        by_label[label][pc] = statistics.median(logs)
    if not by_label:
        raise SystemExit("no PC count has an odds ratio at every selection z")
    per_class = {}
    for label, medians in by_label.items():
        peak_pc = max(medians, key=medians.get)
        peak_log = medians[peak_pc]
        floor = peak_log + math.log(PLATEAU_FRACTION)
        chosen = min(pc for pc, value in medians.items() if value >= floor)
        per_class[label] = (chosen, peak_pc, math.exp(peak_log), math.exp(medians[chosen]))
    selected = max(item[0] for item in per_class.values())
    return thresholds, missing, per_class, selected


def main():
    path = os.environ.get("ENRICHMENT_TSV", "").strip()
    if not path:
        raise SystemExit("Set ENRICHMENT_TSV to the enrichment odds-ratio table.")
    if not os.path.exists(path):
        raise SystemExit("Enrichment table not found: " + path)
    raw_z = os.environ.get("SELECTION_Z", "").strip()
    if raw_z:
        requested = tuple(-abs(float(part)) if float(part) > 0 else float(part) for part in raw_z.split(","))
    else:
        requested = DEFAULT_Z
    thresholds, missing, per_class, selected = select(load_rows(path), requested)
    print("plateau fraction: %.2f" % PLATEAU_FRACTION)
    print("selection z: " + ", ".join("<%g" % z for z in thresholds))
    if missing:
        print("absent from table, not used: " + ", ".join("<%g" % z for z in missing))
    for label in sorted(per_class):
        chosen, peak, peak_or, sel_or = per_class[label]
        print("%s: selected %d (peak %d, peak median OR %.3f, selected median OR %.3f)" % (
            label, chosen, peak, peak_or, sel_or))
    print("selected_pc_count: %d" % selected)


if __name__ == "__main__":
    sys.exit(main())
