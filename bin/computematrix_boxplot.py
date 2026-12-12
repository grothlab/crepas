#!/usr/bin/env python3
"""Box plots of the mean signal per region, by region group, from a deepTools computeMatrix
matrix (.mat.gz).

For every region and sample the bins of the matrix are averaged: the scaled region body in
scale-regions mode, the whole window in reference-point mode (or --window all/body to choose).
Bins without data (NaN, when computeMatrix ran without --missingDataAsZero) are left out of the
mean, and regions without any data are left out of the plot.

Outputs, all prefixed with --prefix:
  .region_values.tsv   one row per region: chrom, start, end, name, group, one column per sample
  .region_summary.tsv  one row per group and sample: regions, regions with data, mean, quartiles
  .region_boxplot.pdf  one box per sample within each group
"""

import argparse
import gzip
import json
import math
import os
import sys

os.environ.setdefault("MPLCONFIGDIR", os.path.join(os.getcwd(), ".mplconfig"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--matrix", required=True, help="computeMatrix output (.mat.gz)")
    parser.add_argument("--prefix", required=True, help="Prefix of the output files")
    parser.add_argument("--window", choices=["auto", "body", "all"], default="auto",
                        help="Bins to average: the scaled region body, all bins, or auto (body in scale-regions mode, all otherwise)")
    parser.add_argument("--group_labels", nargs="+", help="Labels of the region groups (default: from the matrix)")
    parser.add_argument("--title", default="", help="Plot title")
    parser.add_argument("--ylabel", default="Mean signal per region", help="Y-axis label")
    parser.add_argument("--plot_height", type=float, default=5, help="Plot height in inches")
    return parser.parse_args()


def read_matrix(path):
    with gzip.open(path, "rt") as handle:
        header_line = handle.readline()
        if not header_line.startswith("@"):
            sys.exit(f"ERROR: {path} does not start with a computeMatrix header line")
        header = json.loads(header_line[1:])
        regions, rows = [], []
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            regions.append(fields[:6])
            rows.append([float(v) for v in fields[6:]])
    return header, regions, np.array(rows, dtype=float).reshape(len(rows), -1)


def body_bins(header, sample):
    """Column range of the scaled region body within one sample's block of bins."""
    bin_size = header["bin size"][sample]
    unscaled5 = header.get("unscaled 5 prime", [0] * len(header["sample_labels"]))[sample]
    start = (header["upstream"][sample] + unscaled5) // bin_size
    return start, start + header["body"][sample] // bin_size


def fmt(value):
    return "NA" if value is None or (isinstance(value, float) and math.isnan(value)) else f"{value:.6g}"


def main():
    args = parse_args()
    header, regions, matrix = read_matrix(args.matrix)
    samples = header["sample_labels"]
    groups = args.group_labels or header["group_labels"]
    if len(groups) != len(header["group_labels"]):
        sys.exit(f"ERROR: {len(groups)} group labels given for {len(header['group_labels'])} region groups in the matrix")
    bounds = header["sample_boundaries"]
    gbounds = header["group_boundaries"]

    # Mean of the selected bins per region and sample
    means = np.full((len(regions), len(samples)), np.nan)
    for s in range(len(samples)):
        block = matrix[:, bounds[s]:bounds[s + 1]]
        use_body = args.window == "body" or (args.window == "auto" and header["body"][s] > 0)
        if use_body:
            if header["body"][s] == 0:
                sys.exit("ERROR: --window body needs a scale-regions matrix")
            start, end = body_bins(header, s)
            block = block[:, start:end]
        with np.errstate(all="ignore"):
            counts = np.sum(~np.isnan(block), axis=1)
            sums = np.nansum(block, axis=1)
            means[:, s] = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)
    region_group = np.empty(len(regions), dtype=object)
    for g, label in enumerate(groups):
        region_group[gbounds[g]:gbounds[g + 1]] = label

    with open(f"{args.prefix}.region_values.tsv", "w") as out:
        out.write("chrom\tstart\tend\tname\tgroup\t" + "\t".join(samples) + "\n")
        for region, group, row in zip(regions, region_group, means):
            out.write("\t".join(region[:4]) + f"\t{group}\t" + "\t".join(fmt(v) for v in row) + "\n")

    box_data = {}
    with open(f"{args.prefix}.region_summary.tsv", "w") as out:
        out.write("group\tsample\tregions\tregions_with_data\tmean\tq1\tmedian\tq3\n")
        for group in groups:
            in_group = region_group == group
            for s, sample in enumerate(samples):
                vals = means[in_group, s]
                vals = vals[~np.isnan(vals)]
                box_data[(group, sample)] = vals
                if vals.size:
                    q1, median, q3 = np.percentile(vals, [25, 50, 75])
                    stats = [vals.mean(), q1, median, q3]
                else:
                    stats = [None] * 4
                out.write(f"{group}\t{sample}\t{int(in_group.sum())}\t{vals.size}\t" + "\t".join(fmt(v) for v in stats) + "\n")

    n = len(samples)
    width = max(4.0, 1.2 + 0.35 * n * len(groups) + 0.4 * len(groups))
    fig, ax = plt.subplots(figsize=(width, args.plot_height))
    cmap = plt.get_cmap("tab10" if n <= 10 else "tab20")
    box_width = 0.8 / n
    handles = []
    for s, sample in enumerate(samples):
        positions = [g + (s - (n - 1) / 2) * box_width for g in range(len(groups))]
        data = [box_data[(group, sample)] if box_data[(group, sample)].size else [np.nan] for group in groups]
        boxes = ax.boxplot(data, positions=positions, widths=box_width * 0.9, showfliers=False,
                           patch_artist=True, manage_ticks=False, medianprops={"color": "black"})
        for patch in boxes["boxes"]:
            patch.set_facecolor(cmap(s % cmap.N))
            patch.set_alpha(0.85)
        handles.append(boxes["boxes"][0])
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"{group}\n(n={int((region_group == group).sum())})" for group in groups])
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylabel(args.ylabel)
    if args.title:
        ax.set_title(args.title)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles, samples, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize="small")
    fig.savefig(f"{args.prefix}.region_boxplot.pdf", bbox_inches="tight")
    print(f"{len(regions)} regions in {len(groups)} group(s) x {n} sample(s)")


if __name__ == "__main__":
    main()
