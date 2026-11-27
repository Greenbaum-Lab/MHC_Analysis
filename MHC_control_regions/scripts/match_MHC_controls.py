"""Add exact MHC counts and matching-window highlights to HGDP pilot results.

Windows example:
python D:\\HGDP\\match_MHC_controls.py --folder D:\\HGDP --results D:\\HGDP\\pilot_autosomes_1_22 --tolerance 0.10

Keep count_genome_windows.py in the same folder as this script. Existing
genome-wide counts are reused. Only chr6 is streamed, through the MHC end.
No raw VCF or existing pilot output is modified. MHC counts are cached for
later plotting with different matching tolerances.

Matching is provisional: length and SNP-count matching only. There is no
accessibility mask or gene-density matching. Matching windows are candidates,
not a random selection of controls. MHC SNP counts are computed separately
under each panel's filters, using the exact 1-based inclusive interval.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import sys
import time
from datetime import datetime, timezone
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path

try:
    from count_genome_windows import allele_counts, audit_genotypes, COUNT_COLUMNS
except ImportError as exc:
    raise SystemExit("Keep count_genome_windows.py in the same folder as this script.") from exc

VERSION = "1.0"
PANELS = [
    ("polymorphic_snp_sites", "PASS", "#286B8D"),
    ("polymorphic_snp_sites_high_call", "high_call", "#B26A34"),
]


def matching_bounds(count, tolerance):
    if count <= 0:
        raise ValueError("The MHC count is zero; inspect the input and filters before matching.")
    t = Decimal(str(tolerance))
    lower = int((Decimal(count) * (1 - t)).to_integral_value(rounding=ROUND_CEILING))
    upper = int((Decimal(count) * (1 + t)).to_integral_value(rounding=ROUND_FLOOR))
    return lower, upper


def count_exact_mhc(path, start, end, call_fraction, expected_samples, expected_reference):
    counts = {k: 0 for k in COUNT_COLUMNS}
    last_position = None
    last_scanned = 0
    flags = [False] * len(COUNT_COLUMNS)
    samples = None
    reference = None
    chr_length = None
    audited = records = 0
    passed_end = False
    begin = time.monotonic()

    def flush():
        for name, value in zip(COUNT_COLUMNS, flags):
            counts[name] += int(value)

    print(f"Counting exact MHC interval: chr6:{start:,}-{end:,}", flush=True)
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##reference="):
                reference = line.strip().split("=", 1)[1]
            elif line.startswith("##contig=<"):
                match = re.search(r"ID=(?:chr)?6,length=(\d+)(?:,|>)", line)
                if match:
                    chr_length = int(match[1])
            elif line.startswith("#CHROM"):
                samples = line.rstrip("\r\n").split("\t")[9:]
                if len(set(samples)) != len(samples) or set(samples) != set(expected_samples):
                    raise ValueError("The chr6 sample IDs do not match the pilot cohort.")
                if not reference or "grch38" not in reference.lower() or reference != expected_reference:
                    raise ValueError("The chr6 reference differs from the original pilot reference.")
                if chr_length is None or not 1 <= start <= end <= chr_length:
                    raise ValueError("The MHC interval is invalid for the chr6 header length.")
            elif line.startswith("#"):
                continue
            else:
                if samples is None:
                    raise ValueError("Missing VCF #CHROM header.")
                fields = line.rstrip("\r\n").split("\t", 9)
                if len(fields) < 8 or fields[0].removeprefix("chr") != "6":
                    raise ValueError("Unexpected chromosome or malformed VCF record.")
                position = int(fields[1])
                if not 1 <= position <= chr_length or position < last_scanned:
                    raise ValueError("Unsorted or invalid VCF coordinates.")
                last_scanned = position
                records += 1
                if records % 100_000 == 0:
                    print(f"  Scanned {records:,} records; chr6 position {position:,}; "
                          f"{(time.monotonic()-begin)/60:.1f} min", flush=True)
                if position > end:
                    passed_end = True
                    break
                if position < start:
                    continue
                if last_position is not None and position != last_position:
                    flush()
                    flags = [False] * len(COUNT_COLUMNS)
                last_position = position
                if fields[6] != "PASS":
                    continue
                ref = fields[3].upper()
                alts = fields[4].upper().split(",")
                if ref not in ("A", "C", "G", "T") or any(a not in ("A", "C", "G", "T") for a in alts):
                    continue
                if len(set([ref] + alts)) != len(alts) + 1:
                    raise ValueError("Repeated REF/ALT bases in a SNP record.")
                allele_numbers, an = allele_counts(fields[7], len(alts), 2 * len(samples))
                if audited < 100:
                    audit_genotypes(fields, allele_numbers, len(samples))
                    audited += 1
                polymorphic = sum(x > 0 for x in allele_numbers) >= 2
                high_call = an >= math.ceil(call_fraction * 2 * len(samples))
                flags[0] = True
                flags[1] |= polymorphic
                flags[2] |= polymorphic and high_call
                flags[3] |= polymorphic and len(alts) == 1
        if last_position is not None:
            flush()
    if not passed_end:
        raise ValueError("The VCF ended before a record beyond the MHC; check download completeness.")
    if counts["polymorphic_snp_sites"] <= 0:
        raise ValueError("No polymorphic PASS SNPs found in the MHC.")
    return dict(chromosome="chr6", start_1based=start, end_1based=end,
        length_bp=end-start+1, counts=counts, audited_pass_snp_records=audited,
        reference=reference, sample_count=len(samples),
        elapsed_seconds=round(time.monotonic()-begin, 2),
        note="Only the prefix through the MHC was read; source whole-file checksum was not verified here.")


def load_pilot(results, expected_length):
    metadata = json.loads((results / "run_summary.json").read_text(encoding="utf-8"))
    if metadata.get("script_version") != "1.0":
        raise ValueError("This add-on expects count_genome_windows.py version 1.0 results.")
    if metadata.get("coordinate_system") != "1-based inclusive" or metadata.get("window_bp") != expected_length:
        raise ValueError("Pilot coordinates or window length do not match the MHC interval.")
    samples = metadata.get("sample_ids", [])
    if len(samples) != metadata.get("expected_samples") or len(set(samples)) != len(samples):
        raise ValueError("Pilot sample IDs are missing or inconsistent.")
    fraction = metadata.get("called_allele_fraction_threshold")
    if not isinstance(fraction, (int, float)) or not 0 < fraction <= 1:
        raise ValueError("Pilot called-allele threshold is invalid.")
    references = {s.get("reference") for s in metadata["chromosomes"]}
    if len(references) != 1 or not next(iter(references)):
        raise ValueError("Pilot chromosomes have inconsistent reference identifiers.")
    chr6 = [s for s in metadata["chromosomes"] if s["chromosome"].removeprefix("chr") == "6"]
    if len(chr6) != 1:
        raise ValueError("The pilot run must contain chromosome 6.")
    with (results / "window_snp_counts.csv").open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
        original_columns = reader.fieldnames
    if not rows:
        raise ValueError("No pilot windows found.")
    seen = set()
    for row in rows:
        for name in ["start_1based", "end_1based", "length_bp"] + COUNT_COLUMNS:
            row[name] = int(row[name])
        start, end = row["start_1based"], row["end_1based"]
        if start < 1 or end < start or row["length_bp"] != end-start+1:
            raise ValueError("Invalid pilot window coordinates.")
        full = str(row["full_length"]).lower() == "true"
        if full != (row["length_bp"] == expected_length):
            raise ValueError("Inconsistent full_length flag in the pilot CSV.")
        row["full_length"] = full
        if not 0 <= row["polymorphic_snp_sites_high_call"] <= row["polymorphic_snp_sites"] <= row["pass_snp_sites"]:
            raise ValueError("Inconsistent SNP counts in the pilot CSV.")
        key = (row["chromosome"], start, end)
        if key in seen:
            raise ValueError("Duplicated windows in the pilot CSV.")
        seen.add(key)
    for summary in metadata["chromosomes"]:
        chrom = summary["chromosome"]
        selected = [r for r in rows if r["chromosome"] == chrom]
        for name in COUNT_COLUMNS:
            if sum(r[name] for r in selected) != summary["site_counts"][name]:
                raise ValueError("CSV totals differ from run_summary.json; use files from the same run.")
    return metadata, rows, original_columns, samples, fraction, chr6[0]


def annotate_rows(rows, mhc, tolerance):
    comparisons = {}
    for name, short, color in PANELS:
        value = mhc["counts"][name]
        low, high = matching_bounds(value, tolerance)
        comparisons[short] = dict(mhc_snp_sites=value, lower_bound_inclusive=low,
                                 upper_bound_inclusive=high, similar_regions=0)
    start, end = mhc["start_1based"], mhc["end_1based"]
    for row in rows:
        row["region_id"] = f"{row['chromosome']}:{row['start_1based']}-{row['end_1based']}"
        overlaps = row["chromosome"].removeprefix("chr") == "6" and row["start_1based"] <= end and row["end_1based"] >= start
        row["overlaps_MHC"] = overlaps
        row["eligible_full_length_nonMHC"] = bool(row["full_length"] and not overlaps)
        for name, short, color in PANELS:
            c = comparisons[short]
            row["pct_difference_from_MHC_" + short] = round(100*(row[name]-c["mhc_snp_sites"])/c["mhc_snp_sites"], 5)
            matched = row["eligible_full_length_nonMHC"] and c["lower_bound_inclusive"] <= row[name] <= c["upper_bound_inclusive"]
            row["similar_" + short] = matched
            c["similar_regions"] += int(matched)
    return comparisons


def write_csv(path, rows, columns):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def draw_figure(rows, mhc, comparisons, fraction, tolerance, out, bins_count):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    eligible = [r for r in rows if r["eligible_full_length_nonMHC"]]
    if not eligible:
        raise ValueError("No full-length non-MHC windows remain for plotting.")
    max_value = max([r[p[0]] for r in eligible for p in PANELS] + [c["upper_bound_inclusive"] for c in comparisons.values()])
    bins = np.linspace(0, max_value*1.025 + 1, bins_count+1)
    total_counts = [np.histogram([r[p[0]] for r in eligible], bins=bins)[0] for p in PANELS]
    ymax = max(1, max(int(h.max()) for h in total_counts)) * 1.15
    dark, light = "#155B3B", "#9BD29D"
    plt.rcParams.update({"font.size":10, "axes.spines.top":False, "axes.spines.right":False})
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.7), sharex=True, sharey=True)
    fig.subplots_adjust(left=.065, right=.975, bottom=.32, top=.76, wspace=.17)
    for ax, (column, short, base_color) in zip(axes, PANELS):
        c = comparisons[short]
        matching = [r[column] for r in eligible if r["similar_"+short]]
        other = [r[column] for r in eligible if not r["similar_"+short]]
        ax.axvspan(c["lower_bound_inclusive"], c["upper_bound_inclusive"], color=light, alpha=.20, zorder=0)
        ax.hist([other, matching], bins=bins, stacked=True, color=[base_color, light],
                edgecolor="white", linewidth=.45, zorder=2)
        ax.axvline(c["mhc_snp_sites"], color=dark, linewidth=2.4, zorder=4)
        title = "A  PASS polymorphic SNP sites" if short == "PASS" else f"B  PASS SNP sites; called alleles >= {fraction:.0%}"
        ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=15)
        ax.set_xlim(0, bins[-1]); ax.set_ylim(0, ymax)
        ax.set_xlabel(f"Polymorphic SNP sites per {mhc['length_bp']:,}-bp region", labelpad=10)
        ax.xaxis.set_major_locator(MaxNLocator(6))
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.grid(axis="y", alpha=.16, zorder=0)
        ax.text(.97, .96, f"MHC = {c['mhc_snp_sites']:,} SNP sites", transform=ax.transAxes,
                ha="right", va="top", color=dark, fontsize=11,
                bbox=dict(facecolor="white", edgecolor="none", alpha=.88, pad=3))
        ax.text(.5, -.28, f"Similar regions: {c['similar_regions']:,}", transform=ax.transAxes,
                ha="center", va="top", fontsize=13, fontweight="bold", color=dark)
        ax.text(.5, -.39, f"Matching range: {c['lower_bound_inclusive']:,}-{c['upper_bound_inclusive']:,} SNP sites "
                f"(+/-{100*tolerance:g}%)", transform=ax.transAxes, ha="center", va="top", fontsize=10)
    axes[0].set_ylabel("Number of genomic regions", labelpad=9)
    chromosomes = {r["chromosome"] for r in rows}
    excluded = sum(r["full_length"] and r["overlaps_MHC"] for r in rows)
    fig.suptitle("Autosomal regions compared with the MHC", fontsize=19, fontweight="bold", y=.96)
    fig.text(.5,.895,f"{len(chromosomes)} autosomes | {len(eligible):,} full-length non-MHC windows | "
             f"MHC: chr6:{mhc['start_1based']:,}-{mhc['end_1based']:,} (GRCh38)", ha="center", fontsize=11)
    fig.legend(handles=[Line2D([0],[0],color=dark,lw=2.4,label="Exact MHC SNP count"),
                        Patch(facecolor=light,label="Similar regions (candidate subset)"),
                        Patch(facecolor="#71818B",label="Other regions (blue / orange by panel)")],
               loc="upper center",bbox_to_anchor=(.5,.862),ncol=3,frameon=False,fontsize=10)
    fig.text(.5,.045,f"{excluded} full-length window(s) overlapping the MHC excluded. Short end windows excluded. No accessibility mask.\n"
             "The matching tolerance and call-rate comparison are provisional; candidates have not been randomly sampled.",
             ha="center",va="bottom",fontsize=9,color="#555555",linespacing=1.5)
    for ext in ("png", "svg"):
        fig.savefig(out / ("snp_count_histograms_MHC."+ext), dpi=180, bbox_inches="tight", pad_inches=.18)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--folder", type=Path, required=True, help="Folder containing the original chromosome VCFs")
    parser.add_argument("--results", type=Path, required=True, help="Existing pilot output folder with CSV and JSON")
    parser.add_argument("--tolerance", type=float, default=.10, help="Relative SNP-count tolerance; 0.10 means +/-10%%")
    parser.add_argument("--mhc-start", type=int, default=28_510_120)
    parser.add_argument("--mhc-end", type=int, default=33_480_577)
    parser.add_argument("--bins", type=int, default=40)
    parser.add_argument("--outdir", type=Path)
    args = parser.parse_args()
    if not 0 <= args.tolerance <= 1 or not 1 <= args.mhc_start <= args.mhc_end or args.bins < 2:
        parser.error("Invalid matching tolerance, interval or number of histogram bins.")
    import matplotlib  # Check plotting dependency before reading the chromosome.
    metadata, rows, old_columns, samples, fraction, chr6_summary = load_pilot(args.results, args.mhc_end-args.mhc_start+1)
    source = args.folder / "hgdp_wgs.20190516.full.chr6.vcf.gz"
    stat = source.stat()
    if stat.st_size != chr6_summary["input_size_bytes"]:
        raise ValueError("The chr6 file size differs from the file used for the pilot.")
    out = args.outdir or args.results / "mhc_comparison"
    if out.resolve() == args.results.resolve():
        raise ValueError("Use a separate output directory to preserve the original pilot results.")
    out.mkdir(parents=True, exist_ok=True)
    identity = dict(version=VERSION, source=str(source.resolve()), source_size=stat.st_size,
        source_mtime_ns=stat.st_mtime_ns, start=args.mhc_start, end=args.mhc_end,
        call_fraction=fraction, reference=chr6_summary["reference"],
        sample_ids_sha256=hashlib.sha256("\n".join(sorted(samples)).encode()).hexdigest())
    cache = out / "mhc_snp_counts.json"
    if cache.is_file():
        data = json.loads(cache.read_text(encoding="utf-8"))
    else:
        data = {}
    if data.get("identity") == identity:
        mhc = data["mhc"]
        print("Using cached exact MHC counts.", flush=True)
    else:
        mhc = count_exact_mhc(source,args.mhc_start,args.mhc_end,fraction,samples,chr6_summary["reference"])
        cache.write_text(json.dumps(dict(identity=identity,mhc=mhc),indent=2)+"\n",encoding="utf-8")
    comparisons = annotate_rows(rows,mhc,args.tolerance)
    extras = ["region_id","overlaps_MHC","eligible_full_length_nonMHC",
              "pct_difference_from_MHC_PASS","similar_PASS",
              "pct_difference_from_MHC_high_call","similar_high_call"]
    columns = old_columns + extras
    write_csv(out / "window_snp_counts_with_MHC.csv",rows,columns)
    for short in ("PASS","high_call"):
        write_csv(out / ("candidate_regions_"+short+".csv"),[r for r in rows if r["similar_"+short]],columns)
    draw_figure(rows,mhc,comparisons,fraction,args.tolerance,out,args.bins)
    summary = dict(version=VERSION,created_utc=datetime.now(timezone.utc).isoformat(),
        pilot_results=str(args.results.resolve()),mhc=mhc,tolerance=args.tolerance,
        comparisons=comparisons,
        full_length_nonMHC_windows=sum(r["eligible_full_length_nonMHC"] for r in rows),
        full_length_MHC_overlap_windows_excluded=sum(r["full_length"] and r["overlaps_MHC"] for r in rows),
        limitations=["Same exploratory SNP filters as the pilot; original manuscript filters not yet confirmed.",
          "No accessibility mask or gene-density matching. Very low counts may reflect gaps or uncallable sequence.",
          "Candidates are matched by length and SNP count; they have not been randomly sampled.",
          "Each panel matches to its own MHC count; its candidate list may differ."])
    (out / "mhc_comparison_summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    for short,c in comparisons.items():
        print(f"{short}: MHC={c['mhc_snp_sites']:,}; range={c['lower_bound_inclusive']:,}-"
              f"{c['upper_bound_inclusive']:,}; similar regions={c['similar_regions']}",flush=True)
    print("Results saved to: "+str(out.resolve()),flush=True)


if __name__ == "__main__":
    try:
        main()
    except (OSError,ValueError,KeyError,ImportError,EOFError) as exc:
        print("\nSTOPPED: "+str(exc),file=sys.stderr)
        raise SystemExit(1)
