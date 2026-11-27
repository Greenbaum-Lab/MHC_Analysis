"""Exploratory HGDP SNP-window counts on Windows, macOS or Linux.

Run: py -3.13 count_genome_windows.py --folder D:\\HGDP --chromosomes 22 1

Uses the original whole-cohort INFO/AC and INFO/AN annotations; it neither
subsets individuals nor applies genotype-level filters. Pure SNP records only
(REF and every ALT are distinct A/C/G/T bases). Each genomic position counts
once, including multiallelic SNPs. Repeated-position SNP records are merged by
OR for the site-level criteria, not summed. AC/AN are audited against GT for
the first 100 PASS SNP records of each input. An inconsistency stops the run.

Counts are descriptive: no accessibility mask or gene annotations are used.
The 95% called-allele column is a sensitivity diagnostic, not a recommended
final quality threshold. Match the original manuscript's filtering before
using any results for control selection. This is not a full VCF validator.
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
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

VERSION = "1.0"
COUNT_COLUMNS = [
    "pass_snp_sites",
    "polymorphic_snp_sites",
    "polymorphic_snp_sites_high_call",
    "biallelic_polymorphic_snp_sites",
]


def allele_counts(info, number_alt, max_alleles):
    tags = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
    try:
        ac = [int(x) for x in tags["AC"].split(",")]
        an = int(tags["AN"])
    except (KeyError, ValueError) as exc:
        raise ValueError("A PASS SNP record lacks valid INFO/AC or INFO/AN.") from exc
    if len(ac) != number_alt or any(x < 0 for x in ac) or not 0 <= sum(ac) <= an <= max_alleles:
        raise ValueError("Inconsistent AC/AN or non-diploid allele total.")
    return [an - sum(ac)] + ac, an


def audit_genotypes(fields, expected_counts, n_samples):
    if len(fields) < 10 or "GT" not in fields[8].split(":"):
        raise ValueError("GT is missing; unable to audit cohort allele counts.")
    gt_index = fields[8].split(":").index("GT")
    sample_fields = fields[9].split("\t")
    if len(sample_fields) != n_samples:
        raise ValueError("Sample column count does not match the VCF header.")
    observed = [0] * len(expected_counts)
    for sample in sample_fields:
        values = sample.split(":", gt_index + 1)
        gt = values[gt_index] if gt_index < len(values) else "."
        alleles = re.split(r"[/|]", gt)
        if gt != "." and len(alleles) != 2:
            raise ValueError("Unexpected non-diploid GT in an autosomal record.")
        for allele in alleles:
            if allele == ".":
                continue
            if not allele.isdigit() or not 0 <= int(allele) < len(observed):
                raise ValueError("Invalid GT allele index.")
            observed[int(allele)] += 1
    if observed != expected_counts:
        raise ValueError("INFO/AC or AN differs from GT. Do not use these annotations without recalculation.")


def count_chromosome(path, chromosome, window_bp, expected_samples, call_fraction, audit_n):
    start_time = time.monotonic()
    expected_chrom = chromosome.removeprefix("chr")
    lengths = {}
    reference = None
    samples = None
    rows = None
    stats = Counter()
    filters = Counter()
    last_position = None
    flags = [False] * len(COUNT_COLUMNS)

    def flush():
        if last_position is not None:
            row = rows[(last_position - 1) // window_bp]
            for name, value in zip(COUNT_COLUMNS, flags):
                row[name] += int(value)

    print("\nReading " + path.name, flush=True)
    with gzip.open(path, "rt", encoding="utf-8") as vcf:
        for line in vcf:
            if line.startswith("##reference="):
                reference = line.strip().split("=", 1)[1]
            elif line.startswith("##contig=<"):
                match = re.search(r"ID=([^,>]+).*?length=(\d+)", line, re.I)
                if match:
                    lengths[match[1].removeprefix("chr")] = int(match[2])
            elif line.startswith("#CHROM"):
                samples = line.rstrip("\r\n").split("\t")[9:]
                if len(samples) != expected_samples or len(set(samples)) != len(samples):
                    raise ValueError("Unexpected sample count or duplicated sample IDs: " + str(len(samples)))
                if not reference or "grch38" not in reference.lower():
                    raise ValueError("A GRCh38 reference was not identified in the header.")
                if expected_chrom not in lengths:
                    raise ValueError("Chromosome length is absent from the header.")
                length = lengths[expected_chrom]
                rows = []
                for start0 in range(0, length, window_bp):
                    end1 = min(start0 + window_bp, length)
                    rows.append(dict(
                        chromosome="chr" + expected_chrom,
                        start_1based=start0 + 1, end_1based=end1,
                        length_bp=end1 - start0,
                        full_length=(end1 - start0 == window_bp),
                        **{name: 0 for name in COUNT_COLUMNS},
                    ))
                print(f"Samples: {len(samples)}; chromosome length: {length:,} bp", flush=True)
            elif line.startswith("#"):
                continue
            else:
                if rows is None:
                    raise ValueError("VCF data appeared before a valid #CHROM header.")
                fields = line.rstrip("\r\n").split("\t", 9)
                if len(fields) < 8 or fields[0].removeprefix("chr") != expected_chrom:
                    raise ValueError("Unexpected chromosome or malformed VCF record.")
                position = int(fields[1])
                if not 1 <= position <= length:
                    raise ValueError("Variant position lies outside the chromosome.")
                if last_position is not None and position < last_position:
                    raise ValueError("VCF records are not sorted by position.")
                if position != last_position:
                    flush()
                    last_position = position
                    flags = [False] * len(COUNT_COLUMNS)
                stats["records_scanned"] += 1
                filters[fields[6]] += 1
                if stats["records_scanned"] % 100_000 == 0:
                    elapsed = (time.monotonic() - start_time) / 60
                    print(f"  {stats['records_scanned']:,} records; position {position:,}; {elapsed:.1f} min", flush=True)
                if fields[6] != "PASS":
                    continue
                ref = fields[3].upper()
                alts = fields[4].upper().split(",")
                if ref not in ("A", "C", "G", "T") or any(a not in ("A", "C", "G", "T") for a in alts):
                    continue
                if len(set([ref] + alts)) != len(alts) + 1:
                    raise ValueError("Repeated REF/ALT bases in a SNP record.")
                stats["pass_snp_records"] += 1
                counts, an = allele_counts(fields[7], len(alts), 2 * len(samples))
                if stats["audited_records"] < audit_n:
                    audit_genotypes(fields, counts, len(samples))
                    stats["audited_records"] += 1
                polymorphic = sum(x > 0 for x in counts) >= 2
                high_call = an >= math.ceil(call_fraction * 2 * len(samples))
                flags[0] = True
                flags[1] |= polymorphic
                flags[2] |= polymorphic and high_call
                flags[3] |= polymorphic and len(alts) == 1
        flush()
    if rows is None or not stats["records_scanned"] or not stats["pass_snp_records"]:
        raise ValueError("No usable PASS SNP records were found.")
    for row in rows:
        row["polymorphic_snps_per_Mb"] = row["polymorphic_snp_sites"] / (row["length_bp"] / 1_000_000)
    summary = dict(
        chromosome="chr" + expected_chrom, input_file=str(path.resolve()),
        input_size_bytes=path.stat().st_size, reference=reference,
        chromosome_length_bp=length, sample_count=len(samples),
        sample_ids_sha256=hashlib.sha256("\n".join(sorted(samples)).encode()).hexdigest(),
        records=dict(stats), filter_record_counts=dict(filters),
        site_counts={k: sum(row[k] for row in rows) for k in COUNT_COLUMNS},
        elapsed_seconds=round(time.monotonic() - start_time, 2),
    )
    return rows, summary, set(samples)


def make_plot(rows, out, fraction):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.ticker import StrMethodFormatter
    except ImportError:
        print("CSV saved. For plots, install matplotlib and rerun with --plot-only.")
        return
    full = [r for r in rows if str(r["full_length"]).lower() == "true"]
    if not full:
        raise ValueError("No full-length windows are available to plot.")
    all_counts = [int(r["polymorphic_snp_sites"]) for r in full]
    high_counts = [int(r["polymorphic_snp_sites_high_call"]) for r in full]
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.7))
    maximum = max(all_counts + high_counts)
    bins = [i * max(1, maximum + 1) / 10 for i in range(11)]
    for ax, values, title, color in zip(axes, [all_counts, high_counts],
            ["PASS polymorphic SNP sites", f"PASS polymorphic SNP sites; called alleles >= {fraction:.0%}"],
            ["#286B8D", "#B26A34"]):
        ax.hist(values, bins=bins, color=color, edgecolor="white", linewidth=0.8)
        ax.set(title=title, xlabel="Number of SNP sites per full-length window", ylabel="Number of genomic regions")
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.yaxis.get_major_locator().set_params(integer=True)
    chromosomes = ", ".join(dict.fromkeys(r["chromosome"] for r in rows))
    window_bp = int(full[0]["length_bp"])
    fig.suptitle(f"HGDP pilot: {chromosomes} | {len(full)} windows of {window_bp:,} bp", fontsize=13)
    fig.text(0.5, 0.025, "Exploratory counts; no accessibility mask. Gap/uncallable windows may have few or no SNPs.\n"
             "Short chromosome-end windows excluded. MHC not measured in this pilot.", ha="center", fontsize=9, color="#555555")
    fig.tight_layout(rect=(0, 0.12, 1, 0.93))
    for extension in ("png", "svg"):
        fig.savefig(out / ("snp_count_histograms." + extension), dpi=180)
    plt.close(fig)
    print("Plots saved: snp_count_histograms.png and .svg", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--folder", type=Path, required=True)
    parser.add_argument("--chromosomes", nargs="+", default=["22", "1"])
    parser.add_argument("--window-bp", type=int, default=4_970_458)
    parser.add_argument("--expected-samples", type=int, default=929)
    parser.add_argument("--call-fraction", type=float, default=0.95)
    parser.add_argument("--audit-records", type=int, default=100)
    parser.add_argument("--outdir", type=Path)
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.window_bp <= 0 or args.expected_samples <= 0 or args.audit_records < 1 or not 0 < args.call_fraction <= 1:
        parser.error("Invalid window length, sample count, call fraction or audit count.")
    out = args.outdir or args.folder / "pilot_chr1_chr22"
    csv_path = out / "window_snp_counts.csv"
    summary_path = out / "run_summary.json"
    if args.plot_only:
        with csv_path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        make_plot(rows, out, json.loads(summary_path.read_text(encoding="utf-8"))["called_allele_fraction_threshold"])
        return
    chromosomes = [c.removeprefix("chr") for c in args.chromosomes]
    if len(set(chromosomes)) != len(chromosomes) or any(c not in [str(i) for i in range(1, 23)] for c in chromosomes):
        parser.error("Supply distinct autosomes from 1 to 22.")
    paths = [args.folder / f"hgdp_wgs.20190516.full.chr{c}.vcf.gz" for c in chromosomes]
    for path in paths:
        if not path.is_file():
            raise FileNotFoundError(f"Not ready: {path}. Wait for download completion, or use --chromosomes 22.")
    out.mkdir(parents=True, exist_ok=True)
    if csv_path.exists() or summary_path.exists():
        raise FileExistsError("Results already exist. Use --plot-only or choose another --outdir.")
    rows, summaries, common_samples = [], [], None
    for chromosome, path in zip(chromosomes, paths):
        new_rows, summary, samples = count_chromosome(path, chromosome, args.window_bp,
            args.expected_samples, args.call_fraction, args.audit_records)
        if common_samples is not None and samples != common_samples:
            raise ValueError("Different sample IDs in the chromosome files.")
        common_samples = samples
        rows.extend(new_rows)
        summaries.append(summary)
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(script_version=VERSION, created_utc=datetime.now(timezone.utc).isoformat(),
        window_bp=args.window_bp, coordinate_system="1-based inclusive",
        called_allele_fraction_threshold=args.call_fraction,
        expected_samples=args.expected_samples, chromosomes=summaries,
        method="Whole-cohort INFO AC/AN; first PASS SNP records audited against GT; no sample subsetting.",
        limitations=["No accessibility mask or gene-density matching.",
            "No genotype-level filtering; original manuscript filters not yet established.",
            "Only pure SNP records, including multiallelic SNPs; mixed SNP/indel records excluded.",
            "A genomic position counts once. Split records at one position are combined by OR; not full variant normalization.",
            "High-call threshold is a sensitivity diagnostic, not final QC.",
            "Reading to EOF checks gzip stream integrity, not the source archive checksum."],
        sample_ids=sorted(common_samples))
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {len(rows)} windows ({sum(r['full_length'] for r in rows)} full-length).", flush=True)
    print("Results folder: " + str(out.resolve()), flush=True)
    make_plot(rows, out, args.call_fraction)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, EOFError) as exc:
        print("\nSTOPPED: " + str(exc), file=sys.stderr)
        raise SystemExit(1)
