r"""Select matched genomic controls for one MHC target from HGDP VCFs.

Example on Windows
    py -3.13 scripts/run_control_selection.py --target MHCI --vcf-folder D:\HGDP
"""

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import sys

import count_genome_windows as counter
import match_MHC_controls as matcher
import plot_MHC_SNP_counts as plotter


MHC_START = 28_510_120
MHC_END = 33_480_577
TARGET_REGIONS = {
    "MHC": ("MHC", MHC_START, MHC_END),
    "MHCI": ("MHC-I", 29_723_434, 31_511_124),
    "MHCII": ("MHC-II", 32_439_887, 33_131_343),
    "MHCIII": ("MHC-III", 31_518_977, 32_407_181),
}
EXPECTED_SAMPLES = 929
TOLERANCE = 0.10
CALL_FRACTION_DIAGNOSTIC = 0.95
CHROMOSOMES = [str(c) for c in range(1, 23)]
PACKAGE_ROOT = Path(__file__).resolve().parent.parent


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def annotate_windows(rows, target, tolerance):
    count = target["counts"]["polymorphic_snp_sites"]
    low, high = matcher.matching_bounds(count, tolerance)
    matches = 0
    for row in rows:
        row["region_id"] = f"{row['chromosome']}:{row['start_1based']}-{row['end_1based']}"
        overlaps = (row["chromosome"].removeprefix("chr") == "6"
                    and row["start_1based"] <= MHC_END
                    and row["end_1based"] >= MHC_START)
        row["overlaps_MHC"] = overlaps
        row["eligible_full_length_nonMHC"] = row["full_length"] and not overlaps
        row["pct_difference_from_target_PASS"] = 100 * (row["polymorphic_snp_sites"] - count) / count
        row["similar_PASS"] = (row["eligible_full_length_nonMHC"]
                               and low <= row["polymorphic_snp_sites"] <= high)
        matches += int(row["similar_PASS"])
    return {"PASS": dict(mhc_snp_sites=count, lower_bound_inclusive=low,
                         upper_bound_inclusive=high, similar_regions=matches)}


def run_analysis(vcf_folder, outdir, target_region):
    target_label, target_start, target_end = TARGET_REGIONS[target_region]
    window_bp = target_end - target_start + 1
    # Check dependencies and every input before starting the chromosome scan.
    packages = {name: importlib.metadata.version(name) for name in ("numpy", "matplotlib")}
    paths = [vcf_folder / f"hgdp_wgs.20190516.full.chr{c}.vcf.gz" for c in CHROMOSOMES]
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing VCF file(s)\n" + "\n".join(missing))
    config = dict(
        status="running", started_utc=datetime.now(timezone.utc).isoformat(),
        python_version=platform.python_version(), packages=packages,
        target_region=target_region, genome_build="GRCh38", chromosome="chr6",
        start_1based=target_start, end_1based=target_end, length_bp=window_bp,
        chromosomes=CHROMOSOMES, expected_samples=EXPECTED_SAMPLES,
        SNP_tolerance=TOLERANCE,
        selection_column="polymorphic_snp_sites",
        selection_rule="Unique PASS pure A/C/G/T SNP positions with at least two observed cohort alleles; multiallelic positions counted once.",
        window_rule="Non-overlapping windows from chromosome position 1; incomplete terminal and whole-MHC-overlapping windows excluded.",
        high_call_column="Additional 95% called-allele diagnostic, excluded from the control-selection rule.",
        VCF_files=[dict(path=str(p.resolve()), size_bytes=p.stat().st_size,
                        modified_ns=p.stat().st_mtime_ns) for p in paths],
        VCF_identity_note="Input path, size and modification time are recorded. Whole-file VCF SHA256 hashes are not calculated.",
        scripts_sha256={p.name: sha256(p) for p in sorted(Path(__file__).parent.glob("*.py"))},
    )
    outdir.mkdir(parents=True, exist_ok=False)
    provenance = outdir / "provenance"
    provenance.mkdir()
    write_json(outdir / "run_summary.json", config)
    try:
        rows, chromosome_summaries, common_samples = [], [], None
        for chromosome, path in zip(CHROMOSOMES, paths):
            new_rows, summary, samples = counter.count_chromosome(
                path, chromosome, window_bp, EXPECTED_SAMPLES, CALL_FRACTION_DIAGNOSTIC, 100)
            if common_samples is not None and samples != common_samples:
                raise ValueError("The chromosome VCFs contain different sample IDs.")
            common_samples = samples
            rows.extend(new_rows)
            chromosome_summaries.append(summary)
            write_json(provenance / f"chr{chromosome}_count_summary.json", summary)
        references = {s["reference"] for s in chromosome_summaries}
        if len(references) != 1:
            raise ValueError("The chromosome VCFs have different reference identifiers.")
        write_json(provenance / "sample_ids.json", sorted(common_samples))
        mhc = matcher.count_exact_mhc(
            paths[5], target_start, target_end, CALL_FRACTION_DIAGNOSTIC,
            common_samples, references.pop())
        comparisons = annotate_windows(rows, mhc, TOLERANCE)
        eligible = [row for row in rows if row["eligible_full_length_nonMHC"]]
        matched = [row for row in eligible if row["similar_PASS"]]
        columns = list(rows[0])
        matcher.write_csv(outdir / f"{target_region}_all_window_SNP_counts.csv", rows, columns)
        matcher.write_csv(outdir / f"{target_region}_matched_control_regions.csv", matched, columns)

        result = comparisons["PASS"]
        target = dict(target_region=target_region, chromosome="chr6", start_1based=target_start,
                      end_1based=target_end, length_bp=window_bp, sample_count=EXPECTED_SAMPLES,
                      PASS_polymorphic_SNPs=result["mhc_snp_sites"],
                      matching_lower_bound=result["lower_bound_inclusive"],
                      matching_upper_bound=result["upper_bound_inclusive"],
                      eligible_windows=len(eligible), matched_controls=len(matched))
        matcher.write_csv(outdir / f"{target_region}_target_SNP_count.csv", [target], list(target))
        plot_summary = dict(mhc=mhc, tolerance=TOLERANCE, target_label=target_label)
        above = plotter.make_plot(eligible, plot_summary, result["lower_bound_inclusive"],
                                 result["upper_bound_inclusive"], 200_000, 40, outdir)
        matcher.write_csv(outdir / f"{target_region}_regions_above_200000_SNPs.csv", above, columns)
        config.update(status="complete", finished_utc=datetime.now(timezone.utc).isoformat(),
                      target=target,
                      regions_above_200000=len(above), chromosome_summaries=chromosome_summaries)
        write_json(outdir / "run_summary.json", config)
        print(f"\nCOMPLETE\n{target_label} PASS SNP positions: {result['mhc_snp_sites']:,}", flush=True)
        print(f"Matched controls: {len(matched):,}; eligible windows: {len(eligible):,}", flush=True)
        print(f"Results saved in {outdir.resolve()}", flush=True)
    except Exception as exc:
        config.update(status="failed", error=str(exc), finished_utc=datetime.now(timezone.utc).isoformat())
        write_json(outdir / "run_summary.json", config)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", choices=TARGET_REGIONS, required=True)
    parser.add_argument("--vcf-folder", type=Path, required=True,
                        help="Folder containing hgdp_wgs.20190516.full.chr1.vcf.gz through chr22.vcf.gz")
    parser.add_argument("--outdir", type=Path,
                        help="Optional new output directory. Default is a dated folder inside results.")
    args = parser.parse_args()
    outdir = args.outdir or PACKAGE_ROOT / "results" / args.target / datetime.now().strftime("run_%Y%m%d_%H%M%S_%f")
    try:
        run_analysis(args.vcf_folder, outdir, args.target)
    except importlib.metadata.PackageNotFoundError as exc:
        parser.exit(1, f"Missing package {exc.name}. Run py -3.13 -m pip install -r requirements.txt\n")
    except (OSError, ValueError, EOFError) as exc:
        parser.exit(1, f"Stopped: {exc}\n")


if __name__ == "__main__":
    main()
