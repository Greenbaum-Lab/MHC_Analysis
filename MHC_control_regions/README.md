# Matched genomic control selection for the MHC and its subregions

This package contains the counting, selection, and plotting scripts for the
whole MHC, MHC-I, MHC-II, and MHC-III. Each target is selected with the same
command, changing the `--target` value.

## Target regions

All coordinates are GRCh38, chromosome 6, 1-based inclusive.

| Target option | Region | Start | End | Window length (bp) |
| --- | --- | ---: | ---: | ---: |
| `MHC` | Whole MHC | 28,510,120 | 33,480,577 | 4,970,458 |
| `MHCI` | MHC-I | 29,723,434 | 31,511,124 | 1,787,691 |
| `MHCII` | MHC-II | 32,439,887 | 33,131,343 | 691,457 |
| `MHCIII` | MHC-III | 31,518,977 | 32,407,181 | 888,205 |

```powershell
cd D:\HGDP\MHC_all_regions_control_selection
py  -m pip install -r requirements.txt
```

Choose the command for the target to calculate.

```powershell
# Whole MHC
py .\scripts\run_control_selection.py --target MHC --vcf-folder D:\HGDP

# MHC-I
py .\scripts\run_control_selection.py --target MHCI --vcf-folder D:\HGDP

# MHC-II
py .\scripts\run_control_selection.py --target MHCII --vcf-folder D:\HGDP

# MHC-III
py  .\scripts\run_control_selection.py --target MHCIII --vcf-folder D:\HGDP
```

Each command reads all 22 original chromosome VCFs from the beginning. These
scans can take hours. Run individual commands as needed. Expected input names
are `hgdp_wgs.20190516.full.chr1.vcf.gz` through
`hgdp_wgs.20190516.full.chr22.vcf.gz`.

Each execution creates a dated folder inside `results/<target>/`. An optional
`--outdir` can specify another new output folder.

## Counting and selection

The selection count is the number of unique PASS polymorphic SNP positions.
REF and every ALT must be distinct single A/C/G/T bases, and at least two
alleles must be observed in the cohort. Both biallelic and multiallelic SNPs
qualify, with each position counted once. Indels and mixed SNP–indel records are excluded.

Every eligible window whose SNP count is within ±10% of the freshly calculated target count is retained. 

Cohort allele counts come from INFO/AC and INFO/AN. 
Control selection uses `polymorphic_snp_sites`. Matching uses
physical length and SNP count.

## Outputs per target

In the filenames below, replace `<target>` with MHC, MHCI, MHCII, or MHCIII.

| File | Contents |
| --- | --- |
| `<target>_target_SNP_count.csv` | Target coordinates, freshly calculated count, matching limits, and number of selected controls. |
| `<target>_matched_control_regions.csv` | Selected control coordinates and SNP counts. |
| `<target>_all_window_SNP_counts.csv` | All tiled windows, SNP counts, and eligibility/matching flags. |
| `snp_count_histogram_PASS.png`, `.pdf`, `.svg` | Histogram for the chosen target, with its target count and matching range. |
| `<target>_regions_above_200000_SNPs.csv` | Eligible windows beyond the displayed histogram range. |
| `run_summary.json` and `provenance` | Actual run settings, source metadata, and chromosome count summaries. |

The CSV tables open in Excel. Each histogram is saved inside its own target's
dated results folder.

## Script roles

Keep the four scripts together inside `scripts`.

| Script | Role |
| --- | --- |
| `run_control_selection.py` | Selects the target configuration and runs counting, matching, and export. |
| `count_genome_windows.py` | Original whole-cohort SNP-window counting functions. |
| `match_MHC_controls.py` | Exact target-interval counting and integer SNP matching bounds. |
| `plot_MHC_SNP_counts.py` | PASS-SNP histogram functions, labeled for the selected target. |
