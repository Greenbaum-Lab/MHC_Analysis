"""Plot only the PASS polymorphic-SNP comparison from existing HGDP results.

Windows:
python D:\\HGDP\\plot_MHC_SNP_counts.py --results D:\\HGDP\\pilot_autosomes_1_22 --xmax 200000

Requires matplotlib and numpy, already used by the previous plotting script.
Reads only the existing comparison CSV and JSON. It never opens a VCF.
The original SNP filters and matching tolerance are preserved. The x-axis
limit changes the displayed range only, not the candidate set. Regions above
the axis limit are counted explicitly and exported to a separate CSV.
"""

import argparse
import csv
from datetime import datetime, timezone
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import json
from pathlib import Path
import sys


def read_comparison(results):
    folder = results if (results/'mhc_comparison_summary.json').is_file() else results/'mhc_comparison'
    summary = json.loads((folder/'mhc_comparison_summary.json').read_text(encoding='utf-8'))
    mhc = summary['mhc']
    start, end, length = (int(mhc[k]) for k in ('start_1based','end_1based','length_bp'))
    if start < 1 or end < start or end-start+1 != length or mhc['chromosome'].removeprefix('chr') != '6':
        raise ValueError('Invalid MHC interval in the comparison summary.')
    count = int(mhc['counts']['polymorphic_snp_sites'])
    tolerance = Decimal(str(summary['tolerance']))
    if count <= 0 or not 0 <= tolerance <= 1:
        raise ValueError('Invalid MHC count or matching tolerance.')
    low = int((count*(1-tolerance)).to_integral_value(rounding=ROUND_CEILING))
    high = int((count*(1+tolerance)).to_integral_value(rounding=ROUND_FLOOR))
    with (folder/'window_snp_counts_with_MHC.csv').open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        old_columns = list(reader.fieldnames or [])
        rows = list(reader)
    eligible = []
    seen = set()
    for row in rows:
        chrom = row['chromosome'].removeprefix('chr')
        if not chrom.isdigit() or not 1 <= int(chrom) <= 22:
            raise ValueError('Unexpected non-autosomal chromosome in the comparison CSV.')
        for key in ('start_1based','end_1based','length_bp','polymorphic_snp_sites'):
            row[key] = int(row[key])
        a,b = row['start_1based'],row['end_1based']
        if a < 1 or b < a or row['length_bp'] != b-a+1 or row['polymorphic_snp_sites'] < 0:
            raise ValueError('Invalid coordinates or SNP counts in the comparison CSV.')
        key = (chrom,a,b)
        if key in seen:
            raise ValueError('Duplicate region in the comparison CSV.')
        seen.add(key)
        full = row['length_bp'] == length
        if row['full_length'].lower() not in ('true','false') or (row['full_length'].lower() == 'true') != full:
            raise ValueError('Inconsistent full-length flag in the comparison CSV.')
        overlaps = chrom == '6' and a <= end and b >= start
        if full and not overlaps:
            row['similar_PASS'] = low <= row['polymorphic_snp_sites'] <= high
            row['region_id'] = f"{row['chromosome']}:{a}-{b}"
            eligible.append(row)
    if not eligible:
        raise ValueError('No full-length non-MHC windows are available.')
    similar = sum(r['similar_PASS'] for r in eligible)
    expected = summary['comparisons']['PASS']
    if (count != expected['mhc_snp_sites'] or low != expected['lower_bound_inclusive']
            or high != expected['upper_bound_inclusive'] or similar != expected['similar_regions']
            or len(eligible) != summary['full_length_nonMHC_windows']):
        raise ValueError('CSV and comparison summary disagree. Use files from the same run.')
    return folder, summary, eligible, old_columns, low, high


def make_plot(eligible, summary, low, high, xmax, bins_count, out):
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    column='polymorphic_snp_sites'
    mhc=summary['mhc']
    label=summary.get('target_label', 'MHC')
    count=mhc['counts'][column]
    matched=[r[column] for r in eligible if r['similar_PASS']]
    other=[r[column] for r in eligible if not r['similar_PASS']]
    above=[r for r in eligible if r[column] > xmax]
    bins=np.linspace(0,xmax,bins_count+1)
    dark,light,blue='#155B3B','#9BD29D','#286B8D'
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(10.8,7.2))
    fig.subplots_adjust(left=.095,right=.975,bottom=.32,top=.75)
    ax.axvspan(low,high,color=light,alpha=.20,zorder=0)
    ax.hist([other,matched],bins=bins,stacked=True,color=[blue,light],edgecolor='white',linewidth=.5,zorder=2)
    ax.axvline(count,color=dark,lw=2.6,zorder=4)
    ax.set_xlim(0,xmax)
    ax.set_ylim(bottom=0)
    ax.set_xlabel(f"Polymorphic SNP sites per {mhc['length_bp']:,}-bp region",labelpad=12)
    ax.set_ylabel('Number of genomic regions',labelpad=10)
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(axis='y',alpha=.16,zorder=0)
    ax.text(.97,.96,f'{label} = {count:,} SNP sites',transform=ax.transAxes,ha='right',va='top',
            color=dark,fontsize=12,bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=4))
    fig.suptitle('PASS polymorphic SNP sites',fontsize=20,fontweight='bold',y=.975)
    n_chrom=len({r['chromosome'] for r in eligible})
    fig.text(.5,.918,f'{n_chrom} autosomes | {len(eligible):,} full-length non-MHC windows',ha='center',fontsize=11)
    fig.text(.5,.878,f"{label}: chr6:{mhc['start_1based']:,}-{mhc['end_1based']:,} (GRCh38)",ha='center',fontsize=11)
    fig.legend(handles=[Line2D([0],[0],color=dark,lw=2.6,label=f'Exact {label} count'),
                Patch(facecolor=light,label='Similar regions'),Patch(facecolor=blue,label='Other regions')],
               loc='upper center',bbox_to_anchor=(.5,.849),ncol=3,frameon=False,fontsize=10)
    fig.text(.5,.185,f'Similar regions: {len(matched):,}',ha='center',fontsize=15,fontweight='bold',color=dark)
    fig.text(.5,.145,f"Matching range: {low:,}-{high:,} SNP sites (+/-{100*summary['tolerance']:g}%)",ha='center',fontsize=11)
    message=(f'{len(above):,} region(s) above {xmax:,} SNP sites are outside this view; all are retained in the results.'
             if above else f'No eligible regions exceed {xmax:,} SNP sites; all eligible regions are shown.')
    fig.text(.5,.096,message,ha='center',fontsize=10,color='#8A4325' if above else '#555555')
    fig.text(.5,.035,'Pure A/C/G/T SNP records; no 95% called-allele threshold.\n'
             'MHC-overlapping and short end windows excluded. Candidates have not been randomly sampled.',
             ha='center',fontsize=9,color='#555555',linespacing=1.5)
    for ext in ('png','pdf','svg'):
        fig.savefig(out/('snp_count_histogram_PASS.'+ext),dpi=180,bbox_inches='tight',pad_inches=.18)
    plt.close(fig)
    return above


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--results',type=Path,required=True)
    parser.add_argument('--xmax',type=int,default=200_000,help='Displayed x-axis maximum only')
    parser.add_argument('--bins',type=int,default=40)
    parser.add_argument('--outdir',type=Path)
    args=parser.parse_args()
    if args.xmax <= 0 or args.bins < 2:
        parser.error('The axis maximum must be positive; at least two bins are required.')
    folder,summary,eligible,columns,low,high=read_comparison(args.results)
    if args.xmax < high:
        parser.error(f'Use --xmax at least {high:,} to keep the whole matching range visible.')
    out=args.outdir or folder/'PASS_only'
    out.mkdir(parents=True,exist_ok=True)
    above=make_plot(eligible,summary,low,high,args.xmax,args.bins,out)
    above.sort(key=lambda r:r['polymorphic_snp_sites'],reverse=True)
    with (out/'regions_above_xmax_PASS.csv').open('w',newline='',encoding='utf-8-sig') as handle:
        writer=csv.DictWriter(handle,fieldnames=columns,extrasaction='ignore')
        writer.writeheader();writer.writerows(above)
    largest=max(eligible,key=lambda r:r['polymorphic_snp_sites'])
    diagnostic=dict(created_utc=datetime.now(timezone.utc).isoformat(),source_results=str(folder.resolve()),
        x_axis_maximum=args.xmax,bins=args.bins,eligible_regions=len(eligible),
        visible_regions=len(eligible)-len(above),regions_above_xmax=len(above),
        maximum_SNP_count=largest['polymorphic_snp_sites'],maximum_region_id=largest['region_id'],
        MHC_SNP_count=summary['mhc']['counts']['polymorphic_snp_sites'],
        similar_regions=sum(r['similar_PASS'] for r in eligible),
        matching_lower_bound=low,matching_upper_bound=high,
        note='Axis limit affects display only. SNP counts, matching and candidate set are unchanged.')
    (out/'PASS_plot_summary.json').write_text(json.dumps(diagnostic,indent=2)+'\n',encoding='utf-8')
    print(f"MHC: {diagnostic['MHC_SNP_count']:,} PASS polymorphic SNP sites")
    print(f"Similar regions: {diagnostic['similar_regions']:,}; matching range: {low:,}-{high:,}")
    print(f"Maximum eligible region: {largest['region_id']} = {largest['polymorphic_snp_sites']:,} SNP sites")
    print(f'Regions above {args.xmax:,}: {len(above):,} (retained in results; outside the displayed range)')
    print('Figure: '+str((out/'snp_count_histogram_PASS.png').resolve()))
    print('Above-axis region list: '+str((out/'regions_above_xmax_PASS.csv').resolve()))


if __name__ == '__main__':
    try:
        main()
    except (OSError,ValueError,KeyError,ImportError) as exc:
        print('\nSTOPPED: '+str(exc),file=sys.stderr)
        raise SystemExit(1)
