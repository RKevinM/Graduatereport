#!/usr/bin/env python3
"""
P. falciparum PfCRT Mutation Analysis Script
Analyzes K76T mutation and generates publication-quality figures
"""

import sys
import os
import json
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from collections import defaultdict
import re

# Set style for publication-quality figures
sns.set_style("whitegrid")
plt.rcParams['figure.figsize'] = (12, 8)
plt.rcParams['font.size'] = 12

def parse_vcf(vcf_file):
    """Parse VCF file and extract variants"""
    variants = []
    
    with open(vcf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            
            fields = line.strip().split('\t')
            if len(fields) < 8:
                continue
                
            chrom = fields[0]
            pos = int(fields[1])
            ref = fields[3]
            alt = fields[4]
            qual = float(fields[5]) if fields[5] != '.' else 0
            
            variants.append({
                'chrom': chrom,
                'pos': pos,
                'ref': ref,
                'alt': alt,
                'qual': qual
            })
    
    return pd.DataFrame(variants)

def parse_fastp_json(json_file):
    """Parse fastp JSON report"""
    with open(json_file, 'r') as f:
        data = json.load(f)
    
    return {
        'total_reads_before': data['summary']['before_filtering']['total_reads'],
        'total_reads_after': data['summary']['after_filtering']['total_reads'],
        'total_bases_before': data['summary']['before_filtering']['total_bases'],
        'total_bases_after': data['summary']['after_filtering']['total_bases'],
        'q30_rate_before': data['summary']['before_filtering']['q30_rate'],
        'q30_rate_after': data['summary']['after_filtering']['q30_rate'],
        'gc_content_before': data['summary']['before_filtering']['gc_content'],
        'gc_content_after': data['summary']['after_filtering']['gc_content']
    }

def parse_alignment_stats(stats_file):
    """Parse samtools flagstat output"""
    stats = {}
    
    with open(stats_file, 'r') as f:
        for line in f:
            if 'mapped (' in line:
                # Extract mapping percentage
                match = re.search(r'(\d+\.\d+)%', line)
                if match:
                    stats['mapping_rate'] = float(match.group(1))
            elif 'properly paired' in line:
                match = re.search(r'(\d+\.\d+)%', line)
                if match:
                    stats['proper_pairs'] = float(match.group(1))
            elif 'singletons' in line:
                match = re.search(r'(\d+\.\d+)%', line)
                if match:
                    stats['singletons'] = float(match.group(1))
    
    return stats

def create_qc_comparison_plot(strain_data, output_dir):
    """Create comparison plots for QC metrics"""
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle('Quality Control Comparison: Raw vs Trimmed Reads', 
                 fontsize=16, fontweight='bold')
    
    strains = list(strain_data.keys())
    
    # Plot 1: Total Reads
    ax = axes[0, 0]
    before_reads = [strain_data[s]['total_reads_before']/1e6 for s in strains]
    after_reads = [strain_data[s]['total_reads_after']/1e6 for s in strains]
    
    x = range(len(strains))
    width = 0.35
    
    ax.bar([i - width/2 for i in x], before_reads, width, 
           label='Raw', color='#e74c3c', alpha=0.8)
    ax.bar([i + width/2 for i in x], after_reads, width, 
           label='Trimmed', color='#27ae60', alpha=0.8)
    ax.set_ylabel('Total Reads (Millions)', fontweight='bold')
    ax.set_title('Total Reads Before and After Trimming')
    ax.set_xticks(x)
    ax.set_xticklabels(strains)
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    # Plot 2: Q30 Rate
    ax = axes[0, 1]
    before_q30 = [strain_data[s]['q30_rate_before']*100 for s in strains]
    after_q30 = [strain_data[s]['q30_rate_after']*100 for s in strains]
    
    ax.bar([i - width/2 for i in x], before_q30, width, 
           label='Raw', color='#e74c3c', alpha=0.8)
    ax.bar([i + width/2 for i in x], after_q30, width, 
           label='Trimmed', color='#27ae60', alpha=0.8)
    ax.set_ylabel('Q30 Rate (%)', fontweight='bold')
    ax.set_title('Quality Score Distribution (Q30+)')
    ax.set_xticks(x)
    ax.set_xticklabels(strains)
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    ax.set_ylim([0, 100])
    
    # Plot 3: GC Content
    ax = axes[1, 0]
    before_gc = [strain_data[s]['gc_content_before']*100 for s in strains]
    after_gc = [strain_data[s]['gc_content_after']*100 for s in strains]
    
    ax.bar([i - width/2 for i in x], before_gc, width, 
           label='Raw', color='#e74c3c', alpha=0.8)
    ax.bar([i + width/2 for i in x], after_gc, width, 
           label='Trimmed', color='#27ae60', alpha=0.8)
    ax.set_ylabel('GC Content (%)', fontweight='bold')
    ax.set_title('GC Content Distribution')
    ax.set_xticks(x)
    ax.set_xticklabels(strains)
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    # Plot 4: Data Retention
    ax = axes[1, 1]
    retention = [(strain_data[s]['total_reads_after'] / 
                  strain_data[s]['total_reads_before'] * 100) for s in strains]
    
    colors = ['#3498db', '#9b59b6']
    ax.bar(x, retention, color=colors, alpha=0.8)
    ax.set_ylabel('Data Retention (%)', fontweight='bold')
    ax.set_title('Percentage of Reads Retained After Trimming')
    ax.set_xticks(x)
    ax.set_xticklabels(strains)
    ax.axhline(y=80, color='gray', linestyle='--', alpha=0.5, label='80% threshold')
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    ax.set_ylim([0, 100])
    
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'qc_comparison.png'), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'qc_comparison.pdf'), bbox_inches='tight')
    print(f"Saved QC comparison plot to {output_dir}")
    plt.close()

def create_alignment_plot(alignment_data, output_dir):
    """Create alignment statistics comparison plot"""
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    fig.suptitle('Alignment Statistics Comparison', fontsize=16, fontweight='bold')
    
    strains = list(alignment_data.keys())
    
    # Plot 1: Mapping Rate
    ax = axes[0]
    mapping_rates = [alignment_data[s]['mapping_rate'] for s in strains]
    colors = ['#3498db', '#e74c3c']
    
    bars = ax.bar(range(len(strains)), mapping_rates, color=colors, alpha=0.8)
    ax.set_ylabel('Mapping Rate (%)', fontweight='bold')
    ax.set_title('Percentage of Reads Mapped to Reference')
    ax.set_xticks(range(len(strains)))
    ax.set_xticklabels(strains)
    ax.set_ylim([0, 100])
    ax.axhline(y=95, color='green', linestyle='--', alpha=0.5, label='Excellent (>95%)')
    ax.axhline(y=90, color='orange', linestyle='--', alpha=0.5, label='Good (>90%)')
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    # Add value labels on bars
    for i, bar in enumerate(bars):
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
                f'{height:.2f}%',
                ha='center', va='bottom', fontweight='bold')
    
    # Plot 2: Proper Pairs
    ax = axes[1]
    proper_pairs = [alignment_data[s].get('proper_pairs', 0) for s in strains]
    
    bars = ax.bar(range(len(strains)), proper_pairs, color=colors, alpha=0.8)
    ax.set_ylabel('Properly Paired (%)', fontweight='bold')
    ax.set_title('Percentage of Properly Paired Reads')
    ax.set_xticks(range(len(strains)))
    ax.set_xticklabels(strains)
    ax.set_ylim([0, 100])
    ax.grid(axis='y', alpha=0.3)
    
    # Add value labels on bars
    for i, bar in enumerate(bars):
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
                f'{height:.2f}%',
                ha='center', va='bottom', fontweight='bold')
    
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'alignment_stats.png'), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'alignment_stats.pdf'), bbox_inches='tight')
    print(f"Saved alignment statistics plot to {output_dir}")
    plt.close()

def create_pfcrt_mutation_summary(vcf_data, output_dir):
    """Create PfCRT mutation summary visualization"""
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    fig.suptitle('PfCRT Region Variant Analysis', fontsize=16, fontweight='bold')
    
    strains = list(vcf_data.keys())
    colors = ['#27ae60', '#e74c3c']
    
    # Plot 1: Number of variants in PfCRT region
    ax = axes[0]
    variant_counts = [len(vcf_data[s]) for s in strains]
    
    bars = ax.bar(range(len(strains)), variant_counts, color=colors, alpha=0.8)
    ax.set_ylabel('Number of Variants', fontweight='bold')
    ax.set_title('Variants Detected in PfCRT Region')
    ax.set_xticks(range(len(strains)))
    ax.set_xticklabels(strains)
    ax.grid(axis='y', alpha=0.3)
    
    for i, bar in enumerate(bars):
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
                f'{int(height)}',
                ha='center', va='bottom', fontweight='bold')
    
    # Plot 2: Distribution of variant quality scores
    ax = axes[1]
    for i, strain in enumerate(strains):
        if len(vcf_data[strain]) > 0:
            quals = vcf_data[strain]['qual'].values
            ax.hist(quals, bins=20, alpha=0.6, label=strain, color=colors[i])
    
    ax.set_xlabel('Variant Quality Score', fontweight='bold')
    ax.set_ylabel('Frequency', fontweight='bold')
    ax.set_title('Distribution of Variant Quality Scores')
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'pfcrt_variants.png'), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'pfcrt_variants.pdf'), bbox_inches='tight')
    print(f"Saved PfCRT variant plot to {output_dir}")
    plt.close()

def generate_summary_table(fastp_data, alignment_data, vcf_data, output_dir):
    """Generate summary table for the report"""
    
    summary = []
    
    for strain in fastp_data.keys():
        row = {
            'Strain': strain,
            'Raw Reads (M)': f"{fastp_data[strain]['total_reads_before']/1e6:.2f}",
            'Trimmed Reads (M)': f"{fastp_data[strain]['total_reads_after']/1e6:.2f}",
            'Retention (%)': f"{(fastp_data[strain]['total_reads_after']/fastp_data[strain]['total_reads_before']*100):.2f}",
            'Q30 Before (%)': f"{fastp_data[strain]['q30_rate_before']*100:.2f}",
            'Q30 After (%)': f"{fastp_data[strain]['q30_rate_after']*100:.2f}",
            'Mapping Rate (%)': f"{alignment_data[strain]['mapping_rate']:.2f}",
            'PfCRT Variants': len(vcf_data[strain])
        }
        summary.append(row)
    
    df = pd.DataFrame(summary)
    
    # Save as CSV
    csv_path = os.path.join(output_dir, 'summary_statistics.csv')
    df.to_csv(csv_path, index=False)
    print(f"Saved summary table to {csv_path}")
    
    # Create nice table visualization
    fig, ax = plt.subplots(figsize=(14, 4))
    ax.axis('tight')
    ax.axis('off')
    
    table = ax.table(cellText=df.values, colLabels=df.columns,
                     cellLoc='center', loc='center',
                     colWidths=[0.12]*len(df.columns))
    
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1, 2)
    
    # Style header
    for i in range(len(df.columns)):
        table[(0, i)].set_facecolor('#3498db')
        table[(0, i)].set_text_props(weight='bold', color='white')
    
    # Alternate row colors
    for i in range(1, len(df) + 1):
        color = '#ecf0f1' if i % 2 == 0 else 'white'
        for j in range(len(df.columns)):
            table[(i, j)].set_facecolor(color)
    
    plt.title('Pipeline Summary Statistics', fontsize=14, fontweight='bold', pad=20)
    plt.savefig(os.path.join(output_dir, 'summary_table.png'), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'summary_table.pdf'), bbox_inches='tight')
    print(f"Saved summary table visualization to {output_dir}")
    plt.close()
    
    return df

def main():
    # Set paths
    base_dir = os.path.expanduser("~/pfcrt_analysis")
    reports_dir = os.path.join(base_dir, "reports")
    variants_dir = os.path.join(base_dir, "variants")
    figures_dir = os.path.join(reports_dir, "figures")
    
    os.makedirs(figures_dir, exist_ok=True)
    
    print("=" * 70)
    print("P. falciparum PfCRT Analysis - Data Visualization")
    print("=" * 70)
    
    # Parse fastp reports
    print("\n[1/5] Parsing quality control data...")
    fastp_data = {}
    for strain in ['3D7', 'Dd2']:
        json_file = os.path.join(reports_dir, f"{strain}_fastp_report.json")
        if os.path.exists(json_file):
            fastp_data[strain] = parse_fastp_json(json_file)
            print(f"  ✓ Loaded {strain} QC data")
        else:
            print(f"  ✗ Warning: {json_file} not found")
    
    # Parse alignment statistics
    print("\n[2/5] Parsing alignment statistics...")
    alignment_data = {}
    for strain in ['3D7', 'Dd2']:
        stats_file = os.path.join(reports_dir, f"{strain}_alignment_stats.txt")
        if os.path.exists(stats_file):
            alignment_data[strain] = parse_alignment_stats(stats_file)
            print(f"  ✓ Loaded {strain} alignment stats")
        else:
            print(f"  ✗ Warning: {stats_file} not found")
    
    # Parse VCF files
    print("\n[3/5] Parsing variant calls...")
    vcf_data = {}
    for strain in ['3D7', 'Dd2']:
        vcf_file = os.path.join(variants_dir, f"{strain}_pfcrt.vcf")
        if os.path.exists(vcf_file):
            vcf_data[strain] = parse_vcf(vcf_file)
            print(f"  ✓ Loaded {strain} variants: {len(vcf_data[strain])} variants found")
        else:
            print(f"  ✗ Warning: {vcf_file} not found")
    
    # Generate visualizations
    print("\n[4/5] Creating visualizations...")
    
    if fastp_data:
        print("  • Creating QC comparison plot...")
        create_qc_comparison_plot(fastp_data, figures_dir)
    
    if alignment_data:
        print("  • Creating alignment statistics plot...")
        create_alignment_plot(alignment_data, figures_dir)
    
    if vcf_data:
        print("  • Creating PfCRT variant plot...")
        create_pfcrt_mutation_summary(vcf_data, figures_dir)
    
    # Generate summary table
    print("\n[5/5] Generating summary statistics...")
    if fastp_data and alignment_data and vcf_data:
        summary_df = generate_summary_table(fastp_data, alignment_data, 
                                           vcf_data, figures_dir)
        print("\nSummary Statistics:")
        print(summary_df.to_string(index=False))
    
    print("\n" + "=" * 70)
    print("Analysis Complete!")
    print("=" * 70)
    print(f"\nAll figures saved to: {figures_dir}")
    print("\nGenerated files:")
    print("  • qc_comparison.png (and .pdf)")
    print("  • alignment_stats.png (and .pdf)")
    print("  • pfcrt_variants.png (and .pdf)")
    print("  • summary_table.png (and .pdf)")
    print("  • summary_statistics.csv")
    print("\nThese files are ready for your PowerPoint presentation!")

if __name__ == "__main__":
    main()
