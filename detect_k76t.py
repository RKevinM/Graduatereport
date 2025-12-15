#!/usr/bin/env python3
"""
PfCRT K76T Mutation Detector
Specifically identifies the chloroquine resistance mutation at codon 76
"""

import os
import sys
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Rectangle
import seaborn as sns

# PfCRT gene information
PFCRT_GENE = {
    'chromosome': 'Pf3D7_07_v3',
    'start': 403222,
    'end': 405823,
    'k76_position': 403612,  # Approximate position of codon 76
    'gene_id': 'PF3D7_0709000',
    'codons_of_interest': {
        72: {'wt': 'C', 'mut': 'S', 'position': 'relative'},  # C72S
        74: {'wt': 'M', 'mut': 'I', 'position': 'relative'},  # M74I
        75: {'wt': 'N', 'mut': 'E', 'position': 'relative'},  # N75E
        76: {'wt': 'K', 'mut': 'T', 'position': 'relative'},  # K76T - KEY MUTATION
    },
    'haplotypes': {
        'wild_type': 'CVMNK',      # Chloroquine sensitive
        'asian': 'CVIET',          # Southeast Asian resistance
        'south_american': 'SVMNT', # South American resistance
    }
}

def parse_vcf_file(vcf_file):
    """Parse VCF file and extract variants"""
    variants = []
    
    if not os.path.exists(vcf_file):
        print(f"Warning: {vcf_file} not found")
        return variants
    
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
            info = fields[7] if len(fields) > 7 else ''
            
            # Extract depth from INFO field if present
            depth = None
            if 'DP=' in info:
                for item in info.split(';'):
                    if item.startswith('DP='):
                        try:
                            depth = int(item.split('=')[1])
                        except:
                            pass
            
            variants.append({
                'chrom': chrom,
                'pos': pos,
                'ref': ref,
                'alt': alt,
                'qual': qual,
                'depth': depth
            })
    
    return variants

def check_k76_mutation(variants, strain_name):
    """Check for K76T mutation specifically"""
    
    print(f"\n{'='*60}")
    print(f"Analyzing {strain_name} for K76T mutation")
    print(f"{'='*60}")
    
    pfcrt_start = PFCRT_GENE['start']
    pfcrt_end = PFCRT_GENE['end']
    k76_pos = PFCRT_GENE['k76_position']
    
    # Filter variants in PfCRT region
    pfcrt_variants = [v for v in variants 
                      if v['chrom'] == PFCRT_GENE['chromosome'] 
                      and pfcrt_start <= v['pos'] <= pfcrt_end]
    
    print(f"\nTotal variants in PfCRT region: {len(pfcrt_variants)}")
    
    if not pfcrt_variants:
        print(f"⚠️  No variants detected in PfCRT region")
        print(f"   This could indicate:")
        print(f"   • Wild-type sequence (no mutations)")
        print(f"   • Low coverage in this region")
        print(f"   • Variant calling parameters too stringent")
        return None
    
    # Look for K76T mutation
    k76_variant = None
    for v in pfcrt_variants:
        # Check if variant is near K76 position (within ~50bp)
        if abs(v['pos'] - k76_pos) < 50:
            k76_variant = v
            break
    
    print(f"\nKey Mutation Analysis (K76T):")
    print(f"Expected position: ~{k76_pos}")
    
    if k76_variant:
        print(f"\n✓ Variant found near K76 position!")
        print(f"   Position: {k76_variant['pos']}")
        print(f"   Reference: {k76_variant['ref']}")
        print(f"   Alternate: {k76_variant['alt']}")
        print(f"   Quality: {k76_variant['qual']:.2f}")
        if k76_variant['depth']:
            print(f"   Depth: {k76_variant['depth']}x")
        
        # Check if this could be K76T
        # K (Lysine) = AAA/AAG, T (Threonine) = ACA/ACC/ACG/ACT
        if k76_variant['ref'] == 'A' and k76_variant['alt'] == 'C':
            print(f"\n🎯 CHLOROQUINE RESISTANCE MUTATION DETECTED!")
            print(f"   This is consistent with K76T (AAA→ACA)")
            print(f"   Strain: {strain_name} is likely CQ-RESISTANT")
            return 'RESISTANT'
    else:
        print(f"\n✗ No variant detected at K76 position")
        print(f"   Strain: {strain_name} is likely CQ-SENSITIVE (wild-type)")
        return 'SENSITIVE'
    
    # Print all PfCRT variants for reference
    print(f"\nAll PfCRT region variants:")
    print(f"{'Position':<10} {'Ref':<5} {'Alt':<5} {'Quality':<10}")
    print(f"{'-'*35}")
    for v in pfcrt_variants:
        print(f"{v['pos']:<10} {v['ref']:<5} {v['alt']:<5} {v['qual']:<10.2f}")
    
    return k76_variant

def create_pfcrt_gene_diagram(strain_results, output_dir):
    """Create a visual diagram of PfCRT gene with mutation status"""
    
    fig, ax = plt.subplots(figsize=(14, 8))
    
    # Gene structure
    gene_start = 0
    gene_end = 100
    gene_y = 5
    
    # Draw gene
    ax.add_patch(Rectangle((gene_start, gene_y-0.3), gene_end, 0.6, 
                           facecolor='lightgray', edgecolor='black', linewidth=2))
    
    # Mark important codons
    codon_positions = [20, 30, 35, 40]  # Relative positions for 72, 74, 75, 76
    codon_names = ['C72', 'M74', 'N75', 'K76']
    
    for i, (pos, name) in enumerate(zip(codon_positions, codon_names)):
        # Draw codon marker
        color = 'red' if name == 'K76' else 'gray'
        ax.plot([pos, pos], [gene_y-0.8, gene_y+0.8], color=color, linewidth=3)
        ax.text(pos, gene_y+1.2, name, ha='center', fontweight='bold', 
                fontsize=10, color=color)
    
    # Add strain results
    y_offset = 3
    for i, (strain, status) in enumerate(strain_results.items()):
        y_pos = y_offset - i*1.5
        
        # Status indicator
        if status == 'RESISTANT':
            color = 'red'
            marker = '✗'
            status_text = 'RESISTANT (K76T)'
        elif status == 'SENSITIVE':
            color = 'green'
            marker = '✓'
            status_text = 'SENSITIVE (Wild-type K76)'
        else:
            color = 'orange'
            marker = '?'
            status_text = 'UNKNOWN'
        
        # Draw status
        ax.text(-5, y_pos, f'{strain}:', ha='right', fontweight='bold', fontsize=12)
        ax.text(0, y_pos, f'{marker} {status_text}', ha='left', 
                fontsize=11, color=color, fontweight='bold')
    
    # Labels
    ax.set_xlim(-10, 105)
    ax.set_ylim(0, 8)
    ax.axis('off')
    
    # Title
    ax.text(50, 7.5, 'PfCRT Gene - Chloroquine Resistance Status', 
            ha='center', fontsize=16, fontweight='bold')
    
    # Legend
    legend_elements = [
        mpatches.Patch(facecolor='green', label='CQ-Sensitive (Wild-type K)'),
        mpatches.Patch(facecolor='red', label='CQ-Resistant (Mutant T)'),
    ]
    ax.legend(handles=legend_elements, loc='lower right', fontsize=10)
    
    # Add note
    note = ("The K76T mutation (Lysine→Threonine at position 76) is the key mutation\n"
            "associated with chloroquine resistance in P. falciparum")
    ax.text(50, 0.3, note, ha='center', fontsize=9, style='italic', 
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))
    
    plt.tight_layout()
    output_path = os.path.join(output_dir, 'pfcrt_mutation_status.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.savefig(output_path.replace('.png', '.pdf'), bbox_inches='tight')
    print(f"\n✓ Saved mutation status diagram to {output_path}")
    plt.close()

def create_resistance_summary_figure(strain_results, output_dir):
    """Create a simple summary figure showing resistance status"""
    
    fig, ax = plt.subplots(figsize=(10, 6))
    
    strains = list(strain_results.keys())
    statuses = [1 if strain_results[s] == 'RESISTANT' else 
                0 if strain_results[s] == 'SENSITIVE' else 0.5 
                for s in strains]
    
    colors = ['red' if strain_results[s] == 'RESISTANT' else 
              'green' if strain_results[s] == 'SENSITIVE' else 'orange' 
              for s in strains]
    
    bars = ax.barh(range(len(strains)), [1]*len(strains), color=colors, alpha=0.7, height=0.6)
    
    ax.set_yticks(range(len(strains)))
    ax.set_yticklabels(strains, fontsize=12, fontweight='bold')
    ax.set_xlim([0, 1])
    ax.set_xticks([])
    
    # Add status labels on bars
    for i, (strain, status) in enumerate(strain_results.items()):
        if status == 'RESISTANT':
            label = 'CQ-RESISTANT (K76T mutation present)'
        elif status == 'SENSITIVE':
            label = 'CQ-SENSITIVE (Wild-type K76)'
        else:
            label = 'Status unclear'
        
        ax.text(0.5, i, label, ha='center', va='center', 
                fontweight='bold', fontsize=11, color='white')
    
    ax.set_title('Chloroquine Resistance Status by Strain\nBased on PfCRT K76T Mutation', 
                 fontsize=14, fontweight='bold', pad=20)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.spines['left'].set_visible(False)
    
    plt.tight_layout()
    output_path = os.path.join(output_dir, 'resistance_summary.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.savefig(output_path.replace('.png', '.pdf'), bbox_inches='tight')
    print(f"✓ Saved resistance summary to {output_path}")
    plt.close()

def main():
    # Paths
    base_dir = os.path.expanduser("~/pfcrt_analysis")
    variants_dir = os.path.join(base_dir, "variants")
    figures_dir = os.path.join(base_dir, "reports", "figures")
    
    os.makedirs(figures_dir, exist_ok=True)
    
    print("\n" + "="*70)
    print("PfCRT K76T Mutation Analysis")
    print("Detecting Chloroquine Resistance Markers")
    print("="*70)
    
    # Analyze each strain
    strains = ['3D7', 'Dd2']
    strain_results = {}
    
    for strain in strains:
        vcf_file = os.path.join(variants_dir, f"{strain}_pfcrt.vcf")
        
        if os.path.exists(vcf_file):
            variants = parse_vcf_file(vcf_file)
            status = check_k76_mutation(variants, strain)
            strain_results[strain] = status if status else 'UNKNOWN'
        else:
            print(f"\n⚠️  VCF file not found for {strain}: {vcf_file}")
            strain_results[strain] = 'UNKNOWN'
    
    # Create visualizations
    print("\n" + "="*70)
    print("Generating Visualizations")
    print("="*70)
    
    if strain_results:
        create_pfcrt_gene_diagram(strain_results, figures_dir)
        create_resistance_summary_figure(strain_results, figures_dir)
    
    # Final summary
    print("\n" + "="*70)
    print("SUMMARY OF RESULTS")
    print("="*70)
    
    for strain, status in strain_results.items():
        emoji = "🔴" if status == 'RESISTANT' else "🟢" if status == 'SENSITIVE' else "⚪"
        print(f"{emoji} {strain}: {status}")
    
    print("\n" + "="*70)
    print("Analysis Complete!")
    print("="*70)
    print(f"\nFigures saved to: {figures_dir}")
    print("Files ready for PowerPoint:")
    print("  • pfcrt_mutation_status.png")
    print("  • resistance_summary.png")

if __name__ == "__main__":
    main()
