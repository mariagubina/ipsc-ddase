# Construct promoter regions supported by ATAC-seq or ChIP-seq
from common import *
import subprocess

# Input parameters
promoter_path = "intermediate/promoters.bed"
atac_path = "intermediate/atac_numeric.bed"
chip_dir = Path("reference/chipseq/peaks_hg19")
output_dir = Path("intermediate/v3")
output_dir.mkdir(parents=True, exist_ok=True)

marks = ["H3K27ac", "H3K4me3"]
hours = [0, 12, 24, 36, 48, 72]

# Read and standardize BED intervals
def read_bed(path):
    peaks = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2])
    peaks.columns = ["chrom", "start", "end"]
    peaks["chrom"] = peaks["chrom"].astype(str).map(chrom)
    peaks = peaks[peaks.chrom.map(autosome)].copy()

    if (peaks.start < 0).any() or (peaks.end <= peaks.start).any():
        stop(f"Invalid BED coordinates: {path}")

    return peaks

# Merge overlapping and adjacent intervals
def merge_peaks(peaks, name):
    input_path = output_dir / f"{name}_unmerged.bed"
    sorted_path = output_dir / f"{name}_sorted.bed"
    merged_path = output_dir / f"{name}.bed"

    peaks.to_csv(input_path, sep="\t", header=False, index=False)

    with open(sorted_path, "w") as f:
        subprocess.run(["bedtools", "sort", "-i", str(input_path)],
                       stdout=f, check=True)

    with open(merged_path, "w") as f:
        subprocess.run(["bedtools", "merge", "-i", str(sorted_path)],
                       stdout=f, check=True)

    input_path.unlink()
    sorted_path.unlink()

    return merged_path

# Intersect peaks with promoter coordinates
def intersect_promoters(peak_path, name):
    path = output_dir / f"promoters_{name}.bed"

    with open(path, "w") as f:
        subprocess.run(["bedtools", "intersect", "-a", promoter_path,
                        "-b", str(peak_path)], stdout=f, check=True)

    return path

# Collect quality control statistics
def summarize_bed(path, name):
    regions = pd.read_csv(path, sep="\t", header=None)
    regions.columns = ["chrom", "start", "end", "gene_id"]

    return {
        "annotation": name,
        "n_intervals": len(regions),
        "n_genes": regions.gene_id.nunique(),
        "total_bp": (regions.end - regions.start).sum()
    }

# Read the original ATAC-seq peak set
peak_sets = {"ATAC": read_bed(atac_path)}

# Combine ChIP-seq peaks across differentiation time points
for mark in marks:
    print(f"Processing {mark}")

    peak_sets[mark] = pd.concat([
        read_bed(chip_dir / f"{mark}_h{hour}.bed")
        for hour in hours
    ], ignore_index=True)

# Construct ChIP-seq and combined epigenomic unions
peak_sets["ChIP_union"] = pd.concat(
    [peak_sets[mark] for mark in marks], ignore_index=True
)

peak_sets["ATAC_ChIP_union"] = pd.concat(
    [peak_sets["ATAC"], peak_sets["ChIP_union"]], ignore_index=True
)

# Merge peaks and intersect with promoters
qc = []

for name, peaks in peak_sets.items():
    print(f"Constructing regulatory regions: {name}")

    merged_path = merge_peaks(peaks, name)
    promoter_bed = intersect_promoters(merged_path, name)
    qc.append(summarize_bed(promoter_bed, name))

# Save the final regulatory regions for V3
final_regions = output_dir / "promoters_ATAC_ChIP_union.bed"
final_path = output_dir / "accessible_promoters.bed"
final_path.write_bytes(final_regions.read_bytes())

# Export quality control statistics
qc_table = pd.DataFrame(qc)
qc_table["total_Mb"] = qc_table.total_bp / 1e6

write(qc_table, "results/qc/regulatory_regions_v3.tsv")

print("\n=== Regulatory region summary ===")
print(qc_table.to_string(index=False))
print(f"\nSaved: {final_path}")