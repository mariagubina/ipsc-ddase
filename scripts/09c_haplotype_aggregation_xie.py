# Aggregate ASE across all phase-consistent exonic SNPs for Xie temporal
from common import *
import argparse

# Input parameters
parser = argparse.ArgumentParser()
parser.add_argument("--donors", nargs="+", default=None)
args = parser.parse_args()

pilot = args.donors is not None
suffix = "_pilot" if pilot else ""
min_depth = Q["min_depth"]
min_cells = Q.get("min_covering_cells", 5)
min_donors = 1 if pilot else Q["min_het_donors"]

# Read input data
g = read("intermediate/v3/xie/phased_hets.tsv", dtype={"donor_id": str, "chrom": str})
a = read("intermediate/ase_pb.tsv", dtype={"donor_id": str})
reg = read("intermediate/v3/xie/regulatory_snps.tsv")
rep = read("intermediate/v3/xie/reporter_map.tsv")

if pilot:
    missing = set(args.donors) - (set(g.donor_id) & set(a.donor_id))
    if missing:
        stop(f"Donors missing from input data: {sorted(missing)}")
    g = g[g.donor_id.isin(args.donors)]
    a = a[a.donor_id.isin(args.donors)]

unique(g, ["donor_id", "variant_id"], "genotypes")
unique(a, ["donor_id", "variant_id", "day"], "ASE pseudobulk")
print(f"Genotype records: {len(g):,}", flush=True)
print(f"ASE records: {len(a):,}", flush=True)

# Select regulatory SNPs
rr = g[g.is_reg & g.phase_block.notna()].merge(
    reg[["variant_id", "gene_id"]].drop_duplicates(), on="variant_id"
)
rr = rr.rename(columns={"variant_id": "rsnp", "gt": "rgt"})
rr = rr[["donor_id", "rsnp", "gene_id", "rgt", "phase_block"]]
unique(rr, ["donor_id", "rsnp", "gene_id"], "regulatory SNPs")

# Select exonic reporter SNPs and add ASE counts
ee = g[g.is_report & g.phase_block.notna()].merge(
    rep[["variant_id", "gene_id"]].drop_duplicates(), on="variant_id"
)
ee = ee[["donor_id", "variant_id", "gene_id", "gt", "phase_block"]]
ee = ee.merge(a, on=["donor_id", "variant_id"])
ee = ee[ee.total_reads > 0].copy()
unique(ee, ["donor_id", "gene_id", "variant_id", "day"], "reporter observations")

if not ee["gt"].isin(["0|1", "1|0"]).all():
    stop("Unexpected reporter genotypes")

# Orient reporter counts relative to the two phased chromosomes
ee["chrB_reads"] = np.where(ee["gt"] == "0|1", ee.alt_reads, ee.ref_reads)
ee["chrA_reads"] = ee.total_reads - ee.chrB_reads

assert (ee.alt_reads >= 0).all() and (ee.ref_reads >= 0).all()
assert (ee.alt_reads + ee.ref_reads == ee.total_reads).all()
print(f"Reporter SNP observations: {len(ee):,}", flush=True)

# Sum counts across all reporter SNPs within each gene and phase block
# The maximum number of covering cells is a conservative lower bound.
pb = ee.groupby(["donor_id", "gene_id", "phase_block", "day", "sample_id"], sort=False).agg(
    chrA_reads=("chrA_reads", "sum"),
    chrB_reads=("chrB_reads", "sum"),
    total_reads=("total_reads", "sum"),
    n_reporter_snps=("variant_id", "nunique"),
    n_covering_cells_lower_bound=("n_covering_cells", "max")
).reset_index()

print(f"Aggregated gene-phase-block observations: {len(pb):,}", flush=True)
del g, a, ee

# Match regulatory SNPs to reporter counts from the same phase block
d = rr.merge(pb, on=["donor_id", "gene_id", "phase_block"])
if d.empty:
    stop("No phase-consistent regulatory-reporter pairs")
if not d.rgt.isin(["0|1", "1|0"]).all():
    stop("Unexpected regulatory genotypes")

# Orient aggregated counts relative to the regulatory REF and ALT alleles
d["alt_hap_reads"] = np.where(d.rgt == "0|1", d.chrB_reads, d.chrA_reads)
d["ref_hap_reads"] = d.total_reads - d.alt_hap_reads

assert (d.alt_hap_reads >= 0).all() and (d.ref_hap_reads >= 0).all()
assert (d.alt_hap_reads + d.ref_hap_reads == d.total_reads).all()
print(f"Oriented observations before coverage QC: {len(d):,}", flush=True)

# Apply coverage filters after aggregation
d = d[(d.total_reads >= min_depth) & (d.n_covering_cells_lower_bound >= min_cells)].copy()
print(f"Observations after coverage QC: {len(d):,}", flush=True)

# Retain donor trajectories with D0 and at least one follow-up
keys = ["donor_id", "rsnp", "gene_id"]
trajectories = d.groupby(keys).agg(
    n_days=("day", "nunique"),
    baseline=("day", lambda z: 0 in set(z))
).reset_index()

trajectories = trajectories[trajectories.baseline & (trajectories.n_days >= Q["min_timepoints"])]
d = d.merge(trajectories[keys], on=keys, validate="many_to_one")
print(f"Eligible paired trajectories: {len(trajectories):,}", flush=True)

# Filter SNP-gene pairs by the number of informative donors
pair_keys = ["rsnp", "gene_id"]
n = d.groupby(pair_keys).donor_id.nunique().rename("n_donors").reset_index()
write(n, f"results/qc/xie/informative_donors_all_snps{suffix}.tsv")
d = d.merge(n[n.n_donors >= min_donors], on=pair_keys, validate="many_to_one")

if d.empty:
    stop("No pairs meet informative donor threshold")

# Calculate allelic fraction, log2 ASE and change relative to D0
d["allelic_fraction"] = d.alt_hap_reads / d.total_reads
d["log2_ase"] = np.log2((d.alt_hap_reads + 0.5) / (d.ref_hap_reads + 0.5))
base = d.loc[d.day == 0, keys + ["log2_ase"]].rename(columns={"log2_ase": "baseline_ase"})
d = d.merge(base, on=keys, validate="many_to_one")
d["dASE"] = d.log2_ase - d.baseline_ase

# Validate and export results
unique(d, keys + ["day"], "aggregated ASE observations")
assert (d.loc[d.day == 0, "dASE"] == 0).all()
assert d.allelic_fraction.between(0, 1).all()

output_path = f"intermediate/v3/xie/oriented_ase_all_snps{suffix}.tsv"
write(d, output_path)

# Print summary statistics
print("\n=== Final summary ===")
print(f"Mode: {'pilot' if pilot else 'full'}")
print(f"Observations: {len(d):,}")
print(f"Donors: {d.donor_id.nunique():,}")
print(f"Regulatory SNPs: {d.rsnp.nunique():,}")
print(f"Target genes: {d.gene_id.nunique():,}")
print(f"Regulatory SNP-gene pairs: {len(d[pair_keys].drop_duplicates()):,}")

print("\nReporter SNPs per observation:")
print(d.n_reporter_snps.describe())
print("\nAggregated allelic coverage:")
print(d.total_reads.describe())
print("\nLower bound on covering cells:")
print(d.n_covering_cells_lower_bound.describe())
print("\nInformative donors per SNP-gene pair:")
print(d[pair_keys + ["n_donors"]].drop_duplicates().n_donors.describe())
print("\nObservations per day:")
print(d.groupby("day").size())
print(f"\nSaved: {output_path}")
