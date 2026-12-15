import csv
import io
import math
from pathlib import Path
from zipfile import ZipFile
from collections import defaultdict, Counter

BASE = Path("intermediate/v3/xie")
ARCHIVE = Path("reference/adastra/ADASTRA.v.6.1.Mabel.zip")
FDR_THRESHOLD = 0.05


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def normalize_snp(s):
    return s.removeprefix("chr").replace(":", "_")


def numeric(x):
    if x in (None, "", "NA", "None", "n/a", "."):
        return None
    v = float(x)
    return v if math.isfinite(v) else None


# Load candidate SNP-TF pairs
hits = read_tsv(BASE / "motif_hits_mapped.tsv")
pairs = sorted({
    (normalize_snp(r["SNP_id"]), r["tf_gene_id"])
    for r in hits
})

snps = {
    r["rsnp"]: r
    for r in read_tsv(BASE / "adastra_snp_liftover.tsv")
    if r["lift_status"] == "PASS"
}

mapping = {
    r["tf_gene_id"]: r["file"]
    for r in read_tsv(BASE / "adastra_tf_mapping.tsv")
}

assert len(pairs) == 17314
assert len(snps) == 4015
assert len(mapping) == 377
assert all(snp in snps for snp, tf in pairs)

# Group candidate SNPs by ADASTRA TF file
queries = defaultdict(lambda: defaultdict(list))

for snp, tf in pairs:
    if tf not in mapping:
        continue
    s = snps[snp]
    key = (s["chr38"], int(s["pos38"]))
    queries[mapping[tf]][key].append((snp, tf))

covered = sum(tf in mapping for snp, tf in pairs)
assert covered == 14134

# Stream ADASTRA records from ZIP
position_hits = Counter()
matches = defaultdict(list)

with ZipFile(ARCHIVE) as z:
    for i, (filename, targets) in enumerate(queries.items(), 1):
        with z.open(filename) as raw:
            stream = io.TextIOWrapper(raw, encoding="utf-8")
            reader = csv.DictReader(stream, delimiter="\t")

            for row in reader:
                key = (row["#chr"], int(row["end"]))

                if key not in targets:
                    continue

                assert int(row["start"]) == int(row["end"]) - 1

                for pair in targets[key]:
                    snp, tf = pair
                    s = snps[snp]

                    position_hits[pair] += 1

                    expected = (
                        s["ref19_on_hg38"],
                        s["alt19_on_hg38"]
                    )
                    observed = (row["ref"], row["alt"])

                    if observed == expected:
                        matches[pair].append((row, "direct"))
                    elif observed == expected[::-1]:
                        matches[pair].append((row, "swapped"))

        if i % 25 == 0 or i == len(queries):
            print(
                f"Processed {i}/{len(queries)} TF files; "
                f"matched pairs: {len(matches)}",
                flush=True
            )

# Construct final SNP-TF annotation
results = []

raw_fields = [
    "ID", "ref", "alt", "repeat_type",
    "mean_BAD", "mean_SNP_per_segment",
    "n_aggregated", "total_cover",
    "es_mean_ref", "es_mean_alt",
    "fdrp_bh_ref", "fdrp_bh_alt",
    "motif_log_pref", "motif_log_palt",
    "motif_fc", "motif_pos", "motif_orient",
    "motif_conc", "motif_index"
]

for pair in pairs:
    snp, tf = pair
    s = snps[snp]

    out = {
        "rsnp": snp,
        "tf_gene_id": tf,
        "rsid": s["rsid"],
        "chr38": s["chr38"],
        "pos38": s["pos38"],
        "lift_strand": s["lift_strand"],
        "adastra_file": mapping.get(tf, ""),
        "adastra_status": "",
        "allele_match": "",
        "rsid_match": "",
        "n_position_hits": position_hits[pair],
        "n_allele_matches": len(matches.get(pair, [])),
        "fdr_ref19": "",
        "fdr_alt19": "",
        "es_ref19": "",
        "es_alt19": "",
        "asb_direction": "",
        "motif_fc_alt19": ""
    }

    out.update({f"adastra_{k}": "" for k in raw_fields})

    if tf not in mapping:
        out["adastra_status"] = "tf_file_unavailable"

    elif position_hits[pair] == 0:
        out["adastra_status"] = "snp_not_found"

    elif pair not in matches:
        out["adastra_status"] = "allele_mismatch"

    elif len(matches[pair]) > 1:
        out["adastra_status"] = "multiple_records"

    else:
        row, orientation = matches[pair][0]

        out["allele_match"] = orientation
        out.update({
            f"adastra_{k}": row[k] for k in raw_fields
        })

        # Check dbSNP identifiers
        if s["rsid"] in ("", ".", "NA") or row["ID"] in ("", ".", "NA"):
            out["rsid_match"] = "missing"
        else:
            out["rsid_match"] = (
                "match" if s["rsid"] == row["ID"] else "mismatch"
            )

        # Orient experimental results to original hg19 alleles
        f_ref = numeric(row["fdrp_bh_ref"])
        f_alt = numeric(row["fdrp_bh_alt"])
        e_ref = numeric(row["es_mean_ref"])
        e_alt = numeric(row["es_mean_alt"])
        fc = numeric(row["motif_fc"])

        if orientation == "swapped":
            f_ref, f_alt = f_alt, f_ref
            e_ref, e_alt = e_alt, e_ref
            if fc is not None:
                fc = -fc

        out.update({
            "fdr_ref19": f_ref,
            "fdr_alt19": f_alt,
            "es_ref19": e_ref,
            "es_alt19": e_alt,
            "motif_fc_alt19": fc
        })

        # Classify allele-specific binding
        if f_ref is None or f_alt is None:
            out["adastra_status"] = "missing_fdr"
        else:
            assert 0 <= f_ref <= 1
            assert 0 <= f_alt <= 1

            sig_ref = f_ref < FDR_THRESHOLD
            sig_alt = f_alt < FDR_THRESHOLD

            if sig_ref and sig_alt:
                out["adastra_status"] = "significant_both"
            elif sig_ref:
                out["adastra_status"] = "significant_REF"
                out["asb_direction"] = -1
            elif sig_alt:
                out["adastra_status"] = "significant_ALT"
                out["asb_direction"] = 1
            else:
                out["adastra_status"] = "tested_nonsignificant"

    results.append(out)

assert len(results) == len(pairs)

# Save annotation
output = BASE / "adastra_snp_tf_annotation.tsv"
temporary = output.with_suffix(".tsv.tmp")

with open(temporary, "w", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(results[0]), delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(results)

temporary.replace(output)

# QC summary
print("\n=== ADASTRA annotation status ===")
for status, n in Counter(
    r["adastra_status"] for r in results
).most_common():
    print(f"{status:30s} {n:6d} {100*n/len(results):7.3f}%")

print("\n=== Allele orientation ===")
print(Counter(
    r["allele_match"] for r in results if r["allele_match"]
))

print("\n=== rsID concordance ===")
print(Counter(
    r["rsid_match"] for r in results if r["rsid_match"]
))

significant = [
    r for r in results
    if r["adastra_status"] in (
        "significant_REF",
        "significant_ALT",
        "significant_both"
    )
]

print("\n=== Significant ASB ===")
print("SNP-TF pairs:", len(significant))
print("Unique SNPs:", len({r["rsnp"] for r in significant}))
print("Unique TFs:", len({r["tf_gene_id"] for r in significant}))

print("\nSaved:", output)
