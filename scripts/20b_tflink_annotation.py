import csv
import io
from pathlib import Path
from zipfile import ZipFile
from collections import defaultdict, Counter

BASE = Path("intermediate/v3/xie")
ARCHIVE = Path("reference/tflink/TFLink_human_netzschleuder.csv.zip")


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


# Load node-to-Ensembl mappings
nodes = read_tsv(BASE / "tflink_node_mapping.tsv")

node_map = {
    r["node_id"]: r["ensembl_id"]
    for r in nodes
    if r["ensembl_id"] not in ("", "NA")
}

# Load candidate TF-target pairs
queries = read_tsv(BASE / "tflink_queries.tsv")

pairs = {
    (r["tf_gene_id"], r["target_gene_id"])
    for r in queries
}

assert len(pairs) == len(queries)

# Group target genes by TF
targets = defaultdict(set)

for tf, gene in pairs:
    targets[tf].add(gene)

# Collect evidence for candidate interactions
evidence = defaultdict(lambda: {
    "n_edges": 0,
    "small_scale": False,
    "methods": set(),
    "pubmed": set(),
    "databases": set()
})

observed_sources = set()
n_edges = 0


def split_field(value):
    return {
        x.strip() for x in value.split(";")
        if x.strip()
    }


with ZipFile(ARCHIVE) as z:
    with z.open("edges.csv") as raw:
        reader = csv.DictReader(
            io.TextIOWrapper(raw, encoding="utf-8")
        )

        reader.fieldnames = [
            x.lstrip("#").strip()
            for x in reader.fieldnames
        ]

        for row in reader:
            n_edges += 1

            if n_edges % 1000000 == 0:
                print(
                    f"Processed {n_edges:,} edges; "
                    f"matched pairs: {len(evidence):,}",
                    flush=True
                )

            tf = node_map.get(row["source"].strip())

            if tf not in targets:
                continue

            observed_sources.add(tf)

            gene = node_map.get(row["target"].strip())

            if gene not in targets[tf]:
                continue

            pair = (tf, gene)
            e = evidence[pair]

            e["n_edges"] += 1

            flag = row["small_scale"].strip()
            assert flag in ("0", "1")

            e["small_scale"] |= flag == "1"
            e["methods"].update(
                split_field(row["detection_method"])
            )
            e["pubmed"].update(
                split_field(row["pubmed_ids"])
            )
            e["databases"].update(
                split_field(row["source_databases"])
            )

# Annotate all candidate pairs
results = []

for row in queries:
    tf = row["tf_gene_id"]
    gene = row["target_gene_id"]
    pair = (tf, gene)

    e = evidence.get(pair)

    row["tflink_support"] = "TRUE" if e else "FALSE"
    row["tflink_source_available"] = (
        "TRUE" if tf in observed_sources else "FALSE"
    )

    row["tflink_n_edges"] = e["n_edges"] if e else 0

    row["tflink_small_scale"] = (
        "TRUE" if e["small_scale"] else "FALSE"
    ) if e else ""

    row["tflink_detection_methods"] = (
        ";".join(sorted(e["methods"])) if e else ""
    )

    row["tflink_pubmed_ids"] = (
        ";".join(sorted(e["pubmed"])) if e else ""
    )

    row["tflink_source_databases"] = (
        ";".join(sorted(e["databases"])) if e else ""
    )

    row["tflink_n_publications"] = (
        len(e["pubmed"]) if e else 0
    )

    if e:
        row["tflink_status"] = "interaction_found"
    elif row["tf_node_available"] != "TRUE":
        row["tflink_status"] = "tf_node_unavailable"
    elif row["target_node_available"] != "TRUE":
        row["tflink_status"] = "target_node_unavailable"
    elif tf not in observed_sources:
        row["tflink_status"] = "tf_without_outgoing_edges"
    else:
        row["tflink_status"] = "interaction_not_found"

    results.append(row)

# Save annotation
output = BASE / "tflink_tf_target_annotation.tsv"

with open(output, "w", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(results[0]), delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(results)

# QC summary
supported = [
    r for r in results if r["tflink_support"] == "TRUE"
]

small_scale = [
    r for r in supported if r["tflink_small_scale"] == "TRUE"
]

print("\n=== TFLink annotation ===")
print("Total edges processed:", n_edges)
print("Candidate TF-gene pairs:", len(results))
print("Supported TF-gene pairs:", len(supported))
print("Support (%):", 100 * len(supported) / len(results))
print("Small-scale support:", len(small_scale))
print("Supported TFs:", len({
    r["tf_gene_id"] for r in supported
}))
print("Supported target genes:", len({
    r["target_gene_id"] for r in supported
}))

print("\n=== Annotation status ===")
for status, n in Counter(
    r["tflink_status"] for r in results
).most_common():
    print(status, n)

print("\n=== Source databases ===")
print(Counter(
    db
    for r in supported
    for db in split_field(r["tflink_source_databases"])
))

print("\n=== Detection methods ===")
print(Counter(
    method
    for r in supported
    for method in split_field(r["tflink_detection_methods"])
))

print("\nSaved:", output)
