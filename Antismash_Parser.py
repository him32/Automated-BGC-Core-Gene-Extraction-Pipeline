import pandas as pd
from pathlib import Path
from Bio import SeqIO
from tqdm import tqdm
import re

# ---------------- CONFIG ----------------
root_path = Path('/media/himanshu-singh/New Volume/Bacterial Sequences/Antismash opt_16/output1/')
output_base_dir = Path("Extracted_BGC_Data")
gbk_files = list(root_path.rglob('*region*.gbk'))

output_base_dir.mkdir(parents=True, exist_ok=True)
results = []

print(f"Found {len(gbk_files)} region files")

# ---------------- HELPERS ----------------
def clean_filename(name):
    return re.sub(r'[^\w\-_\. ]', '_', name)

def overlaps(a_start, a_end, b_start, b_end):
    """Check if two genomic ranges overlap"""
    return not (a_end <= b_start or b_end <= a_start)

def extract_predicted_core_protein(gene_functions):
    """
    Extract rule-based core protein annotation
    """
    for gf in gene_functions:
        if "biosynthetic (rule-based-clusters)" in gf:
            return gf.split(":", 1)[-1].strip()
    return "Unknown"

seen = set()

# ---------------- MAIN LOOP ----------------
for file in tqdm(gbk_files, desc="Scanning BGCs"):
    try:
        records = list(SeqIO.parse(file, "genbank"))

        for record in records:
            # ---- Extract BGC TYPE & PRODUCT ----
            bgc_type = "Unknown"
            bgc_product = "Unknown"

            for feat in record.features:
                if feat.type == "protocluster":
                    bgc_type = feat.qualifiers.get("category", ["Unknown"])[0]
                    bgc_product = feat.qualifiers.get("product", ["Unknown"])[0]
                    break

            is_ripp = "RiPP" in bgc_product or "RiPP" in bgc_type

            # ---- Process proto_core(s) ----
            for proto in record.features:
                if proto.type != "proto_core":
                    continue

                proto_start = int(proto.location.start)
                proto_end = int(proto.location.end)
                proto_strand = proto.location.strand

                if proto_strand is None:
                    continue
                # ---- Find ALL CDS overlapping proto_core ----
                for cds in record.features:

                    if cds.type != "CDS":
                        continue
                    gene_kind = cds.qualifiers.get("gene_kind", [""])[0]
                    if gene_kind != "biosynthetic":
                        continue


                    cds_strand = cds.location.strand
                    if cds_strand is None:
                        continue

                    if cds_strand != proto_strand:
                        continue

                    # Handle joined CDS properly
                    if cds.location.__class__.__name__ == "CompoundLocation":
                        cds_ranges = [(int(p.start), int(p.end)) for p in cds.location.parts]
                    else:
                        cds_ranges = [(int(cds.location.start), int(cds.location.end))]

                    # Check overlap
                    hit = False
                    for cds_start, cds_end in cds_ranges:
                        if overlaps(proto_start, proto_end, cds_start, cds_end):
                            hit = True
                            break

                    if not hit:
                        continue

                    # ---- Extract sequences ----
                    full_gene_start = min(r[0] for r in cds_ranges)
                    full_gene_end = max(r[1] for r in cds_ranges)

                    gene_seq = record.seq[full_gene_start:full_gene_end]
                    if cds_strand == -1:
                        gene_seq = gene_seq.reverse_complement()

                    gene_seq = str(gene_seq)

                    protein_seq = cds.qualifiers.get("translation", [""])[0]
                    locus_tag = cds.qualifiers.get("locus_tag", ["NA"])[0]
                    gene_functions = cds.qualifiers.get("gene_functions", [])

                    predicted_core_protein = extract_predicted_core_protein(gene_functions)
                    key = (record.id, locus_tag)
                    if key in seen:
                         continue
                    seen.add(key)

                    # ---- Store ----
                    results.append({
                        "File_Name": file.parent.name,
                        "Record_ID": record.id,
                        "BGC_Type": bgc_type,
                        "BGC_Product": bgc_product,
                        "Predicted_Core_Biosynthetic_Protein": predicted_core_protein,
                        "Locus_Tag": locus_tag,
                        "Sequence_Length": len(gene_seq),
                        "Core_Biosynthetic_Gene": gene_seq,
                        "Core_Biosynthetic_Protein": protein_seq
                    })

    except Exception as e:
        print(f"Error processing {file.name}: {e}")

# ---------------- SAVE OUTPUT ----------------
if not results:
    print("❌ No BGCs extracted")
    exit()

df = pd.DataFrame(results)
df.insert(0, "Unique_ID", [f"BGC_{i+1:06d}" for i in range(len(df))])

output_csv = output_base_dir / "master_bgc_sequences.csv"
df.to_csv(output_csv, index=False)

print(f"\n✅ Extracted {len(df)} biosynthetic genes")
print(f"📄 CSV saved to: {output_csv}")

# ---------------- FASTA EXPORT ----------------
fasta_root = output_base_dir / "BGC_Type_FASTAs"
fasta_root.mkdir(exist_ok=True)

for bgc_type, group_df in df.groupby("BGC_Type"):
    safe_type = clean_filename(bgc_type)
    type_dir = fasta_root / safe_type
    type_dir.mkdir(exist_ok=True)

    nuc_file = type_dir / f"{safe_type}_nucleotide.fasta"
    prot_file = type_dir / f"{safe_type}_protein.fasta"

    with open(nuc_file, "w") as n_out, open(prot_file, "w") as p_out:
        for _, row in group_df.iterrows():
            header = (
                f">{row['Unique_ID']} | {row['Locus_Tag']} | "
                f"{row['BGC_Type']} | {row['BGC_Product']} | "
                f"{row['Predicted_Core_Biosynthetic_Protein']}"
            )

            n_out.write(f"{header}\n{row['Core_Biosynthetic_Gene']}\n")

            if row["Core_Biosynthetic_Protein"]:
                p_out.write(f"{header}\n{row['Core_Biosynthetic_Protein']}\n")

print("\nTop BGC Types:")
print(df["BGC_Type"].value_counts().head(10))
print("\nTop BGC Product:")
print(df["BGC_Product"].value_counts().head(100))

