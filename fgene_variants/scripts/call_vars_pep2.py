from Bio import AlignIO
import sys

# -----------------------------
# Argument handling
# -----------------------------
if len(sys.argv) != 4:
    print("Usage: python script.py <alignment.fasta> <ref_seqID> <output.txt>")
    sys.exit(1)

alignmentfile = sys.argv[1]
ref_id = sys.argv[2]
outfile = sys.argv[3]

# -----------------------------
# Load alignment
# -----------------------------
alignment = AlignIO.read(alignmentfile, "fasta")

# Locate reference sequence
try:
    ref_record = next(rec for rec in alignment if rec.id == ref_id)
except StopIteration:
    print(f"ERROR: Reference ID '{ref_id}' not found in alignment.")
    sys.exit(1)

# -----------------------------
# Identify variants
# (alignment-column coordinates)
# -----------------------------
variants = {}

for record in alignment:
    if record.id == ref_record.id:
        continue

    sample_variants = []

    for aln_pos, (ref_aa, sample_aa) in enumerate(
        zip(ref_record.seq, record.seq), start=1
    ):
        # identical (including gap-gap)
        if ref_aa == sample_aa:
            continue

        # insertion relative to reference
        if ref_aa == "-" and sample_aa != "-":
            variant = f"-{aln_pos}{sample_aa}"

        # deletion relative to reference
        elif ref_aa != "-" and sample_aa == "-":
            variant = f"{ref_aa}{aln_pos}-"

        # substitution
        else:
            variant = f"{ref_aa}{aln_pos}{sample_aa}"

        sample_variants.append(variant)

    variants[record.id] = sample_variants

# -----------------------------
# Write output
# -----------------------------
with open(outfile, "w") as out:
    for sample_id, var_list in variants.items():
        for var in var_list:
            out.write(f"{sample_id}\t{var}\n")

print("Variant calling completed successfully.")

