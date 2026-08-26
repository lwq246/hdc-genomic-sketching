import matplotlib.pyplot as plt
import torch
import torchhd

# --- 1. SETUP ---
D = 10000
k = 6
torch.manual_seed(42)

bases = ["A", "C", "G", "T"]
base_to_hv = {b: torchhd.random(1, D)[0] for b in bases}


def get_kmer(kmer_str):
    hv = torch.zeros(D)
    for j, c in enumerate(kmer_str):
        if c in base_to_hv:
            hv += torchhd.permute(base_to_hv[c], shifts=j)
    return torchhd.normalize(hv)


# -------------------------------------------------------------
# 1. REAL E. COLI DATA: REFERENCE VS. SWAPPED QUERY
# -------------------------------------------------------------
# Row 1 and Row 2 from your official NCBI GCF E. coli file:
row1 = (
    "AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGCTTCTGAACTG"
)
row2 = (
    "GTTACCTGCCGTGAGTAAATTAAAATTTTATTGACTTAGGTCACTAAATACTTTAACCAATATAGGCATAGCGCACAGAC"
)

# Remaining sequence rows (Rows 3 to 7):
remaining_rows = (
    "AGATAAAAATTACAGAGTACACAACATCCATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGT"
    "AACGGTGCGGGCTGACGCGTACAGGAAACACAGAAAAAAGCCCGCACCTGACAGTGCGGGCTTTTTTTTTCGACCAAAGG"
    "TAACGAGGTAACAACCATGCGAGTGTTGAAGTTCGGCGGTACATCAGTGGCAAATGCAGAACGTTTTCTGCGTGTTGCCG"
    "ATATTCTGGAAAGCAATGCCAGGCAGGGGCAGGTGGCCACCGTCCTCTCTGCCCCCGCCAAAATCACCAACCACCTGGTG"
    "GCGATGATTGAAAAAACCATTAGCGGCCAGGATGCTTTACCCAATATCAGCGATGCCGAACGTATTTTTGCCGAACTTTT"
)

# TRUE REFERENCE: Row 1 -> Row 2 -> Rows 3-7
ref_dna = row1 + row2 + remaining_rows

# SWAPPED QUERY: Row 2 -> Row 1 -> Rows 3-7 (Simulates your row swap)
query_dna = row2 + row1 + remaining_rows


# -------------------------------------------------------------
# 2. ENCODING & BENCHMARK
# -------------------------------------------------------------
print("Encoding Reference and Query with HyperGen Baseline...")
base_ref = sum([get_kmer(ref_dna[i : i + k]) for i in range(len(ref_dna) - k + 1)])
base_query = sum(
    [get_kmer(query_dna[i : i + k]) for i in range(len(query_dna) - k + 1)]
)
sim_base = torchhd.cosine_similarity(base_ref, base_query).item()

print("Encoding Reference and Query with Proposed Cyclic Permutation...")
smart_ref = sum(
    [
        torchhd.permute(get_kmer(ref_dna[i : i + k]), shifts=i)
        for i in range(len(ref_dna) - k + 1)
    ]
)
smart_query = sum(
    [
        torchhd.permute(get_kmer(query_dna[i : i + k]), shifts=i)
        for i in range(len(query_dna) - k + 1)
    ]
)
sim_smart = torchhd.cosine_similarity(smart_ref, smart_query).item()

print(f"\nHyperGen Baseline Similarity : {sim_base:.4f}")
print(f"Proposed Method Similarity   : {sim_smart:.4f}")


# -------------------------------------------------------------
# 3. VISUALIZATION (BAR CHART)
# -------------------------------------------------------------
labels = [
    "HyperGen Baseline\n(Structurally Blind)",
    "Proposed Cyclic Permutations\n(Detects Row Swap)",
]
values = [sim_base, sim_smart]
colors = ["#ff6666", "#2ca02c"]  # Red for fail, Green for success

plt.figure(figsize=(8, 6))
bars = plt.bar(labels, values, color=colors, width=0.5)

# Set Y-axis scale to clearly highlight the drop
plt.ylim(0.95, 1.005)
plt.ylabel("Cosine Similarity (ANI Estimate)", fontsize=12, fontweight="bold")
plt.title("E. Coli: Reference vs Swapped-Row Query", fontsize=14, fontweight="bold")

# Add value numbers above the bars
for bar in bars:
    yval = bar.get_height()
    plt.text(
        bar.get_x() + bar.get_width() / 2,
        yval + 0.001,
        f"{yval:.4f}",
        ha="center",
        va="bottom",
        fontsize=12,
        fontweight="bold",
    )

plt.axhline(y=1.0, color="black", linestyle="--", linewidth=1)
plt.grid(axis="y", linestyle="--", alpha=0.7)
plt.tight_layout()

# Show the plot
plt.show()
