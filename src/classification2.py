from Bio.Align import PairwiseAligner
from Bio.Align import substitution_matrices
from collections import Counter
import os

# Load BLOSUM62 matrix for amino acid scoring
blosum62 = substitution_matrices.load("BLOSUM62")

# Initialize the pairwise aligner
aligner = PairwiseAligner()
aligner.substitution_matrix = blosum62
aligner.open_gap_score = -10  # Gap opening penalty
aligner.extend_gap_score = -1  # Gap extension penalty
aligner.mode = "local"  # Local alignment

# Parse FASTA
def parse_fasta(file_path):
    headers, sequences = [], []
    with open(file_path, "r") as file:
        header, sequence = None, []
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    headers.append(header)
                    sequences.append("".join(sequence))
                header, sequence = line, []
            else:
                sequence.append(line)
        if header:
            headers.append(header)
            sequences.append("".join(sequence))
    return headers, sequences

# Extract regions around scaffold gaps
def extract_gap_regions(scaffold, window=5):
    gap_regions = []
    scaffold_cleaned = scaffold.replace("-", "")
    for i, char in enumerate(scaffold):
        if char == "-":
            start = max(0, i - window)
            end = min(len(scaffold_cleaned), i + window)
            region = scaffold_cleaned[start:end]
            if region.strip():  # Ensure the region is not empty
                gap_regions.append(region)
    return gap_regions

# Perform local alignment and calculate coverage score
def gap_coverage_score(seq, gap_regions):
    coverage_score = 0
    if not seq.strip():  # Skip empty sequences
        return coverage_score

    for region in gap_regions:
        if not region.strip():  # Skip empty gap regions
            continue
        alignments = aligner.align(region, seq)
        if alignments:
            coverage_score += alignments[0].score  # Take the best alignment score
    return coverage_score

# Classify and rank sequences by gap coverage
def classify_by_gap_coverage(scaffold, headers, sequences, output_dir, top_n=100):
    gap_regions = extract_gap_regions(scaffold)
    if not gap_regions:
        raise ValueError("No valid gap regions extracted from the scaffold.")
    
    scores = []
    for header, seq in zip(headers, sequences):
        score = gap_coverage_score(seq, gap_regions)
        scores.append((header, seq, score))

    # Sort by score in descending order
    scores.sort(key=lambda x: x[2], reverse=True)

    # Save top N sequences
    high_coverage = scores[:top_n]
    low_coverage = scores[top_n:]

    save_classification(high_coverage, os.path.join(output_dir, "high_gap_coverage.fasta"))
    save_classification(low_coverage, os.path.join(output_dir, "low_gap_coverage.fasta"))

    print(f"Top {top_n} sequences saved to 'high_gap_coverage.fasta'")
    print(f"Remaining {len(low_coverage)} sequences saved to 'low_gap_coverage.fasta'")

# Save classification results
def save_classification(results, output_file):
    with open(output_file, "w") as file:
        for header, seq, score in results:
            file.write(f"{header}\n{seq}\n# Alignment Score: {score:.2f}\n")

if __name__ == "__main__":
    scaffold_sequence = "---MTQSPSSISASVGDRVTITCK---NIDKYINWYQQKPGKAPKIIIYNTNNIQTGVPSRF---G----FTFTI-----------YCIQHISRPRTFGQGTKVEIKRSIAAPSVFIFPPSDEQIKSGTASVVCIINNFYPREAQPRRKVDNAIQSGNSQESVTEQDSKDSTYSISSTITISKADYEKHKVYACEVTHQGISSPVTKSFN----"
    input_file = "data/seqdump-2.txt"  # Your NCBI dataset
    output_dir = "gap_classification"
    os.makedirs(output_dir, exist_ok=True)
    headers, sequences = parse_fasta(input_file)
    classify_by_gap_coverage(scaffold_sequence, headers, sequences, output_dir, top_n=100)
