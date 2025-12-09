import os
import re
from Bio import pairwise2
from collections import Counter

# Function to parse the FASTA file
def parse_fasta(file_path):
    headers = []
    sequences = []
    with open(file_path, "r") as file:
        header, sequence = None, []
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    headers.append(header)
                    sequences.append("".join(sequence))
                header = line
                sequence = []
            else:
                sequence.append(re.sub(r"[^A-Z]", "", line))
        if header:
            headers.append(header)
            sequences.append("".join(sequence))
    return headers, sequences

# Function to calculate sequence similarity
def sequence_similarity(seq1, seq2):
    alignments = pairwise2.align.globalxx(seq1, seq2)
    score = alignments[0].score / max(len(seq1), len(seq2))  # Normalize score
    return score

# Function to calculate amino acid composition
def amino_acid_composition(sequence):
    amino_acids = "ACDEFGHIKLMNPQRSTVWY"
    counts = Counter(sequence)
    total = sum(counts.values())
    return {aa: (counts[aa] / total) * 100 for aa in amino_acids}

# Function to classify sequences by similarity
def classify_by_similarity(scaffold, headers, sequences, threshold=0.5):
    high_similarity = []
    low_similarity = []
    for header, seq in zip(headers, sequences):
        score = sequence_similarity(scaffold, seq)
        if score >= threshold:
            high_similarity.append((header, seq))
        else:
            low_similarity.append((header, seq))
    return high_similarity, low_similarity

# Function to classify sequences by amino acid composition
def classify_by_composition(scaffold, headers, sequences, threshold=5):
    scaffold_composition = amino_acid_composition(scaffold.replace("-", ""))
    similar_composition = []
    for header, seq in zip(headers, sequences):
        seq_composition = amino_acid_composition(seq)
        match_count = sum(
            abs(scaffold_composition[aa] - seq_composition[aa]) < threshold
            for aa in scaffold_composition
        )
        if match_count > len(scaffold_composition) * 0.8:  # 80% match
            similar_composition.append((header, seq))
    return similar_composition

# Function to classify sequences by motif matching
def classify_by_motif(scaffold, headers, sequences, motif_length=6):
    motifs = [scaffold[i:i+motif_length] for i in range(len(scaffold) - motif_length + 1) if '-' not in scaffold[i:i+motif_length]]
    matched_sequences = []
    for header, seq in zip(headers, sequences):
        if any(motif in seq for motif in motifs):
            matched_sequences.append((header, seq))
    return matched_sequences

# Main function to classify sequences
def classify_sequences(scaffold, input_file, output_dir):
    os.makedirs(output_dir, exist_ok=True)
    headers, sequences = parse_fasta(input_file)

    # Classify by similarity
    high_sim, low_sim = classify_by_similarity(scaffold, headers, sequences)
    save_classification(high_sim, os.path.join(output_dir, "high_similarity.fasta"))
    save_classification(low_sim, os.path.join(output_dir, "low_similarity.fasta"))

    # Classify by composition
    similar_comp = classify_by_composition(scaffold, headers, sequences)
    save_classification(similar_comp, os.path.join(output_dir, "similar_composition.fasta"))

    # Classify by motif matching
    matched_by_motifs = classify_by_motif(scaffold, headers, sequences)
    save_classification(matched_by_motifs, os.path.join(output_dir, "motif_matches.fasta"))

    print("Classification complete. Results saved to:", output_dir)

# Function to save classification results
def save_classification(results, output_file):
    with open(output_file, "w") as file:
        for header, seq in results:
            file.write(f"{header}\n{seq}\n")

if __name__ == "__main__":
    scaffold_sequence = "---MTQSPSSISASVGDRVTITCK---NIDKYINWYQQKPGKAPKIIIYNTNNIQTGVPSRF---G----FTFTI-----------YCIQHISRPRTFGQGTKVEIKRSIAAPSVFIFPPSDEQIKSGTASVVCIINNFYPREAQPRRKVDNAIQSGNSQESVTEQDSKDSTYSISSTITISKADYEKHKVYACEVTHQGISSPVTKSFN----"
    input_file = "data/seqdump-2.txt"  # Replace with your input FASTA file
    output_dir = "classified_sequences"
    classify_sequences(scaffold_sequence, input_file, output_dir)
