from Bio.Align import PairwiseAligner
from collections import defaultdict
import re
import random

# Amino acid mapping and cleaning
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
def clean_sequence(seq):
    return ''.join([aa for aa in seq if aa in AMINO_ACIDS])

# Increase the window size
WINDOW_SIZE = 10

# Track usage of sequences to penalize frequent contributors
sequence_usage = defaultdict(int)

def predict_gap(region, high_coverage_sequences, sequence_headers):
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.substitution_matrix = aligner.substitution_matrix

    best_aa = None
    best_score = float("-inf")
    best_sequence_header = None

    region_cleaned = clean_sequence(region)
    if not region_cleaned:
        return None, None

    candidate_headers = []

    for seq, header in zip(high_coverage_sequences, sequence_headers):
        seq_cleaned = clean_sequence(seq)
        if not seq_cleaned:
            continue

        alignments = aligner.align(region_cleaned, seq_cleaned)
        if alignments:
            score = alignments[0].score
            penalty = sequence_usage[header] * 2  # Apply penalty for frequent usage
            adjusted_score = score - penalty

            if adjusted_score > best_score:
                best_score = adjusted_score
                best_aa = seq_cleaned[alignments[0].aligned[1][0][0]]  # Extract the aligned amino acid
                best_sequence_header = header
                candidate_headers = [header]  # Reset candidates
            elif adjusted_score == best_score:
                candidate_headers.append(header)  # Add to candidates if tie

    # Randomized tie-breaking for similar scores
    if candidate_headers:
        best_sequence_header = random.choice(candidate_headers)
    else:
        # Fallback: Random amino acid if no match
        best_aa = random.choice(AMINO_ACIDS)
        best_sequence_header = "No valid sequence found"

    if best_sequence_header:
        sequence_usage[best_sequence_header] += 1  # Update usage counter
    return best_aa, best_sequence_header

def fill_gaps_in_scaffold(scaffold, high_coverage_sequences, sequence_headers):
    scaffold_list = list(scaffold)
    gap_contributions = {}

    for i, char in enumerate(scaffold_list):
        if char == "-":
            start = max(0, i - WINDOW_SIZE)
            end = min(len(scaffold_list), i + WINDOW_SIZE)
            region = ''.join(scaffold_list[start:end])

            predicted_aa, contributing_header = predict_gap(region, high_coverage_sequences, sequence_headers)
            if predicted_aa:
                scaffold_list[i] = predicted_aa
                gap_contributions[i] = contributing_header

    return ''.join(scaffold_list), gap_contributions

if __name__ == "__main__":
    # Scaffold sequence with gaps
    scaffold_sequence = "---MTQSPSSISASVGDRVTITCK---NIDKYINWYQQKPGKAPKIIIYNTNNIQTGVPSRF---G----FTFTI-----------YCIQHISRPRTFGQGTKVEIKRSIAAPSVFIFPPSDEQIKSGTASVVCIINNFYPREAQPRRKVDNAIQSGNSQESVTEQDSKDSTYSISSTITISKADYEKHKVYACEVTHQGISSPVTKSFN----"

    # Load high gap coverage sequences
    high_coverage_file = "gap_classification/high_gap_coverage.fasta"
    cleaned_sequences = []
    sequence_headers = []
    
    # Read and clean sequences
    with open(high_coverage_file, "r") as infile:
        current_sequence = ""
        current_header = ""
        for line in infile:
            line = line.strip()
            if line.startswith(">"):
                if current_sequence:
                    cleaned_sequences.append(clean_sequence(current_sequence))
                    sequence_headers.append(current_header)
                current_sequence = ""
                current_header = line
            else:
                current_sequence += line
        if current_sequence:
            cleaned_sequences.append(clean_sequence(current_sequence))
            sequence_headers.append(current_header)

    # Predict and fill the gaps
    filled_scaffold, contributions = fill_gaps_in_scaffold(scaffold_sequence, cleaned_sequences, sequence_headers)

    # Output results
    print("Filled Scaffold Sequence:")
    print(filled_scaffold)

    print("\nGap Contributions:")
    for position, sequence_header in contributions.items():
        print(f"Gap at position {position} filled using: {sequence_header}")
