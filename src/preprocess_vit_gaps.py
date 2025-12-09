import numpy as np
from PIL import Image
import os

# Amino acid mapping (20 amino acids + gap)
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY-"  # '-' represents a gap
aa_to_index = {aa: idx for idx, aa in enumerate(AMINO_ACIDS)}

# Convert sequence into a 2D matrix (image representation)
def sequence_to_matrix(sequence, size=224):
    """
    Convert a protein sequence into a 2D matrix representation.
    - Gaps ('-') are assigned a value of 0 (unknown/missing).
    """
    matrix = np.zeros((size, size), dtype=np.uint8)
    seq_len = len(sequence)

    for i in range(min(seq_len, size)):
        for j in range(min(seq_len, size)):
            aa_i = sequence[i] if sequence[i] in aa_to_index else "-"
            aa_j = sequence[j] if sequence[j] in aa_to_index else "-"
            value_i = aa_to_index[aa_i] if aa_i != "-" else 0
            value_j = aa_to_index[aa_j] if aa_j != "-" else 0
            matrix[i, j] = (value_i + value_j) // 2

    return Image.fromarray(matrix)

# Generate training images and scaffold sequence image
def generate_images(input_file, scaffold_sequence, output_dir="images"):
    """
    Reads sequences from a FASTA-like file:
    - Skips lines starting with '>'
    - Processes single sequence between headers
    - Ensures the last sequence after the final header is processed
    """
    os.makedirs(output_dir, exist_ok=True)
    valid_count = 0
    current_sequence = ""

    print(f"Reading sequences from: {input_file}")

    with open(input_file, "r") as infile:
        for line in infile:
            line = line.strip()

            if line.startswith(">"):  # Header line
                if current_sequence:  # Save the previous sequence if it exists
                    image = sequence_to_matrix(current_sequence)
                    image.save(f"{output_dir}/train_{valid_count}.png")
                    valid_count += 1
                    current_sequence = ""  # Reset for the next sequence
            else:
                current_sequence += line  # Append sequence lines

        # Process the last sequence after the final header
        if current_sequence:
            image = sequence_to_matrix(current_sequence)
            image.save(f"{output_dir}/train_{valid_count}.png")
            valid_count += 1

    # Save scaffold sequence separately
    scaffold_image = sequence_to_matrix(scaffold_sequence)
    scaffold_image.save(f"{output_dir}/scaffold.png")
    print(f"Scaffold sequence with gaps saved as 'scaffold.png'.")

    print(f"Generated {valid_count} training scaffold images in '{output_dir}'.")

# Run preprocessing
if __name__ == "__main__":
    input_file = "data/seqdump-2.txt"  # Path to the raw training sequences
    output_dir = "images"  # Directory to save images

    # Provided scaffold sequence with gaps
    scaffold_sequence = "---MTQSPSSISASVGDRVTITCK---NIDKYINWYQQKPGKAPKIIIYNTNNIQTGVPSRF---G----FTFTI-----------YCIQHISRPRTFGQGTKVEIKRSIAAPSVFIFPPSDEQIKSGTASVVCIINNFYPREAQPRRKVDNAIQSGNSQESVTEQDSKDSTYSISSTITISKADYEKHKVYACEVTHQGISSPVTKSFN----"

    # Generate images
    generate_images(input_file, scaffold_sequence, output_dir)
