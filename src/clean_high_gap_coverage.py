def clean_high_gap_coverage(input_file, output_file):
    """
    Extracts only amino acid sequences from the high_gap_coverage.fasta file
    and saves them to a new file.
    """
    cleaned_sequences = []
    sequence_headers = []
    with open(input_file, "r") as infile:
        current_header = None
        for line in infile:
            line = line.strip()
            if line.startswith(">"):
                current_header = line  # Store the header
            elif line and not line.startswith("#"):
                cleaned_sequences.append(line)
                sequence_headers.append(current_header)
    return cleaned_sequences, sequence_headers


if __name__ == "__main__":
    input_file = "gap_classification/high_gap_coverage.fasta"
    cleaned_sequences, sequence_headers = clean_high_gap_coverage(input_file, None)
    print("Sequences cleaned successfully!")
