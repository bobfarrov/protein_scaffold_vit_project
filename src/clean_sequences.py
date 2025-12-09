import os

def clean_sequences(input_file, output_file):
    """
    Cleans the input file by removing unnecessary lines:
    - Blank lines
    - Lines starting with '>' (headers in FASTA format)
    - Lines containing invalid characters
    """
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY-")  # Valid amino acids + gap
    cleaned_sequences = []

    with open(input_file, "r") as infile:
        for line in infile:
            line = line.strip()
            if not line or line.startswith(">"):  # Skip blank lines and headers
                continue
            if all(char in valid_aa for char in line):  # Check for valid characters
                cleaned_sequences.append(line)

    with open(output_file, "w") as outfile:
        for sequence in cleaned_sequences:
            outfile.write(sequence + "\n")

    print(f"Cleaned {len(cleaned_sequences)} valid sequences.")
    print(f"Cleaned file saved to: {output_file}")

# Run the cleaning process
if __name__ == "__main__":
    input_file = "data/seqdump-2.txt"  # Replace with your input file path
    output_file = "data/cleaned_training_sequences.txt"
    clean_sequences(input_file, output_file)
