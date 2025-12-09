import torch
from torchvision import models, transforms
from PIL import Image
import os

# Amino acid mapping
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY-"
index_to_aa = {idx: aa for idx, aa in enumerate(AMINO_ACIDS)}

# Load the trained model
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
model = models.resnet18()
model.fc = torch.nn.Linear(512, 21)  # Output layer for 21 classes
model.load_state_dict(torch.load("models/resnet_gap_filler.pth", map_location=device))
model = model.to(device)
model.eval()

# Transformations for scaffold image
transform = transforms.Compose([
    transforms.Resize((224, 224)),
    transforms.ToTensor(),
    transforms.Normalize(mean=[0.5], std=[0.5])
])

def predict_gap(image_chunk):
    """
    Predict the amino acid for a given image chunk.
    """
    image = Image.open(image_chunk).convert("RGB")
    image = transform(image).unsqueeze(0).to(device)

    with torch.no_grad():
        outputs = model(image)
        predicted_class = torch.argmax(outputs, dim=1).item()

    return index_to_aa[predicted_class]

def fill_scaffold_gaps(scaffold_sequence, image_dir):
    """
    Predict and fill all gaps in the scaffold sequence using the trained model.
    :param scaffold_sequence: The scaffold sequence with gaps ('-').
    :param image_dir: Directory containing scaffold images.
    :return: Filled scaffold sequence.
    """
    filled_sequence = list(scaffold_sequence)  # Convert sequence to list for modification
    image_files = sorted(f for f in os.listdir(image_dir) if f.startswith("scaffold_") and f.endswith(".png"))
    
    print(f"Total gaps to fill: {scaffold_sequence.count('-')}")
    print(f"Total images found: {len(image_files)}")

    image_idx = 0  # Index for scaffold images

    # Iterate over all positions in the sequence
    for i, amino_acid in enumerate(filled_sequence):
        if amino_acid == "-" and image_idx < len(image_files):
            image_chunk_path = os.path.join(image_dir, image_files[image_idx])
            predicted_aa = predict_gap(image_chunk_path)
            filled_sequence[i] = predicted_aa  # Replace gap with predicted amino acid
            print(f"Replaced gap at position {i} with '{predicted_aa}'")
            image_idx += 1  # Move to the next scaffold image

    return "".join(filled_sequence)

if __name__ == "__main__":
    scaffold_sequence = "---MTQSPSSISASVGDRVTITCK---NIDKYINWYQQKPGKAPKIIIYNTNNIQTGVPSRF---G----FTFTI-----------YCIQHISRPRTFGQGTKVEIKRSIAAPSVFIFPPSDEQIKSGTASVVCIINNFYPREAQPRRKVDNAIQSGNSQESVTEQDSKDSTYSISSTITISKADYEKHKVYACEVTHQGISSPVTKSFN----"
    image_dir = "images"  # Path to directory containing scaffold images

    # Fill gaps in the scaffold sequence
    filled_sequence = fill_scaffold_gaps(scaffold_sequence, image_dir)
    print("\nFilled Scaffold Sequence:")
    print(filled_sequence)
