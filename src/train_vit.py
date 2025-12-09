import torch
import torch.nn as nn
import torch.optim as optim
from torchvision import models, transforms
from torch.utils.data import Dataset, DataLoader
from tqdm import tqdm
import os
from PIL import Image

# Amino acid mapping (21 classes: 20 amino acids + gap '-')
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY-"
aa_to_index = {aa: idx for idx, aa in enumerate(AMINO_ACIDS)}

# Custom Dataset for Protein Images
class ProteinImageDataset(Dataset):
    def __init__(self, image_dir, label_file, transform=None):
        """
        Custom dataset for protein sequence images.
        :param image_dir: Directory containing training images
        :param label_file: File containing FASTA sequences (used to generate labels)
        :param transform: Image transformations
        """
        self.image_dir = image_dir
        self.transform = transform
        self.image_files = [
            f for f in os.listdir(image_dir) if f.startswith("train_") and f.endswith(".png")
        ]
        
        # Load and clean sequences (skip FASTA headers)
        self.labels = self._generate_labels(label_file)

    def _generate_labels(self, label_file):
        """Extract center amino acid as label from each FASTA sequence."""
        labels = []
        with open(label_file, "r") as f:
            sequence = ""
            for line in f:
                line = line.strip()
                if line.startswith(">"):  # Header line, process the previous sequence
                    if sequence:
                        center = len(sequence) // 2
                        labels.append(aa_to_index[sequence[center]])  # Center amino acid
                    sequence = ""  # Reset sequence for next FASTA entry
                else:
                    sequence += line  # Append sequence line
            
            # Process the last sequence
            if sequence:
                center = len(sequence) // 2
                labels.append(aa_to_index[sequence[center]])
        
        return torch.tensor(labels)

    def __len__(self):
        return len(self.image_files)

    def __getitem__(self, idx):
        img_path = os.path.join(self.image_dir, self.image_files[idx])
        image = Image.open(img_path).convert("RGB")
        label = self.labels[idx]

        if self.transform:
            image = self.transform(image)
        return image, label

# Transformations
transform = transforms.Compose([
    transforms.Resize((224, 224)),
    transforms.RandomHorizontalFlip(),
    transforms.ToTensor(),
    transforms.Normalize(mean=[0.5], std=[0.5])
])

# Directories
image_dir = "images"  # Path to training images
label_file = "data/seqdump-2.txt"  # Path to sequences file

# Load Dataset
dataset = ProteinImageDataset(image_dir, label_file, transform=transform)
data_loader = DataLoader(dataset, batch_size=16, shuffle=True)

# Model: ResNet18
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
model = models.resnet18(weights=models.ResNet18_Weights.IMAGENET1K_V1)
model.fc = nn.Linear(512, 21)  # Output layer for 21 classes
model = model.to(device)

# Loss, Optimizer, and Scheduler
criterion = nn.CrossEntropyLoss()
optimizer = optim.Adam(model.parameters(), lr=0.001)
scheduler = optim.lr_scheduler.StepLR(optimizer, step_size=3, gamma=0.5)

# Training Loop
print("Training ResNet18 for Protein Scaffold Gap Prediction...")
epochs = 10
for epoch in range(epochs):
    model.train()
    running_loss = 0.0
    for images, labels in tqdm(data_loader):
        images, labels = images.to(device), labels.to(device)
        
        optimizer.zero_grad()
        outputs = model(images)
        loss = criterion(outputs, labels)
        loss.backward()
        optimizer.step()
        
        running_loss += loss.item()
    scheduler.step()
    print(f"Epoch [{epoch+1}/{epochs}], Loss: {running_loss / len(data_loader):.4f}")

# Save the Model
os.makedirs("models", exist_ok=True)
torch.save(model.state_dict(), "models/resnet_gap_filler.pth")
print("Training complete. Model saved to 'models/resnet_gap_filler.pth'.")
