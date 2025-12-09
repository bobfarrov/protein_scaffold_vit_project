import os

image_dir = "images"  # Update with your images directory path

# Rename train_*.png to scaffold_*.png
for filename in os.listdir(image_dir):
    if filename.startswith("train_") and filename.endswith(".png"):
        old_path = os.path.join(image_dir, filename)
        new_path = os.path.join(image_dir, filename.replace("train_", "scaffold_"))
        os.rename(old_path, new_path)

print("Renaming complete!")
