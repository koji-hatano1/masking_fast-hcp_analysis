#!/usr/bin/env python3

from pathlib import Path

from PIL import Image

# Combine the three Figure 1 panels.
# ============================================================
# Configuration
# ============================================================

BASE = Path.cwd()

INPUTS = [
    BASE / "Figure1A" / "Figure1A_processing_configurations.png",
    BASE / "Figure1B" / "Figure1B_masking_concept.png",
    BASE / "Figure1C" / "Figure1C_mask_relationships.png",
]

OUT_DIR = BASE / "Figure1"
OUT_DIR.mkdir(parents=True, exist_ok=True)

OUT_PNG = OUT_DIR / "Figure1_composite.png"

DPI = 600
FINAL_WIDTH_MM = 190.0
TARGET_WIDTH_PX = round(FINAL_WIDTH_MM / 25.4 * DPI)

# White gap between the three full-width panels.
GAP_MM = 2.0
GAP_PX = round(GAP_MM / 25.4 * DPI)


# ============================================================
# Load and normalize panel widths
# ============================================================

images = []

for path in INPUTS:
    if not path.exists():
        raise FileNotFoundError(f"Missing panel PNG: {path}")

    image = Image.open(path).convert("RGB")

    if image.width != TARGET_WIDTH_PX:
        scale = TARGET_WIDTH_PX / image.width
        target_height = round(image.height * scale)
        image = image.resize(
            (TARGET_WIDTH_PX, target_height),
            resample=Image.Resampling.LANCZOS,
        )

    images.append(image)


# ============================================================
# Assemble A / B / C vertically
# ============================================================

canvas_height = sum(image.height for image in images) + GAP_PX * 2

canvas = Image.new(
    "RGB",
    (TARGET_WIDTH_PX, canvas_height),
    "white",
)

y = 0

for index, image in enumerate(images):
    canvas.paste(image, (0, y))
    y += image.height

    if index < len(images) - 1:
        y += GAP_PX


# ============================================================
# Save
# ============================================================

canvas.save(
    OUT_PNG,
    dpi=(DPI, DPI),
)

print()
print("============================================================")
print("Figure 1 composite saved")
print("============================================================")
print(f"Width: {FINAL_WIDTH_MM:.1f} mm")
print(f"DPI:   {DPI}")
print(f"PNG:   {OUT_PNG}")
