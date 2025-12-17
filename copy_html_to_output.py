"""
Post-render script to copy HTML output to the dated output folder.

This script reads the output directory from the marker file created during rendering
and copies the HTML file there.
"""
from pathlib import Path
import shutil

# Find the most recent output directory
results_dir = Path("results")
marker_files = list(results_dir.glob("*/.html_destination.txt"))

if not marker_files:
    print("No output directory marker file found. HTML not copied.")
    exit(0)

# Get the most recent marker file
marker_file = max(marker_files, key=lambda p: p.stat().st_mtime)
output_dir = marker_file.parent

# Read the marker to confirm
with open(marker_file, 'r') as f:
    content = f.read()
    print(f"Found output directory: {output_dir}")

# Copy the HTML file
html_file = Path("lbp_valuation_population.html")
if html_file.exists():
    dest = output_dir / html_file.name
    shutil.copy2(html_file, dest)
    print(f"\nHTML file copied to: {dest.absolute()}")
else:
    print(f"\nWarning: {html_file} not found. Cannot copy.")

print(f"\nAll outputs are in: {output_dir.absolute()}")
