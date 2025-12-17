#!/bin/bash

# Render the LBP valuation population analysis with automatic output organization
# This script:
# 1. Renders the Quarto document
# 2. Copies the HTML output to the dated results folder

echo "=========================================="
echo "Rendering LBP Valuation Population Analysis"
echo "=========================================="
echo ""

# Render the document
quarto render lbp_valuation_population.qmd

# Check if rendering was successful
if [ $? -ne 0 ]; then
    echo ""
    echo "ERROR: Rendering failed"
    exit 1
fi

# Copy the HTML to the output directory
echo ""
echo "Copying HTML to output directory..."
python copy_html_to_output.py

echo ""
echo "=========================================="
echo "DONE"
echo "=========================================="
