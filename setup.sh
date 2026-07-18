#!/bin/bash
# Ebolathon: Compute to Cure - Setup
# Run this before the hackathon starts

# 1. Create a fresh Python environment
python -m venv ebolathon
source ebolathon/Scripts/activate   # Windows: ebolathon\Scripts\activate

# 2. Install Rowan Python API + dependencies
pip install rowan-python rdkit-pypi pandas matplotlib python-dotenv

# 3. Set your Rowan API key (get one at labs.rowansci.com/account/api-keys)
# Option A: environment variable (recommended)
# export ROWAN_API_KEY=rowan-sk-YOUR_KEY_HERE

# Option B: set in script (less secure, but fine for a hackathon)
echo "Done. Now set your ROWAN_API_KEY and run the pipeline."
