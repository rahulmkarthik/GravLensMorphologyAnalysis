# GravLens Analysis - Setup Guide

## Environment Setup

This project uses a virtual environment to manage dependencies. Follow these steps to set up your development environment:

### Option 1: Using Conda (Recommended)

```bash
# Create the environment from environment.yml
cd "c:\Users\rahul\OneDrive\Documents\GitHub\Simulating_and_Predicting_Nancy_G_Roman_Telescope_Data"
conda env create -f environment.yml

# Activate the environment
conda activate gravlens

# Install the package in editable mode
pip install -e .
```

### Option 2: Using venv and pip

```bash
# Navigate to the project directory
cd "c:\Users\rahul\OneDrive\Documents\GitHub\Simulating_and_Predicting_Nancy_G_Roman_Telescope_Data"

# Create a virtual environment
python -m venv venv

# Activate the virtual environment
# On Windows:
.\venv\Scripts\activate
# On Linux/Mac:
# source venv/bin/activate

# Install dependencies
pip install -r requirements.txt

# Install the package in editable mode
pip install -e .
```

## Package Installation

After setting up your environment, the `gravlens_analysis` package will be installed in editable mode. This means you can import it from anywhere:

```python
import grav lens_analysis
from gravlens_analysis.catalog import read_cosmos_farmer, create_filter_dictionary
from gravlens_analysis.morphology import calculate_morph_params_from_h5
```

## Verifying Installation

Test that everything is working:

```python
# In a Python interpreter or notebook
import gravlens_analysis
print(gravlens_analysis.__version__)  # Should print: 0.1.0

# Test a function
from gravlens_analysis.catalog import create_filter_dictionary
filt_dict = create_filter_dictionary()
print(f"Loaded {len(filt_dict)} filters")
```

## Next Steps

1. **Run the notebooks in order** - See `docs/workflow.md` (to be created) for execution order
2. **Check data directories** - Ensure COSMOS data files are in the expected locations
3. **Review documentation** - See `README.md` for project overview

## Troubleshooting

### ImportError: No module named 'gravlens_analysis'

Make sure you've installed the package in editable mode:
```bash
pip install -e .
```

### Missing Dependencies

If you're missing specific packages:
```bash
# Update from requirements.txt
pip install -r requirements.txt

# Or install specific package
pip install <package-name>
```

### Paltas or Colossus Installation Issues

These packages may need to be installed from source. Refer to their respective documentation:
- Paltas: https://github.com/swagnercarena/paltas
- Colossus: https://bitbucket.org/bdiemer/colossus/

## Development

When developing, make sure to:
1. Work in the activated virtual environment
2. Keep `requirements.txt` updated if adding new dependencies
3. Run code from notebooks that use the modular package functions
