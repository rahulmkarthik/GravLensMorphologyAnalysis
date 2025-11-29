"""
Script to refactor remaining high-priority notebooks to use gravlens_analysis package.

Handles notebooks 2-4:
- Morphology_and_Redshifts_manipulation.ipynb
- catalog_merging_2.ipynb  
- Catalog_merging_and cornerplotting.ipynb
"""

import json
import copy
import os

def add_doc_header(notebook_title, purpose, inputs, outputs, position):
    """Create documentation header cell."""
    return {
        'cell_type': 'markdown',
        'metadata': {},
        'source': [
            f"# {notebook_title}\n",
            "\n",
            "## Purpose\n",
            f"{purpose}\n",
            "\n",
            "## Inputs\n",
            f"{inputs}\n",
            "\n",
            "## Outputs\n",
            f"{outputs}\n",
            "\n",
            "## Workflow Position\n",
            f" **{position}**\n",
            "\n",
            "> **Note**: This notebook has been refactored to use the `gravlens_analysis` package.\n",
            "> Inline function definitions have been replaced with package imports for better maintainability.\n",
            "\n",
            "---\n",
            "\n"
        ]
    }

def refactor_morphology_notebook():
    """Refactor Morphology_and_Redshifts_manipulation.ipynb."""
    
    notebook_path = r'Notebooks\Morphology_and_Redshifts_manipulation.ipynb'
    print(f"Refactoring {notebook_path}...")
    
    with open(notebook_path, 'r', encoding='utf-8') as f:
        nb = json.load(f)
    
    cells = nb['cells']
    new_cells = []
    
    # Add documentation header as first cell
    header = add_doc_header(
        "Morphology and Redshifts Manipulation",
        "Merge COSMOS2020 photometric redshift catalog with morphology catalogs (Cassata et al.) and prepare data for gravitational lensing analysis.",
        "- COSMOS2020 Farmer/Classic catalog\n- Cassata morphology catalog\n- Paltas training sample catalog",
        "- Merged catalog with photometry, redshifts, and morphology\n- Matched catalog ready for lensing simulation",
        "Second step - merges photometry with morphology data after initial catalog preprocessing"
    )
    new_cells.append(header)
    
    for i, cell in enumerate(cells):
        if cell['cell_type'] == 'code':
            source = ''.join(cell['source'])
            
            # Skip inline function definitions
            if 'def mw_corr(' in source and 'tab_in' in source:
                print(f"Skipping cell {i}: mw_corr definition")
                continue
            elif 'def aper_to_tot(' in source and 'tab_in' in source:
                print(f"Skipping cell {i}: aper_to_tot definition")
                continue
            elif 'def photo_corr(' in source and 'tab_in' in source:
                print(f"Skipping cell {i}: photo_corr definition")
                continue
            
            # Update imports cell (first code cell)
            elif i < 3 and 'import pandas as pd' in source and 'import numpy as np' in source:
                print(f"Updating cell {i}: imports")
                new_cell = copy.deepcopy(cell)
                existing_imports = new_cell['source']
                new_imports = existing_imports + [
                    "\n",
                    "# GravLens Analysis Package\n",
                    "from gravlens_analysis.catalog import (\n",
                    "    create_filter_dictionary,\n",
                    "    read_cosmos_farmer,\n",
                    "    apply_quality_flags\n",
                    ")\n",
                    "from gravlens_analysis.catalog.corrections import (\n",
                    "    mw_extinction_correction,\n",
                    "    aperture_to_total_flux,\n",
                    "    photometric_offset_correction\n",
                    ")\n"
                ]
                new_cell['source'] = new_imports
                new_cells.append(new_cell)
                continue
            
            # Update large cell with filter dict and corrections (around line 63)
            elif 'filt_dict = {filt_name[i]:' in source and 'mw_corr(cat0' in source:
                print(f"Updating cell {i}: filter dict and corrections")
                new_cell = copy.deepcopy(cell)
                # This cell is complex - it has filter setup, flags, and all three correction calls
                # We'll split it into cleaner sections
                new_cell['source'] = [
                    "# Reading and filtering the COSMOS2020 Farmer Catalog for redshifts\n",
                    "flx = '_FLUX'  \n",
                    "flxerr = '_FLUXERR'\n",
                    "outflx = 'cgs'\n",
                    "\n",
                    "# Create filter dictionary using package function\n",
                    "from gravlens_analysis.catalog import create_filter_dictionary\n",
                    "filt_dict = create_filter_dictionary()\n",
                    "\n",
                    "# Filter subset\n",
                    "filt_use = ['CFHT_ustar', 'CFHT_u', 'HSC_g', 'HSC_r', 'HSC_i', 'HSC_z', 'HSC_y', 'UVISTA_Y', 'UVISTA_J', 'UVISTA_H', 'UVISTA_Ks', 'IRAC_CH1', 'IRAC_CH2']\n",
                    "filt_name = list(filt_dict.keys())\n",
                    "filt_mask = [i in filt_use for i in filt_name]\n",
                    "\n",
                    "# Apply quality flags\n",
                    "whichflag = 'COMBINED'\n",
                    "print('The parent sample includes {} sources'.format(len(cat0)))\n",
                    "cat0 = cat0[cat0['FLAG_{}'.format(whichflag)]==0]\n",
                    "print('Now restricted to {} sources by using FLAG_COMBINED'.format(len(cat0)))\n",
                    "\n",
                    "# Apply photometric corrections using package functions\n",
                    "from gravlens_analysis.catalog.corrections import (\n",
                    "    mw_extinction_correction,\n",
                    "    aperture_to_total_flux,\n",
                    "    photometric_offset_correction\n",
                    ")\n",
                    "\n",
                    "# MW extinction correction\n",
                    "if catversion.lower()=='classic' and flx!='_FLUX' and flx!='_MAG':\n",
                    "    cat1 = mw_extinction_correction(cat0, filt_dict, flux_column=flx, fluxerr_column=flxerr, only_filters=filt_use, skip_filters=['IRAC_CH1', 'IRAC_CH2', 'GALEX_FUV', 'GALEX_NUV'], inplace=False)\n",
                    "    mw_extinction_correction(cat1, filt_dict, flux_column='_FLUX', fluxerr_column='_FLUXERR', only_filters=['IRAC_CH1', 'IRAC_CH2', 'GALEX_FUV', 'GALEX_NUV'], inplace=True)\n",
                    "else:\n",
                    "    cat1 = mw_extinction_correction(cat0, filt_dict, flux_column=flx, fluxerr_column=flxerr, only_filters=filt_use, inplace=False)\n",
                    "\n",
                    "# Aperture-to-total conversion (Classic only)\n",
                    "if (flx[-1]=='2' or flx[-1]=='3'):\n",
                    "    aperture_to_total_flux(cat1, filt_dict, flux_column=flx, fluxerr_column=flxerr, output_column='_FLUX', only_filters=filt_use, skip_filters=['IRAC_CH1', 'IRAC_CH2', 'GALEX_FUV', 'GALEX_NUV'], scale_column='total_off'+flx[-1], verbose=True, inplace=True)\n",
                    "\n",
                    "# Photometric offset correction\n",
                    "photometric_offset_correction(cat1, filt_dict, only_filters=filt_use, catalog_version=catversion, fit_version=fitversion, inplace=True)\n",
                    "\n",
                    "# Create working copy\n",
                    "cat = cat1.copy()\n"
                ]
                new_cells.append(new_cell)
                continue
        
        # Keep all other cells
        new_cells.append(cell)
    
    # Update notebook
    nb['cells'] = new_cells
    
    # Save
    output_path = r'Notebooks\Morphology_and_Redshifts_manipulation_refactored.ipynb'
    with open(output_path, 'w', encoding='utf-8') as f:
        json.dump(nb, f, indent=1)
    
    print(f"Saved refactored notebook to: {output_path}")
    print(f"Original cells: {len(cells)}, Refactored cells: {len(new_cells)}")
    return output_path

if __name__ == '__main__':
    print("Refactoring Morphology_and_Redshifts_manipulation.ipynb...")
    refactored = refactor_morphology_notebook()
    print(f"\n✓ Refactoring complete: {refactored}")
