"""Morphology-weighted COSMOS galaxy samples for strong-lensing simulations.

Modules, in pipeline order:

``paths``         where data lives (override with the ``GRAVLENS_DATA`` variable)
``cosmos2020``    COSMOS2020 photometry: flags, extinction and zero-point corrections
``catalog``       COSMOS F814W<23.5 stamps x Cassata morphology, physical quantities
``selection``     quality cuts and the training/validation split
``weighting``     per-parameter weights that undo the selection bias
``training_set``  aligned HDF5 training files (images + labels + weights)
``morphology``    C, Gini, M20, asymmetry and clumpiness measured from stamps
``matching``      pair simulated galaxies with real ones by luminosity and size
``plotting``      figures shared by the notebooks
``pipeline``      command line entry point (``gravlens --help``)
"""

__version__ = "0.2.0"
