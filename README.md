# NERSC-HYCOM-CICE

NERSC-HYCOM-CICE is a coupled ocean–sea ice model developed at the
[Nansen Environmental and Remote Sensing Center (NERSC)](https://www.nersc.no). It couples
the [HYCOM](https://www.hycom.org) ocean model with the [CICE](https://github.com/CICE-Consortium/CICE)
sea ice model via the [Earth System Modeling Framework (ESMF)](https://github.com/esmf-org/esmf),
and can optionally include biogeochemistry through FABM/ECOSMO.

## Documentation

📖 **Full documentation: <https://nersc-hycom-cice.readthedocs.io>**

The documentation covers:

- [Overview](https://nersc-hycom-cice.readthedocs.io/en/latest/overview.html): model components and directory layout
- [Installation](https://nersc-hycom-cice.readthedocs.io/en/latest/installation.html): cloning, Python environment and HPC setup
- [Experiment setup](https://nersc-hycom-cice.readthedocs.io/en/latest/experiment-setup.html)
- [Compilation](https://nersc-hycom-cice.readthedocs.io/en/latest/compilation.html)
- [Forcing files](https://nersc-hycom-cice.readthedocs.io/en/latest/forcing.html)
- [Running the model](https://nersc-hycom-cice.readthedocs.io/en/latest/running.html)
- Post-processing with [MSCPROGS](https://nersc-hycom-cice.readthedocs.io/en/latest/mscprogs.html) and [xhycom](https://nersc-hycom-cice.readthedocs.io/en/latest/xhycom.html)

## Quick start

```bash
git clone https://github.com/nansencenter/NERSC-HYCOM-CICE
```

Then follow the [installation guide](https://nersc-hycom-cice.readthedocs.io/en/latest/installation.html).

## Repository layout

```
├── bin           # Scripts and Python tools for setup, compilation and running
├── cice          # CICE source code
├── docs          # Documentation source (built on Read the Docs)
├── environment   # HPC module environments and conda environment file
├── hycom         # HYCOM source code and utilities (RELO, hycom_ALL, MSCPROGS)
├── input         # Shared input files
├── pythonlibs    # NERSC Python libraries for pre- and post-processing
├── tests         # Test suite
└── <REGION>      # Reference regions/experiments (e.g. TP0a1.00, TP2a0.10, TP5a0.06, NMOa0.08)
```

## Contributing

Contributions are welcome! Please open pull requests against the `develop` branch.
See the [contributor guide](https://nersc-hycom-cice.readthedocs.io/en/latest/contributing.html)
for how to build and preview the documentation.
