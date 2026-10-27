#!/usr/bin/env python

from setuptools import setup

setup(name = "theraprof",
      version = "1.0",
      description = "TAP: The Therapeutic Antibody Profiler.",
      author = "Matthew Raybould",
      author_email = "raybould@stats.ox.ac.uk",
      packages = [
          "theraprof",                                           # Entire module
          "theraprof.Amino_Acid_Profiler",                       # Analyses amino acid composition
          "theraprof.CDR_Profiler",                              # Analyses CDR properties
          "theraprof.Canonical_Form_Profiler",                   # Analyses canonical forms
          "theraprof.Hydrophobicity_and_Charge_Profiler",        # Calculates hydrophobicity and charge metrics
          "theraprof.Hydrophobicity_and_Charge_Profiler.Common", # PDB atom/residue classes etc.
          "theraprof.Plotters",                                  # For plotting graphs for the web front.
      ],
      package_dir = {
          "theraprof": "lib/python/theraprof",
          "theraprof.Amino_Acid_Profiler": "lib/python/theraprof/Amino_Acid_Profiler",
          "theraprof.CDR_Profiler": "lib/python/theraprof/CDR_Profiler",           
          "theraprof.Canonical_Form_Profiler": "lib/python/theraprof/Canonical_Form_Profiler",
          "theraprof.Hydrophobicity_and_Charge_Profiler": "lib/python/theraprof/Hydrophobicity_and_Charge_Profiler",
          "theraprof.Hydrophobicity_and_Charge_Profiler.Common": "lib/python/theraprof/Hydrophobicity_and_Charge_Profiler/Common",
          "theraprof.Plotters": "lib/python/theraprof/Plotters",
      },
      package_data = {
          "theraprof.Amino_Acid_Profiler": [ "dat/*" ],
          "theraprof.Canonical_Form_Profiler": [ "dat/*" ],
          "theraprof.Hydrophobicity_and_Charge_Profiler": [ "dat/*" ],
      },
      install_requires = [
          "numpy",
          "scipy",
          "pandas",
          "biopython",
          "anarci",
          "ImmuneBuilder",
          # ABDB lives in the private oxpig/SAbDab repository.  This direct
          # reference is due to be replaced by the SAbDab API.
          "ABDB @ git+https://github.com/oxpig/SAbDab",
      ],
      scripts = ["bin/TAP"], #, "bin/psa", "bin/psa_mac"],
      data_files = [ ('bin', ['bin/psa', 'bin/psa_mac']) ]
)
