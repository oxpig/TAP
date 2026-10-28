```
#######################################################################################

                      __/\\\\\\\\\\\\\\___/\\\\\\\\____/\\\\\\\\\\____
                       _\///////\\/////__/\\\\\\\\\\\__\//////////\\___
                        _______\/\\______/\\/////////\\_\/\\_____\/\\___
                         _______\/\\_____\/\\_______\/\\_\/\\\\\\\\\/____
                          _______\/\\_____\/\\\\\\\\\\/\\_\/////////______
                           _______\/\\_____\/\\/////////\\_\/\\____________
                            _______\/\\_____\/\\_______\/\\_\/\\____________
                             _______\/\\_____\/\\_______\/\\_\/\\____________
                              _______\///_____\///_______\///_\///____________


                                     THE THERAPEUTIC ANTIBODY PROFILER

#######################################################################################
```
# About

This software was developed in the _Oxford Protein Informatics Group_ ([OPIG](http://opig.stats.ox.ac.uk/)), Department of Statistics, 
University of Oxford.

**Authors**

* Matthew I. J. Raybould (Oxford), 
* Claire Marks (Oxford), Konrad Krawczyk (Oxford), 
* Bruck Taddese (AstraZeneca), 
* Jaroslaw Nowak (Oxford), 
* Alan P. Lewis (GSK), 
* Alexander Bujotzek (Roche), 
* Jiye Shi (UCB),
* Charlotte M. Deane (Oxford)

If you are using this resource for a publication, please cite the following paper:

[Raybould, M.I.J., Marks, C., Krawczyk, K., Taddese, B., Nowak, J., Lewis, A.P., Bujotzek, A., Shi, 
J. & Deane, C.M. (2019) Five Computational Developability Guidelines for Therapeutic Antibody 
Profiling Proceedings of the National Academy of Sciences USA, 116(10):4025-4030](https://www.pnas.org/doi/10.1073/pnas.1810576116)

# Installation

```bash
conda env create -f environment.yml
conda activate tap
pip install --no-deps .
```

**Requirements**

- [ANARCI](https://github.com/oxpig/ANARCI)
- [antibody-utils](https://github.com/oxpig/antibody-utils)
- [PEARS](https://github.com/oxpig/PEARS)
- [ABlooper](https://github.com/oxpig/ABlooper)
- [ABodyBuilder2](https://github.com/oxpig/ImmuneBuilder)

# Usage

* For a single sequence

`TAP -s QVKLQESGAELARPGASVKLSCKASGYTFTNYWMQWVKQRPGQGLDWIGAIYPGDGNTRYTHKFKGKATLTADKSSSTAYMQLSSLASEDSGVYYCARGEGNYAWFAYWGQGTTVTVSS/DIELTQSPASLSASVGETVTITCQASENIYSYLAWHQQKQGKSPQLLVYNAKTLAGGVSSRFSGSGSGTHFSLKIKSLQPEDFGIYYCQHHYGILPTFGGGTKLEIK`

Input sequences must be in the format `[heavy chain]/[light chain]`.

* For multiple sequences in a FASTA file

`TAP -f seqs.fasta`

* For a folder with already available PDB models

`TAP -m folder_with_pdb`

For more options and information, run `TAP --help`.


