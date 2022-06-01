```
####################################################################################################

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

####################################################################################################
```
# About

This software was developed in the Oxford Protein Informatics Group, Department of Statistics, 
University of Oxford

_Authors_

* Matthew I. J. Raybould (Oxford), 
* Claire Marks (Oxford), Konrad Krawczyk (Oxford), 
* Bruck Taddese (AstraZeneca), 
* Jaroslaw Nowak (Oxford), 
* Alan P. Lewis (GSK), 
* Alexander Bujotzek (Roche), 
* Jiye Shi (UCB),
* Charlotte M. Deane (Oxford)

If you are using this resource for a publication, please cite the following paper:

```
Raybould, M.I.J., Marks, C., Krawczyk, K., Taddese, B., Nowak, J., Lewis, A.P., Bujotzek, A., Shi, 
J. & Deane, C.M. (2019) Five Computational Developability Guidelines for Therapeutic Antibody 
Profiling Proceedings of the National Academy of Sciences USA, 116(10):4025-4030
```
####################################################################################################

# Installation

`python setup.py install --user`

or

`python setup.py install --home='$HOME_DIR'`

####################################################################################################

# Usage

Input sequences must be in the format `[heavy chain]/[light chain]`.

For a single sequence:

`TAP -s QVKLQESGAELARPGASVKLSCKASGYTFTNYWMQWVKQRPGQGLDWIGAIYPGDGNTRYTHKFKGKATLTADKSSSTAYMQLSSLASEDSGVYYCARGEGNYAWFAYWGQGTTVTVSS/DIELTQSPASLSASVGETVTITCQASENIYSYLAWHQQKQGKSPQLLVYNAKTLAGGVSSRFSGSGSGTHFSLKIKSLQPEDFGIYYCQHHYGILPTFGGGTKLEIK`

For multiple sequences in a FASTA file:

`TAP -f seqs.fasta`

For a folder with already available PDB models:

`TAP -m folder_with_pdb`

For more options and information, run 'TAP --help'.

####################################################################################################


