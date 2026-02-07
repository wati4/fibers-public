# Fibers/cytools

This directory contains software written for the paper "Classifying Fibers and Bases in Toric Hypersurface Calabi-Yau Threefolds", arXiv/2511.10601, by Abbasi, Nally and Taylor. All code in this directory uses the CYTools library, available at cy.tools.

----------------------------------------------------

Overview of files:

cytools_fibration_utils.py: Utilities used for analyzing fibrations in CYTools.


redundancy_test.py: A key part of our analysis is checking which fibrations of a given polytope are equivalent under polytope automorphism. This python script performs this check for all polytopes in a given vxx-yy file, as described in S3.4 of arXiv/2511.10601.

Usage: $ python3  redundancy_test.py <input-file-label> <directory with polytopes> <directory with output of fibers/fibers.jl> <directory with toric_bases.txt> <output directory>

(after activating cytools)


To run this file, first activate the cytools conda environment with the command ``conda activate cytools``. The file can then be run in one of two ways: first, the analysis can then be run with the line ``python3 redundancy_test.py vxx-yy``, where vxx-yy should be replaced with your desired filename. For instance, in ../examples/v05-example/, we would use ``python3 redundancy_test.py v05-1``. More generally, one can specify the directory in which various input and output files can be found by running the command ``python3 redundancy_test.py vxx-yy path_to_polytopes path_to_data path_to_toric_input path_to_output``, where the arguments are as follows:

``vxx-yy`` is the tag of the Kreuzer-Skarke file being analyzed, as specified in the paper.

``path_to_polytopes`` is the path to a folder containing either the KS file vxx-yy.txt or the vertices of the polytopes encoded in such a file (see below).

``path_to_data`` is the path to a folder containing the intermediate file ``vxx-yy-f.txt`` produced by ``fibers/fibers.jl``.

``path_to_toric_input`` is the path to a folder containing the files ``toric_bases.txt`` and ``h11_bases.txt``; in this repo these are stored in ``../fibers/``.

``output_directory`` is the path to which the output file, called ``vxx-yy-r.dat``, will be written.


In the absence of completely specified inputs, ``path_to_polytopes``, ``path_to_data``, and ``output_directory`` will all default to ``../examples/example-v05/data/``, and conversely ``path_to_toric_input`` will default to ``../fibers/``.  and Thus, the shorter line above can equivalently be obtained with the line `` python3 redundancy_test.py v05-1 ../examples/example-v05/data/ ../examples/example-v05/data/ ../fibers/ ../examples/example-v05/data/``. 


The output from this code goes to a file ``vxx-yy-r.dat`` in the specified output directory. The output file contains only those polytopes in the input file which enjoy a nontrivial automorphism, and lists all such polytopes and their automorphism equivalence classes of subpolytopes in the format:


[[v, n], [[[structure 1 base ID, structure 1 base singular?, structure 1 fiber ID], total number of fibers in this structure, [[vertices of one representative in automorphism class 1], [vertices of second automorphism class]]], ...].


translate_ks_files.py: A utility for passing between polytopes saved in the KS format and a format more convenient for use in CYTools. Given a KS file, this utility computes the N-lattice vertices of all polytopes in the input file, and writes them to a .dat file. While this is not strictly speaking necessary, as CYTools has a utility function to read in the KS file directly, it is useful to work with the converted file if one intends to load the same polytopes into CYTools frequently. To run this file, first activate the cytools conda environment with the command ``conda activate cytools``. The file can then be run  with the line ``python3 translate_ks_files.py vxx-yy input-directory output-directory``, where the arguments are as follows:

``vxx-yy`` is the tag of the Kreuzer-Skarke file being analyzed, as specified in the paper.

``input directory`` is the path to a folder containing the KS file ``vxx-yy.txt``.

``output_directory`` is the path to which the output file, called ``vxx-yy-verts.dat``, will be written.


For instance, this script was used to create ``../examples/example-v05/data/v05-1-verts.dat`` from ``../examples/example-v05/data/v05-1.txt``, with the command ``python3 translate_ks_files.py v05-1 ../examples/example-v05/data/ ../examples/example-v05/data/`` .

The output file is a list of lists, where the i-th entry in the outermost list contains the N-lattice vertices of the i-th polytope specified in the KS file.
