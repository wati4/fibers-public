# Fibers

This repository contains software and example data files for the paper "Classifying Fibers and Bases in Toric Hypersurface Calabi-Yau Threefolds", arXiv/2511.10601, by Abbasi, Nally and Taylor

----------------------------------------------------

Directory structure:

/fibers: contains main (julia) analysis code to process KS data and compute fibers and bases for each polytope in the database

/analysis: contains various auxiliary code in python and julia that analyzes and reorganizes the fiber/base data

/cytools: contains complementary code in CYTools that does both fiber/base computation and subsequent analysis

/examples: an example of the workflow and intermediate results for the complete set of polytopes with 5 vertices (KS v05.txt)

Compressed data files with all fiber/base data from all polytopes organized in several different formats will be made available in a separate zenodo archive (size ~8 GB in each of 3 different formats)

Detailed readme files can be found in each subdirectory.

-----------------------------------------------------

Overview of workflow:

1) Computing fiber/base pairs for all fibrations from polytope data in KS format (more details in /fibers/readme.md):

   a) use palp to reformat input files, if necessary

   b) use fibers/fibers.jl to compute fiber/base pairs

2) Computing automorphisms and check for automorphism equivalence of fibrations: Use code in /cytools (more details in /cytools/readme.md)

3) Synthesizing data into final files: Use code in /fibers (more details in /fibers/readme.md)

4) Sorting into bases, Hodge numbers, analyzing data: use code in /analysis (more details in /analysis/readme.md)



