This directory contains various auxiliary files that enable further analysis of polytope fibrations.  Examples of usage can be found in the examples directory.

-----------------------------------------------------------

Hodge.py: Organizes fiber/base/automorphism results into files by Hodge numbers

Usage: $ python Hodge.py <input_directory> <output_directory>

Takes as arguments input directory with files vxx-yy-aut.txt, output directory

Note: automatically combines results from all files with given naming format in the input directory

Polytopes are organized by Hodge number in directories/files /h11/h21/Hodge-h11-h21.txt; within each file, polytopes are ordered by xx (number of vertices), yy (file index)

(Sample output not included, complete results included in zenodo archive)

--------------------------------------------------------


bases.py: Organizes fiber/base/automorphism results into files by base numbers (indexed from 1--61539, as in arXiv:1204.0283

Usage: $ python bases.py <input_directory> <output_directory>

Takes as arguments input directory with files vxx-yy-aut.txt, output directory

Note: automatically combines results from all files with given naming format in the input directory

Polytopes are organized by base number in directories/files /base_ID/base_ID-nn.txt; within each file, polytopes are ordered by xx (number of vertices), yy (file index); for a given base_ID, index nn used to break up files into 1000000 polytope groups.

(Sample output not included, complete results included in zenodo archive)


------------------------------------------------------

transformed_poly.jl: like fibers.jl, takes a palp-processed set of polytope data, but for each fiber/base combination gives the transformed version of the polytope in a canonical basis where the first two coordinates correspond to the fiber and the latter two correspond to the base.

Usage: $ julia transformed_poly.py <input_file> <output_file>

-----------------------------------------------------

basis_change_matrix.jl: Related to transformed_poly, gives the linear transformation in each case that puts the polytope in canonical form.

Usage: $ julia basis_change_matrix.py <input_file> <output_file>

Both transformed_poly and basis_change_matrix depend upon the files toric_bases.txt and h11_bases.dat, which are included redundantly in this directory for convenience.
