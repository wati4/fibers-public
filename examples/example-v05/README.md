In this example, we run through our entire workflow for the case of v05. You can download the KS data from https://hep.itp.tuwien.ac.at/~kreuzer/CY/.  The intermediate example files are in the /data subdirectory.  To reproduce these results you may find it helpful to work in a directory such as "~/test/f/", in which case all the data file names and directories should be relative to this working directory.  (See example-shell-log.txt for an explicit example).  [Note that for simplicity in individual steps we assume in some descriptions that the input file is moved to the directory containing the relevant program, but in all cases the data file can be given as an explicit argument] <br>


1. Start with dividing your input files into smaller files of at most 1M polytopes. <br>
     Run: ``python break_input_files.py v05 1000000 ./`` <br>
     
2. Now, use palp to convert the files into the required format. <br>
     Run: ``poly.x -v -d -g v05-1.txt palp_processed_v05-1.txt`` <br>
     
3. (a) We will need the julia JSON3 package to run step (5). You can install it by using the following command in the julia REPL: <br>
     ``using Pkg`` <br>
     ``Pkg.add("JSON3")`` <br>
     (b) We can now run fibers on the input file. Make sure you have ``toric_bases.txt``  and ``h11_bases.dat`` in the same directory as the fibers code. Navigate to the directory containing all these files and run ``julia fibers.jl "palp_processed_v05-1.txt" "v05-1-f.txt".`` This code identifies all fibrations in the polytopes in palp_processed_v05-1.txt, and outputs them to a file called v05-1-f.txt. <br>
     (c) If you want to run ``transformed_poly.jl`` or ``basis_change_matrix.jl`` instead (code is in the analysis/ directory), similarly ensure that the script code is in the same directory as the input file as well as  ``toric_bases.txt``  and ``h11_bases.dat``. Then, run ``julia transformed_poly.jl "palp_processed_v05-1.txt" "v05-1-tp-out.txt"`` or ``julia basis_change_matrix.jl "palp_processed_v05-1.txt" "v05-1-basis-out.txt"``, which will produce the respective output files. ``"v05-1-tp-out.txt"`` contains the polytopes in the basis where the first two coordinates correspond to the fiber and the latter two correspond to the base. On the other hand, ``"v05-1-basis-out.txt"`` contains the basis change matrix that transform from the KS basis to this basis. <br>
     
4. We now check the fibrations identified in the previous step for equivalence under polytope automorphism. 
    This check is performed in CYTools, using the file ``redundancy_test.py``. 
    To perform this step, first navigate to the /cytools/ directory, and then activate the cytools conda environment: ``conda activate cytools``. 
    Then run the python script using the command ``python3 redundancy_test.py v05-1``. 
    This will create the file v05-1-r.dat, which contains information about the redundancy of fibrations. <br>
    
5. Finally, we combine the information about the redundancy of fibrations with the information computed in step 3 (a).  Navigate to the directory containing add_automorphisms.jl.  If you have ``v05-1.txt``, ``v05-1-f.txt`` and ``v05-1-r.dat`` in the same directory as ``add_automorphisms.jl``, you can just run ``julia add_automorphisms.jl v05-1-f.txt v05-1-r.dat v05-1-aut.txt v05-1.txt``. This creates the file ``v05-1-aut.txt`` which is the final output file containing information about autormorphism-inequivalent fibrations. 
