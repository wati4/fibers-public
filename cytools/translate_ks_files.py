#code written by Richard Nally during the preparation of arXiv:2511.10601
#with F. Abbasi and W. Taylor.

from cytools.utils import read_polytopes
import sys,os

tag = sys.argv[1]
input_dir = sys.argv[2]
output_dir = sys.argv[3]

input_file = input_dir+tag+".txt"
output_file = output_dir+tag+"-verts.dat"

if not os.path.exists(input_file):
    raise Exception(f"specified input file, {input_file}, does not exist!")

if not os.path.exists(output_dir):
    raise Exception(f"specified output directory, {output_file}, does not exist!")

polys = read_polytopes("./v05-1.txt",as_list=True,dualize=True)
print(f"Read in {len(polys)} polytopes from KS file {input_file}.")
with open(output_file,"w") as f:
    for pp in polys:
        f.write(f"{pp.vertices().tolist()} \n")

print(f"Finished processing {tag}. Output file {output_file}, with the N-lattice vertices of {len(polys)} polytopes, was created.")