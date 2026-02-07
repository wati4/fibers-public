#code written by Richard Nally during the preparation of arXiv:2511.10601
#with F. Abbasi and W. Taylor. Portions of this code effecting its efficiency
#but not its internal logic were modified by ChatGPT.

from cytools import *
import numpy as np
from cytools_fibration_utils import *
from math import gcd

from tqdm.auto import tqdm

import sys
import os


fname = sys.argv[1]

if len(sys.argv)==2:
    path_to_polys = "../examples/example-v05/data/"
    path_to_data = "../examples/example-v05/data/"
    path_to_toric_input = "../fibers/"
    path_to_output = "../examples/example-v05/data/"

elif len(sys.argv)== 6:
    path_to_polys = sys.argv[2]
    path_to_data = sys.argv[3]
    path_to_toric_input = sys.argv[4]
    path_to_output = sys.argv[5]

else: raise Exception("Please provide five inputs: a file name, the path to polytope data, the path to processed data, the path to toric reference data, and an output directory! See ./README.md for more details.")




if os.path.exists(path_to_polys+fname+"-verts.dat"):
    print("reading polys from vertices")
    with open(path_to_polys+fname+"-verts.dat","r") as f:
        polys = [Polytope(list(eval(l))) for l in f.readlines()]

elif os.path.exists(path_to_polys+fname+".txt"):
    print("reading polys from KS")
    polys = read_polytopes(path_to_polys+fname+".txt",as_list=True,dualize=True)

else:
    raise Exception("Please provide polytopes either as a list of vertices or as a KS file!")



if os.path.exists(path_to_data + fname + "-f.txt"):
    with open(path_to_data + fname + "-f.txt","r") as f:
        data = [list(eval(l)) for l in f.readlines()]
    print("intermediate data loaded")

else:
    raise Exception("Intermediate data file " + path_to_data + fname + "-f.txt is missing!")


if os.path.exists(path_to_toric_input + "toric_bases.txt"):
    with open(path_to_toric_input + "toric_bases.txt","r") as f:
        torics = [list(eval(l.replace("{","[").replace("}","]"))) for l in f.readlines()]
    torics = [(-1*np.array(t)).tolist() for t in torics]
else:
    raise Exception("Toric bases file " + path_to_toric_input + "toric_bases.txt is missing!")

if os.path.exists(path_to_toric_input + "h11_bases.dat"):
    with open(path_to_toric_input + "h11_bases.dat","r") as f:
        h11s = [int(eval(l)) for l in f.readlines()]
else:
    raise Exception("H11 of each base file " + path_to_toric_input + "h11_bases.txt is missing!")

def normalize(lst):
    """Return the lex smallest rotation of the list."""
    return min(lst[i:] + lst[:i] for i in range(len(lst)))

normalized_torics = set(tuple(normalize(lst)) for lst in torics)
normalized_index_map = {
        tuple(normalize(lst)): idx+1
        for idx, lst in enumerate(torics)
    }

print("toric base information loaded")


res = []

print("all prep done!")

res = []
for _,d in tqdm(enumerate(data), total=len(data)):
    keep = False
    for dd in d[-1]:
        for ddd in dd[-1]:
            if ddd[-1]>1:
                keep=True
    if not keep:
        continue
    backup = polys[_]
    verts = backup.vertices().tolist()
    ref = d[0]
    auts = backup.automorphisms(action="left")
    subs = backup.find_2d_reflexive_subpolytopes()
    if not (len(subs)==d[2]):
                print("wrong subs", ref, len(subs), d[2])
                with open("badSubs.dat","a") as f:
                    f.write(f"{[ref,len(subs),d[2]]} \n")
    base_classes = []
    for ssub in subs:
                    mat = getMatrix(ssub)
                    p = Polytope([mat@vert for vert in backup.vertices()])
                    bases = []
                    bdy_not_int_to_facets = p.boundary_points_not_interior_to_facets().tolist()
                    for ppt in bdy_not_int_to_facets:
                            if not ppt[-2:] in bases and gcd(*ppt[-2:])==1:
                            #if not ppt[-2:] in bases2:
                                bases.append(ppt[-2:])
                    bases = sortByAngles(bases)
                    dets = getDeterminants(bases)
                    goodDets = np.allclose(np.abs(dets),1)
                    if goodDets:
                        base_pts = bases.copy()
                    base = Polytope(bases)
                    base_pts = base.points()
                    prims = sortByAngles([pt.tolist() for pt in base_pts if gcd(*pt)==1])
                    normalized_list1 = tuple(normalize(getIntersectionForm(prims)))
                    index = -1000
                    if normalized_list1 in normalized_index_map:
                            index = normalized_index_map[normalized_list1]
                                #print(index)
                    elif tuple(normalize(list(reversed(normalized_list1)))) in normalized_index_map:
                            index = normalized_index_map[tuple(normalize(list(reversed(normalized_list1))))]
                                #print(index)
                    if (index<0):
                                print("intersection error!", _, ssub.vertices().tolist(),goodDets,index,normalized_list1)
                    tag = [index,goodDets,which_fiber(ssub)]
                    seen = False
                    for c in base_classes:
                        if c[0]==tag:
                            seen=True
                            c[1].append(ssub.vertices().tolist())
                    if not seen:
                        base_classes.append([tag,[ssub.vertices().tolist()]])
    if not any([len(b[1])>1 for b in base_classes]):
                print("redundancy",ref)
                print(fname,fname_current)
                print(verts)
                print(d)
                print(base_classes)
    irred = []
    for c in base_classes:
                tag = c[0]
                redundant = c[1]
                seen = set()
                for verts in redundant:
                    found_equiv = False

                    # verts_as_array: shape (n, d)
                    verts_arr = np.array(verts)

                    for aut in auts:
                        # Apply automorphism
                        transformed = verts_arr @ aut.T  # careful about @ direction
                        # Canonical form: sorted tuple of tuples
                        canonical = tuple(sorted(map(tuple, transformed)))
                        if canonical in seen:
                            found_equiv = True
                            break

                    if not found_equiv:
                        canonical = tuple(sorted(map(tuple, verts_arr.tolist())))
                        seen.add(canonical)
                irred.append([tag,len(redundant),list(seen)])
            #print([d,irred])
    res.append([ref,irred])

with open(path_to_output + fname + "-r.dat","w") as f:
    for r in res:
        f.write(f"{r} \n")

print("done!")