#code written by Richard Nally during the preparation of arXiv:2511.10601
#with F. Abbasi and W. Taylor. Portions of this code effecting its efficiency
#but not its internal logic were modified by ChatGPT.

import numpy as np
from flint import fmpz_mat
from cytools import *



def normalize(lst):
    """Return the lex smallest rotation of the list."""
    if len(lst)==0:
        return []
    return min(lst[i:] + lst[:i] for i in range(len(lst)))

def getMatrix(sub):
    verts = sub.vertices()
    verts = fmpz_mat(verts.T.tolist())
    transformed, mat = verts.hnf(transform=True)
    return np.array(mat.tolist(),dtype=int)
    return mat

def sortByAngles(ppts,return_angles = False):
    formatted = []
    for ppt in ppts:
        if not (0 in ppt):
            theta = np.arctan(abs(ppt[1]/ppt[0]))
            if ppt[0]>0 and ppt[1]>0:
                formatted.append([ppt,theta])
            elif ppt[0]<0 and ppt[1]>0:
                formatted.append([ppt,np.pi - theta])
            elif ppt[0]<0 and ppt[1]<0:
                formatted.append([ppt,theta+np.pi])
                #formatted.append([ppt,3*np.pi/2-theta])
            elif ppt[0]>0 and ppt[1]<0:
                formatted.append([ppt,2*np.pi-theta])
        else:
            if ppt == [0,1]:
                formatted.append([ppt,np.pi/2])
            elif ppt == [0,-1]:
                formatted.append([ppt,3*np.pi/2])
            elif ppt == [1,0]:
                formatted.append([ppt,0])
            elif ppt == [-1,0]:
                formatted.append([ppt,np.pi])
            elif ppt == [0,0]:
                continue
            else:
                print("whoops",ppt)
    #print(formatted)
    formatted = sorted(formatted, key = lambda x:x[-1])
    if return_angles:
        return formatted
    else: return  [f[0] for f in formatted]

def getDeterminants(ppts):
    ppts = np.array(ppts).tolist()
    ppts = sortByAngles(ppts)
    #print(ppts)
    added = np.array([ppts[-1]] + ppts + [ppts[0]])
    determinants = []
    for _ in range(1,len(ppts)+1):
        determinants.append(np.rint(np.linalg.det(added[_:_+2])).astype(int))
    return determinants

def getIntersectionForm(ppts,return_points = False,sort = True):
    ppts = np.array(ppts).tolist()
    if sort: ppts = sortByAngles(ppts)
    #print(ppts)
    added = np.array([ppts[-1]] + ppts + [ppts[0]])
    intersection = []
    #determinants = []
    for _ in range(1,len(ppts)+1):
    #    determinants.append(np.linalg.det(added[_:_+2]))
        s = (added[_-1]+added[_+1]).tolist()
        winner = 0
        for dot in range(-14,14):
            if np.rint((dot*added[_])).astype(int).tolist()==s:
                winner = dot
                #intersection.append([added[_],dot])
                #print([added[_].tolist(),dot])
                break
        intersection.append([added[_],winner])
    if return_points:
        return intersection#, determinants
    else:
        return [i[1] for i in intersection]
    
def which_fiber(sub):


    if sub.dim()==2 and sub.ambient_dim()==2:
        if not sub.is_reflexive():
            raise ValueError("Input polytope is a 2d, non-reflexive polytope!")
        else:
            npts = len(sub.points())
            nverts = len(sub.vertices())
            
            npts_d = 0
            nverts_d = 0
            
            if [npts,nverts] in [[5,4],[9,4]]:
            
                if npts==5:
                    if all([((-1*pt).tolist() in sub.points().tolist()) for pt in sub.vertices()]):
                        return 2
                    else:
                        return 3
                    
                if npts==9:
                    if all([((-1*pt).tolist() in sub.points().tolist()) for pt in sub.vertices()]):
                        return 15
                    else:
                        return 14
                
            
            else:
                if nverts==3:
                    if npts==4:
                        return 1
                    if npts==5:
                        return 4
                    if npts==7:
                        return 10
                    if npts==9:
                        return 13
                    if npts==10:
                        return 16
                    
                if nverts==4:
                    if npts==6:
                        return 6
                    if npts==7:
                        return 8
                    if npts==8:
                        return 11
                    if npts==4:
                        return -1000
                    if npts==9:
                        return -1000
                
                if nverts==5:
                    if npts==6:
                        return 5
                    if npts==7:
                        return 9
                    if npts==8:
                        return 12
                
                if nverts==6:
                    return 7
    elif sub.dim()==2 and sub.ambient_dim()==4:
        mat = getMatrix(sub)
        return which_fiber(Polytope([(mat@vert)[:2] for vert in sub.vertices()]))
    else: raise ValueError("Only two-dimensional reflexive subpolytopes and their embeddings into four dimensions are accepted!")

def are_cyclic(list1, list2):
    if len(list1) != len(list2):
        return False
    if not list1:  # both are empty
        return True
    doubled = list1 * 2
    for i in range(len(list1)):
        if doubled[i:i+len(list2)] == list2:
            return True
    return False

def rotation_offset(l1, l2):
    """If l2 is a cyclic permutation of l1, return the shift amount. Else, return None."""
    if len(l1) != len(l2):
        return None
    n = len(l1)
    for k in range(n):
        if l1[k:] + l1[:k] == l2:
            return k
    return None

def apply_rotation(lst, i):
    """Rotate lst by i (i.e., move the first i elements to the end)."""
    if i is None:
        return lst
    return lst[i:] + lst[:i]
