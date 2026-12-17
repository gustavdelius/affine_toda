"""Corrigan, Dorey & Sasaki hep-th/9304065, first display on p. 9.
Each (k,l) encodes [k H/6 + l]_0. Repetitions are multiplicities.
"""
def row(k,*ls):
    return [(k,l) for l in ls]

spec = {
    11: row(0,1)+row(2,1),
    12: row(1,2)+row(3,2),
    13: row(0,2)+row(2,0,2),
    14: row(0,3)+row(2,-1,1,3),
    22: row(0,1)+row(2,-3,1,3),
    23: row(1,1,3)+row(3,1,3),
    24: row(1,0,2,4)+row(3,0,2,4),
    33: row(0,1,3)+row(2,-1,1,1,3),
    34: row(0,2,4)+row(2,-2,0,0,2,2,4),
    44: row(0,1,3,5)+row(2,-3,-1,-1,1,1,1,3,3,5),
}
def entry(i,j):
    return spec[10*min(i,j)+max(i,j)]
