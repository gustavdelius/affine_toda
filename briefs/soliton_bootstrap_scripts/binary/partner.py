"""Check the crossed partner of the example in section 1."""
from stress import measure, extreme
from binary import exceptional
from rotate import bare
X,Y = ((6,0),(3,7)),((3,3),(3,7))
A,B = ((3,0),(3,4)),((6,9),(3,16))
R = exceptional("F")
if __name__=="__main__":
    C = measure("F",A,B)
    n,Z = extreme(C)
    assert n==1 and set(Z)=={((3,0),(6,5),(1,6),(5,6),(3,16)),((1,2),(5,2))}
    assert bare(R,X,Y)-1==bare(R,A,B)-n==2
    print('PASS projected loss two on both sides')
