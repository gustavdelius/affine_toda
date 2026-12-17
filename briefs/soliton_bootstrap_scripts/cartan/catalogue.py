"""Simple root lists in monomial convention. Indices start at 1, long nodes
first in F4 and short first in G2. Chevalley edge signs are absorbed."""
def den(name,i,j):
    i,j=sorted([i,j])
    g,n=name[0],int(name[1:])
    if g=='G':return {(1,1):[2,8,12],(1,2):[7,11],(2,2):[6,8,10,12]}[i,j]
    if g=='F':
        return {(1,1):[4,10,12,18],(1,2):[6,8,10,12,14,16],(1,3):[7,9,13,15],(1,4):[8,14],
          (2,2):[4,6,8,8,10,10,12,12,14,14,16,18],(2,3):[5,7,9,11,11,13,15,17],
          (2,4):[6,10,12,16],(3,3):[2,6,8,10,12,12,16,18],(3,4):[3,7,11,13,17],(4,4):[2,8,12,18]}[i,j]
    if g=='B':
        if i==n:return [4*s-2 for s in range(1,n+1)]
        if j==n:return [2*n-2*i-1+4*s for s in range(1,i+1)]
        return sorted(x for s in range(1,i+1) for x in [2*(j-i+2*s),2*(2*n-i-j-1+2*s)])
    if g=='C':
        return sorted([j-i+2*s for s in range(1,min(i,n-j)+1)]+[2*n+2-i-j+2*s for s in range(1,i+1)])
