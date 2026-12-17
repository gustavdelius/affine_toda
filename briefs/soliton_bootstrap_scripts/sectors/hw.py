from f4sector import *
def weights(w,name):
    lookup={tuple(row[2]):list(row[:2])+list(row[3:]) for row in listweights(w,name)}
    # Process highest to lowest. A dominant weight in a highest weight module
    # can be handled by the Weyl denominator expansion at the candidate weight.
    rootset=[tuple(z) for z in np.vstack([roots[1:]])]
    seen=set()
    def reflect(v,a):
        n=2*v@a
        assert n%(a@a)==0
        return v-a*(n//(a@a))
    def dominant(t):
        v=np.array(t)
        while np.min(roots[1:]@v)<0:
            v=reflect(v,roots[1+np.argmin(roots[1:]@v)])
        return tuple(v)
    # Weyl orbit of rho and alternating sign
    rho=np.linalg.solve(roots[1:],np.sum(roots[1:]**2,axis=1)/2).round().astype(int)
    rng={tuple(rho):1}
    q=[tuple(rho)]
    for v in q:
        for a in roots[1:]:
            z=tuple(reflect(np.array(v),a))
            if z not in rng:q.append(z);rng[z]=-rng[v]
    assert len(q)==1152
    out={}
    hi=max(np.dot(v,v) for v in lookup)
    for k,v in lookup.items():
        z=np.zeros(len(v),dtype=int)
        for t,s in rng.items():
            a=rho+k-np.array(t)
            if a@a<=hi:z+=np.array(lookup.get(dominant(a),np.zeros(len(v),int)))*s
        out[k]=z
        print(name,k,v[0],'highest',*z)
    return out
if __name__=='__main__':
    w=Witness(3+np.sqrt(2)/50)
    for pair in ['ZY','ZZ']:weights(w,pair)
