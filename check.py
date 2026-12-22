"""Independent finite checks, without using a Markov bridge formula to compute conditional laws."""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
import math
from itertools import product, combinations
from functools import lru_cache
import numpy as np

def I(r):
    return ((1+r)*math.log1p(r)+(1-r)*math.log1p(-r))/2

def law(n,r):
    x = np.array(list(product([-1.,1.], repeat=n)))
    p = ((1+r*x[:,1:]*x[:,:-1])/2).prod(1)/2
    return x,p

def kl(p,q):
    return p @ np.log(p/q)

def exact():
    for n in range(1,11):
        x,p = law(n,.57)
        # Alternating flattening with an asymmetric boundary factor.
        v = p*(1+.4*x[:,0])*(1-.3*x[:,-1])
        a = v.reshape([2]*n).transpose([*range(0,n,2),*range(1,n,2)]).reshape(-1,2**(n//2))
        assert np.linalg.matrix_rank(a)==a.shape[1]
        # Direct DP over masks with gap costs obtained from a separate enumerator.
        states = {0:0}
        for R in range(1,5):
            new = {}
            for mask,h in states.items():
                gaps = ''.join('#' if mask>>i&1 else '.' for i in range(n)).split('#')
                empty = [i for i in range(n) if not (mask>>i&1)]
                for bits in product((0,1),repeat=len(empty)):
                    now = mask+sum(bit<<i for i,bit in zip(empty,bits))
                    charge, start = 0,0
                    for g in gaps:
                        charge += sum(bits[start:start+len(g)])//2
                        start += len(g)
                    new[now] = min(new.get(now,n),max(h,charge))
            states = new
            pred = next(b for b in range(n+1) if n <= (2*b+1)*(2**R-1))
            assert states[2**n-1]==pred
    print("alternating ranks 1..10, exact DP 40 cases OK")

def adaptive(n,r,R):
    # Entropy recursion over all partial assignments. Labels are -1, 0 (blank), +1.
    x,p = law(n,r)
    @lru_cache(None)
    def mass(h):
        return p[((x==h)|(np.array(h)==0)).all(axis=1)].sum()
    @lru_cache(None)
    def best(h,t):
        empty=[i for i,v in enumerate(h) if not v]
        if not empty: return 0.
        def extend(batch,y):
            v=list(h)
            for i,b in zip(batch,y): v[i]=b
            return tuple(v)
        def prob(i): return mass(extend([i],[1]))/mass(h)
        cost={i:I(0)+math.log(2)-I(2*prob(i)-1) for i in empty}
        if t==1: return sum(cost.values())
        answer=math.inf
        for k in range(len(empty)+1):
            for batch in combinations(empty,k):
                children=(extend(batch,y) for y in product([-1,1],repeat=k))
                a=sum(cost[i] for i in batch)+sum(mass(c)*best(c,t-1) for c in children)/mass(h)
                answer=min(answer,a)
        return answer
    return best((0,)*n,R)+p@np.log(p)

def windows():
    for R in [1,2,3]:
        n=2**R
        for f in product(range(R),repeat=n):
            assert any(f[i]==f[j]==min(f[i:j+1]) and j-i<=2**(R-1-f[i])
                       for i,j in combinations(range(n),2))
    print("window tests 6578 labelings OK")
    for r in [.1,.45,.9]:
        for n,R in [(4,2),(6,2),(8,3)]:
            opt=adaptive(n,r,R)
            d=2**(R-1)
            anchor=(n//d-1)*I(r**d)
            assert -1e-11 < opt <= anchor+1e-11
            if ((1-r*r)**2/4)**2*r**d/2 >= 2*I(r**d):
                assert abs(opt-anchor)<1e-11
            print("adaptive",n,R,r, "%.10g %.10g"%(opt,anchor))

def posterior():
    # Explicit prefix conditioning on same-round pairs.
    rng=np.random.default_rng(42)
    x,p=law(8,.68)
    w=rng.dirichlet(np.ones(3))
    means=rng.uniform(-.92,.92,(3,8))
    a=((1+x[:,None,:]*means[None])/2).prod(2)
    q=a@w
    j=p[:,None]*a*w/q[:,None]
    assert abs(kl(j.ravel(),(a*w).ravel())-kl(p,q))<1e-12
    info=tc=0.
    for i in range(0,8,2):
        for row in j.reshape(2**i,4,-1,3).sum(2):
            mass=row.sum()
            v=row.sum(0)/mass
            r=row/row.sum(0)
            un=r@v
            ind=np.einsum('iz,jz->ijz',r.reshape(2,2,3).sum(1),r.reshape(2,2,3).sum(0)).reshape(4,3)
            information=(row*np.log(r/un[:,None])).sum()/mass
            residual=(row*np.log(r/ind)).sum()/mass
            cov=4*np.linalg.det(un.reshape(2,2))
            assert cov <= math.sqrt(2*residual)+2*information+1e-11
            info+=mass*information
            tc+=mass*residual
    assert abs(info-kl(j.ravel(),np.outer(p,j.sum(0)).ravel()))<1e-11
    assert tc<=kl(p,q)+1e-12 and info<=math.log(3)
    print("replayed I, residual, KL", *(round(a,6) for a in (info,tc,kl(p,q))))
    # With two exact copies all pairs report one bit but the whole latent has one bit.
    for n in range(2,9):
        x,p=law(n,.24)
        y,w=law(n-1,.24)
        z=np.pad(y,((0,0),(1,1)))
        means=np.sqrt(.24)*(z[:,:-1]+z[:,1:])/(1+.24*z[:,:-1]*z[:,1:])
        a=((1+x[:,None,:]*means[None])/2).prod(2)
        assert abs(a@w-p).max()<1e-14
        K=64
        r=a[:,rng.choice(len(y),K,p=w)].mean(1)
        q=.95*r+.05/len(p)
        assert kl(p,q)<=1/.95-1+((r-p)**2/p).sum()*1.24**(n-1)/.05+1e-12
    print("spin factorization, smoothed orientation OK")

def curve(t):
    # Mean and variance of a clipped 2cos, integrated in closed form.
    x=math.acos(t/2)
    u=(2*math.sin(x)-t*x)/math.pi
    v=(t*t*x+2*(math.pi-x)-math.sin(2*x))/math.pi-u*u
    return v/4,u/2

def spectrum():
    a=2*np.cos(2*math.pi*np.arange(100000)/100000)
    for t in [-2,-1,0,1,2]:
        e,r=curve(t)
        assert abs(np.var(np.minimum(a,t))/4-e)<1e-8
        assert abs(np.maximum(a-t,0).mean()/2-r)<1e-8
        print("clip %2d   e=%.7f  rate=%.7f"%(t,e,r))
    for R in [2,3,4,5]:
        d=2**(R-1)
        M=2**(3*d)
        print("rho=.5, R",R,"log2 M",3*d,"independent KL now / next %.6g %.6g"%
              ((M-1)*I(.5**d),(M//2-1)*I(.5**(2*d))))

if __name__=='__main__':
    exact()
    windows()
    posterior()
    spectrum()
