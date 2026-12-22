"""Float estimates for Theorems 1-2 and the finite local bound. See finite.py for proof checks."""
from math import ceil, log, log1p, sqrt, pi, acos, sin
import argparse, random


def J(x):
    if x<1e-4:
        return x*x*(.5+x*x/12+x**4/30)
    if x==1:
        return log(2)
    return ((1+x)*log1p(x)+(1-x)*log1p(-x))/2


def weak_rate(e):
    lo,hi=-2.,2.
    for _ in range(65):
        t=(lo+hi)*.5
        x=acos(t*.5)
        u=(2*sin(x)-t*x)/pi
        var=(t*t*x+2*(pi-x)-sin(2*x))/pi-u**2
        if var<4*e:
            lo=t
        else:
            hi=t
    return max(0,u/2)


def describe(n,R,rho,eps):
    if n<1 or R<1 or not 0<rho<1 or eps<0:
        raise ValueError("n,R >= 1, 0 < rho < 1, epsilon >= 0")
    R=min(R,(n+1).bit_length())
    d=1<<(R-1)
    M=n//d
    m=M//2
    delta=rho**d
    scale=2*d-1
    exact=max(0,(n-scale+2*scale-1)//(2*scale))
    print("d M delta",d,M,delta)
    print("minimum exact bits",exact)
    print("independent grid KL, current and next",max(0,M-1)*J(delta),max(0,m-1)*J(delta**2))
    if not delta or not m:
        return
    a=(1-rho*rho)*delta
    w=[1.]
    cost=[1+delta]
    for j in range(R-2,-1,-1):
        r=rho**(2**j)
        w.append(a*(1+rho**2*r)**2/((1-rho*rho)**2*r))
        # The maximum of (1+r)*(1+rho^2*r)^2/r occurs at an endpoint
        # by convexity on r>0. Include the shortest possible edge.
        short=a*(1+rho)*(1+rho**3)**2/((1-rho*rho)**2*rho)
        cost.append(max(w[-1]*(1+r),short))
    print("lower bound on log2 K (floating estimate)",
          max(0.,(a*m-max(w)*sqrt(2*m*eps))/(2*sum(w)*log(2))))
    print("refined lower bound on log2 K (floating estimate)",
          max(0.,(a*m-max(w)*sqrt(2*m*eps))/(sum(cost)*log(2))))
    if delta<=.25:
        v=2*delta/(1+sqrt(1-4*delta))
        print("overlapping bit KL upper estimate",max(0,M-2)*v**4/(2*(1-v*v)))
    if eps and M*delta**2>0:
        print("weak-limit prediction in bits (not a bound)",
              M*delta*weak_rate(eps/(M*delta**2))/log(2))


def local_sample(n,R,rho,rng):
    """Return the full string of signs using independent edge coins and exact bridges."""
    if n<1 or R<1 or not 0<rho<1:
        raise ValueError
    d=1<<min(R-1,n.bit_length())
    M=n//d
    delta=rho**d
    if delta>.25 and M>=2:
        raise ValueError("edge rule requires rho**d <= .25")
    def sign(mu):
        return 1 if rng.random()<(1+mu)*.5 else -1
    y=[0]+[sign(0) for i in range(M-1)]+[0]
    x=[0]*(n+2)
    grid=[0]+[d*(i+1) for i in range(M)]+[n+1]
    for j in range(M):
        x[grid[j+1]]=sign(sqrt(delta)*(y[j]+y[j+1]))
    gaps=list(zip(grid,grid[1:]))
    for _ in range(R-1):
        if not gaps:
            break
        nxt=[]
        for i,j in gaps:
            if j<=i+1:
                continue
            k=(i+j)//2
            a=x[i]*rho**(k-i)
            b=x[j]*rho**(j-k)
            x[k]=sign((a+b)/(1+a*b))
            nxt.extend([(i,k),(k,j)])
        gaps=nxt
    assert 0 not in x[1:-1]
    return x[1:-1]

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--n",type=int,default=32768)
    p.add_argument("--rounds",type=int,default=3)
    p.add_argument("--rho",type=float,default=.5)
    p.add_argument("--epsilon",type=float,default=.1)
    p.add_argument("--draw",action="store_true")
    a=p.parse_args()
    describe(a.n,a.rounds,a.rho,a.epsilon)
    if a.draw:
        x=local_sample(a.n,a.rounds,a.rho,random.Random(370))
        print("length",len(x),"first 24",x[:24])
