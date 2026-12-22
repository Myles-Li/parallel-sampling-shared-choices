"""Direct checks for overlapping local latent variables and the transition curve."""
import itertools, math
from functools import cache
from check import I, law, np, kl, curve

@cache
def partitions(S):
    if not S:
        return ((),)
    i,*rest=S
    parts=[]
    for pi in partitions(tuple(rest)):
        parts.append(((i,),)+pi)
        for j,A in enumerate(pi):
            parts.append(pi[:j]+((i,)+A,)+pi[j+1:])
    return tuple(parts)

def factor(n,r,L):
    # Joint cumulants by set partition inversion, for distinct arguments.
    def moment(S):
        if len(S)%2: return 0.
        return r**sum(j-i for i,j in zip(S[::2],S[1::2]))
    @cache
    def cumulant(S):
        return sum((-1)**(len(pi)-1)*math.factorial(len(pi)-1)*math.prod(map(moment,pi))
                   for pi in partitions(S))
    edges={}
    budget=np.zeros(n)
    for k in range(2,L+1,2):
        for S in itertools.combinations(range(n),k):
            if S[-1]-S[0]>=L: continue
            edges[S]=cumulant(S)
            budget[list(S)]+=abs(edges[S])**(1/k)
    assert max(budget)<1
    x,p=law(n,r)
    q=np.ones(len(p))
    for k in range(2,n+1,2):
        for S in itertools.combinations(range(n),k):
            m=sum(math.prod(edges.get(C,0.) for C in pi) for pi in partitions(S))
            q+=m*x[:,S].prod(1)
    q/=2**n
    assert np.min(q)>0 and abs(sum(q)-1)<1e-12
    if L==2:
        y,_=law(n-1,0.)
        a=np.pad(y,((0,0),(1,1)))
        b=np.sqrt(r)*(a[:,:-1]+a[:,1:])
        raw=((1+x[:,None,:]*b[None])/2).prod(2).mean(1)
        assert abs(q-raw).max()<1e-14
    # Numerically stable summand for D(p||q), subtract the zero linear term.
    h=(p-q)/q
    d=q@((1+h)*np.log1p(h)-h)
    return max(budget),d/(.5*(n-L)*r**(2*L))

def block(L,r,t):
    # Explicit finite block upper construction. Average over all sign vectors.
    x,p=law(L,r)
    a=2*np.cos(2*math.pi*np.arange(L)/L)
    b=np.maximum(0.,a-t)
    S=np.fft.ifft(np.fft.fft(np.eye(L))*np.sqrt(b)).real
    mu=math.sqrt(r)*x@S
    assert abs(mu).max()<1
    joint=((1+x[:,None,:]*mu[None])/2).prod(2)/len(x)
    w=joint.sum(1)
    info=sum((joint*np.log(joint*len(x)/w[:,None])).sum(1))
    B=S@S.T
    P=np.eye(L,k=1)+np.eye(L,k=-1)
    sq=np.sum(np.triu(P-B,1)**2)
    return info/(L*r),np.mean(b)/2,(kl(p,w)+I(r))/(L*r*r),(sq+1)/(2*L)

def codebook(L,r,k,seed):
    x,p=law(L,r)
    rng=np.random.default_rng(seed)
    y=np.cumprod(np.where(rng.random((k,L-1))<(1+r)/2,1.,-1.),axis=1)
    y*=rng.choice([-1.,1.],(k,1))
    z=np.pad(y,((0,0),(1,1)))
    mu=math.sqrt(r)*(z[:,:-1]+z[:,1:])/(1+r*z[:,1:]*z[:,:-1])
    q=sum(((1+x[:,None,:]*a[None])/2).prod(2).sum(1) for a in np.array_split(mu,8))/k
    return kl(p,.99*q+.01/len(p))

if __name__=="__main__":
    for L in (1,2,3,4):
        for r in (.05,.02):
            budget,ratio=factor(8,r,L)
            print("span",L,r,"max bias budget %.5f   KL / leading %.6f"%(budget,ratio))
            assert abs(ratio-1)<.1
    for t in [-1,0,1]:
        a,b,c,d=block(7,.0001,t)
        print("threshold",t,"rate %.7f vs %.7f   error %.7f vs %.7f"%(a,b,c,d))
        assert abs(a-b)+abs(c-d)<.003
    for k in (8,32,128,512):
        vals=[codebook(10,.16,k,s) for s in range(5)]
        print("K",k+1,"forward KL min/mean/max %.5f %.5f %.5f independent %.5f"%
              (min(vals),np.mean(vals),max(vals),9*I(.16)))
