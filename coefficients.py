"""Independent exact checks for the hidden signs and the first omitted term.

Only standard library arithmetic. The finite checks do not establish uniform
remainders or asymptotics. Run without Python optimization flags.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def mass(x, r):
    return F(1, 2) * prod((1 + r*a*b)/2 for a, b in zip(x, x[1:]))


def hidden(n, r):
    # Work with probabilities of the full interleaved words, then marginalize.
    xmass, ymass, joint = {}, {}, {}
    for w in product((-1, 1), repeat=2*n-1):
        x, y = w[::2], w[1::2]
        joint[x, y] = p = mass(w, r)
        xmass[x] = xmass.get(x, 0) + p
        ymass[y] = ymass.get(y, 0) + p
    assert sum(xmass.values()) == 1
    for (x, y), p in joint.items():
        assert xmass[x] == mass(x, r*r) and ymass[y] == mass(y, r*r)
        w = tuple(z for pair in zip(x, y+(0,)) for z in pair)[:-1]
        u = [a*b for a, b in zip(w, w[1:])]
        ratio = prod(1+r*a for a in u) / prod(1+r*r*a*b for a,b in zip(u,u[1:]))
        assert p == xmass[x] * ymass[y] * ratio
        left, right = (0,)+y, y+(0,)
        mu = [r*(a+b)/(1+r*r*a*b) for a,b in zip(left,right)]
        assert p == ymass[y] * prod((1+a*b)/2 for a,b in zip(x,mu))
    return len(joint)


# Polynomials in delta, with integer coefficients through degree D.
D = 6
zero = (0,)*(D+1)
one = (1,)+zero[1:]


def add(a, b, sign=1):
    return tuple(x+sign*y for x,y in zip(a,b))


def mul(a, b):
    c = list(zero)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:D+1-i]):
                c[i+j] += x*y
    return tuple(c)


def transform(v):
    # Evaluate all sign monomials at once. The inverse divides by len(v).
    v = v.copy()
    step = 1
    while step < len(v):
        for i in range(len(v)):
            if not i & step:
                a,b = v[i],v[i+step]
                v[i],v[i+step] = add(a,b),add(a,b,-1)
        step *= 2
    return v


def sign(w, i):
    return 1-2*((w >> i) & 1)


def blocks(s):
    # All subsets containing the least significant set bit.
    i = s & -s
    a = s ^ i
    while True:
        yield a | i
        if a == 0:
            break
        a = (a-1) & (s ^ i)


def local(n):
    density = []
    for w in range(1 << n):
        f = one
        for j in range(1,n):
            f = add(f, (0,)+f[:-1], sign(w,j)*sign(w,j-1))
        density.append(f)
    m = transform(density)
    assert all(x % len(m) == 0 for a in m for x in a)
    m = [tuple(x//len(m) for x in a) for a in m]
    cumulants = [zero]
    for s in range(1,len(m)):
        k = m[s]
        for b in blocks(s):
            if b != s:
                k = add(k, mul(cumulants[b],m[s^b]), -1)
        cumulants.append(k)
    for span in range(1,D+1):
        q = [one]
        for s in range(1,len(m)):
            a = zero
            for b in blocks(s):
                if b.bit_length() - (b & -b).bit_length() < span:
                    a = add(a, mul(cumulants[b],q[s^b]))
            q.append(a)
        prev = [one]
        for i in range(n):
            cur = transform(q[:2 << i])
            for w, f in enumerate(cur):
                g = prev[w & ((1 << i)-1)]
                if i:
                    g = add(g, (0,)+g[:-1], sign(w,i)*sign(w,i-1))
                diff = add(g,f,-1)
                if i < span:
                    assert diff == zero
                else:
                    assert diff[:span] == zero[:span]
                    assert diff[span] == sign(w,i)*sign(w,i-span)
            prev = cur
    return D*((2 << n)-2)


if __name__ == "__main__":
    count = sum(hidden(n,r) for n in range(2,7) for r in [F(1,4), F(3,4)])
    print(count, "interleaved words checked with exact fractions")
    print(local(9), "prefix and span checks with integer polynomials")
