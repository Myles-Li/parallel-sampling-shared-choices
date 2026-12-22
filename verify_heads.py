"""Check all PMFs by summation, then test actual draws against each PMF."""
from itertools import product
from edge import Edge
from bench import C, t, Model, kinds


@t.no_grad()
def run():
    for kind in kinds+["edge"]:
        t.manual_seed(71)
        net = (Edge if kind == "edge" else Model)(kind, 4, 2)
        for par in net.parameters():
            if t.count_nonzero(par) == 0:
                par.normal_(0., .9)
        prefix = t.randint(2, (1, C))
        grid = t.tensor(list(product([0, 1], repeat=4)))
        x = t.cat([prefix.expand(16, C), grid], 1)
        p = t.exp2(-4*net(x))
        assert abs(float(p.sum())-1)<1e-5
        draws = t.cat([net.draw(prefix.expand(1024, C)) for _ in range(48)])
        counts = t.bincount(draws@t.tensor([8, 4, 2, 1]), minlength=16)
        tv = .5*(p-counts/len(draws)).abs().sum()
        assert tv<.025
        print(kind, "sample TV %.5f"%tv)

if __name__=="__main__":
    run()
