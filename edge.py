"""Follow-up arm. Same tensors as tt, with independent transitions."""
import bench
from bench import t, Model
import json, sys
from pathlib import Path


class Edge(Model):
    def __init__(self, kind, T, V):
        super().__init__("tt", T, V)

    def params(self, prefix):
        l, g = super().params(prefix)
        return l, g.mean(-2, keepdim=True).expand_as(g)

    @t.no_grad()
    def draw(self, prefix):
        l, g = self.params(prefix)
        n = len(prefix)
        state = t.multinomial(g[:, :, 0].reshape(-1, 2).softmax(-1), 1).view(n, self.T)
        s = t.cat((t.randint(2, (n, 1)), state), 1)
        emission = l[t.arange(n)[:, None], t.arange(self.T), s[:, :-1], s[:, 1:]]
        return t.multinomial(emission.reshape(-1, self.V).softmax(-1), 1).view(n, self.T)


if __name__ == "__main__":
    bench.Model = Edge
    for name in ["copy", "style", "pg2009.txt", "pg25852.txt"]:
        for T in (8, 16):
            data = bench.dataset(name, T, Path(sys.argv[1]))
            dup = bench.repeats(data[1], data[3]) if data[0] == 128 else None
            for seed in (37, 83, 107):
                result = bench.fit(data, seed, "edge", 600)
                print(json.dumps(dict(name=name, sha256=data[-1], repeats=dup,
                                      torch=t.__version__, **result)), flush=True)
