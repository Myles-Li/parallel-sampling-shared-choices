"""Small CPU diagnostic. See README for data and interpretation."""
import argparse, hashlib, json, math, os, statistics, time
from pathlib import Path
os.environ.update(OMP_NUM_THREADS="2", MKL_NUM_THREADS="2",
                  OPENBLAS_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="-1")
import torch as t
from torch import nn

t.set_num_threads(2)
C = 16
kinds = "single independent global pairs fours tt chain two".split()


class Model(nn.Module):
    def __init__(self, kind, T, V):
        super().__init__()
        self.kind, self.T, self.V = kind, T, V
        self.k = 1 if kind in ("single", "chain", "two") else 4
        self.b = dict(independent=1, pairs=2, fours=4).get(kind, T)
        self.trunk = nn.Sequential(nn.Embedding(V, 16), nn.Flatten(),
                                   nn.Linear(16*C, 96), nn.SiLU(),
                                   nn.Linear(96, 96), nn.SiLU(), nn.LayerNorm(96))
        self.out = nn.Linear(96, T*self.k*(V+int(self.k > 1)))
        if kind in ("chain", "two"):
            self.edge = nn.Embedding(V, V)
            nn.init.zeros_(self.edge.weight)
        if kind == "two":
            self.right = nn.Embedding(V, V)
            nn.init.zeros_(self.right.weight)

    def params(self, prefix):
        l = self.out(self.trunk(prefix)).view(len(prefix), self.T, self.k, -1)
        if self.k == 1:
            return l.squeeze(2), None
        if self.kind == "tt":
            # Rows of a two-state symbol-labelled transition matrix.
            return l[..., :-1].view(-1, self.T, 2, 2, self.V), l[..., -1].view(-1, self.T, 2, 2)
        g = l[..., -1].view(-1, self.T//self.b, self.b, 4).mean(2)
        return l[..., :-1], g

    def refine(self, l, odd):
        a = l[:, 1::2]+self.edge(odd)
        a[:, :-1] += self.right(odd[:, 1:])
        return a

    def forward(self, x):
        y = x[:, C:]
        l, g = self.params(x[:, :C])
        if self.k == 1:
            if self.kind == "chain":
                l[:, 1:] += self.edge(y[:, :-1])
            if self.kind == "two":
                l[:, 1::2] = self.refine(l, y[:, ::2])
            ll = l.log_softmax(-1).gather(-1, y[..., None]).sum((1, 2))
        elif self.kind == "tt":
            p = l.log_softmax(-1).gather(-1, y[..., None, None, None].expand(-1, -1, 2, 2, 1))
            mat = g.log_softmax(-1)+p.squeeze(-1)
            v = mat.new_full((len(x), 2), -math.log(2))
            for a in mat.unbind(1):
                v = (v[..., None]+a).logsumexp(1)
            ll = v.logsumexp(1)
        else:
            p = l.log_softmax(-1).gather(-1, y[..., None, None].expand(-1, -1, 4, 1))
            ll = (g.log_softmax(-1)+p.view(len(x), -1, self.b, 4).sum(2)).logsumexp(2).sum(1)
        return -ll/(math.log(2)*self.T)

    @t.no_grad()
    def draw(self, prefix):
        def cat(a):
            p = a.softmax(-1)
            return t.multinomial(p.reshape(-1, p.size(-1)), 1).reshape(p.shape[:-1])
        n = len(prefix)
        ids = t.arange(n)
        l, g = self.params(prefix)
        if self.kind == "two":
            odd = cat(l[:, ::2])
            return t.stack((odd, cat(self.refine(l, odd))), 2).flatten(1)
        if self.kind == "chain":
            seq = [cat(l[:, 0])]
            for j in range(1, self.T):
                seq.append(cat(l[:, j]+self.edge(seq[-1])))
            return t.stack(seq, 1)
        if self.kind == "tt":
            z = t.randint(2, (n,))
            states = [z]
            for j in range(self.T):
                z = cat(g[ids, j, z])
                states.append(z)
            s = t.stack(states, 1)
            return cat(l[ids[:, None], t.arange(self.T), s[:, :-1], s[:, 1:]])
        if self.k == 1:
            return cat(l)
        z = cat(g).repeat_interleave(self.b, dim=1)
        return cat(l[ids[:, None], t.arange(self.T), z])


def dataset(name, T, root):
    if name in ("copy", "style"):
        rng = t.Generator().manual_seed(317)
        b = 2 if name == "copy" else T
        def make(n):
            y = t.randint(4, (n, T//b), generator=rng).repeat_interleave(b, 1)
            return t.cat((t.zeros(n, C, dtype=t.long), y), 1)
        return 4, make(32768), make(2048), make(2048), "synthetic"
    raw = (root/name).read_bytes()
    s = t.frombuffer(bytearray(raw), dtype=t.uint8)
    s[s >= 128] = 0
    a, b = len(s)*8//10, len(s)*9//10
    def windows(x):
        return x.unfold(0, C+T, C+T)[:2048].long()
    return 128, s[:a].unfold(0, C+T, 1), windows(s[a:b]), windows(s[b:]), hashlib.sha256(raw).hexdigest()


def repeats(train, test):
    # Count complete input/label windows repeated verbatim after mapping.
    raw = train[:, 0].numpy().tobytes()+train[-1, 1:].numpy().tobytes()
    return sum(row.byte().numpy().tobytes() in raw for row in test)


def fit(data, seed, kind, steps):
    V, train, val, test, _ = data
    T = test.size(1)-C
    t.manual_seed(seed)
    net = Model(kind, T, V)
    opt = t.optim.AdamW(net.parameters(), lr=.003)
    gen = t.Generator().manual_seed(911+seed)
    @t.no_grad()
    def score(x):
        return float(t.cat([net(row) for row in x.split(128)]).mean())
    elapsed = 0.
    best = float("inf")
    hist = []
    for i in range(1, steps+1):
        start = time.perf_counter()
        x = train[t.randint(len(train), (96,), generator=gen)].long()
        opt.zero_grad(set_to_none=True)
        net(x).mean().backward()
        opt.step()
        elapsed += time.perf_counter()-start
        if i % 100 == 0 or i == steps:
            loss = score(val)
            if loss < best:
                best = loss
                state = {k: v.detach().clone() for k, v in net.state_dict().items()}
            hist.append([i, round(elapsed, 5), loss, score(test)])
    net.load_state_dict(state)
    t.manual_seed(seed+101)
    lat = []
    for n in [1, 64]:
        batch = test[:n, :C]
        times = []
        for _ in range(35):
            start = time.perf_counter_ns()
            net.draw(batch)
            times.append((time.perf_counter_ns()-start)/1e3)
        lat.append(round(statistics.median(times[5:]), 2))
    out = t.cat([net.draw(a[:, :C]) for a in test.split(128)])
    consistency = None
    if V == 4:
        consistency = [float((out[:, ::2] == out[:, 1::2]).all(1).float().mean()),
                       float((out == out[:, :1]).all(1).float().mean())]
    return dict(seed=seed, kind=kind, length=T, params=sum(p.numel() for p in net.parameters()),
                hist=hist, us=lat, consistent=consistency, test=score(test))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument("--sets", nargs="+", default=["copy", "style"])
    p.add_argument("--steps", type=int, default=600)
    p.add_argument("--seeds", type=int, nargs="+", default=[37, 83, 107])
    p.add_argument("--lengths", type=int, nargs="+", default=[8, 16])
    args = p.parse_args()
    for name in args.sets:
        for T in args.lengths:
            data = dataset(name, T, args.root)
            dup = repeats(data[1], data[3]) if data[0] == 128 else None
            for j, seed in enumerate(args.seeds):
                for kind in kinds[3*j:]+kinds[:3*j]:
                    result = fit(data, seed, kind, args.steps)
                    print(json.dumps(dict(name=name, sha256=data[-1], repeats=dup,
                                          torch=t.__version__, **result)), flush=True)
