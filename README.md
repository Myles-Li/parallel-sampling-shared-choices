# The cost of a shared choice in parallel sampling

[Article](paper.pdf) · [LaTeX source](paper.tex) · [Rebuild](BUILD.md) · [Finite example](finite.py) · [Sampler](decision.py) · [Lean scope](FORMAL.md) · [Experiments](table.txt) · Version 1.1

A decoder can choose a style once and use it everywhere. What happens when it faces thousands of separate nearby decisions instead? For a symmetric 32,768-sign Markov chain with adjacent correlation 1/2, a three-round decoder with one shared label per batch needs **more than 2<sup>127</sup> options** in at least one round at a whole-string forward KL budget of 0.1 nat. Give each neighboring anchor pair its own independent bit and three rounds suffice. A fourth round also works with independent sites.

[Wen et al.](https://arxiv.org/pdf/2608.25505v2) analyze independent batches. [Ahmed et al.](https://arxiv.org/pdf/2607.27529v1) give the posterior decomposition for mixtures and a parity lower bound. [Huang et al.](https://sia.mit.edu/dev_site/wp-content/uploads/2020/11/2020-huang-xu-zheng-wornell-isit.pdf) develop a local common-information objective. We bound a finite menu across adaptive rounds, solve the leading weak-correlation tradeoff including the transition curve, and derive a sharp fixed-grid law for local overlap. The count is support size. It does not imply an equivalent parameter count or a speedup. The small text comparisons favor a simple chain on likelihood.

Version 1.1 puts the same results in the JMLR preprint layout. The section and theorem numbers, assumptions, proofs, data and Lean scope are unchanged. Readers can follow linked citations and check both tables against the original training records. This independent preprint carries no claim of journal submission or acceptance. The [original edition](https://github.com/Myles-Li/parallel-sampling-shared-choices/tree/v1.0) remains available.

## Try it

Run from this directory with Python 3.13, without optimization flags. The first four commands need only the standard library.

```sh
python -B decision.py --draw
python -B finite.py
python -B coefficients.py
python -B verify.py
```

The sample uses 3 rounds, correlation 0.5 and 8,192 anchors. Change the parameters with `--n`, `--rounds`, `--rho`, and `--epsilon`. Sampling uses the local rule, which needs grid correlation at most 1/4 for multiple anchors. The script uses double precision and a serial loop to simulate parallel batches. Its asymptotic estimate is illustrative. Only [finite.py](finite.py) uses rational arithmetic for the finite certificate.

[coefficients.py](coefficients.py) checks the information density in Section 7.1 with exact fractions on 5,456 interleaved words. It also checks the first missing term in Section 8.2 for every sign prefix up to length nine and every span from one to six using integer polynomials. The uniform remainder still needs the argument in the paper.

`verify.py` checks [SHA256SUMS](SHA256SUMS), static proof markers, the numerical example, the archived results of all 216 fits and 48 repeated fits, and the paper tables. Test the untouched bundle before rebuilding outputs.

With NumPy 2.3.2 run the following.

```sh
python -B verify.py --numerical
```

[check.py](check.py) tests alternating ranks, exact scheduling, adaptive independent optimization by enumerating assignments, posterior charging, hidden-spin sampling and the curve. [local.py](local.py) reconstructs cumulants and checks the spectral and list constructions. See [results.txt](results.txt) and [local.txt](local.txt). The recorded strings use the tested versions. If last digits differ on another platform, run both scripts directly to check their assertions and compare the numbers.

## Lean

See [FORMAL.md](FORMAL.md) before interpreting the output. The formalization is partial. In a Mathlib checkout at the revision pinned in lakefile.toml, with the matching Lean and compiled dependencies, run `lake env lean -j2 /absolute/path/to/Choices.lean`. Alternatively, with elan and Git in a fresh copy of this directory, fetch dependencies first.

```sh
lake update
lake exe cache get
lake env lean -j2 Choices.lean
```

Compare the 31 axiom lines with [axioms.txt](axioms.txt). Check exit status and diagnostics too. The pre-existing environment route was tested locally. The network bootstrap is provided for portability.

## Model tests and data

PyTorch 2.8.0+cpu with Python 3.13.7, two CPU threads, no model downloads. Check the likelihood and sampling functions for each head and run a small synthetic fit.

```sh
python -B verify_heads.py
python -B bench.py --steps 100 --seeds 37 --lengths 8 --sets copy
```

The reference [head check](heads.txt) uses 49,152 samples per architecture. The full study also uses Project Gutenberg plain-text files [2009](https://www.gutenberg.org/ebooks/2009) and [25852](https://www.gutenberg.org/ebooks/25852). Put them in a directory called data with the following names. Preserve raw bytes including headers and line endings. A different revision is a new run. No texts or weights are distributed.

| Filename | SHA-256 |
|---|---|
| pg2009.txt | 2b13c8524d813e706ad23336d81a142d48b44f1f96788b41494a0a83e1b82f88 |
| pg25852.txt | 1907061a30e3bff28ac16e60462b5a51f61aad090a923c09318dc57f336ea124 |

The first eight arms and the later edge arm are separate. In the duplicate check we rerun four arms and omit exact training repeats from test scoring. Histories store step, cumulative update seconds, validation bits and test bits. The checkpoint rule uses validation only. Seeds are 37, 83 and 107. All costs are machine specific. Test predictions concern mapped bytes in these two files. The training sets share the file with the held-out windows. The experiments are illustrative, with no pretrained model or repeated backbone calls.

```sh
python -B bench.py --root data --sets copy style pg2009.txt pg25852.txt > new-runs.jsonl
python -B edge.py data > new-edges.jsonl
python -B summary.py new-runs.jsonl new-edges.jsonl
python -B novel.py data > new-novel.jsonl
```

For the archived runs, execute `python -B summary.py` and `python -B novel_summary.py`. To use the second analysis on new data, place the new main and repeat records under the names runs.jsonl and novel.jsonl in a separate working copy. Its outputs report the largest disagreement across validation checkpoints. [table.txt](table.txt) includes training-budget comparisons and median sampling time in microseconds for batches of 1 and 64. [novel.txt](novel.txt) reports the duplicate check.

## Rebuild the article

The [build instructions](BUILD.md) pin the official style by commit and SHA-256. With Tectonic on PATH and Python 3.11 or later, use a clean copy and run the following commands. The first build retrieves the official style if missing. You can also supply the pinned file yourself.

```sh
python -m pip install -r requirements.txt
python -B build.py --fetch-style
python -B check_pdf.py
python -B build.py --cached
```

The included [figure](frontier.pdf) is ready to use. To regenerate it with embedded fonts, run `python -B figure.py` with ReportLab 4.4.9. The original [Typst source](paper.typ) is retained for comparison. Its exact historical inputs and instructions are in [v1.0](https://github.com/Myles-Li/parallel-sampling-shared-choices/tree/v1.0).

## Scope and licenses

The project was developed with human direction and OpenAI Codex assistance in research, writing, programming and verification. The checks are internal. There has been no external peer review. The [MLD3 project](https://mansoor181.github.io/docs/mld3/index.html) already describes a finite routed mixture. Its paper links pointed to the project page when checked on 22 December 2026. We could not verify a separate manuscript.

For [Dependence Cost of Independent Updates in Masked Diffusion](https://openreview.net/forum?id=qB1qJv3woK), we checked the [public abstract](https://acceptodds.com/papers/iclr2027-46248) only. It reports an exact exponential mixture requirement for independent correlated pairs and an exact two-round sampler. We make no priority claim for these observations.

* Original Python and Lean code, executable snippets, lakefile.toml and setup files use [MIT](LICENSE-MIT). Keep the license notice when redistributing copies or substantial portions.
* Original paper and source text, figures, Markdown and compiled tables use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Credit *The cost of a shared choice in parallel sampling*, Parallel Choices contributors, [version 1.1](https://github.com/Myles-Li/parallel-sampling-shared-choices/tree/v1.1), with a link to the source where available and an indication of changes. The same grant applies to original rights in the run records and proof logs. No exclusive rights are claimed in facts.
* The local template helpers [build.py](build.py) and [check_pdf.py](check_pdf.py) and the LaTeX starter retain the template contributors' [MIT notice](STYLE-LICENSE). The [official JMLR style](https://github.com/JmlrOrg/jmlr-style-file/blob/f413f638b407af76074813f8f88a82a7a5a81e9d/jmlr2e.sty) is obtained separately and retains its upstream notices.
* Dependencies, fonts, upstream papers and external texts retain their own terms. The chart embeds subsets of the Bitstream Vera fonts supplied with ReportLab. See [font notices](FONT-LICENSE). No corpus excerpts, weights or dependency distributions are bundled. The project MIT grant covers code only.
