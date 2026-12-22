# Formalization inventory

The file [Choices.lean](Choices.lean) checks finite parts of [the article](paper.pdf). The script uses Lean 4.33.1 with the Mathlib commit in [lakefile.toml](lakefile.toml). It contains no generated proof objects. The local command was `lake env lean -j2 Choices.lean` with the file supplied by absolute path in an existing environment. [Axiom output](axioms.txt) covers 31 selected declarations. Only propext, Classical.choice and Quot.sound occur, sometimes a subset. These are local Lean elaboration and kernel checks. There has been no independent kernel replay.

## Main interface

In namespace `Choices`, `witnessBound` starts from finite arrays of `Witness` records indexed by round and history/pair, with nonnegative masses. Each record supplies a pair law, a label law, conditional pair laws with the correct marginal, comparison laws reproducing the conditional product moment and two bounded tests. The conclusion for total pair mass M, signal floor s, information budget H per round, weight sum bound B and residual budget err is

    s M ≤ 2 B H   or   (s M - 2 B H)^2 ≤ 2 M err.

Here M corresponds to **m** in Theorem 1. The weight and budget hypotheses, including the signal on every positive mass, are explicit. This proof uses the conditional records to derive the per-round inequality. `converse` separately exposes the algebra when that inequality is given. It is valid also if a witness law is repeated in zero-mass padding. Strict positivity below concerns the laws in each record, not its mass.

`D` uses natural-log units when instantiated with ln. `LogSpec` requires the quotient identity and the tangent upper bound on positive reals. `UnboundedNaturals` says every real is exceeded by a natural number. These are theorem parameters. This file does not import the analysis library to discharge them. For the sharp bounded-test inequality, the code first proves a weaker bound and nonnegativity. It then moves the reference towards the target by a small step. If a proposed sharp bound fails, repeated improvements by a fixed positive amount contradict the failing example. This derives the constant 2 in `sharp` directly.

| Article | Checked interfaces | Remaining reasoning |
|---|---|---|
| Sections 3–4 | `SharedChoice.window`, `Choices.bridgeFloor`, `posterior`, `split`, `capacity`, `sharp`, `pair`, `witnessBound` | Cylinder replay, choosing the first visible witness, deriving its conditional bridge law, telescoping on a variable-depth tree, deriving all witness budgets and the geometric weight bound |
| Sections 4–5 | `variance`, `smooth`, `selectList` | Centering and cross-moment hypotheses for random draws, the marked-edge law and second-moment estimate. The Lean smoothing result uses positive reference laws, while the paper allows zeros in the empirical mixture. |
| Section 5 | `SharedChoice.ceiling`, `SharedChoice.attained`, `Choices.gaps`, `independentRegion` | Exact flattening rank, converting the gap abstraction to kernels, assembly of independent charges, the finite rounding algorithm |
| Sections 6–7 | `attenuate`, `contraction`, `projection` | PSD preservation by averaging, scalar contraction and the clipping certificate are checked. Entropy estimates, the block limit, Fourier reduction, concentration and soft covering are written proofs. |
| Sections 8–9 | `filterStep`, `edgeError`, `tightFilter`, `monotoneBridge`, `finiteExample`, `localExample` | Bayesian identification, iteration over the prefix, KL curvature, general cumulant construction, limiting lower bound and translation to the numerical hypotheses. `finiteExample` takes the weighted bound, residual bound and an upper estimate for ln 2 as inputs. |
| Section 9.1 | `tiltedBridge`, `sumTest`, `costRatio`, `strongerExample` | These check the covariance ceiling, the scalar optimization from a variational inequality, monotonicity of the later coefficient and the 127-bit arithmetic. The tilt identity, log moment differentiation and integration, variational premise and sharper aggregation over witnesses are written arguments. `strongerExample` assumes the refined aggregate, a bound on the squared residual and ln 2 at most 0.694. |

The finite probability lemmas that need logs use strictly positive probabilities. In the paper zero-weight labels are discarded and KL uses the usual zero-mass conventions. For a finite sampler with finite forward loss one can also smooth its weights and kernels by positive noise, hold its schedule fixed and pass to the limit on the finite output space. This last argument is outside Lean.

Run the Lean command in the README to check the source. Compare all lines with the recorded output and require a successful exit status. The static check in verify.py does not invoke Lean.
