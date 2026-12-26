# How flat can four-body inertia be?

[Proof for review](proof.pdf) · [Source](proof.md) · [Layout](layout.tex) · [Selected research checks](trace.jsonl)

Four equal masses, three spatial dimensions, continuous observation on any fixed interval centered at the initial time. The proposed lower bound for peak-to-peak inertia is a constant times the seventh power of closest separation times the sixth power of capped distance to rigid rotation. The uniform bound remains a question.

The note proves a local result at all rotations (§§3–13), constructs a family of tight binaries (§§14–18) and relates the existence of an unspecified finite exponent to exact rigidity (§§19–20). All claims are offered for review. A small Fourier coefficient, a short trajectory and a small positive quotient at a single state do not decide the question.

## Reproduction

Tested using Python 3.12.3. Use ordinary Python with assertions enabled. In a fresh environment:

```sh
python -m pip install python-flint==0.9.0 numpy==2.5.5 scipy==1.18.1
python modes.py
python independent.py
python pairs.py
```

- [modes.py](modes.py) needs only python-flint. This is the finite part of the local proof. The square uses height parameter **one**. The line bracket and the kite contraction prove existence; a small residual alone would not do that. Approximate eigenvectors are used only to choose a basis for a rigorously enclosed similarity. The frequencies, separations and nonzero coefficients are interval checks. Initial complex rocking amplitude is the column x minus i times the column y; its conjugate in the positive harmonic is a rigid tilt. No finite precision calculation is used to infer the triangular quadratic zeros.
- [independent.py](independent.py) uses a new parameterization of the kite, a scalar force balance on the line, interlaced Cartesian components, a complex-step Jacobian, and discrete Cauchy coefficient extraction at two radii. It checks the conjugate amplitude as a negative control. It also integrates the actual triangle in inertial coordinates with the second-order corrections of §13. Successive halving ratios were 59.40, 62.87 and 63.71 (sixth power: 64). These computations are numerical diagnostics.
- [pairs.py](pairs.py) compares position and virial coefficients using rationals. It then solves the two-binary equations after projection on Fourier modes: outer frequencies 4 through 4n in steps of 4, inner rotating frequencies 2 through 4n in steps of 2, with 16n samples, n = 3 and 6. At scale 0.002 the oscillation divided by scale to the seventh power is about 0.09516; the predicted limit is 49/512 = 0.095703125. The 0.004 grid endpoint alone missed a 0.001 tolerance. The last test suppresses the fourth harmonic at a moderate scale and measures what is left. No numerical continuation or error control on omitted modes is assumed in the proof.

The square, kite, triangle rocking coefficients in the note's normalization are about +0.1054981573, +0.1555208327 and −0.2849303572. To reproduce rejection checks on a **copy** of modes.py, separately replace `C(x, -y)` by `C(x, y)`, `kite(R(0), R(1))` by `kite(R(0), R(2))`, or the Gershgorin threshold exponent −90 by −1. Each modification should fail an assertion. These scripts check stated subclaims; they do not validate an arbitrary proposed answer.

To rebuild with Pandoc and TeX Live including newtx and sourcesanspro:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Related work and scope

See §21 for sources. On 26 December 2026 we checked the Physics Commons catalogs and GitHub issues and searched arXiv, Crossref and DataCite for Saari's conjecture, constant moment of inertia, relative equilibria, four equal masses and related binary constructions. The nearest catalog tasks are [PC-680](https://openrsi.foundation/openrsi-physics/commons/p/PC-000680/) and [the planar frontier task](https://openrsi.foundation/openrsi-physics/#task-frontier-saari-4body). The recent [equal-mass preprint](https://arxiv.org/abs/2612.01111v2) also concerns a planar exact implication. The proposed powers and uniform three-dimensional bound are our question. We did not find this estimate or a resolution; search coverage is incomplete. In particular the note does not rely on an audit of the recent global planar argument.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), proposers, equal contributions including direction and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivations, verification code and writing. Additional tools: Python, python-flint, NumPy, SciPy, SymPy, Ruff, Pandoc, TeX Live, Poppler, ImageMagick, curl, Git and GitHub CLI. The JSONL file contains selected redacted tool records, not a complete session. Text and data CC BY 4.0; code Apache-2.0.
