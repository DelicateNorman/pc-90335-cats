# Recycling the failed cat amplifier

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST), equal contributions. Written partial solution of [PC-90335(b)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90335).

[Seven-page paper](proof.pdf) · [Text and references](submission/proof.md) · [Work log](log.md) · [Selected technical record](trace/actions.jsonl)

For each finite real nonzero amplitude we improve both previous lower bounds taken together. After a failed full-port test we remove a vacuum term to recover one input. A second protocol uses three even measurement outcomes and a choice of which port to sacrifice. We optimize the latter measurement within this family. Equal parities are paired separately, and a martingale bounds the error including all shortage branches. At amplitude 1 the lower bound exceeds 0.15182626 and at 2 it exceeds 0.32623470. No claim of exact optimality or of a high-amplitude limit.

The model comes from [#3033](https://github.com/OpenRSI-Foundation/physics-commons/issues/3033). We use the success test of [Ferrari et al., Prop. 48](https://arxiv.org/abs/2010.00044) and the half tap and two-bin idea from [Titov #3298](https://github.com/OpenRSI-Foundation/physics-commons/issues/3298). See the paper for the precise comparison.

## Reproduce

There is no registered checker for this expert-review question. With Python 3.12.3, mpmath 1.3.0, python-flint 0.9.0, SymPy 1.14.0, and SciPy 1.18.1 run from this directory:

```sh
python3 -B submission/coherent.py
python3 -B submission/table.py
python3 -B submission/audit.py
```

The [saved output](check_output.txt) includes script labels. The coherent-state tests use no Fock cutoff. The direct optimizer is diagnostic; the ball arithmetic brackets and the written inequalities serve different purposes. Assertions must be enabled. To build the PDF with Pandoc and TeX Live, use:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

AI assistance: OpenAI Codex (gpt-6.3-astra xhigh) for research, derivations, testing and drafting. Text and data CC BY 4.0, code Apache-2.0.
