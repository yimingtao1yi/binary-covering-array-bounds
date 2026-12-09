# The exact value of CAN(3,28,2) and a lower bound for CAN(7,32,2)

Yiming Tao (陶奕名), 9 December 2026. [ORCID](https://orcid.org/0009-0006-7843-4572)

The preprint gives a computer-assisted proof of `CAN(3,28,2) = 20` and `CAN(7,32,2) ≥ 335`. Here `CAN(t,k,2)` is the smallest number of rows in a binary array on `k` columns in which all patterns occur on every choice of `t` columns.

**[Read the preprint (PDF)](https://github.com/yimingtao1yi/binary-covering-array-bounds/blob/main/paper.pdf)** · [Download the verification package](https://github.com/yimingtao1yi/binary-covering-array-bounds/raw/refs/heads/main/verification.zip) · [Exact verification output](https://github.com/yimingtao1yi/binary-covering-array-bounds/blob/main/verification.txt)

## Reproduce the two checks

From the root of this repository or the extracted package, use Python 3.10 or later. The second check also uses a C11 compiler on a little-endian machine.

```sh
python -B strength3/verify_all.py
cc -O2 -std=c11 strength7/verify_counts.c -o verify_counts
python -B strength7/verify_335.py ./verify_counts
```

The first check rules out 19 rows for each possible number of weight-eight columns and verifies the 20-row construction on all 3,276 column triples. The second rules out 334 rows. It enumerates 77,558,760 four-column excess histograms and returns `max_units 1976439488526` with a strict rational contradiction. On Windows, pass the path to the compiled `.exe` in the final command.

## Attribution

Yiming Tao initiated the project and defined its objectives. OpenAI Codex substantially assisted with the derivations, search, implementation, verification and preparation of the manuscript. The matching 20-row construction is due to Christopher Smolen. Its original data file is reproduced byte for byte, and retains its source terms. [Construction](https://github.com/chrispbsmolen/ca-tools/blob/8303539bd4f22e825c9696f69cb12b497410eb24/submissions/smolen-2026-11-t3-orbit-free/HOW.md) · [Array](https://github.com/chrispbsmolen/ca-tools/blob/8303539bd4f22e825c9696f69cb12b497410eb24/table/arrays/CA_20_3_28_2.txt) · [Source data license](https://github.com/chrispbsmolen/ca-tools/blob/main/LICENSE-DATA)

The row-agreement caps in the proof use published covering-array bounds of Irene Hiess and Ludwig Kampel, and of Jose Torres-Jimenez and Idelfonso Izquierdo-Marquez. [Hiess and Kampel](https://arxiv.org/abs/2510.17596) · [Torres-Jimenez and Izquierdo-Marquez](https://doi.org/10.1142/S1793830916500336)

## 中文摘要

对 28 个二元因素，要求任意三个因素的八种取值都出现，最少需要 20 行。Smolen 提供了 20 行构造，本文排除了 19 行。对 32 个二元因素，要求任意七个因素的 128 种取值都出现，本文排除了 334 行，得到至少 335 行的下界。
