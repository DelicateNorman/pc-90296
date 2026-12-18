# PC-90296 | Optimal symmetric Werner–Holevo mixtures from matchings

[Question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2869) · [Paper (PDF)](proof.pdf) · [Source and references](submission/proof.md) · [Work log](log.md) · [Outputs](check_output.txt)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions, 50% each for supervision and computational resources. Research, proof, verification, code and writing with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** Let $d=2m-1\ge3$. An ordinary real Hadamard of order $m$ and a symmetric or skew one of order $2m$ give an exact basis of $dm$ symmetric unitaries. In channel terms, the required number of reversible branches reaches the Choi rank. The pair phases can be chosen locally for any partition into near-perfect matchings.

- Theorem A gives an infinite family for every odd part of $d+1$, with an explicit doubling bound. It also yields every $d\equiv7\pmod 8$ through 1327 using the order tables [5,6]. An application of Kolpakov [7, Corollary 7] gives composite examples in short intervals. Those two applications use recent preprints; the explicit family includes its own account of the finite construction from [7].
- Theorem B characterizes equality within a fixed matching partition. When an order-$m$ real Hadamard is impossible, at least $dm+m$ terms are necessary **within that model**. This does not rule out unrestricted bases. The all-odd-dimensional question remains open here.

## Reproduction

No official checker is specified. The mathematical proof and its dependencies are in the paper. Optional diagnostics use Python 3.12.3 with its standard library. Run from this directory with assertions enabled:

~~~sh
python3 -IBS submission/check.py
python3 -IBS submission/exact.py
~~~

[check.py](submission/check.py) checks integer sign identities and anticorrelation cancellations for the appendix. It also constructs both types of bases in dimensions 3, 7 and 15 with relabeled pairings. It checks the full matrices, their Hilbert–Schmidt Gram and the Choi sum directly, with entrywise tolerance $10^{-11}$. Last digits may vary across platforms.

[exact.py](submission/exact.py) checks a **factored** example in dimension 255 with 32,640 terms. It certifies all edges, the sign matrix, profile moduli and Gram, and within-group inner products by integer calculations. It uses the two-by-two unitary identity in §3 instead of forming every dense matrix. To see the parameterization, divide the two equations $a^2+2ag=d$ and $2ag+dg^2=1-g^2$ in §4 by $g^2$. Then $z=a/g$ solves $z^2=2(d-1)z+d(d+1)$ with $z>0$, and $1/g^2=2z+d+1$. The script also requires three deliberately altered inputs to be rejected. Neither script verifies external censuses or replaces an existence theorem.

Build the PDF with Pandoc and TeX Live (newtx and sourcesanspro):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Selected UTC events](trace/actions.jsonl) include literature searches, technical drafts, corrections, tests and excerpts of outputs. Descriptions are edited, outputs abridged, private paths and unrelated work omitted. Empty output means no retained text. The final proof supersedes all preliminary excerpts, including the initial diagonal parameter.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
