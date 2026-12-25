# Planes of prime order with a transitivity and a homology group of index three

**Theorem 1.** Let Π be a projective plane of prime order p that is (P,ℓ)-transitive for a point P on a line ℓ,
and let H be a group of homologies with centre P and axis B (P ∉ B). If |H| ≥ (p−1)/3, then Π is Desarguesian.
The dual statement holds as well (translations in one direction and dilatations with a common affine centre).

**Theorem 2.** Let p ≡ 1 (mod 3) be prime and C the subgroup of index 3 in F_p^*. If x ↦ f(x) − cx is a permutation of F_p
for every c ∈ C ∪ {0}, then f is affine.

**Corollary 3.** For p ≡ 1 (mod 3), an orthomorphism of F_p that is orthogonal to at least (p−4)/3 linear orthomorphisms
is affine or a translate of a quadratic orthomorphism. Examples orthogonal to exactly (p−10)/3 linear
orthomorphisms (p ≥ 13) come from a construction of Stothers (1990, p. 169, with h = 3), so this is within one of best possible. (Stothers
counts the λ for which f(x) + λx is a permutation; the translation into orthomorphisms is ours.) Fear and Wanless (2017) study such
examples as near-linear orthomorphisms of index 3.

Paper: [`paper/main.pdf`](paper/main.pdf) (5 pages).

> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction. Not peer reviewed.

## Relation to known results

- |H| = p−1: Ostrom, Canad. J. Math. 9 (1957), Theorem 9.
- |H| = (p−1)/2: A. B. Evans, J. Geom. 34 (1989) 36–41 (stated there, according to the zbMATH review, in the dual form: translations and a homology of
  order (p−1)/2 with axis ℓ_∞); via Rédei's theorem also in Pott, J. Combin. Des. 1 (1993).
  In the argument here both cases follow from the Rédei–Megyesi theorem alone. Versions of that theorem for functions are in Stothers,
  Glasgow Math. J. 32 (1990) 165–171 (with the case of equality, as in Lovász–Schrijver), and R. J. Evans–Greene–Niederreiter,
  Michigan Math. J. 39 (1992) 405–413 (Stothers, Theorems 2 and 3; Evans–Greene–Niederreiter, Theorem 1; both read, neither treats index 3).
- |H| = (p−1)/3: we did not find this case in the literature we searched (zbMATH Open, the titles of papers citing Evans 1989, the
  reference lists of Chapters 9 and 10 of Evans's 2018 book *Orthogonal Latin Squares Based on Groups*). The texts of Evans 1989,
  Pott 1993, Gács 2003 and the 2018 book were not available to us. The proof uses three known results on the directions determined by p points of AG(2,p):
  Rédei–Megyesi (a non-line determines at least (p+3)/2 directions), Lovász–Schrijver (equality only for the graph of x^((p+1)/2)),
  and Gács, Combinatorica 23 (2003) (otherwise at least 2(p−1)/3 + 1 directions when p ≡ 1 mod 3).
  The step beyond these is to exclude the Lovász–Schrijver example, which is done with the Weil bound for p > 25 and by computer for p = 7, 13, 19.
- The statement of Gács's theorem was checked through the abstract of his paper, Gács–Lovász–Szőnyi (2008) Result 1.2(ii)
  and De Beule's survey (arXiv:1409.6960) Theorem 2.4; the full text of the 2003 paper was not available to us.
- We found no earlier application of Gács's theorem to homologies or orthomorphisms; the literature search did not include MathSciNet,
  and zbMATH could only be searched partly.
- For index 6 the analogue of Theorem 2 is false (non-affine examples for p = 13 and 19), and for index ≥ 4 the same method would need
  a directions theorem beyond Gács's bound, which is not known.

## Reproducing the computations

```
cd code
g++ -O2 -o missing-slopes-search missing-slopes-search.cpp
./missing-slopes-search 3 7 79 0 e3.out     # index 3, p <= 79
./missing-slopes-search 4 5 41 0 e4.out     # index 4, p <= 41
./missing-slopes-search 5 11 31 0 e5.out
./missing-slopes-search 6 13 19 0 e6.out
python moebius-check.py 110
```

- `code/missing-slopes-search.cpp` (C++, GCC or Clang) — lists all f with f(0) = 0 such that f − c·id is a permutation for all c in
  C ∪ {0}, C the subgroup of index e. This checks Theorem 2 directly for small p, without the theorems on directions.
  Outputs: `code/missing-slopes-search-e3.out` … `-e6.out`. A line `total sols=S linear=L expected_linear=E` with S = L = E means that
  only the linear solutions exist.
- `code/moebius-check.py` (Python 3) — checks that no ρ ∈ PGL(2,p) maps {0, ∞} ∪ C into the nonzero squares (Lemma 6), and the variant
  without 0 (Remark 7), for p ≡ 1 mod 3, p ≤ 109. Output: `code/moebius-check.out` (count 0 = no such ρ; the nonzero count for p = 7 in the
  variant is expected and not used).
- Paper: `cd paper && pdflatex main.tex && pdflatex main.tex`.

## License

Text and papers: CC BY 4.0. Code: MIT (`code/LICENSE`). See `LICENSE`.
