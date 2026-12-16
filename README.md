# Six great circles and their poles

**A sharp degree bound for spherical cubature**  
Michael-alt90 · Preprint for review · 16 December 2026 · v1.0.0-rc.1

[Read the five-page paper](Six_Circle_Cubature.pdf) · [Check the proof](proof/universal.json) · [Review questions](REVIEW.md) · [Citation](CITATION.cff) · [Reuse](LICENSE.md)

How much can we learn about a spherical average if every sample must lie on one of six great circles or at a pole of one of those circles? Even with unlimited finite sampling and negative weights, a polynomial of degree twelve can vanish at **every permitted location** while its true average is positive. The proof constructs such a polynomial for each arrangement.

The best possible degree of exactness over all arrangements is **eleven**. Some arrangements can do worse. A classical positive rule on six meridians gives equality. The theorem makes no claim about the smallest number of points.

The restriction on the poles matters. On page 4, replacing those pole pairs with six freely placed opposite pairs lets a 96-point positive rule reach degree thirteen. Moving part of the equatorial weight through 15° cancels the troublesome frequency. The new points lie outside the original support.

## Reproduce the result

Unpack the release and open a terminal in the directory containing this README. Run with Python 3.10 or later and assertions enabled. The default check uses the standard library and requires no network access.

    python3 verify.py

For a second calculation in Cartesian coordinates, use a C++17 compiler named g++ and the GMP development libraries with their C++ bindings. The temporary directory must allow execution. This command also runs the default checks.

    python3 verify.py --full

The last line of a successful run is “All requested checks passed.” The preparation environment used Linux, Python 3.12.16, g++ 14.2.0 and GMP 6.3.0. The programs use integer or rational arithmetic for every mathematical pass or fail decision.

| Check | Expected result |
| --- | --- |
| [Dot products and determinants](proof/universal.py) | All 190 pole and 187 mean coefficients vanish. All eight square coefficients and the scale are positive. |
| [Examples](checks/examples.py) | The 72- and 96-point examples pass 364 and 560 monomial tests respectively. The next even height powers fail. Three earlier special cases are checked separately. |
| [Cartesian expansion](checks/cartesian.py) with [C++ source](checks/cartesian.cpp) | No residual in 24,457 pole groups or 9,915 mean groups. This route uses none of the 211 determinant corrections. |
| [Perturbations](proof/controls.py) | Each verifier rejects increasing the first coefficient by one and, separately, increasing the scale by one. |

The two verification routes share the same proposed polynomial and squares. Counts refer to sums of coefficients, not to sampled sphere arrangements. The checks test the identities. The reasoning that turns them into a theorem is on pages 1–2.

The [integer certificate](proof/universal.json) is an essential part of the proof. Its SHA-256 is

    bd78ae4bb2b6902d989992926d6b67cda0c6eff6d9b04fcbe57b7d22d9e16424

[SHA256SUMS](SHA256SUMS) records the distributed bytes of all other files. Run the verification before changing any file. Expected outputs are in [proof/expected.txt](proof/expected.txt), [checks/examples.txt](checks/examples.txt), [checks/pass.txt](checks/pass.txt), [checks/alter-test.txt](checks/alter-test.txt) and [checks/alter-scale.txt](checks/alter-scale.txt).

## Rebuild the paper

Use a TeX distribution with pdfLaTeX, the AMS packages, Charter, Helvetica, geometry, microtype, xcolor, TikZ, fancyhdr and hyperref. The [source](paper/Six_Circle_Cubature.tex) includes the diagram and bibliography. Run both passes in a separate build directory to preserve the distributed PDF.

    mkdir build
    cd build
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error ../paper/Six_Circle_Cubature.tex
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error ../paper/Six_Circle_Cubature.tex

A different TeX installation may produce different PDF bytes.

## Credit and review

Michael-alt90 directed the inquiry. OpenAI's ChatGPT and Codex tools contributed substantially to the mathematical development, certificate, programs, literature review and writing. See page 5 and [the review guide](REVIEW.md). Independent human scrutiny of the proof and earlier literature is invited. No priority claim is made here.

The paper and data use [CC BY 4.0](LICENSE.md). The Python and C++ files use the [MIT License](LICENSE-MIT).
