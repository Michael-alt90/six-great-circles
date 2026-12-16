# A guide for reviewers

Two questions would help most.

1. Does an earlier result imply the bound with six arbitrary great circles **and their own poles**, any finite number of nodes and signed real weights? A theorem number or a derivation from an older result would be particularly helpful.
2. Do the certificate and the two verifiers establish the two identities on page 2 for every nonzero choice of the normals, including repetitions?

If reporting a counterexample, please give the normals, nodes and weights, explain their support, and check all moments through degree twelve for area measure of total mass one. Provide exact data or a method to turn numerical evidence into a proof. A potential gap in the reasoning is also worth reporting without a counterexample.

## Where to look in the proof

- **Spherical mean.** Check the factor 13!! and how dropping each factor of the squared length of the integration point changes the pairing count. Repeated occurrences of a vector are separate positions.
- **Poles.** Fix label 5. There are six possible source labels to send there, each with 5! permutations of the others. The result is six times the average. Homogeneity then allows either sign and normalization of the pole.
- **Positivity.** Square each polynomial before averaging. The separate product of fourth powers of the six lengths gives strict positivity even if all eight squares vanish.
- **Distinctions.** A fixed family of six planes, uniform arc weights or an assumption that the poles already lie on the circles may prove a special case. Page 3 compares earlier work. The degree-thirteen illustration on page 4 changes the permitted set.

## What the computations establish

[The first route](proof/universal.py) groups products of inner products, integrates by pairing and uses vanishing minors of matrices of inner products in three dimensions. [The second route](checks/cartesian.cpp) expands in coordinates, integrates coordinate powers and omits all the minor identities. Both use the same [data](proof/universal.json). For a fresh implementation, the second route needs the scale, the 158 test terms and their coefficients, and the eight square polynomials and weights.

The coordinate calculation stores two exponents per vector, each in four bits. The total degree for each vector at any one comparison is fixed. It determines the third exponent. The highest degree is twelve, so no exponent reaches sixteen. A local expansion has at most 3^12 terms before combination. Larger coefficients use GMP integers. Sorting the exchangeable labels is legitimate because each monomial stands for its full permutation average. The marked pole is kept separate.

[The example checks](checks/examples.py) do not use the certificate. They evaluate Gaussian sums by polynomial remainders and test the two grids in a monomial basis. They also check the McLaren and Bellet examples and the means entering the deduction from Popov. Checking examples alone cannot establish the universal assertion.

## Contribution record

Michael-alt90 initiated and directed the inquiry into sampling on the sphere. ChatGPT and Codex contributed to problem formulation, proposed proofs, development of the integer certificate, implementation and testing, comparison with prior work, editing and presentation. Complete historical model identifiers are unavailable. These materials support replay of the proof, without attempting to reconstruct every step of the search for coefficients.

This is an AI-assisted preprint awaiting independent review. A separate implementation tests for different errors but shares the input. Please report issues with a page or file reference, the version, the command and the first differing result when relevant. Omit personal information from public reports.
