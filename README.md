# Continuous Quantum Split-State Non-Malleable Codes from Plain LWE

Qian Peng and Peiwei Wu · Version 1.0.0 · January 1, 2027

Correspondence goes to Qian Peng at <qianpeng@student.unimelb.edu.au>.

## Result

One encoding supports two submissions and, more generally, every prescribed
polynomial horizon. For each public capacity, the same code works for every
shorter horizon. Both shares have equal length, recovery is exact, and the
aggregate rate approaches one. The assumption is plain quantum-secure
decisional LWE. No common reference string or quantum random oracle is used.

The split machines retain local quantum memory. The decoder consumes each
submission and stops at the first rejection. The observer gets the joint
ordered record, the stop time, and the reference, optionally together with
the final left memory. A controller can send a total of O(log λ) command
bits on a fixed schedule, or use any efficiently enumerable polynomial-size
set of command histories including timing and destinations.

A single fixed parameter family that handles all polynomial horizons
simultaneously remains open. Unrestricted feedback of decoded outputs,
pooled final workspaces, and resubmission of decoded codewords are outside
the theorem.

## Reproduce the finite checks

From this directory, run the following command with Python 3. The verifier
uses only the standard library and a fixed pseudorandom seed.

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

A successful run prints eight lines beginning with `PASS`, then
`All finite checks passed.`, and exits with status 0. Failed checks raise
exceptions. Counting and discrete field operations are exact. The tolerance
for floating-point comparisons is 2 × 10⁻¹⁰.

| Group | What the verifier checks |
| --- | --- |
| Parameters | Bit budgets and exact rational grid sampling |
| Extraction | Graph intersections, signs, advice separation, and both update schedules |
| Permutation | Feistel inversion, balanced fibers, repeated points, and interpolation |
| Side information | Entangled local maps, a guessing measurement, and the row support threshold |
| Transfer | Two-return Pauli averaging, local factorization, and noncommuting filters |
| Classical messages | Label shifts, binary characters, and a three-date stopped distribution |
| Quantum messages | Binary matrix orbits, a retained reference, a Bell projection, and key reuse |
| Stopping | Failure subtraction, retained coherence, and total probability |

These checks cover finite identities and examples. They do not instantiate
the asymptotic extractor, establish LWE hardness, or independently certify
the theorem.

## Reading the manuscript

[main.tex](main.tex) contains the complete proofs and an inline bibliography.
No separate bibliography or figure files are required.

| Sections | Contents |
| --- | --- |
| 1–2 | Security experiment, rate, prior work, assumption, and parameters |
| 3–4 | Multi-output extraction with quantum side information and an exactly sampled header |
| 5–6 | Spectral filter, joint prefix comparison, and stopping-time telescoping |
| 7–9 | Polynomial AMD, classical and quantum simulators, and interactive feedback |
| 10–12 | State identities, sharp bounds, and finite verification |

The right header needs at least (r + 1)ℓ bits for the stated joint row
condition when (r + 1)δ < 1 and there are at least r + 1 rows. This limits
the proof method. For exact quantum recovery, statistical privacy of both
shares imposes an asymptotic aggregate rate of at most 1/2. The classical
construction has statistical individual privacy. The quantum construction
uses computational individual privacy.

## Citation and license

Use [CITATION.cff](CITATION.cff) for this release. The deposit metadata is
in [.zenodo.json](.zenodo.json). The [MIT License](LICENSE) applies.

The one-shot companion paper is Q. Peng and P. Wu,
[Plain-LWE Zero-CRS Rate-Approaching-One Quantum Split-State Non-Malleable Codes](https://doi.org/10.5281/zenodo.25861506),
Zenodo, January 1, 2027. Its [concept DOI](https://doi.org/10.5281/zenodo.25861505)
groups versions of that companion paper.
