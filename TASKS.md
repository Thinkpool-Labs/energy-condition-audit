# Tasks

Levels: **warmup** (an afternoon), **solid** (a few days), **hard** (research).

## Witnesses
- **warmup.** Find a null ray that sees negative energy on the axis of `alcubierre-v0.1`, where the
  Eulerian observer measures exactly zero. (Hint: look along the direction of motion.)
- **warmup.** A timelike observer, beta < 1, for whom `alcubierre-v0.1` breaks the WEC at a point where
  the Eulerian density is zero.
- **solid.** For each catalogued metric, the region where only boosted observers see a violation. Submit
  witnesses at its edges, and a write-up of its shape.

## Catalogue (reviewed by a maintainer and an outside reader before it counts)
Transcribe each as exact SymPy with rational parameters, cite the equation numbers, and add a test that
reproduces a number the paper prints.
- **solid.** Natario 2002, gr-qc/0110086 (zero-expansion warp drive).
- **solid.** Van Den Broeck 1999, gr-qc/9905084.
- **hard.** Lentz 2021, arXiv:2006.07125 (claimed positive-energy soliton; piecewise source).
- **hard.** Fell and Heisenberg 2021, arXiv:2104.06488.
- **hard.** Bobrick and Martire 2021, arXiv:2102.06824 (shell metrics).
- **hard.** Fuchs et al. 2024, arXiv:2405.02709 (constant-velocity shell; numerical in WarpFactory,
  needs a closed form or a certified interpolant first).

## Checker
- **solid.** Satisfaction certificates: given a box of the domain and a partition, prove with interval
  arithmetic that NEC holds for every null direction everywhere in it (an S-lemma / 4x4 LMI bound, as in
  arXiv:2602.18023). This is what a "positive energy" claim needs, and the checker can't do it yet.
- **solid.** The strong and dominant energy conditions as observer kinds.
- **hard.** Port the checker's tensor algebra to Lean statements over polynomial metrics.
