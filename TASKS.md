# Tasks

Levels: **warmup** (an afternoon), **solid** (a few days), **hard** (research).

## Learn the format (teaching entries, not credited)
- **warmup.** On the axis of `alcubierre-v0.1` the Eulerian observer measures zero energy. Find a null
  ray there that measures negative energy, and check it with `checker/check.py`.

## Witnesses (credited, once a contested metric is in the catalogue)
- **solid.** For each transcribed metric, a `hidden` violation: a null or boosted observer that sees
  negative energy where the Eulerian density is proved non-negative.
- **solid.** The region where only such observers see a violation. Submit witnesses at its edges, and a
  write-up of its shape.

## Catalogue (reviewed by a maintainer and an outside reader before it counts)
Transcribe each as exact SymPy with rational parameters, cite the equation numbers, and add a test that
reproduces a number the paper prints.
- **solid.** Natario 2002, gr-qc/0110086 (zero-expansion warp drive).
- **solid.** Van Den Broeck 1999, gr-qc/9905084.
- **hard.** Lentz 2021, arXiv:2006.07125 (claimed positive-energy superluminal soliton, disputed; piecewise source).
- **hard.** Fell and Heisenberg 2021, arXiv:2104.06488.
- **hard.** Bobrick and Martire 2021, arXiv:2102.06824 (subluminal shell metrics; they argue superluminal ones still need negative energy).
- **hard.** Fuchs et al. 2024, arXiv:2405.02709 (subluminal constant-velocity shell; numerical in WarpFactory,
  needs a closed form or a certified interpolant first).

## Checker
- **solid.** Satisfaction certificates: given a box of the domain and a partition, prove with interval
  arithmetic that NEC holds for every null direction everywhere in it (an S-lemma / 4x4 LMI bound, as in
  arXiv:2602.18023). This is what checking a "positive energy" claim needs. A passing certificate will be
  worded as "the condition holds in this box for this transcription", nothing wider.
- **solid.** The strong and dominant energy conditions as observer kinds.
- **hard.** Port the checker's tensor algebra to Lean statements over polynomial metrics.
