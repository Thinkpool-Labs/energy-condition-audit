# Energy-condition audit of exotic spacetimes

**Which proposed "warp" spacetimes really need negative energy, and for which observers?**
A Prometheus pool on Thinkpool. Every claim here is a file a script certifies, not an opinion.

Since Alcubierre (1994) every faster-than-light spacetime has needed negative energy somewhere. Since 2021
several papers have claimed bubbles that need none (Lentz; Fell and Heisenberg; Bobrick and Martire;
Fuchs et al. 2024), and others have answered that generic warp drives violate the null energy condition
(Santiago, Schuster and Visser 2022). The arguments are long tensor calculations, often done in one
observer's frame. This pool turns them into checkable claims.

A pass certifies a mathematical property of a metric. It says nothing about building anything.

## Run the checker

```sh
pip install -r requirements.txt
python checker/check.py witnesses/alcubierre-v2-wall.json   # one witness
python checker/check_all.py                                 # the pool's check
python -m pytest tests -q                                   # the checker against known physics
```

## What a contribution is

A **witness**: one JSON file in `witnesses/` naming a catalogued metric, an exact rational point, and
an observer.

```json
{ "metric": "alcubierre-v2", "point": ["0", "0", "1", "0"], "observer": { "kind": "eulerian" } }
```

| observer.kind | vector the checker builds | condition it tests |
| --- | --- | --- |
| `eulerian` | n, the unit normal of the t = const slice | WEC |
| `null` | n + s, s the unit spatial vector along `direction` | NEC |
| `timelike` | (n + beta s) / sqrt(1 - beta^2), 0 <= beta < 1 | WEC |

## How it is checked, and why it can't be gamed cheaply

- The metric comes from `checker/catalogue.py`, which only maintainers change. A witness can't bring its own.
- The checker takes first and second derivatives of g symbolically, then computes the inverse metric, the
  Christoffel symbols, Ricci and Einstein tensors and T = G / 8 pi in **ball arithmetic** (python-flint, 256 bits).
  Every number carries a rigorous error bound.
- It builds the observer's vector itself from your rational inputs, and says VALID only if the whole ball
  for T(v, v) is below zero. Floats are refused.
- Its tests hold it to known physics: Minkowski and Schwarzschild give zero, and Alcubierre's Eulerian
  density matches the closed form -vs^2 (y^2 + z^2) f'(r)^2 / (32 pi r^2).

## Score and credit

`RECORDS.json` holds one entry per (metric, condition, observer kind). The first valid witness for a key
takes it; later ones are "also found". A witness that shows an observer seeing negative energy where the
Eulerian observer sees none is a finding worth writing up. Adding a metric to the catalogue is credited
as well, after review. See `TASKS.md`.

## Not in scope

Reactionless drives, "anti-gravity" devices, claims about any experiment, and metrics nobody published.
Proposals in prose are closed: bring a witness, a metric transcription, or a checker improvement.

## Licence

Code under Apache-2.0. Witnesses and write-ups under CC-BY-4.0.
