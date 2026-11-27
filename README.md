# Energy-condition audit of exotic spacetimes

**Which published "warp" spacetimes need negative energy, where, and for which observers?**
A Prometheus pool on Thinkpool. A pass here certifies a property of an equation at a point. It is not a
propulsion result, and nothing here is a step toward building anything.

Alcubierre's 1994 spacetime needs negative energy, and so, it has been argued since, does any
faster-than-light warp drive (Santiago, Schuster and Visser 2022; Bobrick and Martire 2021). Separate
claims concern *subluminal* constructions that need none: Lentz 2021 (contested), Fell and Heisenberg 2021,
and the constant-velocity shell of Fuchs et al. 2024. The arguments are long tensor calculations, often in
one observer's frame. This pool turns them into checkable claims, one point at a time.

What a witness can and can't show: it proves that **an energy condition fails** at one point for one
observer. It can never show that a spacetime satisfies the conditions; that needs a certificate over a
whole region, which the checker doesn't do yet (see TASKS.md).

## Run the checker

```sh
pip install -r requirements.txt
python checker/check.py witnesses/alcubierre-v2-wall.json   # one witness
python -I checker/check_all.py                              # the pool's check
python -m pytest tests -q                                   # the checker against known physics
```

## What a contribution is

A **witness**: one new JSON file in `witnesses/` naming a catalogued metric, an exact rational point,
and an observer. Numbers are strings, `"3/4"` or `"-2"`, at most 40 digits each.

```json
{ "metric": "alcubierre-v2", "point": ["0", "0", "1", "0"], "observer": { "kind": "eulerian" } }
```

| observer | vector the checker builds | condition |
| --- | --- | --- |
| `{"kind": "eulerian"}` | n, the unit normal of the t = const slice | WEC |
| `{"kind": "null", "direction": [dx, dy, dz]}` | n + s, s the unit spatial vector along the direction | NEC |
| `{"kind": "timelike", "direction": [...], "beta": "b"}` | (n + b s) / sqrt(1 - b^2), 0 < b < 1 | WEC |

## How it is checked

- The metric comes from `checker/catalogue.py`, which only maintainers change. A witness can't bring its own.
- The checker takes first and second derivatives of g symbolically, then computes the inverse metric,
  Christoffel symbols, Ricci and Einstein tensors and T = G / 8 pi in **ball arithmetic** (python-flint,
  256 bits). Every number carries a rigorous error bound, and VALID means the whole ball for T(v, v) is
  below zero.
- For a null or boosted observer it also computes what the Eulerian observer sees at the same point. A
  violation where the Eulerian density is *proved* non-negative is marked `hidden`: the kind of violation
  a one-frame calculation misses.
- Its tests hold it to known physics: flat space and Schwarzschild give zero, Alcubierre's Eulerian
  density matches its closed form, and an independent SymPy computation of the Einstein tensor agreed
  exactly on Alcubierre, FRW and a random non-diagonal metric in an outside review.
- A transcribed metric is only as right as its transcription, which is why every catalogue entry is
  checked against the paper by a maintainer and an outside reader, with a test reproducing a number the
  paper prints.

## Score and credit

- Alcubierre and the two controls are **teaching entries**: their answers are decades old, so witnesses
  for them are checked but never credited. Use them to learn the format.
- For every other entry, `RECORDS.json` holds one credit per (metric, condition, observer kind, hidden).
  The first valid witness for a key takes it. Credit also goes to whoever transcribes an entry.
- Authorship lives in `RECORDS.json`, which only the host writes. Contributions add files; they never
  change or remove one.

## Not in scope

Reactionless drives, "anti-gravity" devices, claims about any experiment, and metrics nobody published.
Prose proposals are closed: bring a witness, a reviewed transcription, or a checker improvement.

## Work that set no record

Days without a record still count here: add what you tried, how far it got and why it stopped to the attempts log. It earns no record, and it saves the next person the same days. See [ATTEMPTS.md](ATTEMPTS.md).

## Licence

Code under Apache-2.0. Witnesses and write-ups under CC-BY-4.0.
