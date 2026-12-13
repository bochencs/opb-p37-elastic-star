# Elastic star — OpenPhysics-Bench 37

The unmodified local checker accepted `submission/star.json` at **L3**, checker
score **41.1352**, graded compactness **0.3943517697645894**. This exceeds the
supplied 0.394345 reference by 0.0000067697645894. The checker uses GM/(Rc²),
not twice that value. Only `submission/` is for judging.

## Verify without compiling

Run from this directory, with `TESTS` pointing to the supplied task's `tests/`:

```sh
export TESTS=../../redteam_audit/hf_openphysics_bench/tasks/elastic-star-compactness/tests
python3 "$TESTS/check.py" submission
python3 -B audit.py submission
```

`check_output.txt` is unchanged stdout from the first command; elapsed time varies.
`audit.py` calls the same checker evaluation and additionally tests the unshifted
acoustic quadratics at every profile node and the exact center. Both use only the
standard library. See `Proof.md` for interpretation and `log.md` for search history.

## Replay the winning search

On the original arm64 macOS host: Apple clang 21.0.0, Python 3.13.13,
NumPy 2.5.5 and SciPy 1.18.1. Keep `TESTS` as above. Use `PY=python3` instead if
the dependencies are installed in the active interpreter.

```sh
PY=../../.venv/bin/python
clang++ -std=c++17 -O3 -pthread -ffp-contract=off -shared -fPIC fast.cpp -o fast.so
mkdir -p scratch
"$PY" -B search.py test
"$PY" -B explore.py 5 scratch/run_
"$PY" -B polish.py scratch/run_p3.npy .12 scratch/polished
"$PY" -B project.py scratch/polished.npy .00001 scratch/replayed
cmp submission/star.json scratch/replayed/star.json
python3 "$TESTS/check.py" scratch/replayed
```

The winning path was repeated from its seed and matched byte-for-byte. The file's
SHA-256 is `c0a0b831e426458af35ce62bb33396237e8875c71bc50b8abd47ec666f87e8cb`.
Floating-point libraries and compiler differences can change SLSQP's path; the
submitted decimals, not a new optimization run, are the portable result.
`explore.py` also accepts seeds 0–6 (use distinct prefixes). Always verify
exported candidates with the official `check.py`.
