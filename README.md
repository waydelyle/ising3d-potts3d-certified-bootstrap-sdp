# Certified lattice-bootstrap SDP bounds for the 3D Ising and three-state Potts models

This archive verifies rational dual witnesses for two classical zero-field ferromagnets on the simple cubic lattice. The [report](REPORT.md) explains the states, proofs, numerical baselines and bibliography. The main results are [45 Ising nearest-neighbor intervals](ising3d/ising3d_nn_summary.csv), [15 other Ising moments](ising3d/ising3d_higher_correlators.csv) and [20 Potts intervals](potts3d/potts3d_summary.csv).

![Ising correlation intervals at tested couplings and comparisons with digitized figures](figures/fig1_ising.png)

The near-critical Ising reference is the exact rational 1108273/5000000 = 0.2216546. It lies 2.6e-8 below the transition estimate 0.221654626(5). Only tested couplings are certified. Pressure claims are discrete. The [Ising plot](figures/fig2_ising_reference.png) and [Potts plot](figures/fig3_potts.png) use numerical strip estimates as comparison axes. Six of eight Darboux uppers lose to those estimates. The Potts interval at one includes the independently checked elementary lower improvement.

## Replay from the archive root

Tested on arm64 macOS with CPython 3.14.8, python-flint 0.9.0, NumPy 2.6.0, Matplotlib 3.11.2 and Apple Clang 21. Use a POSIX shell, a C++17 compiler, Python with lzma support and shasum. The compiler must accept the flags in [replay.py](scripts/replay.py). Set CXX to a compiler executable if needed. Only python-flint is needed from the pinned packages for proof replay. NumPy and Matplotlib support the figures and numerical comparisons.

~~~sh
set -e
unset PYTHONOPTIMIZE
shasum -a 256 -c SHA256SUMS.txt
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B scripts/replay.py --workers 5
.venv/bin/python -B scripts/figures.py
~~~

Installation can use a local wheel cache. After dependencies are installed the replay and plots run offline. Use fewer workers on memory-limited machines. Assertions are required. The replay compiles the orbit helper in a temporary directory and removes it on exit. Regenerating figures replaces the three PNGs, whose bytes can vary with the font and rendering environment.

| Check | Expected result |
|---|---|
| Dual certificates in 320-bit Arb | 346 Ising and 152 Potts pass |
| Darboux pressure records | 4 per model pass, making 506 in total |
| Hostile controls | All 23 altered records rejected |
| Comparisons | 44 digitized figure points and 13 unpublished seed checks pass |
| Monte Carlo diagnostics | 94 chains and 21 pools reconciled with archived bins |

The 256-bit [standalone checker](scripts/standalone.py) is a separate diagnostic for unpacked JSON. A single example follows. The combined replay above supplies the exact archive, dimension, target, side and coupling checks described in Section 2 of the report.

~~~sh
set -e
scratch=$(mktemp -d)
.venv/bin/python -B -c 'import lzma,sys; sys.stdout.buffer.write(lzma.open(sys.argv[1]).read())' ising3d/certs/cheap_J0025_nn_lower.json.xz > "$scratch/example.json"
.venv/bin/python -B scripts/standalone.py "$scratch/example.json"
rm "$scratch/example.json"
rmdir "$scratch"
~~~

## Archive layout

- [Ising endpoints](ising3d/endpoints.csv) and the [Potts manifest](potts3d/manifest.tsv) locate every dual under its model directory. The latter has columns for archive, coupling, side, claim, archive SHA-256 and decoded SHA-256. The [additional Potts grid](potts3d/potts3d_grid_extra.csv) has 56 pairs.
- [Ising payloads](ising3d/payloads.tsv) and [Potts payloads](potts3d/payloads.tsv) bind both the stored archives and decoded JSON bytes. Archive paths in these lists and in Potts child manifests start at the repository root. Child names ending in .json inside pressure proofs identify decompressed payloads. The .xz files contain them in full. For Potts, the companion manifest distinguishes matching basenames in the main and grid directories. Ising children share the parent directory. The original identifier Jc in some archive filenames denotes the rational reference Jstar only.
- [Ising pressure](ising3d/ising3d_free_energy.csv) and [Potts pressure](potts3d/potts3d_free_energy.csv) preserve the raw Darboux results. The [comparison inputs](ising3d/published_benchmarks_full.csv) include all 25 digitized Li and Zhou points. The 17 matched points exclude eight, including low-K widths at or below display resolution.
- [Measured coordinates](ising3d/coordinates.csv) record the paired vector ordinates from Cho et al. Figure 11 and Li and Zhou Figure 5. The replay uses the plotted scales and gauge conversion. [Earlier seed intervals](ising3d/unpublished_seed.csv) are the author's own unpublished baseline. The [simulation summaries](potts3d/potts3d_mc_reference.csv) and [raw bins](potts3d/mc/mc_raw.txt) support statistical checks only.
- All verification inputs are included. Replay evaluates existing witnesses. The numerical searches that found them and the Monte Carlo trajectories are not required or rerun.

## Optional numerical comparisons

The strip estimates and layered trials in Section 4 are floating-point comparisons. The largest strip needs about 750 MB for its state vectors. These programs do not supply interval certificates.

~~~sh
set -e
.venv/bin/python -B scripts/layers.py
scratch=$(mktemp -d)
c++ -std=c++17 -O3 scripts/strips.cpp -o "$scratch/strips"
"$scratch/strips"
rm "$scratch/strips"
rmdir "$scratch"
~~~

See [CITATION.cff](CITATION.cff) for citation metadata and [LICENSE](LICENSE) for the MIT terms.
