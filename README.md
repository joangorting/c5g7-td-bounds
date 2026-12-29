# c5g7-td-bounds v1.0.0 RC1

Continuous-time power bounds for **all 17 two-dimensional exercises of OECD/NEA C5G7-TD Phase I, Part A** on the **reflected 1,056-fuel-pin quarter-core**.

The certified continuous-time solution of the stated M1 collision-probability semi-discrete Metzler ODE `(1/v) phi' = Sigma_t (T Q - phi)` gives a maximum all-time upper/lower power ratio bounded by **1.006398432336**. All 10,340 pieces passed the optimized directed checker. All five step cases are below 1.005. All twelve ramps are below 1.01. The observable is total fuel fission rate divided by its critical initial value on the closed interval [0,10] seconds.

[Paper](paper/main.pdf) · [All results](archive/results.csv) · [Extrema](archive/extrema.csv) · [Static study](study/static.csv) · [Time study](study/refinement.csv) · [Search dossier](literature/README.md)

## Interpretation

The quasi-static instantaneous-current MOC closure retains the local 1/v inventory. It has 18,690 scalar fluxes and 8,480 scaled inventories for eight delayed families, including four chambers. All 96 guides are explicit. The initial k bracket is [1.181599400294, 1.181599400297], about 0.417% below MCNP. The nominal TD0-2 M1 and M4 one-second powers differ by 1.36% relative to M4. Published readings carry roughly ±0.01 uncertainty. The Rattlesnake system is named diffusion, so that comparison needs caution. The paper includes the misses.

The finite-flight diagnostic shifts attenuation by s/v. Six-decimal TD0-2 powers at 1 s are 0.487415 and 0.487413. These differ in the last displayed digits. At 1 ms they are 0.789861 and 0.787888, and at 1 μs they are 0.999517 and 0.999824. The certificate is specific to the stated ODE. Geometry and nuclear data errors, angular storage, continuum transport, feedback and physical safety conclusions are outside its scope.

## Local replay

Run `./verify_all.sh` from the distribution. No network access is needed with the tool and package caches available. All generated files go in a temporary directory. The default checks the 17 archives, rebuilds the starting witness, runs the Lean gates and live numerical checks on TD0-1, TD0-2, TD1-1, TD2-2 and TD3-4, tests negative controls twice and rebuilds the paper twice. Use `./verify_all.sh --full-17` for live regeneration of all 17. Timings depend on contention. There is no four-core time guarantee.

* The tested environment is Darwin arm64, Apple clang 21, C++17 with blocks and Grand Central Dispatch, Bash, shasum and Darwin time. Each process uses single-threaded BLAS. The sweep partitions work into eight fixed stripes. OMP_NUM_THREADS does not control Dispatch. The script runs two live pipelines concurrently.
* Use CPython 3.12.16 with model/requirements.txt. Set PYTHON to its absolute path. With no override the script tries python3 or builds a temporary environment from the local uv cache in offline mode. Plain python3 is also used for standard-library audits.
* Provide leanprover/lean4:v4.36.0 including leanchecker, leanexport, nanoda_bin and con-ron in LEAN_TOOLCHAIN_BIN or the usual pinned elan toolchain bin directory. Provide Tectonic 0.17.0 with cached packages. SOURCE_DATE_EPOCH is set to 1700000000 for both builds.
* The manifest checks the entire file inventory, including the paper. Compare its SHA-256 with the independent build summary. A manifest is an integrity check relative to an authenticated digest. An archive-only check verifies arithmetic and stored receipts. It cannot replace regeneration of the state stream.

## What is checked

The initial binary file contains three doubles (lower and upper q, anchor), four 18,690-entry test vectors, then the 27,170-component center. Binary data use little-endian binary64. Each exercise directory contains the material and characteristic digests, the SHA-256 of the initial frame followed by one hash per piece, the envelope and resource receipts. A frame after the initial state contains the signed 64-bit right endpoint in picoseconds and five state vectors. The previous last vector supplies control zero. The first pair of hashes covers the initial state and first piece separately. Only two short samples are retained in scratch space for extra checks.

For any row, s = (10^12 t - a_ps)/(b_ps - a_ps). Evaluate the six lo coefficients and six hi coefficients in the quintic Bernstein basis and divide by 10^12. At a switch either adjacent row encloses the same state. The ratio column is a running upper bound scaled by 10^12. The local and cumulative budgets are scaled by 10^15. The extrema file includes endpoint witness times, without a claim about exact maximizing times.

The checker evaluates the full positive sweep independently from the solver. Constant phases use signed Bernstein residuals. Changing optical depths use real analytic attenuation, interval arithmetic, rationally bounded interpolation constants and an explicit Cauchy remainder. The supplementary sanitizer check covers the initial tests and first piece for each exercise. Arb verifies the common root and initial box and recomputes all six state controls of a complete piece per case, using the first step piece or the first restored-material piece for ramps. Arb shares the pinned binary factors. It does not duplicate the analytic ramp proof. The optimized checker covers every piece.

Lean proves an abstract continuous comparison theorem under scalar order laws, a fine positive Euler mesh and a uniform derivative modulus, plus barrier, Bernstein, chain and ratio lemmas and rational regressions. Real instantiation, differentiation identities, mesh construction, root analysis, interpolation estimates, binaries and witness files remain outside Lean. The paper audit checks all seven numeric table bodies, named macros, archived data, plot generation and selected scope phrases. It does not verify arbitrary prose or validate readings from published plots.

## Status and credit

This is a local release candidate. An independent Linux x86-64 replay and external review are outstanding. The current build uses Darwin libraries and requires byte identity on the recorded environment. No claim of independent cross-platform replication is made. The optional numerical study has its own instructions and memory profile in study/README.md.

Anders Houlberg (Research Lead, Ainders), with Joan, Anton and Gemini in the wider research project. AI-assisted research included implementation, calculations, Lean formalization and drafting. The search was limited and, to our knowledge, did not identify equivalent checked continuous bounds for this exercise set. See literature/README.md for access limits. MIT covers the original software and manuscript. Benchmark and literature sources retain their respective attribution and terms.
