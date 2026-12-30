# Serial comparison of checked spline rim edits

This is a measurement branch for the design discussion in [SCX #3540](https://github.com/tangency-labs/scx/pull/3540). The benchmark generates all six inputs procedurally. It needs no external models, GUI, renderer or account.

## Run

Use the SCX Rust toolchain, a POSIX shell and Python 3. From the root of this checkout run

```sh
sh benchmarks/rim-comparison/run.sh
```

The script prints a Markdown table of total times in milliseconds. It writes the input stocks, raw TSV rows, output bodies and a surface comparison to the ignored directory `benchmarks/rim-comparison/results`. Supply a different output directory as the first argument to keep more than one run. A relative directory is resolved from the benchmark directory.

For a quick single case, run these two commands from the repository root.

```sh
cargo run --release --locked --manifest-path benchmarks/rim-comparison/Cargo.toml -- shared b-end-cubic
cargo run --release --locked --manifest-path benchmarks/rim-comparison/Cargo.toml -- preview b-end-cubic
```

## Four ways of handling the same two sizes

Each repetition fixes the original body, selection and profile. The two sizes are 0.25 and 0.30 mm. Every edit starts from that original body. There is no mesh, rendering, application adapter, parallel execution, fallback or change to the model tolerance.

| Mode | Construction | Full check |
|---|---|---|
| ordinary | blend per size | fresh check with Scope::Full |
| shared | blend per size | one PreviewChecks session per two steps |
| fresh | prepare a new RimPreview for each size | fresh session for each size |
| preview | prepare one RimPreview per two steps | the same session for both sizes |

Compare shared with preview to give both constructions the same proof reuse opportunity. Compare fresh with preview at 0.30 to isolate the extra effect of keeping the session. The first step includes preparation. Each row is the median of three independent two-step repetitions after a warm-up. Timings use a monotonic wall clock. The build column excludes preparation. The check column includes dispatch and return overhead. The serial executor records the instant the paired proof and empty read begin. Rejected requests stay visible and are never timed as successful operations.

An accepted result must have a proved check without exhaustion. Outside the timer the harness checks created and removed ID sets, the validity of replacement IDs, repeatability of each route's output bytes and change records, and preservation of the input bytes. Each distinct successful output is also decoded and checked again from scratch. These tests do not require two different constructions to make the same number of faces.

The shell script compares output bytes between ordinary and shared, and between fresh and preview, on the external rims. It also samples the new surfaces on both outputs, starting from an 80 by 7 grid per patch, and looks for normal projections inside the other trimmed patches in both directions. Inspect `missed`, `empty`, `over` and `max` in distance.txt. This numerical test cannot prove a global bound or identical topology.

## Inputs and provenance

The selected edges are the complete spline rim of the cap at Z = 24 mm. The rational profile is a radius 4 circle split into two panels. The polynomial profile has four cubic panels and longitudinal X offsets of 0, 2, −3 and 0 mm. The bores reverse the material side in a prism of circumradius 12 mm. The large external case has a rational boss on a 256-sided base extending to Z = −24 mm. Flat-cap bores deliberately exercise the unsupported inner loop.

This snapshot pins the construction code from 96bd1e623. The following public branch heads supply shared kernel changes for a controlled comparison in the same binary.

```text
03d22e9e35b5b6cd62cbb72fb06f0f6f4714752c Certify spline speed and radius together on active control hulls
0e02adbfca9248f1ecf75424aa3c27bee04098a5 Identify the native spline boundary certificate in the source header
e99b81081dfe10e1e742eb8e4a9e101bc75f9432 Account for tight budgets on displaced spherical and conical trims
caeeed5cbc3252becb12c1a0f8487446b482fb55 Bound circular and elliptic edges on spline walls
6da501923fe70e2b13a41200797cf13046a9de7a Resolve trim gap brackets at the requested contact scale
450a12bbe03950295b4f833bbcd2cd1a92c750a6 Merge SCX 0.6 and bound both wall directions along the complete shared rail
bbc530e3b5294e763ef85bfe3ff64c2bfaeafa49 Bound both joint orders together and cover trimmed patches and crossings beyond short edges
66b41ba0608396cb2e4d674484783472e54ca0e9 Exercise edge bounds and trim ordering through the B-rep queries
d70caa1344b65f8e4f450dd1cab0e129b31a8226 Merge SCX 0.6 and charge planar aim ranking and interior scans to the probe share
e00f941797c18d7c02cebe00f0b62d74600229cd Retain turning runs for spline edges on non-spline supports
6a91aab048b47a9aeca428bdd59b11f009bc3596 Bound spline contour crossings on restricted knot spans
```

The combination retains both sets of composition helpers, passes the shared turn data on a radial cache miss and retains both sets of loop tests. There are no changes to scx-blend relative to 96bd1e623. These changes are combined here for measurement only. An individual dependency's contribution cannot be inferred from this comparison.

To time the ordinary path on a separate SCX 0.6 checkout without the preview API, copy only this benchmark directory to the same relative location and use `cargo run --release --no-default-features -- ordinary` inside that directory.
