# Sample run on the synthetic six-body set

Ryzen 9 3950X, Linux x86-64, Rust 1.100.0, release, one pinned logical CPU. Each pair of sizes starts with a new session. One warm-up and three measured repetitions per pair. All times in milliseconds. The [run instructions](README.md) define the four columns. Rejections are reported separately from successful times.

| Case | Operation | mm | ordinary | shared | fresh | preview |
|---|---|---:|---:|---:|---:|---:|
| b-hole-rat-4 | Round | 0.25 | 566.10 | 566.23 | prepare_rejected | prepare_rejected |
| b-hole-rat-4 | Round | 0.30 | 576.62 | 555.17 | prepare_rejected | prepare_rejected |
| b-hole-rat-4 | Chamfer | 0.25 | 213.98 | 212.93 | prepare_rejected | prepare_rejected |
| b-hole-rat-4 | Chamfer | 0.30 | 213.52 | 211.39 | prepare_rejected | prepare_rejected |
| b-hole-cubic-4 | Round | 0.25 | 439.27 | 425.83 | prepare_rejected | prepare_rejected |
| b-hole-cubic-4 | Round | 0.30 | 452.80 | 442.27 | prepare_rejected | prepare_rejected |
| b-hole-cubic-4 | Chamfer | 0.25 | 1243.76 | 1228.24 | prepare_rejected | prepare_rejected |
| b-hole-cubic-4 | Chamfer | 0.30 | 1041.31 | 1027.50 | prepare_rejected | prepare_rejected |
| b-hole-rat-256 | Round | 0.25 | 586.15 | 587.57 | prepare_rejected | prepare_rejected |
| b-hole-rat-256 | Round | 0.30 | 595.73 | 574.97 | prepare_rejected | prepare_rejected |
| b-hole-rat-256 | Chamfer | 0.25 | 238.31 | 238.15 | prepare_rejected | prepare_rejected |
| b-hole-rat-256 | Chamfer | 0.30 | 238.21 | 222.63 | prepare_rejected | prepare_rejected |
| b-end-rat | Round | 0.25 | 562.06 | 564.27 | 10.92 | 10.86 |
| b-end-rat | Round | 0.30 | 565.41 | 558.82 | 10.91 | 10.49 |
| b-end-rat | Chamfer | 0.25 | 207.00 | 211.88 | 10.25 | 10.37 |
| b-end-rat | Chamfer | 0.30 | 206.02 | 207.57 | 10.24 | 9.98 |
| b-end-cubic | Round | 0.25 | 450.19 | 447.30 | 16.68 | 16.49 |
| b-end-cubic | Round | 0.30 | 257.84 | 261.71 | 16.65 | 16.17 |
| b-end-cubic | Chamfer | 0.25 | 1263.26 | 1274.82 | 18.67 | 17.77 |
| b-end-cubic | Chamfer | 0.30 | 1096.55 | 1098.75 | 19.04 | 17.81 |
| b-end-rat-256 | Round | 0.25 | 588.00 | 582.21 | 31.52 | 31.62 |
| b-end-rat-256 | Round | 0.30 | 587.48 | 564.64 | 31.45 | 18.01 |
| b-end-rat-256 | Chamfer | 0.25 | 228.58 | 228.74 | 30.85 | 30.88 |
| b-end-rat-256 | Chamfer | 0.30 | 228.20 | 213.82 | 30.84 | 17.19 |

## Cost of building and checking the external rims

Medians of individual stages can differ slightly from the median total. Ratios divide the corresponding median total times.

| Case | Operation | mm | Shared build | Shared check | Preview prep | Preview build | Preview check | Shared / preview | Fresh / preview |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| b-end-rat | Round | 0.25 | 25.69 | 538.62 | 0.10 | 3.03 | 7.73 | 51.98 | 1.01 |
| b-end-rat | Round | 0.30 | 25.70 | 532.97 | 0.00 | 3.01 | 7.49 | 53.25 | 1.04 |
| b-end-rat | Chamfer | 0.25 | 126.67 | 85.21 | 0.10 | 1.51 | 8.76 | 20.44 | 0.99 |
| b-end-rat | Chamfer | 0.30 | 122.59 | 84.98 | 0.00 | 1.51 | 8.47 | 20.80 | 1.03 |
| b-end-cubic | Round | 0.25 | 52.90 | 394.46 | 0.19 | 3.99 | 12.30 | 27.12 | 1.01 |
| b-end-cubic | Round | 0.30 | 50.50 | 211.15 | 0.00 | 4.01 | 12.16 | 16.19 | 1.03 |
| b-end-cubic | Chamfer | 0.25 | 668.05 | 597.48 | 0.19 | 5.96 | 11.61 | 71.72 | 1.05 |
| b-end-cubic | Chamfer | 0.30 | 630.49 | 466.17 | 0.00 | 6.10 | 11.71 | 61.70 | 1.07 |
| b-end-rat-256 | Round | 0.25 | 26.75 | 555.46 | 0.10 | 3.35 | 28.18 | 18.41 | 1.00 |
| b-end-rat-256 | Round | 0.30 | 26.94 | 537.71 | 0.00 | 3.32 | 14.62 | 31.34 | 1.75 |
| b-end-rat-256 | Chamfer | 0.25 | 124.48 | 104.20 | 0.10 | 1.83 | 28.94 | 7.41 | 1.00 |
| b-end-rat-256 | Chamfer | 0.30 | 122.63 | 91.19 | 0.00 | 1.83 | 15.36 | 12.44 | 1.79 |

## Numerical comparison

The script found 0 missed projections, 0 empty sampled patches and 0 samples over the model approximation threshold among 19040 probes on the external results. The largest sampled distance was 3.52856e-06 mm. Equal body bytes were verified within each method when changing only session reuse. The two constructions may choose different face splits. This sampling does not establish exact equivalence.
