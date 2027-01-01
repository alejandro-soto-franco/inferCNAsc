# inferCNAsc

![Rust · Single-cell RNA](https://img.shields.io/badge/Rust-Single--cell%20RNA-26675f?style=flat-square)

Infer candidate copy number changes from single-cell RNA sequencing data. The Rust code smooths expression within each chromosome and groups consecutive gene calls into regions for each cell. The Python interface reads AnnData and handles annotation and plotting.

[Installation](#installation) · [Python](#python) · [Benchmarks](#benchmarks)

<img src="docs/readme/example.png" alt="One Ryzen laptop run took 0.032 s for the direct call, 0.111 s for the wrapper, 0.547 s for NumPy and 1.134 s for infercnvpy." width="610">

One local run per implementation on 184 cells and 10,338 genes. The wrapper includes data preparation. The infercnvpy algorithm differs from the other three. [Figure source](docs/readme/example.tex)

<details>
<summary>Packages, documentation and build status</summary>

[![crates.io](https://img.shields.io/crates/v/infercnasc.svg)](https://crates.io/crates/infercnasc)
[![docs.rs](https://docs.rs/infercnasc/badge.svg)](https://docs.rs/infercnasc)
[![PyPI](https://img.shields.io/pypi/v/infercnasc.svg)](https://pypi.org/project/infercnasc/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![CI](https://github.com/alejandro-soto-franco/inferCNAsc/actions/workflows/ci.yml/badge.svg)](https://github.com/alejandro-soto-franco/inferCNAsc/actions)
[![MSRV](https://img.shields.io/badge/MSRV-1.85-blue.svg)](Cargo.toml)

</details>

## Installation

```bash
pip install infercnasc
```

Wheels are built for Linux x86_64/aarch64, macOS universal2 and Windows x86_64
against the abi3-py310 stable ABI of Python. One wheel serves Python 3.10 and
later.

For the Rust API:

```toml
[dependencies]
infercnasc = "0.2"
```

No feature flags are needed for the native Rust API.

## Python

```python
from infercnasc import CNAInferrer
import infercnasc.plot as icplot

inferrer = CNAInferrer.from_anndata(adata)

inferrer = CNAInferrer(window_size=50).fit(expression_matrix, gene_df)

cnas = inferrer.cna_df()
icplot.cna_matrix(inferrer)
```

`gene_df` is a DataFrame with columns `gene`, `chrom`, `start`, `end`.
`infercnasc.io.annotate_genes(gene_ids)` fetches these from Ensembl with a
local `requests-cache` backing store.

Sparse `AnnData.X` is supported. Coordinate-annotation filtering runs on the
sparse matrix first, and the dense matrix is built only for the genes that
remain after annotation.

## Rust

```rust
use infercnasc::{smooth_expression, find_cnas, assign_cnas_to_cells, InferError};

let smoothed = smooth_expression(&expression, &chroms, window_size)?;
let (gains, losses) = find_cnas(&smoothed, z_score_threshold);
let cnas = assign_cnas_to_cells(
    &gains, &losses, &chroms, &starts, &ends, &gene_names, min_region_size,
);
```

`smooth_expression` returns `Result<Array2<f64>, InferError>`. `find_cnas` and
`assign_cnas_to_cells` are infallible.

## Pipeline

1. Gene annotation. The Ensembl REST API resolves gene identifiers to genomic
   coordinates, and responses are cached under the platform cache directory.
2. Smoothing. A sliding-window mean runs along each chromosome and resets at
   chromosome boundaries. Columns are processed in parallel.
3. CNA calling. Per-gene z-scores are computed across cells. Entries above
   `+z_threshold` are gains and entries below `-z_threshold` are losses.
   Zero-variance genes are skipped.
4. Region assembly. Consecutive flagged genes on the same chromosome are
   merged into `CnaRecord` regions by a parallel per-cell run-length scan.
   Runs shorter than `min_region_size` are dropped.

## Benchmarks

End-to-end pipeline (smoothing, calling and region assembly) on public tumour
scRNA-seq data: the Tirosh 2016 oligodendroglioma dataset shipped with the
inferCNV R package (184 cells x ~10,000 annotated genes). A synthetic matrix
with a planted chr1 loss shows scaling at larger sizes. The timings come from
a single local run on a Ryzen laptop.

| implementation                | Tirosh (184 x 10,338) | synth (2000 x 10,000) |
|-------------------------------|----------------------:|----------------------:|
| `_core` direct FFI call       |              0.032 s  |              0.62 s   |
| `CNAInferrer.fit` (wrapper)   |              0.111 s  |              0.84 s   |
| `infercnvpy.tl.infercnv`      |              1.134 s  |              1.95 s   |
| pure-numpy reference          |              0.547 s  |             (skip)    |

`_core` direct is the plain FFI call. `CNAInferrer.fit` adds the coordinate
filter, DataFrame sort and DataFrame assembly around it. `infercnvpy.tl.infercnv`
uses a different algorithm (log fold-change on sparse windows) and is the
nearest published Python comparator. The pure-numpy reference reimplements the
per-chromosome cumulative-sum smoothing and z-score as a control for the
algorithm itself.

Reproduce:

```bash
python benchmarks/compare.py                  # real Tirosh data
python benchmarks/compare.py --synth --cells 2000 --genes 10000
cargo bench --no-default-features             # native Rust criterion
```

## Evaluation

```python
metrics = inferrer.evaluate(simulated_df)
# {"true_positives": ..., "precision": ..., "recall": ..., "f1": ...}
```

Matching is any-overlap on genomic coordinates within the same chromosome
and label. A chromosome-and-label-indexed bucket sweep gives O(n_inferred +
n_truth) time.

## Acknowledgements

Raeann Kalinowski and Amy Liu developed a Python prototype with the author as a
2025 course project at Johns Hopkins. This repository is an independent rewrite
and has no affiliation with that coursework.

## Licence

MIT
