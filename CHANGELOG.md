# Changelog

## [0.2.1]

- Retain Rust 1.85 compatibility in the CNA run-length scan.

- Preserve gene-column alignment after dropping incomplete genomic annotations, regardless of DataFrame index labels.
- Reject expression matrices whose gene count differs from the annotation table.

## [0.2.0] - 2026-04-20

### Changed
- MSRV is Rust 1.85 and the edition is 2024.
- `pyo3` 0.22 → 0.28, `numpy` 0.22 → 0.28, `thiserror` 1 → 2.
- The Python FFI returns `np.bool_` arrays from `find_cnas` with no `u8`
  intermediate and no Python-side `.astype(bool)` cast.

### Added
- `find_cnas` parallelised per gene via `ndarray::Zip::par_for_each`.
- `assign_cnas_to_cells` parallelised per cell via rayon; output order is
  deterministic (cells ascending, gains before losses, position ascending).
- Sparse-aware `extract_from_anndata`: coordinate-annotation filtering is
  applied to the sparse matrix first, so dense materialisation is limited
  to annotated genes. A warning appears if the post-filter dense size exceeds
  ~4 GB.
- `evaluate()` is an O(n_inferred + n_truth) chrom-and-label bucket sweep and
  no longer uses a nested `iterrows` loop.
- `genome_line()` plot: `np.lexsort` replaces the O(n²) `list.index` reindex.
- CI runs `cargo fmt --check` and `cargo clippy -D warnings`. The Python job
  skips tests marked `integration`.
- End-to-end integration test against the Tirosh 2016 oligodendroglioma
  dataset shipped with the inferCNV R package (opt-in via
  `pytest -m integration`).
- Criterion benchmarks (`benches/pipeline.rs`) covering each stage and
  the full end-to-end pipeline at 500 x 2000 and 2000 x 10000.
- `benchmarks/compare.py`: apples-to-apples wall-clock comparison of
  `CNAInferrer.fit`, direct `_core` FFI, a pure-numpy reference, and
  `infercnvpy.tl.infercnv`. Default data source is the real Tirosh 2016
  oligodendroglioma matrix (broadinstitute/infercnv extdata); `--synth`
  swaps in a parameterised synthetic matrix for size sweeps.
- `ndarray` moves from 0.16 to 0.17 to match the `numpy 0.28` dependency.
  Cargo.lock is gitignored and CI resolved 0.17 from numpy while Cargo.toml
  pinned 0.16.

### Fixed
- The README authorship section is a single acknowledgement, and the MSRV
  badge and citation year match the codebase.

## [0.1.1] - prior

See git history.
