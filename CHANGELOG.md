# Changelog

## [2025-11-01] Code Safety and Correctness Improvements

### Core Algorithm Fixes
- **Fixed incorrect class references**: Replaced all `ClassCountCalculator` and `GeneralClassCountCalculator` internal references with direct `V2N` and `VKN` class calls for consistency and correctness.
- **Fixed Specht character computation**: Corrected the character value retrieval in `specht_decomposition.py` to properly access the `character` property instead of non-existent `to_character().values()` method.

### Input Validation
- **Added parameter validation**: 
  - `V2N.compute_character_table(n)` now validates `n >= 1`
  - `VKN.compute_character_table(n, k)` now validates `n >= 1` and `k >= 2`
  - Raises `ValueError` with clear messages for invalid inputs.

### Numerical Safety
- **Added division-by-zero protection**: All factorial computations (`group_order`) are now validated to prevent zero division errors.
- **Added NaN/Inf detection**: Specht decomposition now validates computed multiplicities for `NaN` and `Inf` values, raising `ValueError` if detected.
- **Added negative value checks**: Trivial multiplicity and Specht multiplicities are validated to ensure non-negative results, preventing invalid mathematical outputs.

