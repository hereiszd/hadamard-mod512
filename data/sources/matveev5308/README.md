# Hadamard Matrix of Order 5308

This dataset provides an explicitly verified normalized Hadamard matrix $H$ of order $n = 5308$, i.e., a $5308 \times 5308$ matrix with entries in $\{-1, +1\}$ satisfying

$$H H^{\mathsf{T}} = H^{\mathsf{T}} H = 5308\, I_{5308}.$$

## Files Included

| File | Description | Format |
|---|---|---|
| `H_5308.txt` | Normalized $5308 \times 5308$ Hadamard matrix | Plain text: 5308 lines of 5308 characters (`+` = $+1$, `-` = $-1$), first row and first column all `+` |
| `H_5308.npz` | Identical $5308 \times 5308$ Hadamard matrix | Compressed NumPy archive containing single `int8` array `H` with entries in $\{-1, +1\}$ |
| `verify_H5308.py` | Standalone verification script (Python 3 + NumPy) | Checks format, identity between `.txt` and `.npz`, exact orthogonality ($H H^{\mathsf{T}} = H^{\mathsf{T}} H = 5308 I$), determinant magnitude, and SHA-256 checksums |
| `SHA256SUMS.txt` | SHA-256 cryptographic checksums | Standard `sha256sum` format |

## Quick Independent Verification

Requires Python 3 and NumPy (`pip install numpy`):

```bash
python verify_H5308.py
```

For an explicit pure-`int64` full matrix multiplication check in addition to exact IEEE-754 `float64` BLAS verification:

```bash
python verify_H5308.py --full-int64
```

## Matrix Properties & Checksums

- **Order:** $n = 5308 = 4 \times 1327$
- **Form:** Normalized (row 0 and column 0 consist entirely of $+1$)
- **Orthogonality:** $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 5308 I_{5308}$ (verified exact)
- **Determinant:** $|\det(H)| = 5308^{2654}$ ($\ln|\det(H)| = 22763.27942953$)
- **SHA-256 (`H_5308.txt`):** `c58bf0a7c5a1717e3e4c8de0d57dd335207e530206ea9732f6716e98f072a8b5`
- **SHA-256 (`H_5308.npz`):** `b314c91177daef4b86562bd3f9de9ba55a09993965ca0a28b6e45827595c41ad`
