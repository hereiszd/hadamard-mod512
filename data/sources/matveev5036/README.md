# Hadamard Matrix of Order 5036

This dataset provides an explicitly verified normalized Hadamard matrix $H$ of order $n = 5036$, i.e., a $5036 \times 5036$ matrix with entries in $\{-1, +1\}$ satisfying

$$H H^{\mathsf{T}} = H^{\mathsf{T}} H = 5036\, I_{5036}.$$

## Files Included

| File | Description | Format |
|---|---|---|
| `H_5036.txt` | Normalized $5036 \times 5036$ Hadamard matrix | Plain text: 5036 lines of 5036 characters (`+` = $+1$, `-` = $-1$), first row and first column all `+` |
| `H_5036.npz` | Identical $5036 \times 5036$ Hadamard matrix | Compressed NumPy archive containing single `int8` array `H` with entries in $\{-1, +1\}$ |
| `verify_H5036.py` | Standalone verification script (Python 3 + NumPy) | Checks format, identity between `.txt` and `.npz`, exact orthogonality ($H H^{\mathsf{T}} = H^{\mathsf{T}} H = 5036 I$), determinant magnitude, and SHA-256 checksums |
| `SHA256SUMS.txt` | SHA-256 cryptographic checksums | Standard `sha256sum` format |

## Quick Independent Verification

Requires Python 3 and NumPy (`pip install numpy`):

```bash
python verify_H5036.py
```

For an explicit pure-`int64` full matrix multiplication check in addition to exact IEEE-754 `float64` BLAS verification:

```bash
python verify_H5036.py --full-int64
```

## Matrix Properties & Checksums

- **Order:** $n = 5036 = 4 \times 1259$
- **Form:** Normalized (row 0 and column 0 consist entirely of $+1$)
- **Orthogonality:** $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 5036 I_{5036}$ (verified exact)
- **Determinant:** $|\det(H)| = 5036^{2518}$ ($\ln|\det(H)| = 21464.35710102$)
- **SHA-256 (`H_5036.txt`):** `28bb4a4ca2b51666e6a71e9f6e9b11d303c691c83666e68a0ab4c5db2daa63e1`
- **SHA-256 (`H_5036.npz`):** `9a228c7f6ad5e145d7d51ddd7486b06b25df9e37ea89f19e47c9880bf8b4c4f9`
