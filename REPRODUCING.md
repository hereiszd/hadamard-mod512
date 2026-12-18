# Reproducing the modulo 512 result

[Project](README.md) · [Paper](paper/zenodo/mod512.pdf) · [Certificate index](CERTIFICATES.md) · [Proof and scope in Chinese](updates/2026-12-18-all64.md)

Run from the repository root with Python assertions enabled. The reference environment used Python 3.14, NumPy 2.3.4, Pillow 12.0.0 and OR-Tools 9.15.6755. The first checks use only the standard library.

## 1. Check the last seven orders offline

~~~sh
python -B -S tools/verify_last_seven.py
python -B -S tools/audit_last_corners.py
python -B -S tools/index_certificates.py
~~~

The first command reconstructs the packed rows and columns and compares their hashes and inner-product distributions. The original receipts cover 592,614,378 unordered pairs on each side. The verifier exploits the group structure to compute those distributions. The second command checks the corner progressions for residues 332, 428 and 492. The third checks the 48 published receipts and their [index](CERTIFICATES.md) for consistency. It reads histograms and does not reconstruct matrices. The seven-order [standalone archive](results/last_seven_mod512_20261218.zip) supports the first command only.

## 2. Restore the external inputs

In a fresh virtual environment, install the dependencies and restore the 347 PNGs and two compressed text files listed in the [Math74 manifest](results/math74_external_20261218.json).

~~~sh
python -m pip install -r requirements.txt
python -B tools/restore_math74.py --download
~~~

For an offline run, replace the second command with the command below. Supply a flat directory containing the files named in the manifest.

~~~sh
python -B tools/restore_math74.py --from-dir PATH_TO_MATH74_FILES
~~~

The restoration script checks SHA-256 hashes. A successful run reports 349 external files. If an upstream file changes, retain the manifest and obtain the matching version. See the [source inventory](data/sources/README.md) for attribution and licences.

## 3. Reconstruct the explicit modular witnesses

~~~sh
python -B -S tools/verify_breakthroughs.py --records results
python -B -S tools/verify_multigroup.py
~~~

The first verifier includes order 15164, which requires the restored order-2876 PNG. The second handles all 20 multi-group constructions. Together they cover the 48 orders in the [index](CERTIFICATES.md). The seven orders in step 1 are included in those 48.

## 4. Audit the reduction

~~~sh
python -B tools/audit_final_coverage.py
python -B tools/audit_research.py > replay.json
python -c "import json; from pathlib import Path; a,b=[json.loads(Path(p).read_bytes()) for p in ('replay.json','results/audit_20261218_all64.json')]; assert a==b; print('Audit matched')"
~~~

Use a UTF-8 shell for output redirection. The coverage audit checks 64 classes, 1422 prefix orders, the 1476-order earlier list and both Gram conditions for the last seven witnesses. Its [phase record](results/finite_coverage_20261218.json) lists the starting orders for all 1517 phases. The research audit also checks source hashes, proof dependencies and historical controls. On the reference inputs it reports 64 complete residues and zero missing witnesses.

To regenerate the ledger in a disposable checkout, run `python -B tools/reduction.py` before step 4. This writes to `results/`. Preserve the Git line-ending rules because several receipts contain byte-level hashes.

The proof for multiples of eight uses [Yum’s theorem](https://github.com/syumdev/hadamard-mod256/tree/76f228771f04fbf4e9e55e0a1e58b6225d49d74f). These programs check computations and dependencies. They neither formally prove the cited theorems nor establish the ordinary Hadamard conjecture.

## Downloads and integrity

The [existing GitHub release](https://github.com/hereiszd/hadamard-mod512/releases/tag/v0.1-draft) contains the paper, its source archive, the supplementary evidence and the independent seven-order archive. Use the [release checksums](paper/zenodo/SHA256SUMS.txt) with the four original download names. The source archive contains the [TeX file](paper/zenodo/mod512.tex). The supplementary evidence is a separate distribution with its own README and restoration script. Follow its instructions when working outside this repository.
