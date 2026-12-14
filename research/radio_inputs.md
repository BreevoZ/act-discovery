# Radio tables for testing ACT mask associations

14 December 2026 · [Protocol](lattice_radio_plan.md) at 8355fb4, fixed before either table was downloaded. No ACT centers were passed to a remote service.

The following two public gzip tables came from NASA HEASARC via HTTPS. The file size, ETag, last modified date and range support were checked with HEAD. Both GET requests used their exact version in If-Match and returned the expected bytes with no additional encoding. Hashes below are computed on the original compressed payload at first use and fixed for later comparisons. They are local reproducibility checks, without an independent upstream signature.

| Input | Download URL | UTC reservation | Compressed bytes | Stream bytes after decompression |
|---|---|---|---:|---:|
| [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) | [HEASARC table](https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_sumss.tdat.gz) | 05:31:26 | 10,401,763 | 28,967,657 |
| [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) | [HEASARC table](https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_nvss.tdat.gz) | 05:31:28 | 96,545,678 | 260,201,873 |

```text
1abdea743c5b71435fdf280ab7bd71fff2f397e1a22c031ef9da4fcc9d7a9d57  heasarc_sumss.tdat.gz
56f919cf39b33bb9ecc84af7597f3aec13e5a9f58d9d366cddbe8b23dc8c51f9  heasarc_nvss.tdat.gz
```

The [reader](../src/actx/radio_inputs.py) stores the versioned file information separately to preserve the old signature inputs. Two receipts and the matching zero-byte adjustments went to the existing locked transfer ledger. On the research machine both gzip files are in data/raw. Keep them in place. Only use offline validation here.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 32 -- python -B -m actx.radio_inputs
```

For a **fresh** installation on a separate machine, account for prior transfers and use the same module with `--acquire` under the [disk interlock](storage.md) with 256 MiB reserved. Existing files must pass length, SHA-256 and gzip integrity checks. Retain interrupted transfers. Do not discard receipts or overwrite a changed input. The acquisition path opens only the two version-pinned URLs. No files from an archive are executed.
