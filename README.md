<p align="center">
  <img src="assets/kekule-logo.png" alt="Kekulé Logo" width="160" />
</p>

<h1 align="center">Kekulé</h1>

<p align="center">
  <strong>Clean-room, pure-Rust 7-stage CHARMM36-compatible ligand parameterization engine &amp; live WebAssembly web app</strong>
</p>

<p align="center">
  <a href="https://pritampanda15.github.io/Kekule/"><img src="https://img.shields.io/badge/Live%20Web%20App-Try%20in%20Browser%20(WASM)-0a84ff?style=for-the-badge" alt="Live Web App" /></a>
</p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License: MIT" /></a>
  <img src="https://img.shields.io/badge/Rust-1.80%2B-orange.svg" alt="Rust" />
  <img src="https://img.shields.io/badge/1M%20PubChem%20Mols-4.5%20min%20(20.4%20GB%20.itp)-30d158.svg" alt="1M PubChem Benchmark" />
  <img src="https://img.shields.io/badge/Outputs-CHARMM%20%7C%20GROMACS%20%7C%20OpenMM-bf5af2.svg" alt="Outputs" />
</p>

---

### Try It Live in Your Browser (Zero Upload, 100% Client-Side Rust WASM)
👉 **https://pritampanda15.github.io/Kekule/**

Drop any `.mol2`, `.sdf`, or `.pdb` ligand directly into the browser — **Kekulé** runs compiled Rust (`481 KB` WebAssembly) completely locally on your machine with **3D Orbit + 2D Skeletal Diagram** views, real-time 7-stage conversion motion graphics, dark & light themes, and instant downloads for **CHARMM `.str`**, **native GROMACS `.itp` / `.prm` / `.gro`**, **`.kekule.mol2`**, and **OpenMM `.xml`**. Your molecules never leave your browser.

---

## 1,000,000 Real PubChem Molecule Benchmark Study

To test Kekulé at true virtual-screening scale, we downloaded the first **1,000,000 real compounds** from NCBI PubChem (`Compound_000000001_000500000.sdf.gz` through `Compound_001000001_001500000.sdf.gz`, 903 MB compressed) and ran the full 7-stage Rust pipeline against the official public **CHARMM36 CGenFF 5.0** parameter set (`2,331` residues, `1,305` bonds, `6,776` angles, `29,044` dihedral terms, `489` impropers) on a single **12-core M4 Pro laptop (24 GB RAM)**.

### Headline Results

| Benchmark Mode | Molecules | Skipped | Pure Rust Time | End-to-End Wall Time *(incl. `.sdf.gz` decompression)* | Average Throughput | Peak Warm-Cache Throughput | Generated Output |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Stages 1–6** *(Parse, Rings, Kekulé, Typing+LPH, BCI Charges, Bonded Analogy)* | **1,000,000** | **0** | **249.17 s** (`4.15 min`) | **262.74 s** (`4.38 min`) | **4,013 mol/s** (`249 µs/mol`) | **9,733 mol/s** (`103 µs/mol`) | Full in-memory topology |
| **Stages 1–7** *(Full Pipeline + Native GROMACS `.itp` Serialization)* | **1,000,000** | **0** | **256.79 s** (`4.28 min`) | **270.21 s** (`4.50 min`) | **3,894 mol/s** (`257 µs/mol`) | **9,250+ mol/s** (`108 µs/mol`) | **20.43 GB** of `.itp` files |

### Chemistry Scale Processed Across 1,000,000 PubChem Compounds
- **42,487,510 atoms** typed & charged with exact integer charge conservation
- **43,717,636 bonds** perceived & Kekulized
- **2,556,934 rings** perceived (SSSR, fusion & Hückel $4n+2$ aromaticity)
- **242,425 halogen $\sigma$-hole virtual sites** (`LPH` / GROMACS `[ virtual_sites2 ]`) inserted automatically
- **107,482,328 proper dihedrals** assigned via exact O(1) lookup + cached ring-topology-aware analogy search

### Cache-Warming Throughput Progression (1,000,000 Molecules, Stages 1–6)

| Window (Molecules) | Cumulative Wall Time | Window Throughput | Notes |
| :--- | :---: | :---: | :--- |
| `0 → 106k` | `73.6 s` | `1,448 mol/s` | Cold analogy cache discovering diverse PubChem motifs |
| `205k → 303k` | `142.1 s` | `3,121 mol/s` | Cache warming across common heterocycles |
| `508k → 606k` | `218.3 s` | `5,650 mol/s` | High cache hit rate across bonded quartets |
| `606k → 705k` | `228.9 s` | **9,274 mol/s** | Warm steady state |
| `705k → 803k` | `239.0 s` | **9,733 mol/s** | Peak steady state (~10M molecules in ~17 min on 1 laptop) |

### Reproduce This Benchmark Yourself
```bash
# 1. Cache the official public CHARMM36 toppar
cargo run --release --bin kekule -- fetch-toppar

# 2. Download public PubChem SDF chunks (~300 MB each)
curl -fsSLO https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/CURRENT-Full/SDF/Compound_000000001_000500000.sdf.gz
curl -fsSLO https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/CURRENT-Full/SDF/Compound_000500001_001000000.sdf.gz
curl -fsSLO https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/CURRENT-Full/SDF/Compound_001000001_001500000.sdf.gz

# 3. Stream & parameterize 1,000,000 real molecules (with full GROMACS .itp generation)
cargo run --release --bin kekule -- --limit 1000000 --emit-itp bench-sdf Compound_*.sdf.gz
```

---

## 7-Stage Pipeline Architecture

| Stage | Module | What It Does |
| :---: | :--- | :--- |
| **1** | `graph` (`readmol2`) | Parses `.mol2`, `.sdf`/`.mol` (V2000), and `.pdb`; deduplicates atom names; perceives valence, degree, and formal charge. |
| **2** | `rings` (`ringper`) | Discovers elementary SSSR / relevant rings up to size 8, fused ring pairs, and bridgehead junctions (`!RING`). |
| **3** | `resonance` | Perceives Hückel $(4n+2)$ aromaticity (5- and 6-membered heterocycles) and Kekulizes `ar` bonds into explicit single/double orders. |
| **4** | `atom_typing` | Deterministic chemical rule-tree atom typer + automatic collinear halogen $\sigma$-hole virtual sites (`LPH` on aromatic Cl/Br/I). |
| **5** | `bci` | Fits a sparse regularized least-squares Bond-Charge-Increment matrix $(A^T A + \lambda I)\mathbf{b} = A^T(\mathbf{q}_{\text{RTF}} - \mathbf{q}_{\text{formal}})$ directly from public RTF model compounds, guaranteeing exact integer charge conservation. |
| **6** | `analogy` (`paranalogy`) | O(1) exact parameter lookup + cached, ring-topology-aware analogy search preserving coherent multi-term Fourier dihedral groups (`n = 1..6`). |
| **7** | `writers` | Directly exports **CHARMM `.str`**, **`.kekule.mol2`**, **native GROMACS `.itp` + `.prm` + `.gro`** (with `[ virtual_sites2 ]`, `funct 5` Urey–Bradley, `funct 9` dihedrals), and **OpenMM `.xml`**. |

---

## Workspace Crates

- **`crates/kekule-core`** — Pure-Rust library (`KekuleEngine`), public RTF/PRM parsers, thread-safe analogy cache, official toppar auto-fetcher, and 1,600+ residue self-validation benchmark. Compiles natively and to `wasm32-unknown-unknown`.
- **`crates/kekule-cli`** — High-throughput offline CLI (`kekule`) for single ligands, million-molecule streaming `.sdf.gz` benchmarks (`bench-sdf`), toppar caching (`fetch-toppar`), and accuracy validation (`benchmark`).
- **`crates/kekule-web`** — Single-binary Rust (`axum`) local web server (`kekule-web`) with 3D Orbit + 2D Skeletal Diagram motion-graphics UI and dark/light themes.
- **`crates/kekule-wasm`** — `wasm-bindgen` bindings powering the live zero-backend GitHub Pages web app at **https://pritampanda15.github.io/Kekule/**.

---

## Quick Start (Local)

```bash
# Fetch official public CHARMM36 toppar into ~/.cache/kekule/toppar/
cargo run --release --bin kekule -- fetch-toppar

# Launch local interactive 3D/2D web app at http://127.0.0.1:8787
cargo run --release --bin kekule-web

# Parameterize any ligand from the command line
cargo run --release --bin kekule -- path/to/ligand.mol2 --out-dir out_ligand

# Run unit tests
cargo test --workspace
```

---

## License, Attribution & Citations

- **Kekulé Software (Rust Engine, CLI, WASM & Web UI):** Released under the **[MIT License](LICENSE)**.
- **CHARMM36 / CGenFF 5.0 Force-Field Data:** The public topology and parameter files (`top_all36_cgenff.rtf` and `par_all36_cgenff.prm`) are **not** included in this git repository and are **not** covered by the MIT License. They are developed and maintained by the **MacKerell Lab (University of Maryland School of Pharmacy)** ([mackerell.umaryland.edu/charmm_ff.shtml](https://mackerell.umaryland.edu/charmm_ff.shtml)) and are fetched at runtime (`kekule fetch-toppar`) or during academic demo deployment on GitHub Pages.
  - **Academic / non-profit users:** Free for academic research with citation of the original publications below.
  - **Commercial users:** Please verify licensing terms for CHARMM36/CGenFF parameter files directly with the MacKerell Lab / SilcsBio LLC, or supply your own licensed/open parameter files.

### References
If you use Kekulé with the CHARMM36 / CGenFF 5.0 parameter files, please cite:
1. K. Vanommeslaeghe, E. Hatcher, C. Acharya, S. Kundu, S. Zhong, J. Shim, E. Darian, O. Guvench, P. Lopes, I. Vorobyov, and A. D. MacKerell Jr., *J. Comput. Chem.* **2010**, 31, 671–690 (`10.1002/jcc.21367`).
2. K. Vanommeslaeghe and A. D. MacKerell Jr., *J. Chem. Inf. Model.* **2012**, 52, 3144–3154 & 3155–3168 (Parts I & II).
3. W. Yu, X. He, K. Vanommeslaeghe, and A. D. MacKerell Jr., *J. Comput. Chem.* **2012**, 33, 2451–2468 (`10.1002/jcc.23067`).
4. A. Croitoru, A. Kumar, J.-C. Lambry, J. Lee, S. Sharif, W. Yu, A. D. MacKerell Jr., and A. Aleksandrov, *J. Chem. Theory Comput.* **2025**, 21, 3044–3065 (`10.1021/acs.jctc.5c00046`).
