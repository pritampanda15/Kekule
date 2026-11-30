<p align="center">
  <img src="assets/kekule-logo.png" alt="Kekulé Logo" width="160" />
</p>

<h1 align="center">Kekulé</h1>

<p align="center">
  <strong>Clean-room, pure-Rust 7-stage CHARMM36-compatible ligand parameterization engine &amp; Apple-design motion-graphics Studio</strong>
</p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License: MIT" /></a>
  <img src="https://img.shields.io/badge/Rust-1.80%2B-orange.svg" alt="Rust" />
  <img src="https://img.shields.io/badge/Outputs-CHARMM%20%7C%20GROMACS%20%7C%20OpenMM-30d158.svg" alt="Outputs" />
</p>

---

**Kekulé** is a fast, zero-Python, MIT-licensed small-molecule force-field parameterization engine written in Rust. It implements the published 7-stage molecular perception, rule-based atom typing, sparse least-squares bond-charge-increment (BCI) partial charge assignment, and parallel penalty-weighted analogy search—directly emitting ready-to-simulate **CHARMM**, **native GROMACS** (with `[ virtual_sites2 ]` for halogen $\sigma$-holes, Urey–Bradley `funct 5`, and multi-term Fourier `funct 9` dihedrals—zero conversion scripts required), and **OpenMM** topologies.

It also ships with **Kekulé Studio**, a single-binary Apple-design interactive web UI featuring real-time 60fps 3D motion graphics that visualize all 7 stages as ligands are converted.

---

## 7-Stage Pipeline Architecture

| Stage | Module | What It Does |
| :---: | :--- | :--- |
| **1** | `graph` (`readmol2`) | Parses `.mol2`, `.sdf`/`.mol` (V2000), and `.pdb`; deduplicates atom names; perceives valence, degree, and formal charge. |
| **2** | `rings` (`ringper`) | Discovers elementary SSSR / relevant rings up to size 8, fused ring pairs, and bridgehead junctions (`!RING`). |
| **3** | `resonance` | Perceives Hückel $(4n+2)$ aromaticity (5- and 6-membered heterocycles) and Kekulizes `ar` bonds into explicit single/double orders. |
| **4** | `atom_typing` | Deterministic chemical rule-tree atom typer + automatic collinear halogen $\sigma$-hole virtual sites (`LPH` on aromatic Cl/Br/I). |
| **5** | `bci` | Fits a sparse regularized least-squares Bond-Charge-Increment matrix $(A^T A + \lambda I)\mathbf{b} = A^T(\mathbf{q}_{\text{RTF}} - \mathbf{q}_{\text{formal}})$ directly from public RTF model compounds, guaranteeing exact integer charge conservation. |
| **6** | `analogy` (`paranalogy`) | O(1) exact parameter lookup + `rayon`-parallelized chemical-hierarchy & ring-topology-aware analogy search, preserving coherent multi-term Fourier dihedral groups (`n = 1..6`). |
| **7** | `writers` | Directly exports **CHARMM `.str`**, **`.kekule.mol2`**, **GROMACS `.itp` + `.prm` + `.gro`**, and **OpenMM `.xml`**. |

---

## Workspace Crates

- **`crates/kekule-core`** — Pure-Rust library (`KekuleEngine`), public RTF/PRM parsers, official MacKerell Lab toppar auto-fetcher (`toppar`), and a 1,600+ residue self-validation benchmark (`benchmark`).
- **`crates/kekule-cli`** — High-throughput offline CLI (`kekule`) for single ligands, batch pipelines, toppar caching, and benchmarking.
- **`crates/kekule-studio`** — Single-binary Rust (`axum`) server embedding the Apple-design glassmorphic Studio UI (`kekule-studio`) with 7-stage choreographed 3D motion graphics and a live Fourier torsion oscilloscope.

---

## Quick Start

### 1. Fetch the Official Public CHARMM36 Toppar (Recommended)
Kekulé does **not** redistribute external force-field archives in this repository. Run once to download and cache the public MacKerell Lab CHARMM36 topology & parameter files (`top_all36_cgenff.rtf` and `par_all36_cgenff.prm`, 2,300+ residues & 29,044 dihedrals) into `~/.cache/kekule/toppar/`:

```bash
cargo run --release --bin kekule -- fetch-toppar
```

*(You can also click **Load RTF/PRM → Download & Load Official Public CHARMM36 Toppar** inside Kekulé Studio.)*

### 2. Launch Kekulé Studio (Apple-Design Motion-Graphics UI)
```bash
cargo run --release --bin kekule-studio
```
Open **http://127.0.0.1:8787** in your browser to drop `.mol2` / `.sdf` / `.pdb` ligands, scrub through all 7 animated conversion stages, inspect partial charges & analogy penalties, and download `.str`, `.itp`, `.prm`, `.gro`, `.kekule.mol2`, and `.xml`.

### 3. Run the Offline CLI
```bash
# Parameterize a built-in textbook preset
cargo run --release --bin kekule -- ethyl_chlorobenzoate --out-dir out_eclb --json

# Or parameterize your own ligand (.mol2 / .sdf / .pdb)
cargo run --release --bin kekule -- path/to/ligand.mol2 --out-dir out_ligand

# Run the self-validation benchmark across all neutral residues in the cached RTF
cargo run --release --bin kekule -- benchmark
```

### 4. Run Tests
```bash
cargo test --workspace
```

---

## License & Clean-Room Attribution

- **Code & Studio UI:** Released under the [MIT License](LICENSE).
- **Clean-Room Implementation:** Built strictly from published peer-reviewed algorithms (Vanommeslaeghe & MacKerell, *J. Chem. Inf. Model.* 2012, Parts I & II) and compatible with the publicly distributed CHARMM36 force-field files from the MacKerell Lab (University of Maryland), which users fetch directly at runtime.
