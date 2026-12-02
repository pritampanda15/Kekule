<p align="center">
  <img src="assets/kekule-logo.png" alt="Kekulé Logo" width="160" />
</p>

<h1 align="center">Kekulé</h1>

<p align="center">
  <strong>Open-source (MIT), clean-room pure-Rust CHARMM36-compatible ligand parameterization engine, closed-loop QM torsion refiner, CLI, Python module &amp; live WebAssembly app</strong>
</p>

<p align="center">
  <a href="https://pritampanda15.github.io/Kekule/"><img src="https://img.shields.io/badge/Live%20Web%20App-Try%20in%20Browser%20(WASM)-0a84ff?style=for-the-badge" alt="Live Web App" /></a>
</p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License: MIT" /></a>
  <a href="https://github.com/pritampanda15/Kekule/actions/workflows/ci.yml"><img src="https://github.com/pritampanda15/Kekule/actions/workflows/ci.yml/badge.svg" alt="CI" /></a>
  <img src="https://img.shields.io/badge/Rust-1.80%2B-orange.svg" alt="Rust" />
  <img src="https://img.shields.io/badge/CGenFF%205.0%20Typing-92.5%25%20(1%2C649%20RESI)-30d158.svg" alt="92.5% atom typing" />
  <img src="https://img.shields.io/badge/GROMACS%20%E2%86%94%20OpenMM-%E2%89%A40.026%20kJ%2Fmol-bf5af2.svg" alt="GROMACS OpenMM Parity" />
  <img src="https://img.shields.io/badge/1M%20PubChem%20Mols-3.99%20min%20(20.4%20GB%20.itp)-0a84ff.svg" alt="1M PubChem Benchmark" />
</p>

---

## How to Use Kekulé

### 1. Live in Your Browser (Zero Upload, 100% Client-Side Rust WASM)
👉 **https://pritampanda15.github.io/Kekule/**

No installation, no sign-up, and your molecules never leave your machine:
- **Drag & drop** `.mol2`, `.sdf`/`.mol`, `.pdb`, or multi-line **`.smi` / `.smiles`** files — or type any **SMILES** string directly into the left sidebar (built into 2D/3D coordinates in pure Rust, zero RDKit dependency).
- **Inspect interactively** in **3D Orbit** or **2D Skeletal Diagram** mode (Dark & Light Liquid Glass themes):
  - Click any **Dihedral**, **`φ/ψ` Torsion**, **Angle**, **Bond**, or **Improper** to trigger vivid neon highlighting with numbered `1–2–3–4` atom role badges, angle wedges, torsion rotation arcs, and equilibrium callouts.
  - Hover across the **Fourier Torsion Oscilloscope** to scrub $\varphi \in [-180^\circ, +180^\circ]$ and read live $V(\varphi)$ in kcal/mol.
  - Copy the generated **SMILES**, inspect **Hill formula, MW, HBD/HBA, rotatable bonds, and structure health warnings**, and switch between uploaded multi-SDF / multi-SMI ligands with per-ligand **Max Penalty** badges.
- **Export everything in one click**:
  - Single-ligand **`ZIP All`** or multi-ligand **`Batch ZIP`** (with per-ligand folders + `summary.csv`) containing **CHARMM `.str` / `.rtf` / `_charmm.prm` / `.pdb` (CHARMM-GUI.org ready)**, **`.kekule.mol2`**, **GROMACS `.itp` / `.prm` / `.gro` / `topol.top`**, and **OpenMM `.xml`**.
  - One-click **`ORCA Scan`**, **`xTB Scan`**, and **`Refine QM`** directly on every dihedral card.

---

### 2. Local Interactive Web App (`kekule-web`)
Running locally adds **automatic official toppar caching** and **1-click live GFN2-xTB torsion refinement** directly from the browser UI (when `xtb` is installed):

```bash
# 1. Clone and cache the official public CHARMM36 CGenFF 5.0 toppar (~/.cache/kekule/toppar/)
git clone https://github.com/pritampanda15/Kekule.git
cd Kekule
cargo run --release --bin kekule -- fetch-toppar

# 2. Launch the local Liquid Glass web app at http://127.0.0.1:8787
cargo run --release --bin kekule-web
```

---

### 3. Command-Line Interface (`kekule`)
```bash
# Parameterize a file (.mol2, .sdf, .pdb, or .smi)
cargo run --release --bin kekule -- path/to/ligand.sdf --out-dir out_ligand

# Parameterize directly from a SMILES string (+ emit ORCA & GFN2-xTB scan inputs!)
cargo run --release --bin kekule -- "CC(=O)Oc1ccccc1C(=O)O aspirin" --qm-scan --out-dir out_aspirin

# Parameterize a built-in showcase ligand (ethyl_chlorobenzoate, aspirin, caffeine, ibuprofen, chlorobenzene)
cargo run --release --bin kekule -- chlorobenzene --out-dir out_chlb

# Supply your own custom CHARMM36 RTF/PRM files
cargo run --release --bin kekule -- ligand.mol2 --rtf top_custom.rtf --prm par_custom.prm --out-dir out_custom

# Self-validate typing & BCI charge accuracy against all neutral residues in the loaded RTF
cargo run --release --bin kekule -- benchmark
```

#### Generated Outputs (Zero Conversion Scripts Required)
Every run produces 10 simulation-ready files in `--out-dir`:

| File | Target Engine | Highlights |
| :--- | :--- | :--- |
| `<LIG>.str` | CHARMM / CHARMM-GUI / NAMD | Unified toppar stream (`read rtf` + `read param flex`) with `RESI` topology, BCI charges & penalties, `LONEPAIR COLI` halogen $\sigma$-holes, and analogy/QM-fitted `BONDS/ANGLES/DIHEDRALS/IMPROPERS` |
| `<LIG>.rtf` | **CHARMM-GUI.org** / CHARMM / NAMD `psfgen` | Standalone CHARMM36 Residue Topology File (`36 1`, `AUTO ANGLES DIHE`, `RESI`, `ATOM`, `BOND`/`DOUBLE`/`TRIPLE`, `IMPR`, `LONEPAIR COLI`, `PATCHING FIRS NONE LAST NONE`, `END`) for direct ligand upload into CHARMM-GUI PDB Reader / Solution Builder |
| `<LIG>_charmm.prm` | **CHARMM-GUI.org** / CHARMM / NAMD | Standalone CHARMM36 flexible parameter companion (`BONDS/ANGLES/DIHEDRALS/IMPROPERS/END`) for `<LIG>.rtf` (includes analogy & QM-refined Fourier terms) |
| `<LIG>.pdb` | **CHARMM-GUI.org** / CHARMM / NAMD / VMD / PyMOL | Strict 78-column PDB v3.3 coordinate file with exact full-precision Ångström coordinates, exact atom & residue names matching `<LIG>.rtf`, right-justified element symbols, explicit `CONECT` records, and omitted `LP` sites (built automatically via `LONEPAIR COLI`) — zero `.gro → .pdb` conversion distortion |
| `<LIG>.kekule.mol2` | Visualizers / Docking | Sanitized TRIPOS MOL2 with deduplicated atom names, CGenFF types, and exact conserved BCI charges |
| `<LIG>.itp` | **GROMACS** | Native `[ atoms ]`, `[ bonds ]`, topological 1–4 `[ pairs ]`, `funct 5` Urey–Bradley `[ angles ]`, `funct 9` multi-term `[ dihedrals ]`, `funct 2` impropers, `[ virtual_sites2 ]` (`fd2` halogen `LPH`) & `nrexcl=3` `[ exclusions ]` |
| `<LIG>.prm` | **GROMACS** | Standalone `[ atomtypes ]`, CHARMM 1–4 `[ pairtypes ]`, and analogy `[ bondtypes / angletypes / dihedraltypes ]` |
| `<LIG>.gro` | **GROMACS / OpenMM** | Coordinates centered cleanly in a strictly positive cubic box (no PBC wrap artifacts) |
| `<LIG>_topol.top` | **GROMACS** | Ready-to-use `topol.top` `#include` integration snippet |
| `<LIG>.xml` | **OpenMM** | Native `<UseAttributeFromResidue name="charge"/>`, `<AmoebaUreyBradleyForce>`, `<PeriodicTorsionForce>`, periodic `<CustomTorsionForce>` harmonic impropers, `<LennardJonesForce lj14scale="1.0">` (`sigma14`/`epsilon14`), and `<VirtualSite type="average2">` |

---

### 4. Handling High Penalties (`> 50`) — Closed-Loop QM Refinement (`kekule refine`)
Like CGenFF, Kekulé flags substituted parameters with analogy penalties (`< 10` ready to simulate; `10–50` basic validation; `> 50` QM validation recommended). When a ligand has a high-penalty rotatable dihedral, **Kekulé closes the loop automatically**:

```bash
# Option A: Automatically run local GFN2-xTB relaxed scans on every rotatable dihedral >= penalty 50,
# compute the 3D CHARMM36 (QM - MM_rest) residual with ffTK conformational weighting (0–10 kcal/mol),
# fit CHARMM36 Fourier terms (n = 1, 2, 3, 4, 6), set penalty -> 0.0, and rewrite all 7 MD files!
cargo run --release --bin kekule -- refine path/to/ligand.sdf --threshold 50 --steps 18 --out-dir out_refined

# Option B: Import any pre-computed QM scan output from ORCA, xTB, or HPC (xtbscan.log, ORCA .relaxscanact.dat, or 2-col CSV)
cargo run --release --bin kekule -- refine path/to/ligand.sdf --scan-file xtbscan.log --out-dir out_refined
```

In the Web UI, the **High-Penalty Advisor** distinguishes critical rotatable bonds from rigid rings, highlights the offending dihedral on the 3D molecule, and opens the **`Refine QM`** modal — where you can run live local GFN2-xTB or import/paste `xtbscan.log` / ORCA `.dat` / CSV, inspect the live **QM vs. Before vs. Fitted** overlay chart + RMSE (`kcal/mol`), and patch all 7 export files instantaneously.

---

### 5. Python Bindings (`kekule-ff` via PyO3 + `maturin`)
```bash
pip install maturin && (cd crates/kekule-py && maturin develop --release)
```

```python
import kekule_ff

eng = kekule_ff.KekuleEngine.auto_load()
out = eng.parameterize_smiles("CC(=O)Oc1ccccc1C(=O)O aspirin")
print(out.formula, f"{out.molecular_weight:.2f} Da", out.smiles)
print(f"Q_tot = {out.total_charge:+.3f} e | max_param_penalty = {out.max_param_penalty:.1f}")

open("aspirin.itp", "w").write(out.gromacs_itp)
open("aspirin.xml", "w").write(out.openmm_xml)

# Export ORCA / GFN2-xTB torsion scan inputs for the highest-penalty dihedral
qm = out.qm_scan(steps=24)

# Parallel Rayon screening over a multi-record SDF string
stats = eng.batch_sdf(open("library.sdf").read(), emit_itp=False)
```

---

## Benchmarks & Scientific Verification

### 1. Cross-Engine Single-Point Energy Parity (GROMACS ↔ OpenMM `8.5.1`)
Every exported topology — including bonds, angles, CHARMM Urey–Bradley (`funct 5` / `<AmoebaUreyBradleyForce>`), multi-term Fourier dihedrals (`funct 9` / `<PeriodicTorsionForce>`), harmonic impropers (`funct 2` / `<CustomTorsionForce>`), BCI electrostatics, CHARMM 1–4 Lennard-Jones (`[ pairtypes ]` / `<LennardJonesForce>`), collinear `180°` `sp` nitrile/alkyne handling, and collinear halogen $\sigma$-hole virtual sites (`[ virtual_sites2 ]` `fd2` / `<VirtualSite type="average2">`) — matches **between GROMACS and OpenMM `8.5.1` within `≤ 0.026 kJ/mol` (`≤ 0.006 kcal/mol`)** on identical `.gro` coordinates:

| Ligand | Virtual Sites (`LPH`) | GROMACS $E_0$ (kJ/mol) | OpenMM `8.5.1` $E_0$ (kJ/mol) | $\Delta E$ (kJ/mol) |
| :--- | :---: | :---: | :---: | :---: |
| **Aspirin** (`ASPIRI`) | `0` | `-31.9715` | `-31.9850` | **`-0.0135`** |
| **Caffeine** (`CAFF`) | `0` | `+122.8154` | `+122.8001` | **`-0.0153`** |
| **Chlorobenzene** (`CHLB`) | **`1` (`CLGR1` + `LPH`)** | `+50.6212` | `+50.6200` | **`-0.0011`** |
| **Ethyl 4-Chlorobenzoate** (`ECLB`) | **`1` (`CLGR1` + `LPH`)** | `+138.9349` | `+138.9223` | **`-0.0126`** |
| **Ibuprofen** (`IBUP`) | `0` | `+901.7318` | `+901.7060` | **`-0.0257`** |

---

### 2. CHARMM36 CGenFF 5.0 Self-Validation (`kekule benchmark`)
Evaluated across all **1,649 neutral organic model residues** (`35,266` atoms) in official `top_all36_cgenff.rtf`:
- **All-Atom Typing Accuracy:** **`92.50%`** (`32,620 / 35,266` exact CGenFF atom-type matches)
- **Heavy-Atom Typing Accuracy:** **`88.86%`** (`16,257 / 18,296`)
- **BCI Partial Charge Error:** **`MAE = 0.0504 e`** (`RMSE = 0.1039 e`), with exact integer charge conservation

---

### 3. 1,000,000 Real PubChem Molecule Benchmark Study (Speed & Max Penalty)
To test both **virtual-screening throughput** and **max-penalty quality** at million-molecule scale, we downloaded the first **1,000,000 real compounds** from NCBI PubChem (`Compound_000000001_000500000.sdf.gz` through `Compound_001000001_001500000.sdf.gz`, 903 MB compressed) and ran the full 7-stage Rust pipeline — including native GROMACS `.itp` serialization — against official public **CHARMM36 CGenFF 5.0** (`2,331` residues, `1,305` bonds, `6,776` angles, `29,044` dihedral terms, `489` impropers) on a single **12-core laptop (24 GB RAM)**.

#### Headline Throughput Results

| Benchmark Mode | Molecules | Skipped | Pure Rust Time | End-to-End Wall Time *(incl. `.sdf.gz`)* | Average Rate | Peak Warm-Cache Rate | Output Generated |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Full Stages 1–7** *(Parse, Implicit-H, Rings, Kekulé, Typing+LPH, BCI Charges, Bonded Analogy + GROMACS `.itp`)* | **1,000,000** | **0** | **226.13 s** (`3.77 min`) | **239.86 s** (`3.99 min`) | **4,422 mol/s** (`226 µs/mol`) | **13,284 mol/s** (`75 µs/mol`) | **20.39 GB** of `.itp` files |

#### Max-Penalty Quality Distribution Across 1,000,000 Real PubChem Compounds

| Penalty Metric | Exact (`0.0`) | Good (`< 10`) | Fair (`10 – 50`) | High (`> 50`) | Median | Mean | p90 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Max Parameter Penalty** *(bonds, angles, dihedrals, impropers)* | `32,715` (`3.27%`) | **`220,607` (`22.06%`)** | **`526,720` (`52.67%`)** | `252,673` (`25.27%`) | **`34`** | `44.3` | `122` |
| **Max Charge Penalty** *(BCI least-squares)* | `206,511` (`20.65%`) | **`804,081` (`80.41%`)** | `195,919` (`19.59%`) | **`0` (`0.00%`)** | **`2`** | `8.0` | `24` |
| **Combined `max(param, charge)`** | — | **`22.04%`** | **`52.69%`** | `25.27%` | **`34`** | — | — |

- **74.73% (`747,327` molecules)** of all 1,000,000 unfiltered PubChem compounds score **≤ 50** max parameter penalty (`81.06%` mean exact bonded match across `107.48 million` dihedrals).
- **80.41% (`804,081` molecules)** achieve **Good (`< 10`)** max charge penalty (median charge penalty **`2`**).
- **Scale processed:** `42,491,653` atoms, `43,721,779` bonds, `2,556,934` rings, `242,425` halogen $\sigma$-hole virtual sites (`LPH`), and `107,482,447` proper dihedrals.

#### Cache-Warming Throughput Progression (1,000,000 Molecules, Full Stages 1–7 + `.itp`)

| Window (Molecules) | Cumulative Wall Time | Window Throughput | Notes |
| :--- | :---: | :---: | :--- |
| `0 → 106k` | `70.8 s` | `1,503 mol/s` | Cold analogy cache discovering diverse PubChem motifs |
| `205k → 303k` | `136.8 s` | `3,255 mol/s` | Cache warming across common heterocycles |
| `508k → 606k` | `207.3 s` | `6,222 mol/s` | High cache hit rate across bonded quartets |
| `606k → 705k` | `215.7 s` | **11,703 mol/s** | Warm steady state (incl. GROMACS `.itp` serialization) |
| `705k → 803k` | `223.1 s` | **13,284 mol/s** | Peak steady state (~10M molecules in ~12.5 min on 1 laptop) |

#### Reproduce the 1,000,000-Molecule Benchmark Yourself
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

## 7-Stage Pipeline Architecture & Workspace Crates

| Stage | Module | What It Does |
| :---: | :--- | :--- |
| **1** | `graph` + `smiles` | Parses `.mol2`, `.sdf`/`.mol` (V2000), `.pdb`, and **pure-Rust SMILES** (with automatic 2D/3D layout & implicit-H addition); generates SMILES; computes Hill formula, MW, HBD/HBA & health diagnostics. |
| **2** | `rings` (`ringper`) | Discovers elementary SSSR / relevant rings up to size 8, fused ring pairs, and bridgehead junctions (`!RING`). |
| **3** | `resonance` | Perceives Hückel $(4n+2)$ aromaticity (5- and 6-membered heterocycles) and Kekulizes `ar` bonds into explicit single/double orders. |
| **4** | `atom_typing` | Deterministic chemical rule-tree atom typer (`92.50%` exact across 1,649 CGenFF 5.0 residues) + automatic collinear halogen $\sigma$-hole virtual sites (`LPH` on aromatic Cl/Br/I). |
| **5** | `bci` | Fits a sparse regularized least-squares Bond-Charge-Increment matrix $(A^T A + \lambda I)\mathbf{b} = A^T(\mathbf{q}_{\text{RTF}} - \mathbf{q}_{\text{formal}})$ directly from public RTF model compounds, guaranteeing exact integer charge conservation. |
| **6** | `analogy` (`paranalogy`) | O(1) exact parameter lookup + cached, ring-topology-aware analogy search preserving coherent multi-term Fourier dihedral groups (`n = 1..6`), skipping singular $180^\circ$ `sp` dihedrals, plus rotatable torsion ($\varphi, \psi, \chi$) discovery & barrier analysis. |
| **7** | `writers` + `qm` + `refine` | Directly exports **CHARMM `.str`**, **`.kekule.mol2`**, **native GROMACS `.itp` + `.prm` + `.gro` + `topol.top`**, **OpenMM `.xml`**, **ORCA / GFN2-xTB relaxed torsion-scan inputs**, and closed-loop **QM-to-Fourier torsion refitting**. |

### Workspace Crates
- **`crates/kekule-core`** — Pure-Rust library (`KekuleEngine`), SMILES parser/generator + 2D/3D layout, RTF/PRM parsers, thread-safe analogy cache, ORCA/xTB scan exporter, closed-loop Fourier refitter (`refine`), official toppar auto-fetcher, and MD validation tests (`cargo test --workspace`).
- **`crates/kekule-cli`** — Offline CLI (`kekule`) for single files, SMILES, `--qm-scan`, closed-loop `refine`, million-molecule `bench-sdf`, `fetch-toppar`, and `benchmark`.
- **`crates/kekule-web`** — Single-binary Rust (`axum`) local web server (`kekule-web`) with Liquid Glass UI, 3D Orbit + 2D Skeletal Diagram views, interactive $\varphi/\psi/\chi$ torsion overlays, Fourier scrubber, vivid bonded focus, Batch ZIP export, and live local GFN2-xTB refinement.
- **`crates/kekule-wasm`** — `wasm-bindgen` bindings powering **https://pritampanda15.github.io/Kekule/** (including client-side QM scan import & Fourier torsion refitting).
- **`crates/kekule-py`** — Native Python bindings (`kekule-ff` via PyO3 + `maturin`) with Rayon-parallel batch SDF screening, SMILES parameterization, descriptors, and QM scan generation.

---

## License, Attribution & Citations

- **Kekulé Software (Rust Engine, CLI, Python Bindings, WASM & Web UI):** Released under the **[MIT License](LICENSE)**.
- **CHARMM36 / CGenFF 5.0 Force-Field Data:** The public topology and parameter files (`top_all36_cgenff.rtf` and `par_all36_cgenff.prm`) are **not** included in this git repository and are **not** covered by the MIT License. They are developed and maintained by the **MacKerell Lab (University of Maryland School of Pharmacy)** ([mackerell.umaryland.edu/charmm_ff.shtml](https://mackerell.umaryland.edu/charmm_ff.shtml)) and are fetched at runtime (`kekule fetch-toppar`) or during academic demo deployment on GitHub Pages.
  - **Academic / non-profit users:** Free for academic research with citation of the original publications below.
  - **Commercial users:** Please verify licensing terms for CHARMM36/CGenFF parameter files directly with the MacKerell Lab / SilcsBio LLC, or supply your own licensed/open parameter files via `--rtf` / `--prm`.

### References
If you use Kekulé with the CHARMM36 / CGenFF 5.0 parameter files, please cite:
1. K. Vanommeslaeghe, E. Hatcher, C. Acharya, S. Kundu, S. Zhong, J. Shim, E. Darian, O. Guvench, P. Lopes, I. Vorobyov, and A. D. MacKerell Jr., *J. Comput. Chem.* **2010**, 31, 671–690 (`10.1002/jcc.21367`).
2. K. Vanommeslaeghe and A. D. MacKerell Jr., *J. Chem. Inf. Model.* **2012**, 52, 3144–3154 & 3155–3168 (Parts I & II).
3. W. Yu, X. He, K. Vanommeslaeghe, and A. D. MacKerell Jr., *J. Comput. Chem.* **2012**, 33, 2451–2468 (`10.1002/jcc.23067`).
4. A. Croitoru, A. Kumar, J.-C. Lambry, J. Lee, S. Sharif, W. Yu, A. D. MacKerell Jr., and A. Aleksandrov, *J. Chem. Theory Comput.* **2025**, 21, 3044–3065 (`10.1021/acs.jctc.5c00046`).
