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
  <img src="https://img.shields.io/badge/CGenFF%205.0%20Typing-92.5%25%20(1%2C649%20RESI)-30d158.svg" alt="92.5% atom typing" />
  <img src="https://img.shields.io/badge/1M%20PubChem%20Mols-3.99%20min%20(20.4%20GB%20.itp)-0a84ff.svg" alt="1M PubChem Benchmark" />
  <img src="https://img.shields.io/badge/Verified-GROMACS%20%7C%20OpenMM%208.5-bf5af2.svg" alt="GROMACS & OpenMM Verified" />
</p>

---

### Try It Live in Your Browser (Zero Upload, 100% Client-Side Rust WASM)
👉 **https://pritampanda15.github.io/Kekule/**

Drop any `.mol2`, `.sdf`, or `.pdb` ligand — or type any **SMILES** string directly — into the browser. **Kekulé** runs compiled Rust WebAssembly completely locally with a translucent **Liquid Glass UI**, **3D Orbit + 2D Skeletal Diagram** views, interactive **φ / ψ / χ rotatable torsion depictions**, vivid bonded parameter highlighting, real-time 7-stage conversion motion graphics, dark & light themes, **one-click ORCA / GFN2-xTB torsion scans**, and **Batch ZIP** exports for **CHARMM `.str`**, **native GROMACS `.itp` / `.prm` / `.gro` / `topol.top`**, **`.kekule.mol2`**, and **OpenMM `.xml`**. Your molecules never leave your browser.

---

## 1,000,000 Real PubChem Molecule Benchmark Study (Speed & Max Penalty)

To evaluate both **virtual-screening throughput** and **parameter analogy quality (max penalty)** at true million-molecule scale, we downloaded the first **1,000,000 real compounds** from NCBI PubChem (`Compound_000000001_000500000.sdf.gz` through `Compound_001000001_001500000.sdf.gz`, 903 MB compressed) and ran the full 7-stage Rust pipeline — including native GROMACS `.itp` generation — against the official public **CHARMM36 CGenFF 5.0** parameter set (`2,331` residues, `1,305` bonds, `6,776` angles, `29,044` dihedral terms, `489` impropers) on a single **12-core M4 Pro laptop (24 GB RAM)**.

### Headline Throughput Results

| Benchmark Mode | Molecules | Skipped | Pure Rust Time | End-to-End Wall Time *(incl. `.sdf.gz`)* | Average Rate | Peak Warm-Cache Rate | Output Generated |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Full Stages 1–7** *(Parse, Implicit-H, Rings, Kekulé, Typing+LPH, BCI Charges, Bonded Analogy + GROMACS `.itp`)* | **1,000,000** | **0** | **226.13 s** (`3.77 min`) | **239.86 s** (`3.99 min`) | **4,422 mol/s** (`226 µs/mol`) | **13,284 mol/s** (`75 µs/mol`) | **20.39 GB** of `.itp` files |

### Max-Penalty Quality Distribution Across 1,000,000 Real PubChem Compounds

Following the standard CGenFF penalty interpretation (`< 10` good / ready to simulate; `10–50` fair / basic validation recommended; `> 50` high / QM validation recommended):

| Penalty Metric | Exact (`0.0`) | Good (`< 10`) | Fair (`10 – 50`) | High (`> 50`) | Median | Mean | p90 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Max Parameter Penalty** *(bonds, angles, dihedrals, impropers)* | `32,715` (`3.27%`) | **`220,607` (`22.06%`)** | **`526,720` (`52.67%`)** | `252,673` (`25.27%`) | **`34`** | `44.3` | `122` |
| **Max Charge Penalty** *(BCI least-squares)* | `206,511` (`20.65%`) | **`804,081` (`80.41%`)** | `195,919` (`19.59%`) | **`0` (`0.00%`)** | **`2`** | `8.0` | `24` |
| **Combined `max(param, charge)`** | — | **`22.04%`** | **`52.69%`** | `25.27%` | **`34`** | — | — |

- **74.73% (`747,327` molecules)** of all 1,000,000 unfiltered PubChem compounds score **≤ 50** max parameter penalty (`81.06%` mean exact bonded match across `107.48 million` dihedrals!).
- **80.41% (`804,081` molecules)** achieve **Good (`< 10`)** max charge penalty (median charge penalty **`2`**).

### Chemistry Scale Processed Across 1,000,000 PubChem Compounds
- **42,491,653 atoms** typed & charged with exact integer charge conservation
- **43,721,779 bonds** perceived & Kekulized
- **2,556,934 rings** perceived (SSSR, fusion & Hückel $4n+2$ aromaticity)
- **242,425 halogen $\sigma$-hole virtual sites** (`LPH` / GROMACS `[ virtual_sites2 ]`) inserted automatically
- **107,482,447 proper dihedrals** assigned via exact O(1) lookup + cached ring-topology-aware analogy search

### Cache-Warming Throughput Progression (1,000,000 Molecules, Full Stages 1–7 + `.itp`)

| Window (Molecules) | Cumulative Wall Time | Window Throughput | Notes |
| :--- | :---: | :---: | :--- |
| `0 → 106k` | `70.8 s` | `1,503 mol/s` | Cold analogy cache discovering diverse PubChem motifs |
| `205k → 303k` | `136.8 s` | `3,255 mol/s` | Cache warming across common heterocycles |
| `508k → 606k` | `207.3 s` | `6,222 mol/s` | High cache hit rate across bonded quartets |
| `606k → 705k` | `215.7 s` | **11,703 mol/s** | Warm steady state (incl. GROMACS `.itp` serialization) |
| `705k → 803k` | `223.1 s` | **13,284 mol/s** | Peak steady state (~10M molecules in ~12.5 min on 1 laptop) |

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

## Self-Validation & Live MD Engine Verification (GROMACS & OpenMM)

### 1. CHARMM36 CGenFF 5.0 Self-Validation (`kekule benchmark`)
Evaluated across all **1,649 neutral organic model residues** (`35,266` atoms) in official `top_all36_cgenff.rtf`:
- **All-Atom Typing Accuracy:** **`92.50%`** (`32,620 / 35,266` exact CGenFF atom-type matches)
- **Heavy-Atom Typing Accuracy:** **`88.86%`** (`16,257 / 18,296`)
- **BCI Partial Charge Error:** **`MAE = 0.0504 e`** (`RMSE = 0.1039 e`), with exact integer charge conservation

### 2. Cross-Engine Single-Point Energy Parity (GROMACS ↔ OpenMM `8.5.1`)
Every exported topology — including bonds, angles, CHARMM Urey–Bradley (`funct 5` / `<AmoebaUreyBradleyForce>`), multi-term Fourier dihedrals (`funct 9` / `<PeriodicTorsionForce>`), harmonic impropers (`funct 2` / `<CustomTorsionForce>`), BCI electrostatics, CHARMM 1–4 Lennard-Jones (`[ pairtypes ]` / `<LennardJonesForce>`), and collinear halogen $\sigma$-hole virtual sites (`[ virtual_sites2 ]` `fd2` / `<VirtualSite type="average2">`) — matches **between GROMACS and OpenMM `8.5.1` within `≤ 0.026 kJ/mol` (`≤ 0.006 kcal/mol`)** on identical `.gro` coordinates:

| Ligand | Virtual Sites (`LPH`) | GROMACS $E_0$ (kJ/mol) | OpenMM `8.5.1` $E_0$ (kJ/mol) | $\Delta E$ (kJ/mol) |
| :--- | :---: | :---: | :---: | :---: |
| **Aspirin** (`ASPIRI`) | `0` | `-31.9715` | `-31.9850` | **`-0.0135`** |
| **Caffeine** (`CAFF`) | `0` | `+122.8154` | `+122.8001` | **`-0.0153`** |
| **Chlorobenzene** (`CHLB`) | **`1` (`CLGR1` + `LPH`)** | `+50.6212` | `+50.6200` | **`-0.0011`** |
| **Ethyl 4-Chlorobenzoate** (`ECLB`) | **`1` (`CLGR1` + `LPH`)** | `+138.9349` | `+138.9223` | **`-0.0126`** |
| **Ibuprofen** (`IBUP`) | `0` | `+901.7318` | `+901.7060` | **`-0.0257`** |

---

## 7-Stage Pipeline Architecture

| Stage | Module | What It Does |
| :---: | :--- | :--- |
| **1** | `graph` + `smiles` | Parses `.mol2`, `.sdf`/`.mol` (V2000), `.pdb`, and **pure-Rust SMILES** (with automatic 2D/3D layout & implicit-H addition); generates canonical-style SMILES; deduplicates atom names. |
| **2** | `rings` (`ringper`) | Discovers elementary SSSR / relevant rings up to size 8, fused ring pairs, and bridgehead junctions (`!RING`). |
| **3** | `resonance` | Perceives Hückel $(4n+2)$ aromaticity (5- and 6-membered heterocycles) and Kekulizes `ar` bonds into explicit single/double orders. |
| **4** | `atom_typing` | Deterministic chemical rule-tree atom typer (`92.5%` exact across 1,649 CGenFF 5.0 residues) + automatic collinear halogen $\sigma$-hole virtual sites (`LPH` on aromatic Cl/Br/I). |
| **5** | `bci` | Fits a sparse regularized least-squares Bond-Charge-Increment matrix $(A^T A + \lambda I)\mathbf{b} = A^T(\mathbf{q}_{\text{RTF}} - \mathbf{q}_{\text{formal}})$ directly from public RTF model compounds, guaranteeing exact integer charge conservation. |
| **6** | `analogy` (`paranalogy`) | O(1) exact parameter lookup + cached, ring-topology-aware analogy search preserving coherent multi-term Fourier dihedral groups (`n = 1..6`), plus rotatable torsion ($\varphi, \psi, \chi$) discovery & barrier analysis. |
| **7** | `writers` + `qm` | Directly exports **CHARMM `.str`**, **`.kekule.mol2`**, **native GROMACS `.itp` + `.prm` + `.gro` + `topol.top`**, **OpenMM `.xml`**, and **ORCA / GFN2-xTB relaxed torsion-scan inputs**. |

---

## Workspace Crates

- **`crates/kekule-core`** — Pure-Rust library (`KekuleEngine`), SMILES parser/generator + 2D/3D layout, public RTF/PRM parsers, thread-safe analogy cache, ORCA/xTB QM scan exporter, official toppar auto-fetcher, and MD validation tests. Compiles natively and to `wasm32-unknown-unknown`.
- **`crates/kekule-cli`** — High-throughput offline CLI (`kekule`) supporting files, presets, **SMILES**, `--qm-scan` ORCA/xTB export, million-molecule streaming `.sdf.gz` benchmarks (`bench-sdf`), toppar caching (`fetch-toppar`), and accuracy validation (`benchmark`).
- **`crates/kekule-web`** — Single-binary Rust (`axum`) local web server (`kekule-web`) with Liquid Glass UI, 3D Orbit + 2D Skeletal Diagram views, interactive $\varphi/\psi/\chi$ torsion overlays, vivid bonded parameter focus, Batch ZIP export, and dark/light themes.
- **`crates/kekule-wasm`** — `wasm-bindgen` bindings powering the live zero-backend GitHub Pages web app at **https://pritampanda15.github.io/Kekule/**.
- **`crates/kekule-py`** — Native Python bindings (`kekule-ff` via PyO3 + `maturin`) with Rayon-parallel batch SDF screening, SMILES parameterization, and QM scan generation.

---

## Quick Start (CLI, Web App & Python)

```bash
# Fetch official public CHARMM36 toppar into ~/.cache/kekule/toppar/
cargo run --release --bin kekule -- fetch-toppar

# Launch local interactive 3D/2D Liquid Glass web app at http://127.0.0.1:8787
cargo run --release --bin kekule-web

# Parameterize any ligand file or SMILES string (+ generate ORCA & xTB torsion scans!)
cargo run --release --bin kekule -- "CC(=O)Oc1ccccc1C(=O)O aspirin" --qm-scan --out-dir out_aspirin

# Closed-loop QM torsion refinement (runs local GFN2-xTB relaxed scan OR imports xtbscan.log / ORCA .dat,
# fits CHARMM36 Fourier terms in Rust, drops penalty to 0.0, and patches .str / .itp / .prm / .xml!)
cargo run --release --bin kekule -- refine path/to/ligand.sdf --threshold 50 --steps 18 --out-dir out_refined
cargo run --release --bin kekule -- refine path/to/ligand.sdf --scan-file xtbscan.log --out-dir out_refined

# Run unit tests + live GROMACS grompp validation
cargo test --workspace
```

### Python (`crates/kekule-py`)
```bash
pip install maturin && (cd crates/kekule-py && maturin develop --release)
```
```python
import kekule_ff

eng = kekule_ff.KekuleEngine.auto_load()
out = eng.parameterize_smiles("CC(=O)Oc1ccccc1C(=O)O aspirin")
print(out.smiles, out.total_charge, out.max_param_penalty)  # 0.000 e, penalty 5.0
open("aspirin.itp", "w").write(out.gromacs_itp)
open("aspirin.xml", "w").write(out.openmm_xml)
qm = out.qm_scan()  # Ready-to-run ORCA & GFN2-xTB relaxed torsion scans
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
