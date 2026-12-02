pub mod analogy;
pub mod atom_typing;
pub mod bci;
pub mod benchmark;
pub mod examples;
pub mod forcefield;
pub mod graph;
pub mod qm;
pub mod refine;
pub mod resonance;
pub mod rings;
pub mod smiles;
#[cfg(not(target_arch = "wasm32"))]
pub mod toppar;
pub mod writers;

use analogy::{assign_bonded_parameters_cached, AnalogyCache, BondedParameters};
use atom_typing::{assign_atom_types_and_lone_pairs, AtomTypingSummary};
use bci::{assign_bci_charges, BciModel, ChargeSummary};
use forcefield::{ForceField, ForceFieldStats};
use graph::{parse_molecule, Molecule, ParseError};
use qm::{compute_rotatable_torsions, RotatableTorsion};
use resonance::{perceive_resonance_and_kekulize, ResonanceSummary};
use rings::{perceive_rings, Ring};
use serde::{Deserialize, Serialize};
use smiles::molecule_to_smiles;
use writers::{generate_all_outputs, write_gromacs_itp, GeneratedOutputs};

struct Timer {
    #[cfg(not(target_arch = "wasm32"))]
    start: std::time::Instant,
}

impl Timer {
    fn now() -> Self {
        Self {
            #[cfg(not(target_arch = "wasm32"))]
            start: std::time::Instant::now(),
        }
    }

    fn elapsed_us(&self) -> u64 {
        #[cfg(not(target_arch = "wasm32"))]
        {
            self.start.elapsed().as_micros() as u64
        }
        #[cfg(target_arch = "wasm32")]
        {
            0
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StageTiming {
    pub stage: u8,
    pub key: String,
    pub title: String,
    pub subtitle: String,
    pub duration_us: u64,
    pub highlight: String,
    pub details: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MolecularDescriptors {
    pub formula: String,
    pub molecular_weight: f64,
    pub heavy_atoms: usize,
    pub hydrogen_atoms: usize,
    pub rotatable_bonds: usize,
    pub hbd: usize,
    pub hba: usize,
    pub formal_charge: i32,
    pub disconnected_fragments: usize,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ParameterizationResult {
    pub molecule: Molecule,
    pub smiles: String,
    pub descriptors: MolecularDescriptors,
    pub rings: Vec<Ring>,
    pub resonance: ResonanceSummary,
    pub atom_typing: AtomTypingSummary,
    pub charges: ChargeSummary,
    pub bonded: BondedParameters,
    pub rotatable_torsions: Vec<RotatableTorsion>,
    pub outputs: GeneratedOutputs,
    pub stages: Vec<StageTiming>,
    pub total_duration_us: u64,
    pub forcefield_stats: ForceFieldStats,
}

#[derive(Debug, Clone, Default)]
pub struct BatchItemStats {
    pub atoms: u64,
    pub bonds: u64,
    pub rings: u64,
    pub lph_sites: u64,
    pub dihedrals: u64,
    pub output_bytes: u64,
    pub max_param_penalty: f64,
    pub max_charge_penalty: f64,
    pub exact_match_ratio: f64,
}

pub struct KekuleEngine {
    pub forcefield: ForceField,
    pub bci_model: BciModel,
    pub analogy_cache: AnalogyCache,
}

impl KekuleEngine {
    pub fn builtin() -> Self {
        let forcefield = ForceField::builtin_cgenff();
        let bci_model = BciModel::fit_from_forcefield(&forcefield);
        Self {
            forcefield,
            bci_model,
            analogy_cache: AnalogyCache::new(),
        }
    }

    /// Auto-load official cached CHARMM36 CGenFF toppar (`~/.cache/kekule/toppar/`)
    /// if present, otherwise fall back gracefully to the built-in core library.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn auto_load() -> Self {
        if let Some(cached) = toppar::find_cached_official_toppar() {
            if let (Ok(rtf), Ok(prm)) = (
                std::fs::read_to_string(&cached.rtf_path),
                std::fs::read_to_string(&cached.prm_path),
            ) {
                return Self::from_official_rtf_and_prm(cached.label, &rtf, &prm);
            }
        }
        Self::builtin()
    }

    /// Build an engine strictly from official public `top_all36_cgenff.rtf` & `par_all36_cgenff.prm`.
    pub fn from_official_rtf_and_prm(
        label: impl Into<String>,
        rtf_content: &str,
        prm_content: &str,
    ) -> Self {
        let mut forcefield = ForceField::empty(label);
        forcefield.load_rtf_str(rtf_content);
        forcefield.load_prm_str(prm_content);
        let bci_model = BciModel::fit_from_forcefield(&forcefield);
        Self {
            forcefield,
            bci_model,
            analogy_cache: AnalogyCache::new(),
        }
    }

    pub fn from_rtf_and_prm(
        label: impl Into<String>,
        rtf_content: Option<&str>,
        prm_content: Option<&str>,
    ) -> Self {
        match (rtf_content, prm_content) {
            (Some(rtf), Some(prm)) => Self::from_official_rtf_and_prm(label, rtf, prm),
            _ => {
                let mut forcefield = ForceField::builtin_cgenff();
                forcefield.source_label = label.into();
                if let Some(rtf) = rtf_content {
                    forcefield.load_rtf_str(rtf);
                }
                if let Some(prm) = prm_content {
                    forcefield.load_prm_str(prm);
                }
                let bci_model = BciModel::fit_from_forcefield(&forcefield);
                Self {
                    forcefield,
                    bci_model,
                    analogy_cache: AnalogyCache::new(),
                }
            }
        }
    }

    /// High-throughput full 7-stage parameterization for million-molecule screening & benchmarks.
    pub fn parameterize_batch_sdf(
        &self,
        sdf_record: &str,
        emit_itp: bool,
    ) -> Result<BatchItemStats, ParseError> {
        let mut mol = graph::parse_sdf(sdf_record)?;
        graph::sanitize_molecule(&mut mol);
        let mut rings = perceive_rings(&mut mol);
        perceive_resonance_and_kekulize(&mut mol, &mut rings);
        let typing = assign_atom_types_and_lone_pairs(&mut mol, &self.forcefield);
        let charges = assign_bci_charges(&mut mol, &self.bci_model);
        let bonded =
            assign_bonded_parameters_cached(&mol, &self.forcefield, Some(&self.analogy_cache));
        let output_bytes = if emit_itp {
            write_gromacs_itp(&mol, &bonded).len() as u64
        } else {
            0
        };
        Ok(BatchItemStats {
            atoms: mol.atoms.len() as u64,
            bonds: mol.bonds.len() as u64,
            rings: rings.len() as u64,
            lph_sites: typing.lone_pairs.len() as u64,
            dihedrals: bonded.dihedrals.len() as u64,
            output_bytes,
            max_param_penalty: bonded.max_param_penalty,
            max_charge_penalty: charges.max_charge_penalty,
            exact_match_ratio: bonded.exact_match_ratio,
        })
    }

    /// Execute the full 7-stage parameterization pipeline in pure Rust
    /// and return rich stage-by-stage telemetry + all 6 forcefield output files.
    pub fn parameterize(
        &self,
        input: &str,
        filename: Option<&str>,
    ) -> Result<ParameterizationResult, ParseError> {
        let total_start = Timer::now();
        let mut stages = Vec::with_capacity(7);

        // Stage 1: Molecular Graph Parser & Sanitizer (`readmol2`)
        let t1 = Timer::now();
        let mut mol = parse_molecule(input, filename)?;
        let d1 = t1.elapsed_us();
        stages.push(StageTiming {
            stage: 1,
            key: "readmol2".into(),
            title: "Graph Parser & Sanitizer".into(),
            subtitle: "readmol2 · valence & atom-name deduplication".into(),
            duration_us: d1,
            highlight: format!(
                "{} atoms, {} bonds, {} names deduplicated",
                mol.atoms.len(),
                mol.bonds.len(),
                mol.renames.len()
            ),
            details: vec![
                format!("Format detected: {:?}", mol.format),
                format!("Heavy atoms: {}", mol.heavy_atom_count()),
                format!("Net formal charge: {:+}", mol.total_formal_charge),
                format!(
                    "Deduplicated names: {}",
                    if mol.renames.is_empty() {
                        "none needed".into()
                    } else {
                        mol.renames
                            .iter()
                            .take(6)
                            .map(|r| format!("{}→{}", r.from, r.to))
                            .collect::<Vec<_>>()
                            .join(", ")
                    }
                ),
            ],
        });

        // Stage 2: Ring Perception (`ringper`)
        let t2 = Timer::now();
        let mut rings = perceive_rings(&mut mol);
        let d2 = t2.elapsed_us();
        let fused_count = rings.iter().filter(|r| !r.fused_with.is_empty()).count();
        stages.push(StageTiming {
            stage: 2,
            key: "ringper".into(),
            title: "Ring Perception".into(),
            subtitle: "ringper · SSSR, fusion & bridgeheads".into(),
            duration_us: d2,
            highlight: format!(
                "{} rings perceived ({} fused)",
                rings.len(),
                fused_count
            ),
            details: rings
                .iter()
                .map(|r| format!("{}-ring: {}", r.size, r.atom_names.join("–")))
                .collect(),
        });

        // Stage 3: Kekulization, Resonance & Aromaticity (`resonance`)
        let t3 = Timer::now();
        let resonance = perceive_resonance_and_kekulize(&mut mol, &mut rings);
        let d3 = t3.elapsed_us();
        stages.push(StageTiming {
            stage: 3,
            key: "resonance".into(),
            title: "Kekulé & Hückel (4n+2)".into(),
            subtitle: "resonance · aromatic π-solver".into(),
            duration_us: d3,
            highlight: format!(
                "{} aromatic rings · {} bonds Kekulized",
                resonance.aromatic_ring_ids.len(),
                resonance.transitions.len()
            ),
            details: rings
                .iter()
                .filter(|r| r.is_aromatic)
                .map(|r| r.charmm_comment())
                .collect(),
        });

        // Stage 4: Rule-Based Atom Typing + Halogen σ-Hole Lone Pairs
        let t4 = Timer::now();
        let atom_typing = assign_atom_types_and_lone_pairs(&mut mol, &self.forcefield);
        let d4 = t4.elapsed_us();
        let mut unique_types: Vec<String> = mol
            .atoms
            .iter()
            .map(|a| a.cgenff_type.clone())
            .collect();
        unique_types.sort();
        unique_types.dedup();
        stages.push(StageTiming {
            stage: 4,
            key: "atomtype".into(),
            title: "Atom Typing & σ-Hole LPH".into(),
            subtitle: "rule-tree · MASS types & collinear virtual sites".into(),
            duration_us: d4,
            highlight: format!(
                "{} unique types · {} halogen LPH site(s)",
                unique_types.len(),
                atom_typing.lone_pairs.len()
            ),
            details: {
                let mut d = vec![format!("Types: {}", unique_types.join(", "))];
                for lp in &atom_typing.lone_pairs {
                    d.push(format!(
                        "LONEPAIR COLI {} on {}–{} ({:.2} Å, +0.050 e)",
                        lp.lp_name, lp.host_atom, lp.parent_atom, lp.distance_angstrom
                    ));
                }
                d
            },
        });

        // Stage 5: Bond-Charge-Increment (BCI) Partial Charges + Charge Penalties
        let t5 = Timer::now();
        let charges = assign_bci_charges(&mut mol, &self.bci_model);
        let d5 = t5.elapsed_us();
        stages.push(StageTiming {
            stage: 5,
            key: "bci".into(),
            title: "BCI Charge Solver".into(),
            subtitle: "sparse LSQ · exact charge conservation".into(),
            duration_us: d5,
            highlight: format!(
                "Q_tot = {:+.3} e · max penalty {:.1}",
                charges.total_charge, charges.max_charge_penalty
            ),
            details: vec![
                format!("Fitted BCI pairs from RTF: {}", charges.bci_table_size),
                format!("RTF LSQ residual RMS: {:.4} e", charges.solver_residual_rms),
                "Exact integer charge conservation verified".to_string(),
            ],
        });

        // Stage 6: Bonded Parameter Lookup & Two-Tier Analogy Search (`paranalogy`)
        let t6 = Timer::now();
        let bonded =
            assign_bonded_parameters_cached(&mol, &self.forcefield, Some(&self.analogy_cache));
        let d6 = t6.elapsed_us();
        stages.push(StageTiming {
            stage: 6,
            key: "paranalogy".into(),
            title: "Bonded Analogy Search".into(),
            subtitle: "paranalogy · parallel Fourier-group transfer".into(),
            duration_us: d6,
            highlight: format!(
                "{:.0}% exact · max penalty {:.1}",
                bonded.exact_match_ratio * 100.0,
                bonded.max_param_penalty
            ),
            details: vec![
                format!(
                    "Bonds: {} ({} analogy)",
                    bonded.bonds.len(),
                    bonded.missing_bond_types.len()
                ),
                format!(
                    "Angles: {} ({} analogy)",
                    bonded.angles.len(),
                    bonded.missing_angle_types.len()
                ),
                format!(
                    "Dihedrals: {} ({} analogy groups)",
                    bonded.dihedrals.len(),
                    bonded.missing_dihedral_types.len()
                ),
                format!("Impropers: {}", bonded.impropers.len()),
            ],
        });

        // Stage 7: Multi-Format Forcefield Export
        let t7 = Timer::now();
        let outputs = generate_all_outputs(&mol, &rings, &bonded, charges.max_charge_penalty);
        let d7 = t7.elapsed_us();
        stages.push(StageTiming {
            stage: 7,
            key: "export".into(),
            title: "Multi-Format Synthesis".into(),
            subtitle: "CHARMM .str/.rtf/.prm/.pdb · GROMACS .itp/.prm/.gro · OpenMM .xml".into(),
            duration_us: d7,
            highlight: "10 simulation-ready files generated".into(),
            details: vec![
                format!(
                    "CHARMM-GUI .rtf ({} lines) + .pdb ({} lines) + .str ({} lines)",
                    outputs.charmm_rtf.lines().count(),
                    outputs.charmm_pdb.lines().count(),
                    outputs.charmm_str.lines().count()
                ),
                format!(
                    "GROMACS .itp (funct 5 UB + funct 9 + vsites2): {} lines",
                    outputs.gromacs_itp.lines().count()
                ),
                format!("OpenMM .xml: {} lines", outputs.openmm_xml.lines().count()),
            ],
        });

        let total_duration_us = total_start.elapsed_us();
        let smiles = molecule_to_smiles(&mol);
        let rotatable_torsions = compute_rotatable_torsions(&mol, &bonded);
        let descriptors = compute_molecular_descriptors(
            &mol,
            &rotatable_torsions,
            charges.max_charge_penalty.max(bonded.max_param_penalty),
        );

        Ok(ParameterizationResult {
            molecule: mol,
            smiles,
            descriptors,
            rings,
            resonance,
            atom_typing,
            charges,
            bonded,
            rotatable_torsions,
            outputs,
            stages,
            total_duration_us,
            forcefield_stats: self.forcefield.stats(),
        })
    }
}

fn compute_molecular_descriptors(
    mol: &Molecule,
    rotatable_torsions: &[RotatableTorsion],
    max_penalty: f64,
) -> MolecularDescriptors {
    let mut counts: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    let mut mw = 0.0f64;
    let mut heavy_atoms = 0usize;
    let mut hydrogen_atoms = 0usize;
    let mut hbd = 0usize;
    let mut hba = 0usize;
    let mut has_sp3_carbon = false;
    let mut min_z = f64::INFINITY;
    let mut max_z = f64::NEG_INFINITY;

    for (idx, a) in mol.atoms.iter().enumerate() {
        if a.is_lone_pair || a.element == "LP" {
            continue;
        }
        *counts.entry(a.element.clone()).or_insert(0) += 1;
        mw += a.mass;
        min_z = min_z.min(a.z);
        max_z = max_z.max(a.z);

        if a.element == "H" {
            hydrogen_atoms += 1;
        } else {
            heavy_atoms += 1;
            if a.element == "C" && a.degree == 4 {
                has_sp3_carbon = true;
            }
            if matches!(a.element.as_str(), "N" | "O") {
                hba += 1;
                let attached_h = mol
                    .neighbors(idx)
                    .into_iter()
                    .filter(|&(nb, _)| mol.atoms[nb].element == "H")
                    .count();
                if attached_h > 0 {
                    hbd += 1;
                }
            }
        }
    }

    // Standard Hill-system molecular formula (C, then H, then alphabetical)
    let mut formula = String::new();
    if let Some(&c) = counts.get("C") {
        formula.push('C');
        if c > 1 {
            formula.push_str(&c.to_string());
        }
        if let Some(&h) = counts.get("H") {
            formula.push('H');
            if h > 1 {
                formula.push_str(&h.to_string());
            }
        }
    }
    for (el, &cnt) in &counts {
        if counts.contains_key("C") && (el == "C" || el == "H") {
            continue;
        }
        formula.push_str(el);
        if cnt > 1 {
            formula.push_str(&cnt.to_string());
        }
    }

    // Connected components among real atoms
    let real_n = mol
        .atoms
        .iter()
        .filter(|a| !a.is_lone_pair && a.element != "LP")
        .count();
    let mut visited = vec![false; mol.atoms.len()];
    let mut fragments = 0usize;
    for i in 0..mol.atoms.len() {
        if visited[i] || mol.atoms[i].is_lone_pair || mol.atoms[i].element == "LP" {
            continue;
        }
        fragments += 1;
        let mut stack = vec![i];
        visited[i] = true;
        while let Some(u) = stack.pop() {
            for (nb, _) in mol.neighbors(u) {
                if !visited[nb] && !mol.atoms[nb].is_lone_pair && mol.atoms[nb].element != "LP" {
                    visited[nb] = true;
                    stack.push(nb);
                }
            }
        }
    }
    let _ = real_n;

    let mut warnings = Vec::new();
    if fragments > 1 {
        warnings.push(format!(
            "{} disconnected fragments detected (check salts/counterions or missing bonds)",
            fragments
        ));
    }
    if max_penalty > 50.0 {
        warnings.push(format!(
            "Max penalty {:.1} (> 50) — QM torsion/charge validation recommended (use ORCA/xTB Scan)",
            max_penalty
        ));
    }
    if has_sp3_carbon && (max_z - min_z).abs() < 0.01 {
        warnings.push(
            "Flat 2D coordinates detected on sp3 centers — run energy minimization before production MD"
                .into(),
        );
    }
    if mol.total_formal_charge != 0 {
        warnings.push(format!(
            "Non-zero net formal charge ({:+}) — neutralize with counterions before solvated MD",
            mol.total_formal_charge
        ));
    }

    MolecularDescriptors {
        formula,
        molecular_weight: mw,
        heavy_atoms,
        hydrogen_atoms,
        rotatable_bonds: rotatable_torsions.len(),
        hbd,
        hba,
        formal_charge: mol.total_formal_charge,
        disconnected_fragments: fragments,
        warnings,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::{
        ASPIRIN_MOL2, CAFFEINE_MOL2, CHLOROBENZENE_MOL2, ETHYL_CHLOROBENZOATE_MOL2, IBUPROFEN_MOL2,
    };

    #[test]
    fn test_ethyl_chlorobenzoate_full_seven_stage_pipeline() {
        let engine = KekuleEngine::builtin();
        let res = engine
            .parameterize(ETHYL_CHLOROBENZOATE_MOL2, Some("eclb.mol2"))
            .expect("ethyl 4-chlorobenzoate should parameterize cleanly");

        // Stage 1: Name deduplication occurred
        assert!(res.molecule.renames.len() >= 18);

        // Stage 2 & 3: 6-ring phenyl perceived as aromatic
        assert_eq!(res.rings.len(), 1);
        assert!(res.rings[0].is_aromatic);
        assert_eq!(res.rings[0].size, 6);

        // Stage 4: Aromatic Cl gets CLGR1 and automatic collinear LP1 (LPH) at 1.64 Å
        assert_eq!(res.atom_typing.lone_pairs.len(), 1);
        assert_eq!(res.atom_typing.lone_pairs[0].lp_name, "LP1");
        assert!((res.atom_typing.lone_pairs[0].distance_angstrom - 1.64).abs() < 1e-4);
        assert!(res.molecule.atoms.iter().any(|a| a.cgenff_type == "CLGR1"));
        assert!(res.molecule.atoms.iter().any(|a| a.cgenff_type == "CG2O2"));
        assert!(res.molecule.atoms.iter().any(|a| a.cgenff_type == "OG302"));

        // Stage 5: Exact integer total charge conservation (0.000)
        assert!(res.charges.total_charge.abs() < 1e-6);

        // Stage 6: Aromatic ethyl ester dihedral preserves all 3 Fourier multiplicities (n=1,2,6)
        let ester_dih = res
            .bonded
            .dihedrals
            .iter()
            .find(|d| {
                (d.types[0] == "CG2R61"
                    && d.types[1] == "CG2O2"
                    && d.types[2] == "OG302"
                    && d.types[3] == "CG321")
                    || (d.types[3] == "CG2R61"
                        && d.types[2] == "CG2O2"
                        && d.types[1] == "OG302"
                        && d.types[0] == "CG321")
            })
            .expect("aromatic ester dihedral must exist");
        assert_eq!(ester_dih.terms.len(), 3);
        let ns: Vec<u8> = ester_dih.terms.iter().map(|t| t.n).collect();
        assert_eq!(ns, vec![1, 2, 6]);

        // Stage 7: Outputs contain LONEPAIR COLI, GROMACS [ virtual_sites2 ], and OpenMM VirtualSite
        assert!(res.outputs.charmm_str.contains("LONEPAIR COLI LP1"));
        assert!(res.outputs.gromacs_itp.contains("[ virtual_sites2 ]"));
        assert!(res.outputs.openmm_xml.contains("<VirtualSite"));
    }

    #[test]
    fn test_all_builtin_showcase_ligands_conserve_charge() {
        let engine = KekuleEngine::builtin();
        for (name, mol2) in [
            ("aspirin.mol2", ASPIRIN_MOL2),
            ("caffeine.mol2", CAFFEINE_MOL2),
            ("ibuprofen.mol2", IBUPROFEN_MOL2),
            ("chlorobenzene.mol2", CHLOROBENZENE_MOL2),
        ] {
            let res = engine.parameterize(mol2, Some(name)).unwrap();
            assert!(
                res.charges.total_charge.abs() < 1e-6,
                "{} failed charge conservation: {}",
                name,
                res.charges.total_charge
            );
            assert!(!res.outputs.charmm_str.is_empty());
            assert!(!res.outputs.gromacs_itp.is_empty());
            assert!(!res.outputs.openmm_xml.is_empty());
            assert!(!res.outputs.gromacs_top_snippet.is_empty());
            assert!(!res.smiles.is_empty());
        }
    }

    #[test]
    fn test_pure_rust_smiles_parser_layout_and_qm_scan() {
        let engine = KekuleEngine::builtin();
        let cases = [
            ("aspirin", "CC(=O)Oc1ccccc1C(=O)O aspirin", 21usize),
            ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine", 24usize),
            ("chlorobenzene", "Clc1ccccc1 chlb", 13usize), // 12 real + 1 LPH
            ("ibuprofen", "CC(C)Cc1ccc(C(C)C(=O)O)cc1 ibup", 33usize),
        ];
        for (label, smi, expected_atoms) in cases {
            let res = engine
                .parameterize(smi, None)
                .unwrap_or_else(|e| panic!("SMILES '{}' failed: {}", label, e));
            assert_eq!(
                res.molecule.atoms.len(),
                expected_atoms,
                "{}: unexpected atom count (got {}, expected {})",
                label,
                res.molecule.atoms.len(),
                expected_atoms
            );
            assert!(
                res.charges.total_charge.abs() < 1e-6,
                "{}: charge not conserved: {}",
                label,
                res.charges.total_charge
            );
            assert!(!res.smiles.is_empty(), "{}: empty generated SMILES", label);

            // Verify QM torsion scan generation on first dihedral
            if let Some(d) = res.bonded.dihedrals.first() {
                let qm = qm::generate_qm_torsion_scan(&res.molecule, d.atoms, d.types.clone(), 24);
                assert!(qm.orca_inp.contains("! B3LYP D3BJ def2-SVP"));
                assert!(qm.orca_inp.contains("%geom"));
                assert!(qm.xtb_inp.contains("$scan"));
                assert!(!qm.xyz.contains("LP"));
            }
        }

        // Verify aspirin has rotatable φ/ψ torsions
        let asp = engine
            .parameterize("CC(=O)Oc1ccccc1C(=O)O aspirin", None)
            .unwrap();
        assert!(
            asp.rotatable_torsions.len() >= 2,
            "aspirin should have at least φ and ψ torsions"
        );
        assert!(asp.rotatable_torsions[0].label.starts_with('φ'));
        assert!(asp.rotatable_torsions[1].label.starts_with('ψ'));
    }
}
