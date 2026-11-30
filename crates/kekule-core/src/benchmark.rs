use crate::atom_typing::assign_atom_types_and_lone_pairs;
use crate::bci::assign_bci_charges;
use crate::forcefield::ResiEntry;
use crate::graph::{element_properties, Atom, Bond, BondOrder, InputFormat, Molecule};
use crate::resonance::perceive_resonance_and_kekulize;
use crate::rings::perceive_rings;
use crate::KekuleEngine;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConfusionPair {
    pub expected: String,
    pub predicted: String,
    pub count: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RtfBenchmarkReport {
    pub forcefield_label: String,
    pub residues_tested: usize,
    pub total_atoms_tested: usize,
    pub exact_type_matches: usize,
    pub atom_type_accuracy_pct: f64,
    pub heavy_atoms_tested: usize,
    pub heavy_type_matches: usize,
    pub heavy_type_accuracy_pct: f64,
    pub charge_mae: f64,
    pub charge_rmse: f64,
    pub top_confusions: Vec<ConfusionPair>,
}

/// Self-test the Stage 2–5 engine against every neutral organic model molecule
/// inside the loaded `top_all36_cgenff.rtf` (500+ residues when official toppar is loaded).
pub fn benchmark_against_loaded_rtf(engine: &KekuleEngine) -> RtfBenchmarkReport {
    let mut residues_tested = 0usize;
    let mut total_atoms_tested = 0usize;
    let mut exact_type_matches = 0usize;
    let mut heavy_atoms_tested = 0usize;
    let mut heavy_type_matches = 0usize;
    let mut abs_q_err = 0.0f64;
    let mut sq_q_err = 0.0f64;
    let mut confusions: HashMap<(String, String), usize> = HashMap::new();

    for resi in &engine.forcefield.residues {
        // Evaluate standard neutral small molecules (skip ions/single atoms/polymers)
        if resi.total_charge.abs() > 0.05 || resi.atoms.len() < 4 || resi.bonds.len() < 3 {
            continue;
        }
        let Some((mut mol, truth_types, truth_charges)) = molecule_from_resi(resi) else {
            continue;
        };
        residues_tested += 1;

        let mut rings = perceive_rings(&mut mol);
        perceive_resonance_and_kekulize(&mut mol, &mut rings);
        assign_atom_types_and_lone_pairs(&mut mol, &engine.forcefield);
        assign_bci_charges(&mut mol, &engine.bci_model);

        for idx in 0..truth_types.len() {
            let pred_t = &mol.atoms[idx].cgenff_type;
            let exp_t = &truth_types[idx];
            let is_heavy = mol.atoms[idx].element != "H";

            total_atoms_tested += 1;
            if is_heavy {
                heavy_atoms_tested += 1;
            }
            if pred_t == exp_t {
                exact_type_matches += 1;
                if is_heavy {
                    heavy_type_matches += 1;
                }
            } else {
                *confusions
                    .entry((exp_t.clone(), pred_t.clone()))
                    .or_insert(0) += 1;
            }

            let dq = (mol.atoms[idx].partial_charge - truth_charges[idx]).abs();
            abs_q_err += dq;
            sq_q_err += dq * dq;
        }
    }

    let mut top_confusions: Vec<ConfusionPair> = confusions
        .into_iter()
        .map(|((expected, predicted), count)| ConfusionPair {
            expected,
            predicted,
            count,
        })
        .collect();
    top_confusions.sort_by_key(|a| std::cmp::Reverse(a.count));
    top_confusions.truncate(15);

    let denom = total_atoms_tested.max(1) as f64;
    let heavy_denom = heavy_atoms_tested.max(1) as f64;

    RtfBenchmarkReport {
        forcefield_label: engine.forcefield.source_label.clone(),
        residues_tested,
        total_atoms_tested,
        exact_type_matches,
        atom_type_accuracy_pct: (exact_type_matches as f64 / denom) * 100.0,
        heavy_atoms_tested,
        heavy_type_matches,
        heavy_type_accuracy_pct: (heavy_type_matches as f64 / heavy_denom) * 100.0,
        charge_mae: abs_q_err / denom,
        charge_rmse: (sq_q_err / denom).sqrt(),
        top_confusions,
    }
}

fn molecule_from_resi(resi: &ResiEntry) -> Option<(Molecule, Vec<String>, Vec<f64>)> {
    let mut atoms = Vec::new();
    let mut name_to_idx: HashMap<&str, usize> = HashMap::new();
    let mut truth_types = Vec::new();
    let mut truth_charges = Vec::new();

    for a in &resi.atoms {
        if a.atom_type == "LPH" || a.atom_type.starts_with("LP") {
            continue;
        }
        let el = element_from_cgenff_type(&a.atom_type)?;
        let (z, mass) = element_properties(el);
        let idx = atoms.len();
        name_to_idx.insert(a.name.as_str(), idx);
        truth_types.push(a.atom_type.clone());
        truth_charges.push(a.charge);

        atoms.push(Atom {
            index: idx,
            original_name: a.name.clone(),
            name: a.name.clone(),
            element: el.to_string(),
            atomic_number: z,
            x: 0.0,
            y: 0.0,
            z: 0.0,
            vis_x: 0.0,
            vis_y: 0.0,
            input_type: "RTF".into(),
            formal_charge: 0,
            degree: 0,
            valence: 0.0,
            is_aromatic: false,
            in_ring: false,
            ring_sizes: Vec::new(),
            is_bridgehead: false,
            cgenff_type: String::new(),
            mass,
            partial_charge: 0.0,
            charge_penalty: 0.0,
            is_lone_pair: false,
            lone_pair_spec: None,
        });
    }

    if atoms.len() < 4 {
        return None;
    }

    let mut bonds = Vec::new();
    for b in &resi.bonds {
        let (Some(&ia), Some(&ib)) = (
            name_to_idx.get(b.a.as_str()),
            name_to_idx.get(b.b.as_str()),
        ) else {
            continue;
        };
        let ord = match b.order {
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            _ => BondOrder::Single,
        };
        bonds.push(Bond {
            index: bonds.len(),
            a: ia,
            b: ib,
            input_order: ord,
            kekule_order: ord,
            is_aromatic: false,
            in_ring: false,
        });
    }

    let mut mol = Molecule {
        name: resi.name.clone(),
        format: InputFormat::Mol2,
        atoms,
        bonds,
        renames: Vec::new(),
        total_formal_charge: 0,
    };
    mol.recompute_degrees_and_valence();

    // Official CHARMM RTF files omit bond orders on many `BOND` lines (e.g. BENZ uses only `BOND`,
    // and carbonyls often use `BOND C O`). Infer unsaturation from atom degrees before Stage 2-5
    // so the self-validation benchmark tests perception on realistic molecular graphs.
    infer_rtf_bond_orders_from_degrees(&mut mol);
    Some((mol, truth_types, truth_charges))
}

fn infer_rtf_bond_orders_from_degrees(mol: &mut Molecule) {
    // 1. Terminal O/S bonded to a degree-3 C or S/P => Double bond
    for i in 0..mol.bonds.len() {
        let (a, b) = (mol.bonds[i].a, mol.bonds[i].b);
        let (ea, eb) = (mol.atoms[a].element.as_str(), mol.atoms[b].element.as_str());
        let (da, db) = (mol.atoms[a].degree, mol.atoms[b].degree);
        if (ea == "C" && da == 3 && matches!(eb, "O" | "S") && db == 1)
            || (eb == "C" && db == 3 && matches!(ea, "O" | "S") && da == 1)
            || (matches!(ea, "S" | "P") && da >= 3 && eb == "O" && db == 1)
            || (matches!(eb, "S" | "P") && db >= 3 && ea == "O" && da == 1)
        {
            mol.bonds[i].input_order = BondOrder::Double;
            mol.bonds[i].kekule_order = BondOrder::Double;
        } else if (ea == "C" && da == 2 && eb == "N" && db == 1)
            || (eb == "C" && db == 2 && ea == "N" && da == 1)
        {
            mol.bonds[i].input_order = BondOrder::Triple;
            mol.bonds[i].kekule_order = BondOrder::Triple;
        }
    }

    // 2. Perceive rings and mark fully sp2-candidate 5/6-membered rings as aromatic bonds
    let rings = perceive_rings(mol);
    for ring in &rings {
        if ring.size != 5 && ring.size != 6 {
            continue;
        }
        let all_sp2_candidate = ring.atoms.iter().all(|&idx| {
            let at = &mol.atoms[idx];
            match at.element.as_str() {
                "C" => at.degree == 3,
                "N" => at.degree == 2 || at.degree == 3,
                "O" | "S" => at.degree == 2 && ring.size == 5,
                _ => false,
            }
        });
        if all_sp2_candidate {
            for &b_idx in &ring.bonds {
                mol.bonds[b_idx].input_order = BondOrder::Aromatic;
                mol.bonds[b_idx].kekule_order = BondOrder::Aromatic;
            }
        }
    }
    mol.recompute_degrees_and_valence();
}

fn element_from_cgenff_type(t: &str) -> Option<&'static str> {
    if t.starts_with("CLG") {
        Some("Cl")
    } else if t.starts_with("BRG") {
        Some("Br")
    } else if t.starts_with("CG") {
        Some("C")
    } else if t.starts_with("HG") {
        Some("H")
    } else if t.starts_with("NG") {
        Some("N")
    } else if t.starts_with("OG") {
        Some("O")
    } else if t.starts_with("SG") {
        Some("S")
    } else if t.starts_with("PG") {
        Some("P")
    } else if t.starts_with("FG") {
        Some("F")
    } else if t.starts_with("IG") {
        Some("I")
    } else {
        None
    }
}
