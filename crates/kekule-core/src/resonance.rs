use crate::graph::{BondOrder, Molecule};
use crate::rings::Ring;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KekuleTransition {
    pub bond_index: usize,
    pub atom_a: String,
    pub atom_b: String,
    pub from_order: BondOrder,
    pub to_order: BondOrder,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResonanceSummary {
    pub aromatic_ring_ids: Vec<usize>,
    pub pi_electrons_per_ring: Vec<(usize, usize)>,
    pub transitions: Vec<KekuleTransition>,
}

/// Stage 3: Kekulization, Hückel (4n+2) aromaticity perception, and resonance solver.
pub fn perceive_resonance_and_kekulize(mol: &mut Molecule, rings: &mut [Ring]) -> ResonanceSummary {
    let mut transitions = Vec::new();
    let mut aromatic_ring_ids = Vec::new();
    let mut pi_electrons_per_ring = Vec::new();

    // Step 3a: Normalize amide (`am`) bonds to Single so C=O remains double and C-N is single
    for bond in &mut mol.bonds {
        if bond.input_order == BondOrder::Amide {
            transitions.push(KekuleTransition {
                bond_index: bond.index,
                atom_a: mol.atoms[bond.a].name.clone(),
                atom_b: mol.atoms[bond.b].name.clone(),
                from_order: BondOrder::Amide,
                to_order: BondOrder::Single,
            });
            bond.kekule_order = BondOrder::Single;
        }
    }

    // Step 3b: Perceive Hückel (4n+2) aromatic rings
    for ring in rings.iter_mut() {
        if ring.size < 5 || ring.size > 7 {
            continue;
        }
        let all_input_ar = ring
            .bonds
            .iter()
            .all(|&b| mol.bonds[b].input_order == BondOrder::Aromatic);
        let pi_e = count_ring_pi_electrons(mol, ring);
        let is_huckel = pi_e.map(|e| e >= 2 && (e - 2) % 4 == 0).unwrap_or(false);

        if all_input_ar || is_huckel {
            ring.is_aromatic = true;
            aromatic_ring_ids.push(ring.id);
            pi_electrons_per_ring.push((ring.id, pi_e.unwrap_or(6)));
            for &a_idx in &ring.atoms {
                mol.atoms[a_idx].is_aromatic = true;
            }
            for &b_idx in &ring.bonds {
                mol.bonds[b_idx].is_aromatic = true;
            }
        }
    }

    // Step 3c: Kekulize all bonds whose current order is Aromatic using exact maximum-matching backtracking
    let ar_bonds: Vec<usize> = mol
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(idx, b)| {
            if b.kekule_order == BondOrder::Aromatic {
                Some(idx)
            } else {
                None
            }
        })
        .collect();

    if !ar_bonds.is_empty() {
        // Compute remaining pi-bond capacity (0 or 1) for every atom touching an aromatic bond
        let mut need_double = vec![false; mol.atoms.len()];
        let mut touched_atoms = Vec::new();
        for &b_idx in &ar_bonds {
            let a = mol.bonds[b_idx].a;
            let b = mol.bonds[b_idx].b;
            if !touched_atoms.contains(&a) {
                touched_atoms.push(a);
            }
            if !touched_atoms.contains(&b) {
                touched_atoms.push(b);
            }
        }

        for &a_idx in &touched_atoms {
            let atom = &mol.atoms[a_idx];
            // Count explicit non-aromatic bond orders already incident on this atom
            let mut non_ar_bo = 0usize;
            let mut non_ar_deg = 0usize;
            let mut ar_deg = 0usize;
            let mut has_exocyclic_double = false;
            for bond in &mol.bonds {
                if bond.a == a_idx || bond.b == a_idx {
                    if bond.kekule_order == BondOrder::Aromatic {
                        ar_deg += 1;
                    } else {
                        non_ar_deg += 1;
                        let o = match bond.kekule_order {
                            BondOrder::Single => 1,
                            BondOrder::Double => {
                                has_exocyclic_double = true;
                                2
                            }
                            BondOrder::Triple => 3,
                            _ => 1,
                        };
                        non_ar_bo += o;
                    }
                }
            }

            let target = match atom.element.as_str() {
                "C" => {
                    // sp2 aromatic carbon has total bond order 4; if exocyclic =O/=N/=C already accounts for 2, no ring double bond needed
                    if has_exocyclic_double {
                        false
                    } else {
                        (non_ar_bo + ar_deg) < 4
                    }
                }
                "N" => {
                    // Pyridine-like N (degree 2, neutral) needs 1 ring double bond;
                    // Pyrrole-like N (degree 3, e.g. N-H or N-CH3) contributes lone pair -> 0 ring double bonds!
                    if atom.formal_charge > 0 {
                        (non_ar_bo + ar_deg) < 4
                    } else {
                        (non_ar_deg + ar_deg) <= 2
                    }
                }
                "O" | "S" => {
                    // Furan/thiophene O/S contributes lone pair -> no ring double bond unless cationic
                    atom.formal_charge > 0 && (non_ar_deg + ar_deg) == 2
                }
                _ => false,
            };
            need_double[a_idx] = target;
        }

        let mut assigned_double = vec![false; mol.bonds.len()];
        let mut atom_matched = vec![false; mol.atoms.len()];

        // Backtracking matching to cover as many `need_double` atoms as possible without conflicts
        let mut best_matched_count = 0usize;
        let mut best_assignment = assigned_double.clone();

        fn search_kekule(
            pos: usize,
            ar_bonds: &[usize],
            mol: &Molecule,
            need_double: &[bool],
            atom_matched: &mut [bool],
            assigned_double: &mut [bool],
            cur_matched: usize,
            target_total: usize,
            best_matched_count: &mut usize,
            best_assignment: &mut Vec<bool>,
            steps: &mut usize,
        ) {
            if *steps > 50_000 || *best_matched_count == target_total {
                return;
            }
            *steps += 1;

            if cur_matched > *best_matched_count {
                *best_matched_count = cur_matched;
                *best_assignment = assigned_double.to_vec();
                if cur_matched == target_total {
                    return;
                }
            }
            if pos >= ar_bonds.len() {
                return;
            }

            // Upper bound pruning
            let remaining_max = (ar_bonds.len() - pos) * 2;
            if cur_matched + remaining_max <= *best_matched_count {
                return;
            }

            let b_idx = ar_bonds[pos];
            let a = mol.bonds[b_idx].a;
            let b = mol.bonds[b_idx].b;

            // Option 1: Make this bond a double bond if both endpoints want one and are unmatched
            if need_double[a] && need_double[b] && !atom_matched[a] && !atom_matched[b] {
                atom_matched[a] = true;
                atom_matched[b] = true;
                assigned_double[b_idx] = true;
                search_kekule(
                    pos + 1,
                    ar_bonds,
                    mol,
                    need_double,
                    atom_matched,
                    assigned_double,
                    cur_matched + 2,
                    target_total,
                    best_matched_count,
                    best_assignment,
                    steps,
                );
                assigned_double[b_idx] = false;
                atom_matched[a] = false;
                atom_matched[b] = false;
            }

            // Option 2: Leave this bond as single
            search_kekule(
                pos + 1,
                ar_bonds,
                mol,
                need_double,
                atom_matched,
                assigned_double,
                cur_matched,
                target_total,
                best_matched_count,
                best_assignment,
                steps,
            );
        }

        let target_total = touched_atoms.iter().filter(|&&a| need_double[a]).count();
        let mut steps = 0usize;
        search_kekule(
            0,
            &ar_bonds,
            mol,
            &need_double,
            &mut atom_matched,
            &mut assigned_double,
            0,
            target_total,
            &mut best_matched_count,
            &mut best_assignment,
            &mut steps,
        );

        for &b_idx in &ar_bonds {
            let new_order = if best_assignment[b_idx] {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            transitions.push(KekuleTransition {
                bond_index: b_idx,
                atom_a: mol.atoms[mol.bonds[b_idx].a].name.clone(),
                atom_b: mol.atoms[mol.bonds[b_idx].b].name.clone(),
                from_order: BondOrder::Aromatic,
                to_order: new_order,
            });
            mol.bonds[b_idx].kekule_order = new_order;
        }
    }

    // Recompute degrees & Kekulé valences
    mol.recompute_degrees_and_valence();

    ResonanceSummary {
        aromatic_ring_ids,
        pi_electrons_per_ring,
        transitions,
    }
}

fn count_ring_pi_electrons(mol: &Molecule, ring: &Ring) -> Option<usize> {
    let mut total_pi = 0usize;
    for &a_idx in &ring.atoms {
        let atom = &mol.atoms[a_idx];
        let nbrs = mol.neighbors(a_idx);
        let mut has_in_ring_double_or_ar = false;
        let mut has_exocyclic_double_to_hetero = false;

        for &(nb, b_idx) in &nbrs {
            let bond = &mol.bonds[b_idx];
            if ring.bonds.contains(&b_idx) {
                if matches!(bond.input_order, BondOrder::Double | BondOrder::Aromatic) {
                    has_in_ring_double_or_ar = true;
                }
            } else if bond.input_order == BondOrder::Double
                && matches!(mol.atoms[nb].element.as_str(), "O" | "S" | "N")
            {
                has_exocyclic_double_to_hetero = true;
            }
        }

        let contrib = match atom.element.as_str() {
            "C" => {
                if atom.degree > 3 {
                    return None; // sp3 carbon breaks conjugation
                }
                if has_exocyclic_double_to_hetero {
                    0 // exocyclic C=O donates 0 pi electrons (pyridone/xanthine)
                } else if has_in_ring_double_or_ar || atom.input_type.eq_ignore_ascii_case("C.ar") {
                    1
                } else {
                    return None;
                }
            }
            "N" => {
                if atom.degree == 3 {
                    // Pyrrole / indole / xanthine N contributes its lone pair (2 pi e-)
                    2
                } else if atom.degree == 2 {
                    // Pyridine / imidazole =N- contributes 1 pi e-
                    1
                } else {
                    return None;
                }
            }
            "O" | "S" => {
                if atom.degree == 2 {
                    2 // Furan / thiophene lone pair
                } else {
                    return None;
                }
            }
            _ => return None,
        };
        total_pi += contrib;
    }
    Some(total_pi)
}
