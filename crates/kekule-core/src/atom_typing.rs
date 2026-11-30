use crate::forcefield::ForceField;
use crate::graph::{Atom, BondOrder, LonePairSpec, Molecule};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtomTypeAssignment {
    pub atom_index: usize,
    pub atom_name: String,
    pub element: String,
    pub cgenff_type: String,
    pub rule_reason: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LonePairInsertion {
    pub lp_index: usize,
    pub lp_name: String,
    pub host_atom: String,
    pub parent_atom: String,
    pub distance_angstrom: f64,
    pub charge_transfer: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtomTypingSummary {
    pub assignments: Vec<AtomTypeAssignment>,
    pub lone_pairs: Vec<LonePairInsertion>,
}

/// Stage 4: Deterministic rule-based CGenFF atom typing + automatic halogen σ-hole
/// collinear virtual sites (`LPH`) on aromatic Cl/Br/I (`CLGR1`, `BRGR1`, `IGR1`).
pub fn assign_atom_types_and_lone_pairs(
    mol: &mut Molecule,
    ff: &ForceField,
) -> AtomTypingSummary {
    let real_count = mol.atoms.len();
    let mut assignments = Vec::with_capacity(real_count);

    // First pass: assign heavy atoms so hydrogens can inspect parent CGenFF type
    for idx in 0..real_count {
        if mol.atoms[idx].element == "H" {
            continue;
        }
        let (ctype, reason) = classify_heavy_atom(mol, idx);
        mol.atoms[idx].cgenff_type = ctype.clone();
        if let Some(m) = ff.mass_of(&ctype) {
            mol.atoms[idx].mass = m;
        }
        assignments.push(AtomTypeAssignment {
            atom_index: idx,
            atom_name: mol.atoms[idx].name.clone(),
            element: mol.atoms[idx].element.clone(),
            cgenff_type: ctype,
            rule_reason: reason,
        });
    }

    // Second pass: assign hydrogens based on parent atom type & chemical environment
    for idx in 0..real_count {
        if mol.atoms[idx].element != "H" {
            continue;
        }
        let (ctype, reason) = classify_hydrogen(mol, idx);
        mol.atoms[idx].cgenff_type = ctype.clone();
        if let Some(m) = ff.mass_of(&ctype) {
            mol.atoms[idx].mass = m;
        }
        assignments.push(AtomTypeAssignment {
            atom_index: idx,
            atom_name: mol.atoms[idx].name.clone(),
            element: mol.atoms[idx].element.clone(),
            cgenff_type: ctype,
            rule_reason: reason,
        });
    }

    assignments.sort_by_key(|a| a.atom_index);

    // Third pass: insert halogen σ-hole collinear virtual sites (LPH) for aromatic Cl/Br/I
    let mut lone_pairs = Vec::new();
    let mut lp_counter = 0usize;
    let mut to_insert = Vec::new();

    for idx in 0..real_count {
        let dist_opt = match mol.atoms[idx].cgenff_type.as_str() {
            "CLGR1" => Some(1.6400),
            "BRGR1" => Some(1.8500),
            "IGR1" => Some(2.0000),
            _ => None,
        };
        if let Some(dist) = dist_opt {
            if let Some((parent_idx, _)) = mol.neighbors(idx).into_iter().next() {
                lp_counter += 1;
                to_insert.push((lp_counter, idx, parent_idx, dist));
            }
        }
    }

    for (lp_num, host_idx, parent_idx, dist) in to_insert {
        let host = &mol.atoms[host_idx];
        let parent = &mol.atoms[parent_idx];
        let dx = host.x - parent.x;
        let dy = host.y - parent.y;
        let dz = host.z - parent.z;
        let len = (dx * dx + dy * dy + dz * dz).sqrt().max(1e-6);
        let ux = dx / len;
        let uy = dy / len;
        let uz = dz / len;

        // Place LP at `dist` along parent -> host direction beyond host
        let lpx = host.x + ux * dist;
        let lpy = host.y + uy * dist;
        let lpz = host.z + uz * dist;

        // Also place vis_x / vis_y collinearly
        let vdx = host.vis_x - parent.vis_x;
        let vdy = host.vis_y - parent.vis_y;
        let vlen = (vdx * vdx + vdy * vdy).sqrt().max(1e-6);
        let vis_x = host.vis_x + (vdx / vlen) * 0.19;
        let vis_y = host.vis_y + (vdy / vlen) * 0.19;

        let lp_name = format!("LP{}", lp_num);
        let lp_index = mol.atoms.len();
        let host_name = host.name.clone();
        let parent_name = parent.name.clone();

        mol.atoms.push(Atom {
            index: lp_index,
            original_name: lp_name.clone(),
            name: lp_name.clone(),
            element: "LP".into(),
            atomic_number: 0,
            x: lpx,
            y: lpy,
            z: lpz,
            vis_x,
            vis_y,
            input_type: "LPH".into(),
            formal_charge: 0,
            degree: 1,
            valence: 0.0,
            is_aromatic: false,
            in_ring: false,
            ring_sizes: Vec::new(),
            is_bridgehead: false,
            cgenff_type: "LPH".into(),
            mass: 0.0,
            partial_charge: 0.050,
            charge_penalty: 0.0,
            is_lone_pair: true,
            lone_pair_spec: Some(LonePairSpec {
                host_index: host_idx,
                parent_index: parent_idx,
                distance: dist,
                scale: 0.0,
            }),
        });

        assignments.push(AtomTypeAssignment {
            atom_index: lp_index,
            atom_name: lp_name.clone(),
            element: "LP".into(),
            cgenff_type: "LPH".into(),
            rule_reason: format!(
                "Collinear σ-hole virtual site on {} ({} Å)",
                host_name, dist
            ),
        });

        lone_pairs.push(LonePairInsertion {
            lp_index,
            lp_name,
            host_atom: host_name,
            parent_atom: parent_name,
            distance_angstrom: dist,
            charge_transfer: 0.050,
        });
    }

    AtomTypingSummary {
        assignments,
        lone_pairs,
    }
}

fn classify_heavy_atom(mol: &Molecule, idx: usize) -> (String, String) {
    let atom = &mol.atoms[idx];
    let nbrs = mol.neighbors(idx);
    let h_count = nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].element == "H").count();
    let double_o = nbrs
        .iter()
        .filter(|&&(nb, b)| {
            mol.atoms[nb].element == "O" && mol.bonds[b].kekule_order == BondOrder::Double
        })
        .count();
    let single_o = nbrs
        .iter()
        .filter(|&&(nb, b)| {
            mol.atoms[nb].element == "O" && mol.bonds[b].kekule_order == BondOrder::Single
        })
        .count();
    let triple_n = nbrs
        .iter()
        .any(|&(nb, b)| {
            mol.atoms[nb].element == "N" && mol.bonds[b].kekule_order == BondOrder::Triple
        });
    let has_double_bond = nbrs
        .iter()
        .any(|&(_, b)| mol.bonds[b].kekule_order == BondOrder::Double);
    let has_triple_bond = nbrs
        .iter()
        .any(|&(_, b)| mol.bonds[b].kekule_order == BondOrder::Triple);
    let n_nbrs = nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].element == "N").count();
    let s_nbrs = nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].element == "S").count();
    let o_nbrs = nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].element == "O").count();
    let in_5 = atom.ring_sizes.contains(&5);
    let in_6 = atom.ring_sizes.contains(&6);

    match atom.element.as_str() {
        "C" => {
            if triple_n {
                return ("CG1N1".into(), "Nitrile sp carbon (-C≡N)".into());
            }
            if has_triple_bond {
                return ("CG1T1".into(), "Alkyne sp carbon".into());
            }
            // Carbonyl / Carboxylate / Ester / Amide / Urea C=O
            if double_o >= 1 {
                // Check carboxylate (two terminal oxygens, one negative)
                let term_o = nbrs
                    .iter()
                    .filter(|&&(nb, _)| {
                        mol.atoms[nb].element == "O" && mol.atoms[nb].degree == 1
                    })
                    .count();
                if term_o == 2 {
                    return ("CG2O3".into(), "Deprotonated carboxylate carbon (-COO-)".into());
                }
                if atom.in_ring && in_5 && n_nbrs >= 1 {
                    return ("CG2R53".into(), "5-ring lactam / urea / oxazolidinone carbonyl carbon".into());
                }
                if atom.in_ring && in_6 && atom.is_aromatic && n_nbrs >= 1 {
                    return ("CG2R63".into(), "6-ring aromatic amide / urea / xanthine carbonyl carbon".into());
                }
                if (n_nbrs >= 2) || (n_nbrs >= 1 && single_o >= 1) || (single_o >= 2) {
                    return ("CG2O6".into(), "Urea / carbamate / carbonate carbonyl carbon".into());
                }
                if single_o >= 1 {
                    return ("CG2O2".into(), "Ester / carboxylic acid carbonyl carbon".into());
                }
                if n_nbrs >= 1 {
                    return ("CG2O1".into(), "Amide carbonyl carbon".into());
                }
                if h_count >= 1 {
                    return ("CG2O4".into(), "Aldehyde carbonyl carbon".into());
                }
                return ("CG2O5".into(), "Ketone carbonyl carbon".into());
            }

            // Aromatic ring carbons
            if atom.is_aromatic {
                if in_5 && in_6 {
                    return ("CG2RC0".into(), "Fused 5/6 aromatic ring bridgehead carbon".into());
                }
                if in_5 {
                    let hetero_in_ring = nbrs
                        .iter()
                        .filter(|&&(nb, b)| {
                            mol.bonds[b].in_ring
                                && matches!(mol.atoms[nb].element.as_str(), "N" | "O" | "S")
                        })
                        .count();
                    let double_to_n = nbrs.iter().any(|&(nb, b)| {
                        mol.atoms[nb].element == "N"
                            && mol.bonds[b].kekule_order == BondOrder::Double
                    });
                    if hetero_in_ring >= 2 {
                        return (
                            "CG2R53".into(),
                            "5-membered aromatic carbon between 2 heteroatoms (imidazole/purine)".into(),
                        );
                    }
                    if double_to_n {
                        return ("CG2R52".into(), "5-membered aromatic carbon double-bonded to N".into());
                    }
                    if atom.is_bridgehead {
                        return ("CG2R53".into(), "5-membered aromatic bridgehead carbon".into());
                    }
                    return ("CG2R51".into(), "5-membered aromatic heterocycle carbon".into());
                }
                if in_6 {
                    // Check amidine/guanidine 6-ring carbon (bonded to >=2 N atoms, e.g. pyrimidine/purine C2/C6)
                    if n_nbrs >= 2 {
                        return (
                            "CG2R64".into(),
                            "6-ring aromatic amidine/guanidine carbon (between 2+ N)".into(),
                        );
                    }
                    // Check if bonded to F (official CG2R66 = 6-mem aromatic C bound to F)
                    if nbrs.iter().any(|&(nb, _)| mol.atoms[nb].element == "F") {
                        return ("CG2R66".into(), "6-ring aromatic carbon bonded to fluorine".into());
                    }
                    // Check if bonded to another aromatic 6-ring carbon via exocyclic bond (biphenyl -> CG2R67)
                    let exo_ar6 = nbrs.iter().any(|&(nb, b)| {
                        !mol.bonds[b].in_ring
                            && mol.atoms[nb].element == "C"
                            && mol.atoms[nb].is_aromatic
                            && mol.atoms[nb].ring_sizes.contains(&6)
                    });
                    if exo_ar6 {
                        return ("CG2R67".into(), "Biphenyl-linked 6-ring aromatic carbon".into());
                    }
                    // Check if this 6-ring contains a ring carbonyl (uracil/pyridone -> CG2R62)
                    let ring_has_carbonyl = nbrs.iter().any(|&(nb, b)| {
                        mol.bonds[b].in_ring
                            && mol.atoms[nb].element == "C"
                            && mol.neighbors(nb).iter().any(|&(o, bo)| {
                                mol.atoms[o].element == "O"
                                    && mol.bonds[bo].kekule_order == BondOrder::Double
                            })
                    });
                    if ring_has_carbonyl {
                        return (
                            "CG2R62".into(),
                            "6-ring aromatic C adjacent to ring carbonyl (pyridone/uracil)".into(),
                        );
                    }
                    return ("CG2R61".into(), "6-membered aromatic ring carbon".into());
                }
            }

            // Non-aromatic sp2 alkene / conjugated diene / imine carbon
            if has_double_bond || atom.degree == 3 {
                if h_count == 2 {
                    return ("CG2D2".into(), "Terminal alkene =CH2 carbon".into());
                }
                // Check if conjugated (single-bonded to another sp2/aromatic carbon)
                let conjugated = nbrs.iter().any(|&(nb, b)| {
                    mol.bonds[b].kekule_order == BondOrder::Single
                        && mol.atoms[nb].element == "C"
                        && (mol.atoms[nb].is_aromatic || mol.atoms[nb].degree == 3)
                });
                if conjugated && h_count == 0 {
                    return ("CG2DC1".into(), "Conjugated alkene sp2 carbon".into());
                }
                return ("CG2D1".into(), "Alkene / sp2 carbon".into());
            }

            // Aliphatic sp3 carbons (including bicyclic bridgehead & 3-, 4-, 5-membered cyclic aliphatic CGenFF types)
            if atom.in_ring {
                if atom.is_bridgehead && atom.ring_sizes.iter().any(|&s| s <= 5) {
                    return ("CG3RC1".into(), "Aliphatic bridgehead carbon in bicyclic ring (<=5)".into());
                }
                if atom.ring_sizes.contains(&3) {
                    return ("CG3C31".into(), "Cyclopropyl sp3 carbon".into());
                }
                if atom.ring_sizes.contains(&4) {
                    return ("CG3C41".into(), "Cyclobutyl sp3 carbon".into());
                }
                if atom.ring_sizes.contains(&5) {
                    return match h_count {
                        2 => ("CG3C52".into(), "5-membered aliphatic ring CH2 carbon".into()),
                        1 => ("CG3C51".into(), "5-membered aliphatic ring CH carbon".into()),
                        _ => ("CG3C50".into(), "5-membered aliphatic ring quaternary carbon".into()),
                    };
                }
            }
            let next_to_pos_n = nbrs
                .iter()
                .any(|&(nb, _)| mol.atoms[nb].element == "N" && mol.atoms[nb].formal_charge > 0);
            match h_count {
                3 => ("CG331".into(), "Aliphatic methyl (-CH3) sp3 carbon".into()),
                2 => {
                    if next_to_pos_n {
                        ("CG324".into(), "Methylene adjacent to cationic nitrogen".into())
                    } else {
                        ("CG321".into(), "Aliphatic methylene (-CH2-) sp3 carbon".into())
                    }
                }
                1 => ("CG311".into(), "Aliphatic methine (>CH-) sp3 carbon".into()),
                _ => {
                    if o_nbrs + n_nbrs + s_nbrs == 0 {
                        ("CG301".into(), "Quaternary aliphatic sp3 carbon".into())
                    } else {
                        ("CG301".into(), "Substituted quaternary sp3 carbon".into())
                    }
                }
            }
        }
        "N" => {
            if has_triple_bond {
                return ("NG1T1".into(), "Nitrile sp nitrogen (-C≡N)".into());
            }
            if atom.is_aromatic {
                if in_5 {
                    if atom.degree == 3 {
                        return ("NG2R51".into(), "5-ring pyrrole/imidazole-NH aromatic nitrogen".into());
                    }
                    return ("NG2R50".into(), "5-ring imine-like aromatic nitrogen (=N-)".into());
                }
                if in_6 {
                    if atom.degree == 3 {
                        return ("NG2R61".into(), "6-ring pyridone/xanthine planar nitrogen".into());
                    }
                    // Pyrimidine / pyrazine / purine N (=N- in 6-ring with another heteroatom)
                    let ortho_or_meta_hetero = nbrs.iter().any(|&(nb, _)| {
                        mol.neighbors(nb).iter().any(|&(n2, _)| {
                            n2 != idx
                                && mol.atoms[n2].in_ring
                                && matches!(mol.atoms[n2].element.as_str(), "N" | "O" | "S")
                        })
                    });
                    if ortho_or_meta_hetero {
                        return (
                            "NG2R62".into(),
                            "6-ring diazine/pyrimidine/purine aromatic nitrogen".into(),
                        );
                    }
                    return ("NG2R60".into(), "6-ring pyridine aromatic nitrogen".into());
                }
            }
            // Check amide / sulfonamide / aniline
            let bonded_to_carbonyl = nbrs.iter().any(|&(nb, _)| {
                mol.atoms[nb].element == "C"
                    && mol.neighbors(nb).iter().any(|&(o, b)| {
                        mol.atoms[o].element == "O"
                            && mol.bonds[b].kekule_order == BondOrder::Double
                    })
            });
            if bonded_to_carbonyl {
                if atom.in_ring && in_5 && !atom.is_aromatic {
                    return ("NG2R53".into(), "5-ring non-aromatic lactam amide nitrogen".into());
                }
                return match h_count {
                    2 => ("NG2S2".into(), "Primary amide nitrogen (-CONH2)".into()),
                    1 => ("NG2S1".into(), "Secondary amide nitrogen (-CONH-)".into()),
                    _ => ("NG2S0".into(), "Tertiary amide nitrogen (-CONR2)".into()),
                };
            }
            if atom.formal_charge > 0 {
                return ("NG3P3".into(), "Protonated ammonium nitrogen".into());
            }
            if o_nbrs >= 2 {
                return ("NG2O1".into(), "Nitro group nitrogen (-NO2)".into());
            }
            if has_double_bond {
                return ("NG2D1".into(), "Imine / azo sp2 double-bonded nitrogen (=N-)".into());
            }
            let bonded_to_aromatic = nbrs.iter().any(|&(nb, _)| mol.atoms[nb].is_aromatic);
            if bonded_to_aromatic && h_count >= 1 {
                return ("NG2S3".into(), "Aniline / aromatic amine nitrogen".into());
            }
            if atom.in_ring && in_5 {
                return ("NG3C51".into(), "5-membered aliphatic ring amine nitrogen".into());
            }
            match h_count {
                2 => ("NG321".into(), "Primary aliphatic amine (-NH2)".into()),
                1 => ("NG311".into(), "Secondary aliphatic amine (>NH)".into()),
                _ => ("NG301".into(), "Tertiary aliphatic amine (>N-)".into()),
            }
        }
        "O" => {
            if atom.is_aromatic && in_5 {
                return ("OG2R50".into(), "5-ring furan/oxazole aromatic oxygen".into());
            }
            // Check carboxylate oxygen
            let parent_is_carboxylate = nbrs.iter().any(|&(nb, _)| {
                mol.atoms[nb].element == "C"
                    && mol
                        .neighbors(nb)
                        .iter()
                        .filter(|&&(o, _)| mol.atoms[o].element == "O" && mol.atoms[o].degree == 1)
                        .count()
                        == 2
            });
            if parent_is_carboxylate && atom.degree == 1 {
                return ("OG2D2".into(), "Carboxylate resonant oxygen (-COO-)".into());
            }
            if has_double_bond {
                if nbrs.iter().any(|&(nb, _)| {
                    mol.atoms[nb].element == "N"
                        && mol
                            .neighbors(nb)
                            .iter()
                            .filter(|&&(o2, _)| mol.atoms[o2].element == "O")
                            .count()
                            >= 2
                }) {
                    return ("OG2N1".into(), "Nitro group oxygen (-NO2)".into());
                }
                if nbrs.iter().any(|&(nb, _)| matches!(mol.atoms[nb].element.as_str(), "S" | "P")) {
                    return ("OG2P1".into(), "Phosphate / sulfate / sulfone =O oxygen".into());
                }
                if let Some(&(c_idx, _)) = nbrs.iter().find(|&&(nb, _)| mol.atoms[nb].element == "C") {
                    let c_nbrs = mol.neighbors(c_idx);
                    let c_has_n = c_nbrs.iter().any(|&(n2, _)| mol.atoms[n2].element == "N");
                    let c_has_single_o = c_nbrs.iter().any(|&(o2, b2)| {
                        o2 != idx && mol.atoms[o2].element == "O" && mol.bonds[b2].kekule_order == BondOrder::Single
                    });
                    let c_has_h = c_nbrs.iter().any(|&(h2, _)| mol.atoms[h2].element == "H");
                    if mol.atoms[c_idx].is_aromatic && mol.atoms[c_idx].ring_sizes.contains(&6) && c_has_n {
                        return ("OG2D4".into(), "6-ring aromatic amide / urea / xanthine carbonyl oxygen (=O)".into());
                    }
                    if !c_has_n && !c_has_single_o && !c_has_h {
                        return ("OG2D3".into(), "Ketone carbonyl oxygen (=O)".into());
                    }
                }
                return ("OG2D1".into(), "Carbonyl double-bonded oxygen (=O)".into());
            }
            if atom.degree == 1
                && nbrs.iter().any(|&(nb, _)| {
                    mol.atoms[nb].element == "N"
                        && mol
                            .neighbors(nb)
                            .iter()
                            .filter(|&&(o2, _)| mol.atoms[o2].element == "O")
                            .count()
                            >= 2
                })
            {
                return ("OG2N1".into(), "Nitro group oxygen (-NO2)".into());
            }
            if atom.degree == 1
                && nbrs
                    .iter()
                    .any(|&(nb, _)| matches!(mol.atoms[nb].element.as_str(), "S" | "P"))
            {
                return ("OG2P1".into(), "Terminal oxygen on phosphate/sulfate/sulfone".into());
            }
            if h_count >= 1 {
                return ("OG311".into(), "Hydroxyl / alcohol / acid oxygen (-OH)".into());
            }
            // Ester alkoxy -O- bonded to carbonyl C
            let bonded_to_carbonyl = nbrs.iter().any(|&(nb, _)| {
                mol.atoms[nb].element == "C"
                    && mol.neighbors(nb).iter().any(|&(o, b)| {
                        mol.atoms[o].element == "O"
                            && mol.bonds[b].kekule_order == BondOrder::Double
                    })
            });
            if bonded_to_carbonyl {
                return ("OG302".into(), "Ester / lactone alkoxy oxygen (-C(=O)-O-)".into());
            }
            if atom.in_ring {
                if atom.ring_sizes.contains(&3) {
                    return ("OG3C31".into(), "3-membered epoxide ring oxygen".into());
                }
                if atom.ring_sizes.contains(&5) {
                    return ("OG3C51".into(), "5-membered aliphatic ring ether oxygen".into());
                }
                if atom.ring_sizes.contains(&6) {
                    return ("OG3C61".into(), "6-membered aliphatic ring ether oxygen".into());
                }
            }
            ("OG301".into(), "Ether oxygen (-O-)".into())
        }
        "S" => {
            if atom.is_aromatic && in_5 {
                return ("SG2R50".into(), "5-ring thiophene aromatic sulfur".into());
            }
            if has_double_bond && atom.degree == 1 {
                return ("SG2D1".into(), "Thiocarbonyl double-bonded sulfur (=S)".into());
            }
            if double_o >= 2 || o_nbrs >= 2 {
                if o_nbrs >= 3 {
                    return ("SG3O1".into(), "Sulfate / sulfonate sulfur (-SO3-)".into());
                }
                return ("SG3O2".into(), "Neutral sulfone / sulfonamide sulfur (-SO2-)".into());
            }
            if double_o == 1 || o_nbrs == 1 {
                return ("SG3O3".into(), "Sulfoxide sulfur (-S(=O)-)".into());
            }
            if s_nbrs >= 1 {
                return ("SG301".into(), "Disulfide sulfur (C-S-S-C)".into());
            }
            ("SG311".into(), "Thiol / thioether sulfur (-SH / -S-)".into())
        }
        "P" => ("PG1".into(), "Phosphate / phosphonate phosphorus".into()),
        "F" => {
            if let Some(&(parent, _)) = nbrs.first() {
                if mol.atoms[parent].is_aromatic {
                    ("FGR1".into(), "Aromatic fluorine (Ar-F)".into())
                } else {
                    let f_count = mol
                        .neighbors(parent)
                        .iter()
                        .filter(|&&(nb, _)| mol.atoms[nb].element == "F")
                        .count();
                    match f_count {
                        3 => ("FGA3".into(), "Trifluoromethyl (-CF3) fluorine".into()),
                        2 => ("FGA2".into(), "Difluoromethyl (-CF2-) fluorine".into()),
                        _ => ("FGA1".into(), "Aliphatic monofluoro (C-F) fluorine".into()),
                    }
                }
            } else {
                ("FGA1".into(), "Aliphatic fluorine (C-F)".into())
            }
        }
        "Cl" => {
            if nbrs.iter().any(|&(nb, _)| mol.atoms[nb].is_aromatic) {
                ("CLGR1".into(), "Aromatic chlorine (Ar-Cl) with σ-hole LPH".into())
            } else {
                ("CLGA1".into(), "Aliphatic chlorine (C-Cl)".into())
            }
        }
        "Br" => {
            if nbrs.iter().any(|&(nb, _)| mol.atoms[nb].is_aromatic) {
                ("BRGR1".into(), "Aromatic bromine (Ar-Br) with σ-hole LPH".into())
            } else {
                ("BRGA1".into(), "Aliphatic bromine (C-Br)".into())
            }
        }
        "I" => {
            if nbrs.iter().any(|&(nb, _)| mol.atoms[nb].is_aromatic) {
                ("IGR1".into(), "Aromatic iodine (Ar-I) with σ-hole LPH".into())
            } else {
                ("IGA1".into(), "Aliphatic iodine (C-I)".into())
            }
        }
        _ => ("CG321".into(), "Fallback generic type".into()),
    }
}

fn classify_hydrogen(mol: &Molecule, idx: usize) -> (String, String) {
    let nbrs = mol.neighbors(idx);
    let Some(&(parent_idx, _)) = nbrs.first() else {
        return ("HGA2".into(), "Unbonded hydrogen fallback".into());
    };
    let parent = &mol.atoms[parent_idx];
    let ptype = parent.cgenff_type.as_str();

    match parent.element.as_str() {
        "O" | "N" | "S" => {
            if parent.formal_charge > 0 {
                ("HGP2".into(), "Polar hydrogen on cationic heteroatom".into())
            } else if parent.element == "S" {
                ("HGP3".into(), "Polar hydrogen on thiol (-SH)".into())
            } else if ptype == "NG2S3" {
                ("HGP4".into(), "Polar hydrogen on conjugated aromatic -NH2".into())
            } else if ptype == "NG311" {
                ("HGPAM1".into(), "Polar hydrogen on neutral secondary amine".into())
            } else if ptype == "NG321" {
                ("HGPAM2".into(), "Polar hydrogen on neutral primary amine".into())
            } else {
                ("HGP1".into(), "Polar hydrogen on neutral N/O/S".into())
            }
        }
        "C" => {
            if parent.is_aromatic {
                if parent.ring_sizes.contains(&5) {
                    let adj_hetero = mol.neighbors(parent_idx).iter().any(|&(nb, _)| {
                        nb != idx && matches!(mol.atoms[nb].element.as_str(), "N" | "O" | "S")
                    });
                    if ptype == "CG2R52" || ptype == "CG2R53" || adj_hetero {
                        ("HGR52".into(), "5-ring aromatic H adjacent to heteroatom".into())
                    } else {
                        ("HGR51".into(), "5-ring aromatic heterocycle C-H".into())
                    }
                } else {
                    // Check if ortho to a ring heteroatom or halogen substituent
                    let ortho_hetero_or_hal = mol.neighbors(parent_idx).iter().any(|&(nb, _)| {
                        if nb == idx {
                            return false;
                        }
                        let el = mol.atoms[nb].element.as_str();
                        if matches!(el, "N" | "O" | "S") {
                            return true;
                        }
                        // Check substituent on ortho aromatic carbon (e.g. Cl/F/Br)
                        if mol.atoms[nb].is_aromatic {
                            return mol.neighbors(nb).iter().any(|&(sub, _)| {
                                matches!(mol.atoms[sub].element.as_str(), "Cl" | "Br" | "F" | "I")
                            });
                        }
                        false
                    });
                    if ortho_hetero_or_hal {
                        ("HGR62".into(), "6-ring aromatic H adjacent to heteroatom/halogen".into())
                    } else {
                        ("HGR61".into(), "6-ring aromatic phenyl C-H".into())
                    }
                }
            } else {
                match ptype {
                    "CG331" => ("HGA3".into(), "Aliphatic methyl (-CH3) hydrogen".into()),
                    "CG321" | "CG324" | "CG3C52" => {
                        ("HGA2".into(), "Aliphatic methylene (-CH2-) hydrogen".into())
                    }
                    "CG311" | "CG3C51" | "CG3C41" | "CG3C31" | "CG3RC1" => {
                        let parent_h_count = mol
                            .neighbors(parent_idx)
                            .iter()
                            .filter(|&&(nb, _)| mol.atoms[nb].element == "H")
                            .count();
                        if parent_h_count >= 2 {
                            ("HGA2".into(), "Cyclic aliphatic -CH2- hydrogen".into())
                        } else {
                            ("HGA1".into(), "Aliphatic methine (>CH-) hydrogen".into())
                        }
                    }
                    "CG2D1" => ("HGA4".into(), "Internal alkene (=CH-) hydrogen".into()),
                    "CG2D2" => ("HGA5".into(), "Terminal alkene (=CH2) hydrogen".into()),
                    "CG2O4" => ("HGR52".into(), "Aldehyde C(=O)H hydrogen".into()),
                    _ => ("HGA2".into(), "Aliphatic C-H hydrogen".into()),
                }
            }
        }
        _ => ("HGA2".into(), "Generic hydrogen".into()),
    }
}
