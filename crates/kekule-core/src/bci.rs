use crate::analogy::atom_type_penalty;
use crate::forcefield::ForceField;
use crate::graph::Molecule;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::sync::RwLock;

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct BciKey {
    pub type_a: String,
    pub type_b: String,
    pub order: u8,
}

impl BciKey {
    /// Returns canonical key (type_a <= type_b) and sign (+1.0 if not flipped, -1.0 if flipped).
    pub fn canonical(a: &str, b: &str, order: u8) -> (Self, f64) {
        if a <= b {
            (
                Self {
                    type_a: a.to_string(),
                    type_b: b.to_string(),
                    order,
                },
                1.0,
            )
        } else {
            (
                Self {
                    type_a: b.to_string(),
                    type_b: a.to_string(),
                    order,
                },
                -1.0,
            )
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BciContribution {
    pub bond_index: usize,
    pub atom_a: String,
    pub atom_b: String,
    pub delta_q_on_a: f64,
    pub matched_key: String,
    pub penalty: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChargeSummary {
    pub total_charge: f64,
    pub max_charge_penalty: f64,
    pub bci_table_size: usize,
    pub solver_residual_rms: f64,
    pub contributions: Vec<BciContribution>,
}

type BciLookupCache = HashMap<(String, String, u8), (f64, f64, String)>;

/// Fitted Bond-Charge-Increment (BCI) model derived mathematically from `top_all36_cgenff.rtf`
/// via regularized sparse least squares: (A^T A + λI) b = A^T (q_rtf - q_formal).
pub struct BciModel {
    pub increments: HashMap<BciKey, f64>,
    pub training_rms: f64,
    lookup_cache: RwLock<BciLookupCache>,
}

impl BciModel {
    pub fn fit_from_forcefield(ff: &ForceField) -> Self {
        // Assign an index to every distinct non-symmetric bond key across all RTF residues
        let mut key_to_col: HashMap<BciKey, usize> = HashMap::new();
        let mut col_to_key: Vec<BciKey> = Vec::new();

        // Each row in A corresponds to an atom in a RESI entry:
        // row_entries[row] = Vec<(col, +1.0 or -1.0)>, rhs[row] = q_rtf - q_formal
        let mut rows: Vec<Vec<(usize, f64)>> = Vec::new();
        let mut rhs: Vec<f64> = Vec::new();

        for resi in &ff.residues {
            // Skip heavily multi-charged or weird inorganic species so neutral organic BCIs stay razor-sharp
            if resi.total_charge.abs() > 1.5 || resi.atoms.len() < 2 {
                continue;
            }

            // Fold LPH lone-pair charges onto their host halogen atoms before building bond incidence rows
            let mut lp_to_host: HashMap<&str, &str> = HashMap::new();
            for lp in &resi.lone_pairs {
                lp_to_host.insert(lp.lp_name.as_str(), lp.host_name.as_str());
            }

            let mut real_atoms: Vec<(String, String, f64)> = Vec::with_capacity(resi.atoms.len());
            let mut name_to_idx: HashMap<&str, usize> = HashMap::new();
            let mut lp_charges: Vec<(&str, f64)> = Vec::new();

            for a in &resi.atoms {
                if a.atom_type == "LPH" || a.atom_type.starts_with("LP") {
                    if let Some(&host) = lp_to_host.get(a.name.as_str()) {
                        lp_charges.push((host, a.charge));
                    }
                    continue;
                }
                let idx = real_atoms.len();
                name_to_idx.insert(a.name.as_str(), idx);
                real_atoms.push((a.name.clone(), a.atom_type.clone(), a.charge));
            }
            for (host, q_lp) in lp_charges {
                if let Some(&h_idx) = name_to_idx.get(host) {
                    real_atoms[h_idx].2 += q_lp;
                }
            }

            if real_atoms.is_empty() {
                continue;
            }

            let base_row = rows.len();
            let formal_per_atom = if resi.total_charge.abs() > 0.5 {
                let mut f = vec![0.0; real_atoms.len()];
                let mut placed = false;
                if resi.total_charge < -0.5 {
                    let neg_sites: Vec<usize> = real_atoms
                        .iter()
                        .enumerate()
                        .filter_map(|(i, (_, t, _))| {
                            if t == "OG2D2" || t == "OG2P1" || t == "OG312" {
                                Some(i)
                            } else {
                                None
                            }
                        })
                        .collect();
                    if !neg_sites.is_empty() {
                        let per = resi.total_charge / neg_sites.len() as f64;
                        for i in neg_sites {
                            f[i] = per;
                        }
                        placed = true;
                    }
                } else if resi.total_charge > 0.5 {
                    let pos_sites: Vec<usize> = real_atoms
                        .iter()
                        .enumerate()
                        .filter_map(|(i, (_, t, _))| {
                            if t.starts_with("NG3P") || t.starts_with("NG2P") || t == "NG2R52" {
                                Some(i)
                            } else {
                                None
                            }
                        })
                        .collect();
                    if !pos_sites.is_empty() {
                        let per = resi.total_charge / pos_sites.len() as f64;
                        for i in pos_sites {
                            f[i] = per;
                        }
                        placed = true;
                    }
                }
                if !placed {
                    // Skip ambiguous charged residues rather than smearing formal charge across carbons
                    continue;
                }
                f
            } else {
                vec![0.0; real_atoms.len()]
            };

            for (i, (_, _, q)) in real_atoms.iter().enumerate() {
                rows.push(Vec::new());
                rhs.push(*q - formal_per_atom[i]);
            }

            for bond in &resi.bonds {
                let (Some(&ia), Some(&ib)) = (
                    name_to_idx.get(bond.a.as_str()),
                    name_to_idx.get(bond.b.as_str()),
                ) else {
                    continue;
                };
                let ta = &real_atoms[ia].1;
                let tb = &real_atoms[ib].1;
                if ta == tb {
                    // Self-type bond has zero BCI by symmetry
                    continue;
                }
                let (key, sign) = BciKey::canonical(ta, tb, bond.order);
                let col = *key_to_col.entry(key.clone()).or_insert_with(|| {
                    let idx = col_to_key.len();
                    col_to_key.push(key);
                    idx
                });
                rows[base_row + ia].push((col, sign));
                rows[base_row + ib].push((col, -sign));
            }
        }

        let m = col_to_key.len();
        if m == 0 {
            return Self {
                increments: HashMap::new(),
                training_rms: 0.0,
                lookup_cache: RwLock::new(HashMap::new()),
            };
        }

        // Solve (A^T A + λ I) b = A^T y via Conjugate Gradient (fast, sparse, machine precision)
        let lambda = 1e-4f64;
        let mut at_y = vec![0.0f64; m];
        for (row, &y_val) in rows.iter().zip(rhs.iter()) {
            for &(col, coeff) in row {
                at_y[col] += coeff * y_val;
            }
        }

        let apply_ata = |x: &[f64]| -> Vec<f64> {
            let mut ax = vec![0.0f64; rows.len()];
            for (r_idx, row) in rows.iter().enumerate() {
                let mut sum = 0.0;
                for &(col, coeff) in row {
                    sum += coeff * x[col];
                }
                ax[r_idx] = sum;
            }
            let mut out = vec![0.0f64; m];
            for (r_idx, row) in rows.iter().enumerate() {
                let v = ax[r_idx];
                for &(col, coeff) in row {
                    out[col] += coeff * v;
                }
            }
            for i in 0..m {
                out[i] += lambda * x[i];
            }
            out
        };

        let mut b = vec![0.0f64; m];
        let mut r = at_y.clone();
        let mut p = r.clone();
        let mut rs_old: f64 = r.iter().map(|v| v * v).sum();

        for _ in 0..m.clamp(80, 400) {
            if rs_old.sqrt() < 1e-11 {
                break;
            }
            let ap = apply_ata(&p);
            let denom: f64 = p.iter().zip(ap.iter()).map(|(pi, api)| pi * api).sum();
            if denom.abs() < 1e-18 {
                break;
            }
            let alpha = rs_old / denom;
            for i in 0..m {
                b[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            let rs_new: f64 = r.iter().map(|v| v * v).sum();
            if rs_new.sqrt() < 1e-11 {
                break;
            }
            let beta = rs_new / rs_old;
            for i in 0..m {
                p[i] = r[i] + beta * p[i];
            }
            rs_old = rs_new;
        }

        // Compute training RMS residual
        let mut sq_err = 0.0f64;
        for (row, &y_val) in rows.iter().zip(rhs.iter()) {
            let pred: f64 = row.iter().map(|&(col, coeff)| coeff * b[col]).sum();
            let diff = pred - y_val;
            sq_err += diff * diff;
        }
        let training_rms = if rows.is_empty() {
            0.0
        } else {
            (sq_err / rows.len() as f64).sqrt()
        };

        let mut increments = HashMap::with_capacity(m);
        for (key, val) in col_to_key.into_iter().zip(b) {
            increments.insert(key, val);
        }

        Self {
            increments,
            training_rms,
            lookup_cache: RwLock::new(HashMap::new()),
        }
    }

    /// Look up BCI for oriented pair (type_a -> type_b, order), falling back to
    /// bond-order-agnostic or analogy-weighted nearest BCI key with a calibrated charge penalty.
    pub fn lookup(&self, type_a: &str, type_b: &str, order: u8) -> (f64, f64, String) {
        if type_a == type_b {
            return (0.0, 0.0, format!("{}-{} (sym)", type_a, type_b));
        }

        let (exact_key, sign) = BciKey::canonical(type_a, type_b, order);
        if let Some(&val) = self.increments.get(&exact_key) {
            return (
                sign * val,
                0.0,
                format!("{}-{}:{}", exact_key.type_a, exact_key.type_b, exact_key.order),
            );
        }

        // Check memoization cache for unseen bond pairs (massive speedup across 1M+ molecules)
        let cache_key = (
            exact_key.type_a.clone(),
            exact_key.type_b.clone(),
            exact_key.order,
        );
        if let Some((val, pen, label)) = self.lookup_cache.read().unwrap().get(&cache_key).cloned()
        {
            return (sign * val, pen, label);
        }

        // Try same atom types with alternate Kekulé order (important in aromatic rings where 1 and 2 alternate)
        for alt_order in [1u8, 2u8, 3u8] {
            if alt_order == order {
                continue;
            }
            let (alt_key, alt_sign) = BciKey::canonical(type_a, type_b, alt_order);
            if let Some(&val) = self.increments.get(&alt_key) {
                let res = (
                    alt_sign * sign * val,
                    1.5,
                    format!(
                        "{}-{}:{} (order-analog)",
                        alt_key.type_a, alt_key.type_b, alt_key.order
                    ),
                );
                self.lookup_cache.write().unwrap().insert(cache_key, res.clone());
                return (sign * res.0, res.1, res.2);
            }
        }

        // Analogy search across fitted BCI table minimizing substitution penalty
        let mut best_pen = f64::INFINITY;
        let mut best_val = 0.0;
        let mut best_label = String::from("electronegativity-fallback");

        for (k, &v) in &self.increments {
            let ord_pen = if k.order == order { 0.0 } else { 4.0 };
            let p_dir = atom_type_penalty(&exact_key.type_a, &k.type_a)
                + atom_type_penalty(&exact_key.type_b, &k.type_b)
                + ord_pen;
            if p_dir < best_pen {
                best_pen = p_dir;
                best_val = v;
                best_label = format!("{}-{}:{} (analog)", k.type_a, k.type_b, k.order);
            }
            let p_rev = atom_type_penalty(&exact_key.type_a, &k.type_b)
                + atom_type_penalty(&exact_key.type_b, &k.type_a)
                + ord_pen;
            if p_rev < best_pen {
                best_pen = p_rev;
                best_val = -v;
                best_label = format!("{}-{}:{} (analog-rev)", k.type_a, k.type_b, k.order);
            }
        }

        let canon_res = if best_pen < 48.0 {
            (best_val, best_pen, best_label)
        } else {
            let en_a = type_electronegativity(&exact_key.type_a);
            let en_b = type_electronegativity(&exact_key.type_b);
            let est = ((en_b - en_a) * 0.14).clamp(-0.35, 0.35);
            (est, 45.0, best_label)
        };
        self.lookup_cache
            .write()
            .unwrap()
            .insert(cache_key, canon_res.clone());
        (sign * canon_res.0, canon_res.1, canon_res.2)
    }
}

/// Stage 5: Compute exact charge-conserving BCI partial charges and per-atom charge penalties.
pub fn assign_bci_charges(mol: &mut Molecule, bci: &BciModel) -> ChargeSummary {
    for atom in &mut mol.atoms {
        if atom.is_lone_pair {
            atom.partial_charge = 0.050;
            atom.charge_penalty = 0.0;
        } else {
            atom.partial_charge = atom.formal_charge as f64;
            atom.charge_penalty = 0.0;
        }
    }

    let mut contributions = Vec::with_capacity(mol.bonds.len());

    for bond in &mol.bonds {
        let a = bond.a;
        let b = bond.b;
        let ta = mol.atoms[a].cgenff_type.clone();
        let tb = mol.atoms[b].cgenff_type.clone();
        let ord = bond.kekule_order.bci_code();

        let (dq_a, penalty, label) = bci.lookup(&ta, &tb, ord);
        mol.atoms[a].partial_charge += dq_a;
        mol.atoms[b].partial_charge -= dq_a;
        mol.atoms[a].charge_penalty = mol.atoms[a].charge_penalty.max(penalty);
        mol.atoms[b].charge_penalty = mol.atoms[b].charge_penalty.max(penalty);

        contributions.push(BciContribution {
            bond_index: bond.index,
            atom_a: mol.atoms[a].name.clone(),
            atom_b: mol.atoms[b].name.clone(),
            delta_q_on_a: dq_a,
            matched_key: label,
            penalty,
        });
    }

    // Apply halogen σ-hole LPH transfer: subtract +0.050 from parent halogen so total charge stays exact!
    let lp_transfers: Vec<(usize, f64)> = mol
        .atoms
        .iter()
        .filter_map(|a| {
            a.lone_pair_spec
                .as_ref()
                .map(|spec| (spec.host_index, a.partial_charge))
        })
        .collect();
    for (host_idx, lp_q) in lp_transfers {
        mol.atoms[host_idx].partial_charge -= lp_q;
    }

    // Round to 3 decimal places cleanly while preserving exact integer total charge
    let target_total = mol.total_formal_charge as f64;
    for atom in &mut mol.atoms {
        if !atom.is_lone_pair {
            atom.partial_charge = (atom.partial_charge * 1000.0).round() / 1000.0;
        }
    }
    let current_sum: f64 = mol.atoms.iter().map(|a| a.partial_charge).sum();
    let drift = target_total - current_sum;
    if drift.abs() > 1e-6 {
        if let Some(heavy) = mol
            .atoms
            .iter_mut()
            .find(|a| !a.is_lone_pair && a.element != "H")
        {
            heavy.partial_charge = ((heavy.partial_charge + drift) * 1000.0).round() / 1000.0;
        }
    }

    let total_charge_raw: f64 = mol.atoms.iter().map(|a| a.partial_charge).sum();
    let total_charge = if total_charge_raw.abs() < 1e-9 {
        0.0
    } else {
        total_charge_raw
    };
    let max_charge_penalty = mol
        .atoms
        .iter()
        .map(|a| a.charge_penalty)
        .fold(0.0f64, f64::max);

    ChargeSummary {
        total_charge,
        max_charge_penalty,
        bci_table_size: bci.increments.len(),
        solver_residual_rms: bci.training_rms,
        contributions,
    }
}

fn type_electronegativity(t: &str) -> f64 {
    if t.starts_with("FG") {
        3.98
    } else if t.starts_with("OG") {
        3.44
    } else if t.starts_with("CLG") {
        3.16
    } else if t.starts_with("NG") {
        3.04
    } else if t.starts_with("BRG") {
        2.96
    } else if t.starts_with("IG") {
        2.66
    } else if t.starts_with("SG") {
        2.58
    } else if t.starts_with("CG") {
        2.55
    } else if t.starts_with("HG") {
        2.20
    } else {
        2.50
    }
}
