use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum ParseError {
    #[error("unsupported or empty molecular input format")]
    UnsupportedFormat,
    #[error("malformed MOL2 file: {0}")]
    InvalidMol2(String),
    #[error("malformed SDF/MOL file: {0}")]
    InvalidSdf(String),
    #[error("malformed PDB file: {0}")]
    InvalidPdb(String),
    #[error("malformed SMILES string: {0}")]
    InvalidSmiles(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum InputFormat {
    Mol2,
    Sdf,
    Pdb,
    Smiles,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BondOrder {
    Single,
    Double,
    Triple,
    Aromatic,
    Amide,
}

impl BondOrder {
    pub fn numeric(self) -> f64 {
        match self {
            BondOrder::Single => 1.0,
            BondOrder::Double => 2.0,
            BondOrder::Triple => 3.0,
            BondOrder::Aromatic => 1.5,
            BondOrder::Amide => 1.5,
        }
    }

    pub fn mol2_str(self) -> &'static str {
        match self {
            BondOrder::Single => "1",
            BondOrder::Double => "2",
            BondOrder::Triple => "3",
            BondOrder::Aromatic => "ar",
            BondOrder::Amide => "am",
        }
    }

    pub fn bci_code(self) -> u8 {
        match self {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic | BondOrder::Amide => 4,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Atom {
    pub index: usize,
    pub original_name: String,
    pub name: String,
    pub element: String,
    pub atomic_number: u8,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    /// Projected 2D viewport coordinates normalized for clean visualization
    pub vis_x: f64,
    pub vis_y: f64,
    pub input_type: String,
    pub formal_charge: i8,
    pub degree: usize,
    pub valence: f64,
    pub is_aromatic: bool,
    pub in_ring: bool,
    pub ring_sizes: Vec<usize>,
    pub is_bridgehead: bool,
    /// Assigned in Stage 4
    pub cgenff_type: String,
    pub mass: f64,
    /// Assigned in Stage 5
    pub partial_charge: f64,
    pub charge_penalty: f64,
    pub is_lone_pair: bool,
    /// For LPH virtual sites: (host_halogen_idx, parent_carbon_idx, dist_angstrom)
    pub lone_pair_spec: Option<LonePairSpec>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LonePairSpec {
    pub host_index: usize,
    pub parent_index: usize,
    pub distance: f64,
    pub scale: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Bond {
    pub index: usize,
    pub a: usize,
    pub b: usize,
    pub input_order: BondOrder,
    pub kekule_order: BondOrder,
    pub is_aromatic: bool,
    pub in_ring: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NameDeduplication {
    pub index: usize,
    pub from: String,
    pub to: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Molecule {
    pub name: String,
    pub format: InputFormat,
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    pub renames: Vec<NameDeduplication>,
    pub total_formal_charge: i32,
}

impl Molecule {
    pub fn neighbors(&self, atom_idx: usize) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        for bond in &self.bonds {
            if bond.a == atom_idx {
                out.push((bond.b, bond.index));
            } else if bond.b == atom_idx {
                out.push((bond.a, bond.index));
            }
        }
        out
    }

    pub fn bond_between(&self, a: usize, b: usize) -> Option<&Bond> {
        self.bonds
            .iter()
            .find(|bond| (bond.a == a && bond.b == b) || (bond.a == b && bond.b == a))
    }

    pub fn heavy_atom_count(&self) -> usize {
        self.atoms
            .iter()
            .filter(|a| !a.is_lone_pair && a.element != "H")
            .count()
    }

    pub fn real_atom_count(&self) -> usize {
        self.atoms.iter().filter(|a| !a.is_lone_pair).count()
    }

    pub fn recompute_degrees_and_valence(&mut self) {
        for atom in &mut self.atoms {
            atom.degree = 0;
            atom.valence = 0.0;
        }
        for bond in &self.bonds {
            let ord = bond.kekule_order.numeric();
            if bond.a < self.atoms.len() && bond.b < self.atoms.len() {
                self.atoms[bond.a].degree += 1;
                self.atoms[bond.b].degree += 1;
                self.atoms[bond.a].valence += ord;
                self.atoms[bond.b].valence += ord;
            }
        }
    }

    pub fn compute_vis_projection(&mut self) {
        if self.atoms.is_empty() {
            return;
        }
        let n = self.atoms.len() as f64;
        let cx = self.atoms.iter().map(|a| a.x).sum::<f64>() / n;
        let cy = self.atoms.iter().map(|a| a.y).sum::<f64>() / n;
        let cz = self.atoms.iter().map(|a| a.z).sum::<f64>() / n;

        // Compute covariance matrix for PCA 2D alignment (best viewing plane)
        let mut cov = [[0.0f64; 3]; 3];
        for a in &self.atoms {
            let v = [a.x - cx, a.y - cy, a.z - cz];
            for r in 0..3 {
                for c in 0..3 {
                    cov[r][c] += v[r] * v[c];
                }
            }
        }

        // Power iteration for top two eigenvectors
        let e1 = power_eigenvector(&cov, [1.0, 0.37, 0.19]);
        let lambda1 = rayleigh(&cov, e1);
        let mut cov2 = cov;
        for r in 0..3 {
            for c in 0..3 {
                cov2[r][c] -= lambda1 * e1[r] * e1[c];
            }
        }
        let e2_raw = power_eigenvector(&cov2, [0.17, 1.0, -0.43]);
        // Orthogonalize e2 against e1
        let dot12 = e1[0] * e2_raw[0] + e1[1] * e2_raw[1] + e1[2] * e2_raw[2];
        let mut e2 = [
            e2_raw[0] - dot12 * e1[0],
            e2_raw[1] - dot12 * e1[1],
            e2_raw[2] - dot12 * e1[2],
        ];
        let norm2 = (e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2]).sqrt();
        if norm2 > 1e-8 {
            e2[0] /= norm2;
            e2[1] /= norm2;
            e2[2] /= norm2;
        } else {
            e2 = [0.0, 1.0, 0.0];
        }

        let mut max_r = 1e-6f64;
        for a in &mut self.atoms {
            let v = [a.x - cx, a.y - cy, a.z - cz];
            let px = v[0] * e1[0] + v[1] * e1[1] + v[2] * e1[2];
            let py = v[0] * e2[0] + v[1] * e2[1] + v[2] * e2[2];
            a.vis_x = px;
            a.vis_y = py;
            max_r = max_r.max(px.abs()).max(py.abs());
        }
        for a in &mut self.atoms {
            a.vis_x /= max_r;
            a.vis_y /= max_r;
        }
    }
}

fn power_eigenvector(m: &[[f64; 3]; 3], init: [f64; 3]) -> [f64; 3] {
    let mut v = init;
    let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt().max(1e-12);
    v = [v[0] / norm, v[1] / norm, v[2] / norm];
    for _ in 0..32 {
        let nv = [
            m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
            m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
            m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
        ];
        let n = (nv[0] * nv[0] + nv[1] * nv[1] + nv[2] * nv[2]).sqrt();
        if n < 1e-12 {
            break;
        }
        v = [nv[0] / n, nv[1] / n, nv[2] / n];
    }
    v
}

fn rayleigh(m: &[[f64; 3]; 3], v: [f64; 3]) -> f64 {
    let mv = [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ];
    v[0] * mv[0] + v[1] * mv[1] + v[2] * mv[2]
}

pub fn detect_format(content: &str, filename: Option<&str>) -> InputFormat {
    if let Some(name) = filename {
        let lower = name.to_lowercase();
        if lower.ends_with(".mol2") {
            return InputFormat::Mol2;
        }
        if lower.ends_with(".sdf") || lower.ends_with(".mol") {
            return InputFormat::Sdf;
        }
        if lower.ends_with(".pdb") {
            return InputFormat::Pdb;
        }
        if lower.ends_with(".smi") || lower.ends_with(".smiles") {
            return InputFormat::Smiles;
        }
    }
    if content.contains("@<TRIPOS>MOLECULE") || content.contains("@<TRIPOS>ATOM") {
        InputFormat::Mol2
    } else if content.contains("M  END") || content.contains("V2000") {
        InputFormat::Sdf
    } else if crate::smiles::looks_like_smiles(content.trim()) {
        InputFormat::Smiles
    } else {
        InputFormat::Pdb
    }
}

pub fn parse_molecule(content: &str, filename: Option<&str>) -> Result<Molecule, ParseError> {
    let trimmed = content.trim();
    if trimmed.is_empty() {
        return Err(ParseError::UnsupportedFormat);
    }
    let fmt = detect_format(trimmed, filename);
    let mut mol = match fmt {
        InputFormat::Mol2 => parse_mol2(trimmed)?,
        InputFormat::Sdf => parse_sdf(trimmed)?,
        InputFormat::Pdb => parse_pdb(trimmed)?,
        InputFormat::Smiles => crate::smiles::parse_smiles(trimmed)?,
    };
    sanitize_molecule(&mut mol);
    Ok(mol)
}

pub fn parse_mol2(content: &str) -> Result<Molecule, ParseError> {
    let mut section = "";
    let mut mol_name = String::from("LIG");
    let mut mol_line_idx = 0usize;
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut id_to_idx: HashMap<usize, usize> = HashMap::new();

    for raw_line in content.lines() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line.starts_with("@<TRIPOS>") {
            section = line;
            mol_line_idx = 0;
            continue;
        }

        match section {
            "@<TRIPOS>MOLECULE" => {
                if mol_line_idx == 0 {
                    let candidate = line.split_whitespace().next().unwrap_or("LIG");
                    mol_name = sanitize_resname(candidate);
                }
                mol_line_idx += 1;
            }
            "@<TRIPOS>ATOM" => {
                let parts: Vec<&str> = line.split_whitespace().collect();
                if parts.len() < 6 {
                    continue;
                }
                let atom_id: usize = parts[0]
                    .parse()
                    .map_err(|_| ParseError::InvalidMol2(format!("bad atom id: {}", parts[0])))?;
                let atom_name = parts[1].to_string();
                let x: f64 = parts[2].parse().unwrap_or(0.0);
                let y: f64 = parts[3].parse().unwrap_or(0.0);
                let z: f64 = parts[4].parse().unwrap_or(0.0);
                let sybyl_type = parts[5].to_string();
                let element = element_from_sybyl(&sybyl_type, &atom_name);
                let (atomic_number, mass) = element_properties(&element);
                let idx = atoms.len();
                id_to_idx.insert(atom_id, idx);
                atoms.push(Atom {
                    index: idx,
                    original_name: atom_name.clone(),
                    name: atom_name,
                    element,
                    atomic_number,
                    x,
                    y,
                    z,
                    vis_x: 0.0,
                    vis_y: 0.0,
                    input_type: sybyl_type,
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
            "@<TRIPOS>BOND" => {
                let parts: Vec<&str> = line.split_whitespace().collect();
                if parts.len() < 4 {
                    continue;
                }
                let a_id: usize = parts[1].parse().unwrap_or(0);
                let b_id: usize = parts[2].parse().unwrap_or(0);
                let (&a, &b) = match (id_to_idx.get(&a_id), id_to_idx.get(&b_id)) {
                    (Some(a), Some(b)) => (a, b),
                    _ => continue,
                };
                let order = match parts[3].to_lowercase().as_str() {
                    "1" => BondOrder::Single,
                    "2" => BondOrder::Double,
                    "3" => BondOrder::Triple,
                    "ar" => BondOrder::Aromatic,
                    "am" => BondOrder::Amide,
                    _ => BondOrder::Single,
                };
                bonds.push(Bond {
                    index: bonds.len(),
                    a,
                    b,
                    input_order: order,
                    kekule_order: order,
                    is_aromatic: matches!(order, BondOrder::Aromatic),
                    in_ring: false,
                });
            }
            _ => {}
        }
    }

    if atoms.is_empty() {
        return Err(ParseError::InvalidMol2("no atoms parsed".into()));
    }

    Ok(Molecule {
        name: mol_name,
        format: InputFormat::Mol2,
        atoms,
        bonds,
        renames: Vec::new(),
        total_formal_charge: 0,
    })
}

pub fn parse_sdf(content: &str) -> Result<Molecule, ParseError> {
    let lines: Vec<&str> = content.lines().collect();
    if lines.len() < 4 {
        return Err(ParseError::InvalidSdf("too few lines".into()));
    }
    let mol_name = sanitize_resname(lines[0].trim());
    let counts_line = lines[3];
    let n_atoms: usize = counts_line
        .get(0..3)
        .and_then(|s| s.trim().parse().ok())
        .or_else(|| {
            counts_line
                .split_whitespace()
                .next()
                .and_then(|s| s.parse().ok())
        })
        .ok_or_else(|| ParseError::InvalidSdf("cannot parse atom count".into()))?;
    let n_bonds: usize = counts_line
        .get(3..6)
        .and_then(|s| s.trim().parse().ok())
        .or_else(|| {
            counts_line
                .split_whitespace()
                .nth(1)
                .and_then(|s| s.parse().ok())
        })
        .ok_or_else(|| ParseError::InvalidSdf("cannot parse bond count".into()))?;

    let mut atoms = Vec::with_capacity(n_atoms);
    for i in 0..n_atoms {
        let line = lines
            .get(4 + i)
            .ok_or_else(|| ParseError::InvalidSdf("truncated atom block".into()))?;
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 4 {
            return Err(ParseError::InvalidSdf(format!("bad atom line {}", i + 1)));
        }
        let x: f64 = parts[0].parse().unwrap_or(0.0);
        let y: f64 = parts[1].parse().unwrap_or(0.0);
        let z: f64 = parts[2].parse().unwrap_or(0.0);
        let element = normalize_element(parts[3]);
        let (atomic_number, mass) = element_properties(&element);
        let formal_charge = if parts.len() > 5 {
            match parts[5].parse::<i8>().unwrap_or(0) {
                1 => 3,
                2 => 2,
                3 => 1,
                5 => -1,
                6 => -2,
                7 => -3,
                _ => 0,
            }
        } else {
            0
        };
        atoms.push(Atom {
            index: i,
            original_name: element.clone(),
            name: element.clone(),
            element,
            atomic_number,
            x,
            y,
            z,
            vis_x: 0.0,
            vis_y: 0.0,
            input_type: "SDF".into(),
            formal_charge,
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

    let mut bonds = Vec::with_capacity(n_bonds);
    for i in 0..n_bonds {
        let line = lines
            .get(4 + n_atoms + i)
            .ok_or_else(|| ParseError::InvalidSdf("truncated bond block".into()))?;
        let a_opt = line.get(0..3).and_then(|s| s.trim().parse::<usize>().ok());
        let b_opt = line.get(3..6).and_then(|s| s.trim().parse::<usize>().ok());
        let o_opt = line.get(6..9).and_then(|s| s.trim().parse::<u8>().ok());
        let (a1, b1, ord_num) = match (a_opt, b_opt, o_opt) {
            (Some(a), Some(b), Some(o)) => (a, b, o),
            _ => {
                let parts: Vec<&str> = line.split_whitespace().collect();
                if parts.len() < 3 {
                    continue;
                }
                (
                    parts[0].parse().unwrap_or(0),
                    parts[1].parse().unwrap_or(0),
                    parts[2].parse().unwrap_or(1),
                )
            }
        };
        if a1 == 0 || b1 == 0 || a1 > n_atoms || b1 > n_atoms {
            continue;
        }
        let order = match ord_num {
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            4 => BondOrder::Aromatic,
            _ => BondOrder::Single,
        };
        bonds.push(Bond {
            index: bonds.len(),
            a: a1 - 1,
            b: b1 - 1,
            input_order: order,
            kekule_order: order,
            is_aromatic: matches!(order, BondOrder::Aromatic),
            in_ring: false,
        });
    }

    // Parse M  CHG lines
    for line in lines.iter().skip(4 + n_atoms + n_bonds) {
        if line.starts_with("M  CHG") {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() >= 5 {
                let count: usize = parts[2].parse().unwrap_or(0);
                for k in 0..count {
                    let idx_pos = 3 + 2 * k;
                    if idx_pos + 1 < parts.len() {
                        if let (Ok(a_id), Ok(chg)) =
                            (parts[idx_pos].parse::<usize>(), parts[idx_pos + 1].parse::<i8>())
                        {
                            if a_id >= 1 && a_id <= atoms.len() {
                                atoms[a_id - 1].formal_charge = chg;
                            }
                        }
                    }
                }
            }
        }
    }

    Ok(Molecule {
        name: mol_name,
        format: InputFormat::Sdf,
        atoms,
        bonds,
        renames: Vec::new(),
        total_formal_charge: 0,
    })
}

pub fn parse_pdb(content: &str) -> Result<Molecule, ParseError> {
    let mut mol_name = String::from("LIG");
    let mut atoms = Vec::new();
    let mut serial_to_idx: HashMap<usize, usize> = HashMap::new();
    let mut conect_pairs: Vec<(usize, usize)> = Vec::new();

    for line in content.lines() {
        if line.starts_with("HETATM") || line.starts_with("ATOM  ") {
            let serial: usize = line
                .get(6..11)
                .and_then(|s| s.trim().parse().ok())
                .unwrap_or(atoms.len() + 1);
            let name = line.get(12..16).map(|s| s.trim()).unwrap_or("X").to_string();
            if mol_name == "LIG" {
                if let Some(res) = line.get(17..20).map(|s| s.trim()).filter(|s| !s.is_empty()) {
                    mol_name = sanitize_resname(res);
                }
            }
            let x: f64 = line.get(30..38).and_then(|s| s.trim().parse().ok()).unwrap_or(0.0);
            let y: f64 = line.get(38..46).and_then(|s| s.trim().parse().ok()).unwrap_or(0.0);
            let z: f64 = line.get(46..54).and_then(|s| s.trim().parse().ok()).unwrap_or(0.0);
            let elem_raw = line
                .get(76..78)
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .unwrap_or(&name);
            let element = normalize_element(elem_raw);
            let (atomic_number, mass) = element_properties(&element);
            let idx = atoms.len();
            serial_to_idx.insert(serial, idx);
            atoms.push(Atom {
                index: idx,
                original_name: name.clone(),
                name,
                element,
                atomic_number,
                x,
                y,
                z,
                vis_x: 0.0,
                vis_y: 0.0,
                input_type: "PDB".into(),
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
        } else if line.starts_with("CONECT") {
            let parts: Vec<usize> = line
                .split_whitespace()
                .skip(1)
                .filter_map(|s| s.parse().ok())
                .collect();
            if parts.len() >= 2 {
                let a = parts[0];
                for &b in &parts[1..] {
                    if a < b {
                        conect_pairs.push((a, b));
                    }
                }
            }
        }
    }

    if atoms.is_empty() {
        return Err(ParseError::InvalidPdb("no ATOM/HETATM records found".into()));
    }

    let mut bonds = Vec::new();
    if !conect_pairs.is_empty() {
        conect_pairs.sort_unstable();
        conect_pairs.dedup();
        for (sa, sb) in conect_pairs {
            if let (Some(&a), Some(&b)) = (serial_to_idx.get(&sa), serial_to_idx.get(&sb)) {
                bonds.push(Bond {
                    index: bonds.len(),
                    a,
                    b,
                    input_order: BondOrder::Single,
                    kekule_order: BondOrder::Single,
                    is_aromatic: false,
                    in_ring: false,
                });
            }
        }
    } else {
        // Distance-based covalent bond perception
        for i in 0..atoms.len() {
            for j in (i + 1)..atoms.len() {
                let dx = atoms[i].x - atoms[j].x;
                let dy = atoms[i].y - atoms[j].y;
                let dz = atoms[i].z - atoms[j].z;
                let dist = (dx * dx + dy * dy + dz * dz).sqrt();
                let r_sum = covalent_radius(&atoms[i].element) + covalent_radius(&atoms[j].element);
                if dist > 0.4 && dist <= r_sum + 0.42 {
                    bonds.push(Bond {
                        index: bonds.len(),
                        a: i,
                        b: j,
                        input_order: BondOrder::Single,
                        kekule_order: BondOrder::Single,
                        is_aromatic: false,
                        in_ring: false,
                    });
                }
            }
        }
    }

    Ok(Molecule {
        name: mol_name,
        format: InputFormat::Pdb,
        atoms,
        bonds,
        renames: Vec::new(),
        total_formal_charge: 0,
    })
}

/// Stage 1 sanitization: deduplicate atom names (`C` -> `C1..C20`, `H` -> `H1..H18`),
/// compute degrees, valences, infer formal charges for standard motifs, and compute 2D projection.
pub fn sanitize_molecule(mol: &mut Molecule) {
    // Count how many times each original atom name appears
    let mut counts: HashMap<String, usize> = HashMap::new();
    for atom in &mol.atoms {
        *counts.entry(atom.original_name.clone()).or_insert(0) += 1;
    }

    let mut used_names: HashMap<String, usize> = HashMap::new();
    let mut element_counters: HashMap<String, usize> = HashMap::new();
    mol.renames.clear();

    for atom in &mut mol.atoms {
        let needs_rename = counts.get(&atom.original_name).copied().unwrap_or(0) > 1
            || atom.original_name.len() > 4;
        if needs_rename {
            let base = atom.element.to_uppercase();
            let counter = element_counters.entry(base.clone()).or_insert(0);
            loop {
                *counter += 1;
                let candidate = format!("{}{}", base, *counter);
                if let std::collections::hash_map::Entry::Vacant(e) = used_names.entry(candidate.clone()) {
                    if candidate != atom.original_name {
                        mol.renames.push(NameDeduplication {
                            index: atom.index,
                            from: atom.original_name.clone(),
                            to: candidate.clone(),
                        });
                    }
                    atom.name = candidate;
                    e.insert(1);
                    break;
                }
            }
        } else {
            used_names.insert(atom.name.clone(), 1);
        }
    }

    mol.recompute_degrees_and_valence();

    // If the input file is heavy-atom-only (e.g., 2D/3D RDKit/ChEMBL SDF or PDB with 0 explicit H),
    // automatically add explicit hydrogens with clean valence-aware geometry before typing & BCI charges!
    let has_explicit_h = mol.atoms.iter().any(|a| a.element == "H");
    if !has_explicit_h && !mol.atoms.is_empty() {
        add_implicit_hydrogens(mol);
        mol.recompute_degrees_and_valence();
    }

    // Infer formal charges if none explicitly provided (e.g. from MOL2 SYBYL types)
    for i in 0..mol.atoms.len() {
        if mol.atoms[i].formal_charge == 0 {
            let syb = mol.atoms[i].input_type.as_str();
            if syb == "N.4" && mol.atoms[i].degree == 4 {
                mol.atoms[i].formal_charge = 1;
            } else if syb == "O.co2" && mol.atoms[i].degree == 1 {
                // Handled pairwise below for carboxylates
            }
        }
    }

    // Detect deprotonated carboxylates: C bonded to two degree-1 oxygens with O.co2 or resonant orders
    let mut carboxylate_oxygens = Vec::new();
    for i in 0..mol.atoms.len() {
        if mol.atoms[i].element == "C" && mol.atoms[i].degree == 3 {
            let nbrs = mol.neighbors(i);
            let term_os: Vec<usize> = nbrs
                .iter()
                .filter_map(|&(nb, _)| {
                    if mol.atoms[nb].element == "O" && mol.atoms[nb].degree == 1 {
                        Some(nb)
                    } else {
                        None
                    }
                })
                .collect();
            if term_os.len() == 2 {
                let any_co2 = term_os
                    .iter()
                    .any(|&o| mol.atoms[o].input_type.eq_ignore_ascii_case("O.co2"));
                let both_single_or_ar = term_os.iter().all(|&o| {
                    mol.bond_between(i, o)
                        .map(|b| matches!(b.input_order, BondOrder::Single | BondOrder::Aromatic))
                        .unwrap_or(false)
                });
                if any_co2 || both_single_or_ar {
                    carboxylate_oxygens.push(term_os[1]);
                }
            }
        }
    }
    for o_idx in carboxylate_oxygens {
        if mol.atoms[o_idx].formal_charge == 0 {
            mol.atoms[o_idx].formal_charge = -1;
        }
    }

    mol.total_formal_charge = mol.atoms.iter().map(|a| a.formal_charge as i32).sum();
    // SMILES parser computes its own crossing-free 2D diagram coordinates (`vis_x, vis_y`)
    // separately from 3D coordinates (`x, y, z`), so do not overwrite them with 3D PCA!
    if mol.format != InputFormat::Smiles {
        mol.compute_vis_projection();
    }
}

/// Automatically perceive and place explicit hydrogens on heavy-atom-only inputs
/// (such as RDKit 2D/3D ChEMBL/ZINC SDFs or crystal-structure PDBs) so CGenFF atom typing,
/// BCI partial charges, and GROMACS .itp generation are chemically complete.
fn add_implicit_hydrogens(mol: &mut Molecule) {
    let orig_n = mol.atoms.len();
    let mut h_counter = 0usize;

    // Detect if coordinates are essentially planar 2D (all z ≈ 0)
    let is_2d = mol.atoms.iter().all(|a| a.z.abs() < 1e-3);

    for i in 0..orig_n {
        let el = mol.atoms[i].element.clone();
        let fc = mol.atoms[i].formal_charge as i32;
        let nbrs = mol.neighbors(i);

        // Compute integer bond-order sum (treating aromatic bonds as 1.5 -> rounded correctly for valence)
        let mut bo_sum = 0.0f64;
        let mut ar_count = 0usize;
        for &(_, b_idx) in &nbrs {
            let ord = mol.bonds[b_idx].input_order;
            if ord == BondOrder::Aromatic {
                ar_count += 1;
                bo_sum += 1.5;
            } else {
                bo_sum += ord.numeric();
            }
        }
        // In an aromatic ring, a carbon with 2 aromatic bonds has bond order sum 3 (1 single + 1 double),
        // while a carbon with 3 aromatic bonds (ring junction) has 4!
        let eff_valence = if ar_count == 2 {
            (bo_sum.floor()) as i32
        } else if ar_count >= 3 {
            4
        } else {
            bo_sum.round() as i32
        };

        let target_valence: i32 = match el.as_str() {
            "C" => 4 - fc.abs(),
            "N" => {
                // Neutral N has valence 3; ammonium N+ has 4; nitro N+ has 4; pyrrole-like aromatic N with 2 ar bonds needs 1 H if not imine
                if ar_count == 2 && nbrs.len() == 2 && fc == 0 {
                    // Pyridine-like =N- has 0 H (valence 3 satisfied by 1 single + 1 double)
                    3
                } else {
                    3 + fc
                }
            }
            "O" => 2 + fc,
            "S" => {
                if eff_valence <= 2 {
                    2 + fc
                } else if eff_valence <= 4 {
                    4
                } else {
                    6
                }
            }
            "P" => {
                if eff_valence <= 3 {
                    3 + fc
                } else {
                    5
                }
            }
            _ => eff_valence, // Halogens F/Cl/Br/I and metals: 0 implicit H
        };

        let need_h = (target_valence - eff_valence).max(0) as usize;
        if need_h == 0 {
            continue;
        }

        // Compute outward unit direction away from existing heavy neighbors
        let ax = mol.atoms[i].x;
        let ay = mol.atoms[i].y;
        let az = mol.atoms[i].z;
        let mut sx = 0.0f64;
        let mut sy = 0.0f64;
        let mut sz = 0.0f64;
        for &(nb, _) in &nbrs {
            let dx = mol.atoms[nb].x - ax;
            let dy = mol.atoms[nb].y - ay;
            let dz = mol.atoms[nb].z - az;
            let len = (dx * dx + dy * dy + dz * dz).sqrt().max(1e-6);
            sx += dx / len;
            sy += dy / len;
            sz += dz / len;
        }
        let mut ox = -sx;
        let mut oy = -sy;
        let mut oz = -sz;
        let olen = (ox * ox + oy * oy + oz * oz).sqrt();
        if olen < 1e-4 {
            ox = 0.0;
            oy = 1.0;
            oz = 0.0;
        } else {
            ox /= olen;
            oy /= olen;
            oz /= olen;
        }

        let bond_len = match el.as_str() {
            "O" => 0.96,
            "N" => 1.01,
            "S" => 1.34,
            _ => 1.09,
        };

        // Construct orthogonal basis (u, v) around outward vector o
        let (ux, uy, uz) = if is_2d {
            (-oy, ox, 0.0)
        } else if ox.abs() < 0.8 {
            let tx = 0.0;
            let ty = -oz;
            let tz = oy;
            let l = (ty * ty + tz * tz).sqrt().max(1e-6);
            (tx, ty / l, tz / l)
        } else {
            let tx = oz;
            let ty = 0.0;
            let tz = -ox;
            let l = (tx * tx + tz * tz).sqrt().max(1e-6);
            (tx / l, ty, tz / l)
        };
        let vx = oy * uz - oz * uy;
        let vy = oz * ux - ox * uz;
        let vz = ox * uy - oy * ux;

        for k in 0..need_h {
            h_counter += 1;
            let (dx, dy, dz) = if need_h == 1 {
                (ox, oy, oz)
            } else if need_h == 2 {
                let sign = if k == 0 { 1.0 } else { -1.0 };
                let a = 0.78;
                let b = 0.62 * sign;
                if is_2d {
                    (ox * a + ux * b, oy * a + uy * b, 0.35 * sign)
                } else {
                    (ox * a + ux * b, oy * a + uy * b, oz * a + uz * b)
                }
            } else {
                // Methyl (-CH3) or -NH3+
                let ang = (k as f64) * std::f64::consts::TAU / (need_h as f64);
                let ca = ang.cos() * 0.68;
                let sa = ang.sin() * 0.68;
                let fwd = 0.73;
                (
                    ox * fwd + ux * ca + vx * sa,
                    oy * fwd + uy * ca + vy * sa,
                    oz * fwd + uz * ca + vz * sa,
                )
            };
            let dlen = (dx * dx + dy * dy + dz * dz).sqrt().max(1e-6);
            let hx = ax + (dx / dlen) * bond_len;
            let hy = ay + (dy / dlen) * bond_len;
            let hz = az + (dz / dlen) * bond_len;

            let h_idx = mol.atoms.len();
            let h_name = format!("H{}", h_counter);
            let (_, h_mass) = element_properties("H");
            mol.atoms.push(Atom {
                index: h_idx,
                original_name: h_name.clone(),
                name: h_name,
                element: "H".into(),
                atomic_number: 1,
                x: hx,
                y: hy,
                z: hz,
                vis_x: 0.0,
                vis_y: 0.0,
                input_type: "H".into(),
                formal_charge: 0,
                degree: 1,
                valence: 1.0,
                is_aromatic: false,
                in_ring: false,
                ring_sizes: Vec::new(),
                is_bridgehead: false,
                cgenff_type: String::new(),
                mass: h_mass,
                partial_charge: 0.0,
                charge_penalty: 0.0,
                is_lone_pair: false,
                lone_pair_spec: None,
            });
            mol.bonds.push(Bond {
                index: mol.bonds.len(),
                a: i,
                b: h_idx,
                input_order: BondOrder::Single,
                kekule_order: BondOrder::Single,
                is_aromatic: false,
                in_ring: false,
            });
        }
    }
}

pub fn sanitize_resname(raw: &str) -> String {
    let cleaned: String = raw
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
        .map(|c| c.to_ascii_uppercase())
        .take(4)
        .collect();
    if cleaned.is_empty() {
        "LIG".into()
    } else {
        cleaned
    }
}

pub fn element_from_sybyl(sybyl: &str, fallback_name: &str) -> String {
    let prefix = sybyl.split('.').next().unwrap_or(sybyl);
    let normalized = normalize_element(prefix);
    if element_properties(&normalized).0 > 0 {
        normalized
    } else {
        normalize_element(fallback_name)
    }
}

pub fn normalize_element(raw: &str) -> String {
    let letters: String = raw.chars().filter(|c| c.is_ascii_alphabetic()).collect();
    if letters.is_empty() {
        return "C".into();
    }
    let upper = letters.to_uppercase();
    for two in ["CL", "BR", "SI", "NA", "MG", "CA", "FE", "ZN", "SE", "LP"] {
        if upper == two || (upper.starts_with(two) && upper.len() <= 2) {
            return match two {
                "CL" => "Cl",
                "BR" => "Br",
                "SI" => "Si",
                "NA" => "Na",
                "MG" => "Mg",
                "CA" => "Ca",
                "FE" => "Fe",
                "ZN" => "Zn",
                "SE" => "Se",
                "LP" => "LP",
                _ => two,
            }
            .to_string();
        }
    }
    let first = upper.chars().next().unwrap_or('C');
    first.to_string()
}

pub fn element_properties(el: &str) -> (u8, f64) {
    match el {
        "H" => (1, 1.0080),
        "C" => (6, 12.0110),
        "N" => (7, 14.0070),
        "O" => (8, 15.9994),
        "F" => (9, 18.9984),
        "Na" => (11, 22.9898),
        "Mg" => (12, 24.3050),
        "Si" => (14, 28.0855),
        "P" => (15, 30.9738),
        "S" => (16, 32.0600),
        "Cl" => (17, 35.4500),
        "K" => (19, 39.0983),
        "Ca" => (20, 40.0780),
        "Br" => (35, 79.9040),
        "I" => (53, 126.9045),
        "LP" => (0, 0.0000),
        _ => (0, 12.0110),
    }
}

fn covalent_radius(el: &str) -> f64 {
    match el {
        "H" => 0.31,
        "C" => 0.76,
        "N" => 0.71,
        "O" => 0.66,
        "F" => 0.57,
        "P" => 1.07,
        "S" => 1.05,
        "Cl" => 1.02,
        "Br" => 1.20,
        "I" => 1.39,
        _ => 0.77,
    }
}
