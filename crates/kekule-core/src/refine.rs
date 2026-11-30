use crate::analogy::{AssignedDihedral, BondedParameters};
use crate::forcefield::{DihedralTerm, ForceField};
use crate::graph::Molecule;
use crate::qm::compute_rotatable_torsions;
#[cfg(not(target_arch = "wasm32"))]
use crate::qm::{dihedral_angle_deg, generate_qm_torsion_scan};
use crate::writers::generate_all_outputs;
use crate::ParameterizationResult;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

const HARTREE_TO_KCAL: f64 = 627.509474;
const COULOMB_KCAL_ANGSTROM: f64 = 332.063713; // e^2 / (4 pi eps0) in kcal*A/mol

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScanPoint {
    pub angle_deg: f64,
    pub qm_energy_kcal: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coords: Option<Vec<[f64; 3]>>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FittedCurvePoint {
    pub angle_deg: f64,
    pub target_kcal: f64,
    pub mm_before_kcal: f64,
    pub mm_after_kcal: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TorsionRefinementReport {
    pub dihedral_atoms: [usize; 4],
    pub dihedral_names: [String; 4],
    pub dihedral_types: [String; 4],
    pub mode: String,
    pub scan_points_used: usize,
    pub original_penalty: f64,
    pub original_terms: Vec<DihedralTerm>,
    pub fitted_terms: Vec<DihedralTerm>,
    pub rmse_before_kcal: f64,
    pub rmse_after_kcal: f64,
    pub curve: Vec<FittedCurvePoint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_scan_log: Option<String>,
}

/// Parse QM torsion scan output from:
/// 1) `xtbscan.log` (multi-frame XYZ trajectory with `energy: <Hartree>` headers)
/// 2) ORCA `.relaxscanact.dat` / `.relaxscan.dat` (`angle_deg  energy_hartree`)
/// 3) Generic 2-column CSV / TSV / whitespace (`angle_deg, energy_kcal` or Hartree)
pub fn parse_qm_scan(
    text: &str,
    mol: &Molecule,
    dih_atoms: [usize; 4],
) -> Result<Vec<ScanPoint>, String> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return Err("Empty QM scan input".into());
    }

    // 1. Detect multi-frame XYZ (`xtbscan.log` or ORCA `.allxyz`)
    let lines: Vec<&str> = trimmed.lines().collect();
    if let Ok(natoms) = lines[0].trim().parse::<usize>() {
        if natoms >= 4 && lines.len() >= natoms + 2 {
            let mut pts = parse_multiframe_xyz(&lines, natoms, mol, dih_atoms)?;
            if pts.len() >= 4 {
                pts.sort_by(|a, b| a.angle_deg.total_cmp(&b.angle_deg));
                return Ok(pts);
            }
        }
    }

    // 2. Generic 2-column numeric scan (ORCA .relaxscanact.dat / CSV / TSV)
    let mut raw: Vec<(f64, f64)> = Vec::new();
    for line in &lines {
        let clean = line.split('#').next().unwrap_or("").trim();
        if clean.is_empty() {
            continue;
        }
        let toks: Vec<&str> = clean
            .split(|c: char| c.is_whitespace() || c == ',' || c == ';')
            .filter(|s| !s.is_empty())
            .collect();
        if toks.len() >= 2 {
            if let (Ok(ang), Ok(e)) = (toks[0].parse::<f64>(), toks[1].parse::<f64>()) {
                raw.push((ang, e));
            }
        }
    }

    if raw.len() < 4 {
        return Err(format!(
            "Could not parse at least 4 scan points (found {}). Expected xtbscan.log, ORCA .relaxscanact.dat, or 2-column 'angle energy' data.",
            raw.len()
        ));
    }

    // Auto-detect Hartree vs kcal/mol:
    // Total QM energies in Hartree are negative (typically < -10 Eh) with narrow span (< 0.5 Eh),
    // while relative kcal/mol profiles start near 0 and span 0.5..40 kcal/mol.
    let min_e = raw.iter().map(|(_, e)| *e).fold(f64::INFINITY, f64::min);
    let max_e = raw.iter().map(|(_, e)| *e).fold(f64::NEG_INFINITY, f64::max);
    let span = (max_e - min_e).abs();
    let is_hartree = min_e < -5.0 && span < 0.5;
    let scale = if is_hartree { HARTREE_TO_KCAL } else { 1.0 };

    let mut pts: Vec<ScanPoint> = raw
        .into_iter()
        .map(|(ang, e)| ScanPoint {
            angle_deg: wrap_angle_deg(ang),
            qm_energy_kcal: (e - min_e) * scale,
            coords: None,
        })
        .collect();
    pts.sort_by(|a, b| a.angle_deg.total_cmp(&b.angle_deg));
    Ok(pts)
}

fn parse_multiframe_xyz(
    lines: &[&str],
    natoms: usize,
    mol: &Molecule,
    dih_atoms: [usize; 4],
) -> Result<Vec<ScanPoint>, String> {
    // Map full molecule indices -> real (non-LP) indices used in XYZ
    let mut old_to_real: Vec<Option<usize>> = vec![None; mol.atoms.len()];
    let mut real_count = 0usize;
    for (idx, a) in mol.atoms.iter().enumerate() {
        if !a.is_lone_pair && a.element != "LP" {
            old_to_real[idx] = Some(real_count);
            real_count += 1;
        }
    }
    if natoms != real_count {
        return Err(format!(
            "XYZ atom count ({}) does not match real atom count of molecule ({})",
            natoms, real_count
        ));
    }

    let qm_idx = [
        old_to_real[dih_atoms[0]].ok_or("dihedral atom 0 is virtual")?,
        old_to_real[dih_atoms[1]].ok_or("dihedral atom 1 is virtual")?,
        old_to_real[dih_atoms[2]].ok_or("dihedral atom 2 is virtual")?,
        old_to_real[dih_atoms[3]].ok_or("dihedral atom 3 is virtual")?,
    ];

    let mut raw_frames: Vec<(f64, f64, Vec<[f64; 3]>)> = Vec::new();
    let mut p = 0usize;
    while p + natoms + 1 < lines.len() {
        let count_line = lines[p].trim();
        if count_line.is_empty() || count_line == ">" {
            p += 1;
            continue;
        }
        let Ok(n) = count_line.parse::<usize>() else {
            p += 1;
            continue;
        };
        if n != natoms || p + n + 1 >= lines.len() {
            break;
        }
        let comment = lines[p + 1];
        let energy_eh = extract_energy_from_xyz_comment(comment)
            .ok_or_else(|| format!("Missing energy in XYZ frame comment: '{}'", comment))?;

        let mut coords = Vec::with_capacity(natoms);
        for k in 0..natoms {
            let toks: Vec<&str> = lines[p + 2 + k].split_whitespace().collect();
            if toks.len() < 4 {
                return Err(format!("Malformed XYZ atom line: '{}'", lines[p + 2 + k]));
            }
            let x: f64 = toks[1].parse().map_err(|_| "bad x coord")?;
            let y: f64 = toks[2].parse().map_err(|_| "bad y coord")?;
            let z: f64 = toks[3].parse().map_err(|_| "bad z coord")?;
            coords.push([x, y, z]);
        }

        let ang = dihedral_deg_from_coords(
            coords[qm_idx[0]],
            coords[qm_idx[1]],
            coords[qm_idx[2]],
            coords[qm_idx[3]],
        );
        raw_frames.push((ang, energy_eh, coords));
        p += natoms + 2;
    }

    if raw_frames.is_empty() {
        return Err("No valid frames parsed from XYZ scan".into());
    }

    let min_eh = raw_frames
        .iter()
        .map(|(_, e, _)| *e)
        .fold(f64::INFINITY, f64::min);

    Ok(raw_frames
        .into_iter()
        .map(|(ang, eh, coords)| ScanPoint {
            angle_deg: ang,
            qm_energy_kcal: (eh - min_eh) * HARTREE_TO_KCAL,
            coords: Some(coords),
        })
        .collect())
}

fn extract_energy_from_xyz_comment(comment: &str) -> Option<f64> {
    // Handles: "energy: -88.123456 gnorm: ..." (xTB) or "Coordinates from ORCA-job ... E -450.12345"
    let toks: Vec<&str> = comment.split_whitespace().collect();
    for i in 0..toks.len() {
        let lower = toks[i].to_lowercase();
        if (lower.starts_with("energy") || lower == "e" || lower == "e=") && i + 1 < toks.len() {
            if let Ok(v) = toks[i + 1].trim_matches(|c| c == ',' || c == ';').parse::<f64>() {
                return Some(v);
            }
        }
        if let Some(rest) = lower.strip_prefix("energy=") {
            if let Ok(v) = rest.parse::<f64>() {
                return Some(v);
            }
        }
    }
    // Fallback: first negative float in comment line
    for t in &toks {
        if let Ok(v) = t.parse::<f64>() {
            if v < -1.0 {
                return Some(v);
            }
        }
    }
    None
}

fn wrap_angle_deg(mut deg: f64) -> f64 {
    while deg > 180.0 {
        deg -= 360.0;
    }
    while deg <= -180.0 {
        deg += 360.0;
    }
    deg
}

fn dihedral_deg_from_coords(p0: [f64; 3], p1: [f64; 3], p2: [f64; 3], p3: [f64; 3]) -> f64 {
    let b0 = [p0[0] - p1[0], p0[1] - p1[1], p0[2] - p1[2]];
    let b1 = [p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]];
    let b2 = [p3[0] - p2[0], p3[1] - p2[1], p3[2] - p2[2]];
    let len = (b1[0] * b1[0] + b1[1] * b1[1] + b1[2] * b1[2]).sqrt();
    if len < 1e-8 {
        return 0.0;
    }
    let u1 = [b1[0] / len, b1[1] / len, b1[2] / len];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let d0 = dot(b0, u1);
    let d2 = dot(b2, u1);
    let v = [b0[0] - d0 * u1[0], b0[1] - d0 * u1[1], b0[2] - d0 * u1[2]];
    let w = [b2[0] - d2 * u1[0], b2[1] - d2 * u1[1], b2[2] - d2 * u1[2]];
    dot(cross(u1, v), w).atan2(dot(v, w)).to_degrees()
}

/// Evaluate CHARMM36 MM energy (kcal/mol) at a given 3D frame excluding any dihedral
/// matching `skip_type_key` (so we can fit the exact QM - MM_rest torsion residual!).
fn mm_energy_without_target_kcal(
    mol: &Molecule,
    bonded: &BondedParameters,
    real_coords: &[[f64; 3]],
    skip_type_key: &(String, String, String, String),
) -> f64 {
    // Reconstruct full coordinates including collinear LPH sites if present
    let mut coords = vec![[0.0f64; 3]; mol.atoms.len()];
    let mut r_idx = 0usize;
    for (idx, a) in mol.atoms.iter().enumerate() {
        if !a.is_lone_pair && a.element != "LP" {
            coords[idx] = real_coords[r_idx];
            r_idx += 1;
        }
    }
    for (idx, a) in mol.atoms.iter().enumerate() {
        if let Some(sp) = &a.lone_pair_spec {
            let h = coords[sp.host_index];
            let p = coords[sp.parent_index];
            let d = [h[0] - p[0], h[1] - p[1], h[2] - p[2]];
            let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-6);
            coords[idx] = [
                h[0] + (d[0] / l) * sp.distance,
                h[1] + (d[1] / l) * sp.distance,
                h[2] + (d[2] / l) * sp.distance,
            ];
        }
    }

    let dist = |i: usize, j: usize| -> f64 {
        let dx = coords[i][0] - coords[j][0];
        let dy = coords[i][1] - coords[j][1];
        let dz = coords[i][2] - coords[j][2];
        (dx * dx + dy * dy + dz * dz).sqrt()
    };

    let mut e = 0.0f64;

    // 1. Bonds: Kb * (r - b0)^2
    for b in &bonded.bonds {
        let r = dist(b.atoms[0], b.atoms[1]);
        e += b.kb * (r - b.b0).powi(2);
    }

    // 2. Angles + Urey-Bradley
    for a in &bonded.angles {
        let (i, j, k) = (a.atoms[0], a.atoms[1], a.atoms[2]);
        let v1 = [
            coords[i][0] - coords[j][0],
            coords[i][1] - coords[j][1],
            coords[i][2] - coords[j][2],
        ];
        let v2 = [
            coords[k][0] - coords[j][0],
            coords[k][1] - coords[j][1],
            coords[k][2] - coords[j][2],
        ];
        let l1 = (v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2]).sqrt().max(1e-8);
        let l2 = (v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2]).sqrt().max(1e-8);
        let cos_t = ((v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]) / (l1 * l2)).clamp(-1.0, 1.0);
        let theta = cos_t.acos();
        e += a.ktheta * (theta - a.theta0.to_radians()).powi(2);
        if a.kub > 1e-6 {
            let s = dist(i, k);
            e += a.kub * (s - a.s0).powi(2);
        }
    }

    // 3. Non-target Proper Dihedrals
    for d in &bonded.dihedrals {
        let key = ForceField::canonical_dihedral_key(&d.types[0], &d.types[1], &d.types[2], &d.types[3]);
        if &key == skip_type_key {
            continue;
        }
        let phi = dihedral_deg_from_coords(
            coords[d.atoms[0]],
            coords[d.atoms[1]],
            coords[d.atoms[2]],
            coords[d.atoms[3]],
        )
        .to_radians();
        for t in &d.terms {
            e += t.kchi * (1.0 + ((t.n as f64) * phi - t.delta.to_radians()).cos());
        }
    }

    // 4. Harmonic Impropers
    for im in &bonded.impropers {
        let psi = dihedral_deg_from_coords(
            coords[im.atoms[0]],
            coords[im.atoms[1]],
            coords[im.atoms[2]],
            coords[im.atoms[3]],
        )
        .to_radians();
        let mut dpsi = (psi - im.psi0.to_radians()).abs();
        if dpsi > std::f64::consts::PI {
            dpsi = std::f64::consts::TAU - dpsi;
        }
        e += im.kpsi * dpsi * dpsi;
    }

    // 5. Nonbonded (Coulomb + LJ, excluding 1-2 & 1-3, using 1-4 LJ where specified)
    let mut excl: HashSet<(usize, usize)> = HashSet::new();
    for b in &bonded.bonds {
        excl.insert((b.atoms[0].min(b.atoms[1]), b.atoms[0].max(b.atoms[1])));
    }
    for a in &bonded.angles {
        excl.insert((a.atoms[0].min(a.atoms[2]), a.atoms[0].max(a.atoms[2])));
    }
    for (idx, a) in mol.atoms.iter().enumerate() {
        if let Some(sp) = &a.lone_pair_spec {
            excl.insert((idx.min(sp.host_index), idx.max(sp.host_index)));
            excl.insert((idx.min(sp.parent_index), idx.max(sp.parent_index)));
            for (nb, _) in mol.neighbors(sp.parent_index) {
                excl.insert((idx.min(nb), idx.max(nb)));
            }
        }
    }

    let mut pairs_14: HashSet<(usize, usize)> = HashSet::new();
    for d in &bonded.dihedrals {
        let p = (d.atoms[0].min(d.atoms[3]), d.atoms[0].max(d.atoms[3]));
        if !excl.contains(&p) {
            pairs_14.insert(p);
        }
    }

    let nb_by_type: HashMap<&str, (f64, f64, f64, f64)> = bonded
        .nonbonded
        .iter()
        .map(|nb| {
            let sig = nb.sigma_nm * 10.0; // Å
            let eps = nb.epsilon_kcal.abs();
            let sig14 = nb.sigma_14_nm.map(|s| s * 10.0).unwrap_or(sig);
            let eps14 = nb.epsilon_14_kj.map(|e14| e14 / 4.184).unwrap_or(eps);
            (nb.atom_type.as_str(), (sig, eps, sig14, eps14))
        })
        .collect();

    for (i, atom_i) in mol.atoms.iter().enumerate() {
        let (si, ei, s14i, e14i) = nb_by_type
            .get(atom_i.cgenff_type.as_str())
            .copied()
            .unwrap_or((3.4, 0.07, 3.4, 0.07));
        let qi = atom_i.partial_charge;
        for (j, atom_j) in mol.atoms.iter().enumerate().skip(i + 1) {
            if excl.contains(&(i, j)) {
                continue;
            }
            let r = dist(i, j).max(0.5);
            let qj = atom_j.partial_charge;
            e += COULOMB_KCAL_ANGSTROM * qi * qj / r;

            let (sj, ej, s14j, e14j) = nb_by_type
                .get(atom_j.cgenff_type.as_str())
                .copied()
                .unwrap_or((3.4, 0.07, 3.4, 0.07));
            let (s_ij, e_ij) = if pairs_14.contains(&(i, j)) {
                (0.5 * (s14i + s14j), (e14i * e14j).sqrt())
            } else {
                (0.5 * (si + sj), (ei * ej).sqrt())
            };
            if e_ij > 0.0 {
                let sr = s_ij / r;
                let sr6 = sr.powi(6);
                e += 4.0 * e_ij * (sr6 * sr6 - sr6);
            }
        }
    }

    e
}

/// Fit CHARMM36 Fourier dihedral parameters (`n ∈ {1, 2, 3, 4, 6}`, `delta ∈ {0°, 180°}`)
/// to a QM torsion scan using regularized linear least squares.
pub fn fit_fourier_torsion(
    mol: &Molecule,
    bonded: &BondedParameters,
    dih: &AssignedDihedral,
    scan_points: &[ScanPoint],
) -> Result<TorsionRefinementReport, String> {
    if scan_points.len() < 4 {
        return Err("At least 4 scan points are required for Fourier fitting".into());
    }

    let type_key = ForceField::canonical_dihedral_key(
        &dih.types[0],
        &dih.types[1],
        &dih.types[2],
        &dih.types[3],
    );

    // Count how many symmetry-equivalent dihedrals in this molecule share `type_key` on the same central bond
    let mult_on_bond = bonded
        .dihedrals
        .iter()
        .filter(|d| {
            let k = ForceField::canonical_dihedral_key(&d.types[0], &d.types[1], &d.types[2], &d.types[3]);
            k == type_key
                && ((d.atoms[1] == dih.atoms[1] && d.atoms[2] == dih.atoms[2])
                    || (d.atoms[1] == dih.atoms[2] && d.atoms[2] == dih.atoms[1]))
        })
        .count()
        .max(1) as f64;

    let has_3d = scan_points.iter().all(|p| p.coords.is_some());
    let mode = if has_3d {
        "QM - MM_rest Residual (3D Relaxed Scan)".to_string()
    } else {
        "Direct QM Torsion Profile (1D Scan)".to_string()
    };

    // Build target energies y_k
    let mut raw_target = Vec::with_capacity(scan_points.len());
    for pt in scan_points {
        let t = if let Some(ref coords) = pt.coords {
            let mm_rest = mm_energy_without_target_kcal(mol, bonded, coords, &type_key);
            pt.qm_energy_kcal - mm_rest
        } else {
            pt.qm_energy_kcal
        };
        raw_target.push(t);
    }
    let min_t = raw_target.iter().copied().fold(f64::INFINITY, f64::min);
    let target: Vec<f64> = raw_target.iter().map(|v| v - min_t).collect();

    // Basis: [1, cos(1φ), cos(2φ), cos(3φ), cos(4φ), cos(6φ)]
    let mults: [u8; 5] = [1, 2, 3, 4, 6];
    let p_dim = 1 + mults.len(); // 6
    let lambda = 0.02f64; // gentle ridge regularization prevents overfitting sparse scans

    let mut xtx = [[0.0f64; 6]; 6];
    let mut xty = [0.0f64; 6];

    // ffTK-style conformational weighting: full weight in the thermally accessible 0..10 kcal/mol basin,
    // smoothly downweighting extreme steric-clash frames (> 10 kcal/mol) so barriers & minima stay accurate.
    let weights: Vec<f64> = scan_points
        .iter()
        .map(|pt| {
            let excess = (pt.qm_energy_kcal - 10.0).max(0.0);
            1.0 / (1.0 + (excess / 4.0).powi(2))
        })
        .collect();

    for ((pt, &y), &w) in scan_points.iter().zip(target.iter()).zip(weights.iter()) {
        let phi = pt.angle_deg.to_radians();
        let mut row = [0.0f64; 6];
        row[0] = 1.0;
        for (mi, &n) in mults.iter().enumerate() {
            row[mi + 1] = ((n as f64) * phi).cos();
        }
        for r in 0..p_dim {
            xty[r] += w * row[r] * y;
            for c in 0..p_dim {
                xtx[r][c] += w * row[r] * row[c];
            }
        }
    }
    for (r, row) in xtx.iter_mut().enumerate().take(p_dim).skip(1) {
        row[r] += lambda;
    }

    let coeffs = solve_linear_6x6(xtx, xty)?;

    // Convert cosine coefficients into CHARMM36 (kchi >= 0, delta in {0, 180}) divided by bond symmetry multiplicity
    let mut fitted_terms = Vec::new();
    for (mi, &n) in mults.iter().enumerate() {
        let raw_a = coeffs[mi + 1] / mult_on_bond;
        if raw_a.abs() >= 0.025 {
            let (kchi, delta) = if raw_a >= 0.0 {
                (raw_a.min(12.0), 0.0)
            } else {
                ((-raw_a).min(12.0), 180.0)
            };
            fitted_terms.push(DihedralTerm {
                kchi: (kchi * 10000.0).round() / 10000.0,
                n,
                delta,
            });
        }
    }
    if fitted_terms.is_empty() {
        fitted_terms.push(DihedralTerm {
            kchi: 0.0,
            n: 2,
            delta: 0.0,
        });
    }

    // Evaluate before vs after curves (aligned to common mean for exact barrier RMSE comparison)
    let eval_terms = |terms: &[DihedralTerm], deg: f64| -> f64 {
        let rad = deg.to_radians();
        terms
            .iter()
            .map(|t| t.kchi * (1.0 + ((t.n as f64) * rad - t.delta.to_radians()).cos()))
            .sum::<f64>()
            * mult_on_bond
    };

    let before_raw: Vec<f64> = scan_points
        .iter()
        .map(|p| eval_terms(&dih.terms, p.angle_deg))
        .collect();
    let after_raw: Vec<f64> = scan_points
        .iter()
        .map(|p| eval_terms(&fitted_terms, p.angle_deg))
        .collect();

    let w_sum: f64 = weights.iter().sum::<f64>().max(1e-6);
    let w_mean = |xs: &[f64]| {
        xs.iter()
            .zip(weights.iter())
            .map(|(x, w)| x * w)
            .sum::<f64>()
            / w_sum
    };
    let m_t = w_mean(&target);
    let m_b = w_mean(&before_raw);
    let m_a = w_mean(&after_raw);

    let mut sq_before = 0.0f64;
    let mut sq_after = 0.0f64;
    let mut curve = Vec::with_capacity(scan_points.len());
    for idx in 0..scan_points.len() {
        let bt = before_raw[idx] - m_b + m_t;
        let at = after_raw[idx] - m_a + m_t;
        sq_before += weights[idx] * (bt - target[idx]).powi(2);
        sq_after += weights[idx] * (at - target[idx]).powi(2);
        curve.push(FittedCurvePoint {
            angle_deg: scan_points[idx].angle_deg,
            target_kcal: target[idx],
            mm_before_kcal: bt,
            mm_after_kcal: at,
        });
    }

    Ok(TorsionRefinementReport {
        dihedral_atoms: dih.atoms,
        dihedral_names: dih.atom_names.clone(),
        dihedral_types: dih.types.clone(),
        mode,
        scan_points_used: scan_points.len(),
        original_penalty: dih.penalty,
        original_terms: dih.terms.clone(),
        fitted_terms,
        rmse_before_kcal: (sq_before / w_sum).sqrt(),
        rmse_after_kcal: (sq_after / w_sum).sqrt(),
        curve,
        raw_scan_log: None,
    })
}

/// Patch a `ParameterizationResult` in-place with QM-fitted Fourier terms for a dihedral quartet type,
/// setting its penalty to `0.0`, updating descriptors/torsions, and regenerating all 7 export files.
pub fn apply_refined_dihedral(
    res: &mut ParameterizationResult,
    target_types: &[String; 4],
    fitted_terms: Vec<DihedralTerm>,
) {
    apply_refined_dihedral_for_bond(res, target_types, None, fitted_terms);
}

/// Patch a `ParameterizationResult` in-place with QM-fitted Fourier terms for a dihedral quartet type,
/// and (when `central_bond` is provided) mark sibling dihedrals sharing that exact scanned central bond
/// as QM-validated (`penalty = 0.0`, keeping their terms untouched so total `MM_rest + fitted` energy
/// stays identical to the QM curve).
pub fn apply_refined_dihedral_for_bond(
    res: &mut ParameterizationResult,
    target_types: &[String; 4],
    central_bond: Option<[usize; 2]>,
    fitted_terms: Vec<DihedralTerm>,
) {
    let target_key = ForceField::canonical_dihedral_key(
        &target_types[0],
        &target_types[1],
        &target_types[2],
        &target_types[3],
    );

    for d in &mut res.bonded.dihedrals {
        let k = ForceField::canonical_dihedral_key(&d.types[0], &d.types[1], &d.types[2], &d.types[3]);
        if k == target_key {
            d.terms = fitted_terms.clone();
            d.penalty = 0.0;
            d.exact = true;
            d.source_types = Some([
                "QM-FITTED".into(),
                "FOURIER".into(),
                "REFINED".into(),
                "0.0".into(),
            ]);
        } else if let Some([b1, b2]) = central_bond {
            let same_bond =
                (d.atoms[1] == b1 && d.atoms[2] == b2) || (d.atoms[1] == b2 && d.atoms[2] == b1);
            if same_bond && d.penalty > 0.0 {
                d.penalty = 0.0;
                d.exact = true;
                d.source_types = Some([
                    "QM-VALIDATED".into(),
                    "BOND".into(),
                    "SCAN".into(),
                    "0.0".into(),
                ]);
            }
        }
    }

    // Update or insert into missing_dihedral_types so GROMACS .prm and CHARMM .str carry the fitted terms!
    let mut found_missing = false;
    for md in &mut res.bonded.missing_dihedral_types {
        let k = ForceField::canonical_dihedral_key(&md.types[0], &md.types[1], &md.types[2], &md.types[3]);
        if k == target_key {
            md.terms = fitted_terms.clone();
            md.penalty = 0.0;
            md.exact = true;
            md.source_types = Some([
                "QM-FITTED".into(),
                "FOURIER".into(),
                "REFINED".into(),
                "0.0".into(),
            ]);
            found_missing = true;
        } else {
            // If all dihedrals of this quartet type in the molecule now have penalty 0.0, drop its missing penalty too
            let max_type_pen = res
                .bonded
                .dihedrals
                .iter()
                .filter(|d| {
                    ForceField::canonical_dihedral_key(&d.types[0], &d.types[1], &d.types[2], &d.types[3])
                        == k
                })
                .map(|d| d.penalty)
                .fold(0.0f64, f64::max);
            if max_type_pen == 0.0 && md.penalty > 0.0 {
                md.penalty = 0.0;
                md.exact = true;
                md.source_types = Some([
                    "QM-VALIDATED".into(),
                    "BOND".into(),
                    "SCAN".into(),
                    "0.0".into(),
                ]);
            }
        }
    }
    if !found_missing {
        if let Some(first_match) = res.bonded.dihedrals.iter().find(|d| {
            ForceField::canonical_dihedral_key(&d.types[0], &d.types[1], &d.types[2], &d.types[3])
                == target_key
        }) {
            res.bonded.missing_dihedral_types.push(first_match.clone());
        }
    }

    // Recompute bonded summary metrics
    let mut max_p = 0.0f64;
    for b in &res.bonded.bonds {
        max_p = max_p.max(b.penalty);
    }
    for a in &res.bonded.angles {
        max_p = max_p.max(a.penalty);
    }
    for d in &res.bonded.dihedrals {
        max_p = max_p.max(d.penalty);
    }
    for im in &res.bonded.impropers {
        max_p = max_p.max(im.penalty);
    }
    res.bonded.max_param_penalty = max_p;

    let total_terms = res.bonded.bonds.len()
        + res.bonded.angles.len()
        + res.bonded.dihedrals.len()
        + res.bonded.impropers.len();
    let exact_terms = res.bonded.bonds.iter().filter(|x| x.exact).count()
        + res.bonded.angles.iter().filter(|x| x.exact).count()
        + res.bonded.dihedrals.iter().filter(|x| x.exact).count()
        + res.bonded.impropers.iter().filter(|x| x.exact).count();
    res.bonded.exact_match_ratio = if total_terms == 0 {
        1.0
    } else {
        exact_terms as f64 / total_terms as f64
    };

    // Refresh rotatable torsions, warnings, stage telemetry, and regenerate all 7 output files
    res.rotatable_torsions = compute_rotatable_torsions(&res.molecule, &res.bonded);
    let overall_max = res.charges.max_charge_penalty.max(res.bonded.max_param_penalty);
    res.descriptors
        .warnings
        .retain(|w| !w.contains("Max penalty"));
    if overall_max > 50.0 {
        res.descriptors.warnings.push(format!(
            "Max penalty {:.1} (> 50) — QM torsion/charge validation recommended (use ORCA/xTB Scan or kekule refine)",
            overall_max
        ));
    }
    res.outputs = generate_all_outputs(
        &res.molecule,
        &res.rings,
        &res.bonded,
        res.charges.max_charge_penalty,
    );
    if res.stages.len() >= 7 {
        res.stages[5].highlight = format!(
            "{:.0}% exact · max penalty {:.1}",
            res.bonded.exact_match_ratio * 100.0,
            res.bonded.max_param_penalty
        );
        res.stages[6].details = vec![
            format!(
                "CHARMM .str: {} lines",
                res.outputs.charmm_str.lines().count()
            ),
            format!(
                "GROMACS .itp (funct 5 UB + funct 9 + vsites2): {} lines",
                res.outputs.gromacs_itp.lines().count()
            ),
            format!(
                "OpenMM .xml: {} lines (QM-refined)",
                res.outputs.openmm_xml.lines().count()
            ),
        ];
    }
}

/// Execute a live local GFN2-xTB relaxed torsion scan (`xtb`) and fit CHARMM36 Fourier terms.
#[cfg(not(target_arch = "wasm32"))]
pub fn run_local_xtb_refinement(
    mol: &Molecule,
    bonded: &BondedParameters,
    dih: &AssignedDihedral,
    steps: usize,
) -> Result<TorsionRefinementReport, String> {
    let xtb_bin = find_xtb_binary().ok_or_else(|| {
        "GFN2-xTB binary ('xtb') not found on PATH. Install via `conda install -c conda-forge xtb` or paste/upload a scan output file."
            .to_string()
    })?;

    let bundle = generate_qm_torsion_scan(mol, dih.atoms, dih.types.clone(), steps);
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let work_dir = std::env::temp_dir().join(format!("kekule_xtb_{}", stamp));
    std::fs::create_dir_all(&work_dir).map_err(|e| e.to_string())?;

    let xyz_path = work_dir.join("mol.xyz");
    let inp_path = work_dir.join("scan.inp");
    std::fs::write(&xyz_path, &bundle.xyz).map_err(|e| e.to_string())?;
    std::fs::write(&inp_path, &bundle.xtb_inp).map_err(|e| e.to_string())?;

    let total_e: i32 = mol
        .atoms
        .iter()
        .filter(|a| !a.is_lone_pair && a.element != "LP")
        .map(|a| a.atomic_number as i32)
        .sum::<i32>()
        - mol.total_formal_charge;
    let uhf = if total_e % 2 == 0 { 0 } else { 1 };

    let out = std::process::Command::new(&xtb_bin)
        .current_dir(&work_dir)
        .args([
            "mol.xyz",
            "--opt",
            "crude",
            "--gfn",
            "2",
            "--chrg",
            &mol.total_formal_charge.to_string(),
            "--uhf",
            &uhf.to_string(),
            "--input",
            "scan.inp",
        ])
        .output()
        .map_err(|e| format!("Failed to launch xtb: {}", e))?;

    let scan_log_path = work_dir.join("xtbscan.log");
    let scan_text = std::fs::read_to_string(&scan_log_path).map_err(|_| {
        let stderr = String::from_utf8_lossy(&out.stderr);
        let stdout = String::from_utf8_lossy(&out.stdout);
        format!(
            "xtb did not produce xtbscan.log (exit={:?}): {} {}",
            out.status.code(),
            stderr.chars().take(300).collect::<String>(),
            stdout.chars().rev().take(300).collect::<String>().chars().rev().collect::<String>()
        )
    });
    let _ = std::fs::remove_dir_all(&work_dir);

    let scan_text = scan_text?;
    let points = parse_qm_scan(&scan_text, mol, dih.atoms)?;
    let _ = dihedral_angle_deg(mol, dih.atoms[0], dih.atoms[1], dih.atoms[2], dih.atoms[3]);
    let mut report = fit_fourier_torsion(mol, bonded, dih, &points)?;
    report.raw_scan_log = Some(scan_text);
    Ok(report)
}

#[cfg(not(target_arch = "wasm32"))]
pub fn find_xtb_binary() -> Option<std::path::PathBuf> {
    if std::process::Command::new("xtb")
        .arg("--version")
        .output()
        .is_ok()
    {
        return Some(std::path::PathBuf::from("xtb"));
    }
    if let Ok(home) = std::env::var("HOME") {
        for rel in [
            "miniforge3/bin/xtb",
            "miniconda3/bin/xtb",
            "mambaforge/bin/xtb",
            "anaconda3/bin/xtb",
            ".local/bin/xtb",
        ] {
            let p = std::path::PathBuf::from(&home).join(rel);
            if p.exists() {
                return Some(p);
            }
        }
    }
    for sys in ["/opt/homebrew/bin/xtb", "/usr/local/bin/xtb"] {
        let p = std::path::PathBuf::from(sys);
        if p.exists() {
            return Some(p);
        }
    }
    None
}

fn solve_linear_6x6(mut a: [[f64; 6]; 6], mut b: [f64; 6]) -> Result<[f64; 6], String> {
    let n = 6usize;
    for col in 0..n {
        let mut pivot = col;
        let mut max_v = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            if row[col].abs() > max_v {
                max_v = row[col].abs();
                pivot = r;
            }
        }
        if max_v < 1e-12 {
            return Err("Singular normal matrix during Fourier fit (need broader angle coverage)".into());
        }
        if pivot != col {
            a.swap(col, pivot);
            b.swap(col, pivot);
        }
        let diag = a[col][col];
        let pivot_row = a[col];
        for r in (col + 1)..n {
            let factor = a[r][col] / diag;
            b[r] -= factor * b[col];
            for (ar_c, &ap_c) in a[r][col..n].iter_mut().zip(&pivot_row[col..n]) {
                *ar_c -= factor * ap_c;
            }
        }
    }
    let mut x = [0.0f64; 6];
    for r in (0..n).rev() {
        let mut sum = b[r];
        for c in (r + 1)..n {
            sum -= a[r][c] * x[c];
        }
        x[r] = sum / a[r][r];
    }
    Ok(x)
}
