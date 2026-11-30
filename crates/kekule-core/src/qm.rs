use crate::analogy::BondedParameters;
use crate::graph::{BondOrder, Molecule};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use std::fmt::Write as _;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct QmScanBundle {
    pub dihedral_atoms: [usize; 4],
    pub dihedral_names: [String; 4],
    pub dihedral_types: [String; 4],
    pub current_angle_deg: f64,
    pub steps: usize,
    pub orca_inp: String,
    pub xtb_inp: String,
    pub xyz: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RotatableTorsion {
    pub label: String,
    pub atoms: [usize; 4],
    pub atom_names: [String; 4],
    pub types: [String; 4],
    pub angle_deg: f64,
    pub barrier_kcal: f64,
    pub penalty: f64,
    pub role: String,
}

/// Compute exact 3D signed dihedral angle (degrees, in [-180, +180]) for atoms (i, j, k, l).
pub fn dihedral_angle_deg(mol: &Molecule, i: usize, j: usize, k: usize, l: usize) -> f64 {
    let p0 = &mol.atoms[i];
    let p1 = &mol.atoms[j];
    let p2 = &mol.atoms[k];
    let p3 = &mol.atoms[l];

    let b0 = [p0.x - p1.x, p0.y - p1.y, p0.z - p1.z];
    let b1 = [p2.x - p1.x, p2.y - p1.y, p2.z - p1.z];
    let b2 = [p3.x - p2.x, p3.y - p2.y, p3.z - p2.z];

    let b1_len = (b1[0] * b1[0] + b1[1] * b1[1] + b1[2] * b1[2]).sqrt();
    if b1_len < 1e-8 {
        return 0.0;
    }
    let u1 = [b1[0] / b1_len, b1[1] / b1_len, b1[2] / b1_len];

    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };

    let d0 = dot(b0, u1);
    let v = [b0[0] - d0 * u1[0], b0[1] - d0 * u1[1], b0[2] - d0 * u1[2]];
    let d2 = dot(b2, u1);
    let w = [b2[0] - d2 * u1[0], b2[1] - d2 * u1[1], b2[2] - d2 * u1[2]];

    let x = dot(v, w);
    let y = dot(cross(u1, v), w);
    if x.abs() < 1e-12 && y.abs() < 1e-12 {
        return 0.0;
    }
    y.atan2(x).to_degrees()
}

/// Discover key rotatable ligand torsions (labeled φ, ψ, χ) with their live 3D angles,
/// CHARMM36 rotational energy barriers (kcal/mol), and analogy penalties.
pub fn compute_rotatable_torsions(
    mol: &Molecule,
    bonded: &BondedParameters,
) -> Vec<RotatableTorsion> {
    let mut results = Vec::new();
    let mut seen_central: HashSet<(usize, usize)> = HashSet::new();

    for bond in &mol.bonds {
        // Rotatable bond: non-ring single bond between two heavy atoms, each having >=1 other heavy neighbor
        if bond.in_ring || bond.is_aromatic || bond.kekule_order != BondOrder::Single {
            continue;
        }
        let j = bond.a;
        let k = bond.b;
        if mol.atoms[j].element == "H"
            || mol.atoms[k].element == "H"
            || mol.atoms[j].is_lone_pair
            || mol.atoms[k].is_lone_pair
        {
            continue;
        }

        let j_heavy: Vec<usize> = mol
            .neighbors(j)
            .into_iter()
            .map(|(nb, _)| nb)
            .filter(|&nb| nb != k && mol.atoms[nb].element != "H" && !mol.atoms[nb].is_lone_pair)
            .collect();
        let k_heavy: Vec<usize> = mol
            .neighbors(k)
            .into_iter()
            .map(|(nb, _)| nb)
            .filter(|&nb| nb != j && mol.atoms[nb].element != "H" && !mol.atoms[nb].is_lone_pair)
            .collect();

        if j_heavy.is_empty() || k_heavy.is_empty() {
            continue;
        }

        // Skip terminal -CF3 / -C(CH3)3 symmetrical caps? Keep if heavy neighbors have branches or heteroatoms
        let key = (j.min(k), j.max(k));
        if !seen_central.insert(key) {
            continue;
        }

        // Pick best representative flanking atoms i (attached to j) and l (attached to k)
        // Prefer ring / heteroatom / double-bonded atoms for clean chemical torsion definition
        let pick_flank = |cands: &[usize]| -> usize {
            *cands
                .iter()
                .max_by_key(|&&idx| {
                    let a = &mol.atoms[idx];
                    (
                        a.in_ring as u8,
                        (a.element != "C") as u8,
                        a.degree,
                        std::cmp::Reverse(idx),
                    )
                })
                .unwrap()
        };
        let i = pick_flank(&j_heavy);
        let l = pick_flank(&k_heavy);

        let angle_deg = dihedral_angle_deg(mol, i, j, k, l);

        // Find all matched dihedral terms on this central bond (j, k)
        let matching_dihs: Vec<_> = bonded
            .dihedrals
            .iter()
            .filter(|d| {
                (d.atoms[1] == j && d.atoms[2] == k) || (d.atoms[1] == k && d.atoms[2] == j)
            })
            .collect();

        let exact_dih = matching_dihs.iter().find(|d| {
            (d.atoms[0] == i && d.atoms[1] == j && d.atoms[2] == k && d.atoms[3] == l)
                || (d.atoms[3] == i && d.atoms[2] == j && d.atoms[1] == k && d.atoms[0] == l)
        });

        let penalty = matching_dihs
            .iter()
            .map(|d| d.penalty)
            .fold(0.0f64, f64::max);

        // Compute Fourier rotational barrier (max V - min V over 0..360° in 5° steps)
        let barrier_kcal = if let Some(d) = exact_dih.or_else(|| matching_dihs.first()) {
            let mut vmin = f64::INFINITY;
            let mut vmax = f64::NEG_INFINITY;
            for deg in (0..360).step_by(5) {
                let rad = (deg as f64).to_radians();
                let mut v = 0.0;
                for t in &d.terms {
                    v += t.kchi * (1.0 + ((t.n as f64) * rad - t.delta.to_radians()).cos());
                }
                if v < vmin {
                    vmin = v;
                }
                if v > vmax {
                    vmax = v;
                }
            }
            if vmax.is_finite() && vmin.is_finite() {
                (vmax - vmin).max(0.0)
            } else {
                0.0
            }
        } else {
            0.0
        };

        // Classify chemical torsion role
        let (aj, ak) = (&mol.atoms[j], &mol.atoms[k]);
        let role = if (aj.in_ring && !ak.in_ring) || (!aj.in_ring && ak.in_ring) {
            if aj.cgenff_type.starts_with("CG2O") || ak.cgenff_type.starts_with("CG2O") {
                "Aryl–carbonyl torsion".into()
            } else if aj.element == "O" || ak.element == "O" {
                "Aryl–ether/ester torsion".into()
            } else if aj.element == "N" || ak.element == "N" {
                "Aryl–amine/amide torsion".into()
            } else {
                "Ring–linker torsion".into()
            }
        } else if (aj.cgenff_type.starts_with("CG2O") && ak.element == "O")
            || (ak.cgenff_type.starts_with("CG2O") && aj.element == "O")
        {
            "Ester C–O torsion".into()
        } else if (aj.cgenff_type.starts_with("CG2O") && ak.element == "N")
            || (ak.cgenff_type.starts_with("CG2O") && aj.element == "N")
        {
            "Amide C–N torsion".into()
        } else if aj.element == "O" || ak.element == "O" {
            "Alkoxy C–O torsion".into()
        } else if aj.element == "S" || ak.element == "S" {
            "Sulfonyl/thio torsion".into()
        } else {
            "Aliphatic C–C torsion".into()
        };

        results.push(RotatableTorsion {
            label: String::new(),
            atoms: [i, j, k, l],
            atom_names: [
                mol.atoms[i].name.clone(),
                mol.atoms[j].name.clone(),
                mol.atoms[k].name.clone(),
                mol.atoms[l].name.clone(),
            ],
            types: [
                mol.atoms[i].cgenff_type.clone(),
                mol.atoms[j].cgenff_type.clone(),
                mol.atoms[k].cgenff_type.clone(),
                mol.atoms[l].cgenff_type.clone(),
            ],
            angle_deg,
            barrier_kcal,
            penalty,
            role,
        });
    }

    // Assign standard structural-biology torsion Greek symbols:
    // First 2 central/backbone torsions -> φ, ψ (or φ₁, ψ₁, φ₂, ψ₂...), additional side-chain torsions -> χ₁, χ₂...
    let count = results.len();
    for (idx, t) in results.iter_mut().enumerate() {
        t.label = if count == 1 {
            "φ".into()
        } else if count == 2 {
            if idx == 0 {
                "φ".into()
            } else {
                "ψ".into()
            }
        } else {
            match idx {
                0 => "φ₁".into(),
                1 => "ψ₁".into(),
                2 => "φ₂".into(),
                3 => "ψ₂".into(),
                other => format!("χ{}", other - 3),
            }
        };
    }

    results
}

/// Generate ORCA and xTB relaxed torsion-scan inputs + XYZ coordinates for a dihedral `(i, j, k, l)`.
/// Automatically excludes virtual `LPH` lone-pair sites from QM coordinates and remaps atom indices cleanly.
pub fn generate_qm_torsion_scan(
    mol: &Molecule,
    atoms: [usize; 4],
    types: [String; 4],
    steps: usize,
) -> QmScanBundle {
    let steps = steps.clamp(6, 72);
    let current_angle = dihedral_angle_deg(mol, atoms[0], atoms[1], atoms[2], atoms[3]);

    // Map real (non-LP) atom indices to 0-based (ORCA) and 1-based (xTB) indices
    let mut old_to_qm0: Vec<Option<usize>> = vec![None; mol.atoms.len()];
    let mut real_atoms = Vec::new();
    for (idx, a) in mol.atoms.iter().enumerate() {
        if !a.is_lone_pair && a.element != "LP" {
            old_to_qm0[idx] = Some(real_atoms.len());
            real_atoms.push(a);
        }
    }

    let qm0 = [
        old_to_qm0[atoms[0]].unwrap_or(0),
        old_to_qm0[atoms[1]].unwrap_or(1),
        old_to_qm0[atoms[2]].unwrap_or(2),
        old_to_qm0[atoms[3]].unwrap_or(3),
    ];
    let qm1 = [qm0[0] + 1, qm0[1] + 1, qm0[2] + 1, qm0[3] + 1];

    let names = [
        mol.atoms[atoms[0]].name.clone(),
        mol.atoms[atoms[1]].name.clone(),
        mol.atoms[atoms[2]].name.clone(),
        mol.atoms[atoms[3]].name.clone(),
    ];

    let total_charge = mol.total_formal_charge;
    let total_electrons: i32 = real_atoms
        .iter()
        .map(|a| a.atomic_number as i32)
        .sum::<i32>()
        - total_charge;
    let multiplicity = if total_electrons % 2 == 0 { 1 } else { 2 };

    // 1. Standard XYZ file
    let mut xyz = String::with_capacity(real_atoms.len() * 48 + 128);
    let _ = writeln!(xyz, "{}", real_atoms.len());
    let _ = writeln!(
        xyz,
        "{} | Kekule QM Torsion Scan {}-{}-{}-{} ({}-{}-{}-{})",
        mol.name, names[0], names[1], names[2], names[3], types[0], types[1], types[2], types[3]
    );
    for a in &real_atoms {
        let _ = writeln!(xyz, "{:<2}  {:12.6}  {:12.6}  {:12.6}", a.element, a.x, a.y, a.z);
    }

    // 2. ORCA relaxed 360° surface scan input (B3LYP-D3BJ/def2-SVP, MP2/6-31G* comment note)
    let mut orca = String::with_capacity(real_atoms.len() * 52 + 512);
    let _ = writeln!(
        orca,
        "# Kekule ORCA Relaxed Torsion Scan — Residue: {}",
        mol.name
    );
    let _ = writeln!(
        orca,
        "# Dihedral: {}-{}-{}-{} | CGenFF types: {}-{}-{}-{}",
        names[0], names[1], names[2], names[3], types[0], types[1], types[2], types[3]
    );
    let _ = writeln!(
        orca,
        "# Tip: For strict CHARMM36/CGenFF fitting, refine single-point energies at MP2/6-31G(d)."
    );
    let _ = writeln!(orca, "! B3LYP D3BJ def2-SVP TightOpt");
    let _ = writeln!(orca, "%pal nprocs 4 end");
    let _ = writeln!(orca, "%maxcore 2000");
    let _ = writeln!(orca, "%geom");
    let _ = writeln!(orca, "  Scan");
    let _ = writeln!(
        orca,
        "    D {} {} {} {} = {:.1}, {:.1}, {}",
        qm0[0],
        qm0[1],
        qm0[2],
        qm0[3],
        current_angle,
        current_angle + 360.0,
        steps
    );
    let _ = writeln!(orca, "  end");
    let _ = writeln!(orca, "end");
    let _ = writeln!(orca, "* xyz {} {}", total_charge, multiplicity);
    for a in &real_atoms {
        let _ = writeln!(orca, "  {:<2}  {:12.6}  {:12.6}  {:12.6}", a.element, a.x, a.y, a.z);
    }
    let _ = writeln!(orca, "*");

    // 3. xTB (GFN2-xTB) relaxed scan input (`xtb mol.xyz --opt --input scan.inp`)
    let mut xtb = String::with_capacity(512);
    let _ = writeln!(
        xtb,
        "# Kekule GFN2-xTB Relaxed Torsion Scan — run with: xtb {}_scan.xyz --opt --chrg {} --uhf {} --input {}_xtb_scan.inp",
        mol.name,
        total_charge,
        multiplicity - 1,
        mol.name
    );
    let _ = writeln!(
        xtb,
        "# Dihedral: {}-{}-{}-{} ({}-{}-{}-{})",
        names[0], names[1], names[2], names[3], types[0], types[1], types[2], types[3]
    );
    let _ = writeln!(xtb, "$constrain");
    let _ = writeln!(xtb, "  force constant=0.5");
    let _ = writeln!(
        xtb,
        "  dihedral: {},{},{},{},{:.2}",
        qm1[0], qm1[1], qm1[2], qm1[3], current_angle
    );
    let _ = writeln!(xtb, "$scan");
    let _ = writeln!(xtb, "  mode=concerted");
    let _ = writeln!(
        xtb,
        "  1: {:.2},{:.2},{}",
        current_angle,
        current_angle + 360.0,
        steps
    );
    let _ = writeln!(xtb, "$end");

    QmScanBundle {
        dihedral_atoms: atoms,
        dihedral_names: names,
        dihedral_types: types,
        current_angle_deg: current_angle,
        steps,
        orca_inp: orca,
        xtb_inp: xtb,
        xyz,
    }
}
