use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MassEntry {
    pub atom_type: String,
    pub mass: f64,
    pub comment: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResiAtom {
    pub name: String,
    pub atom_type: String,
    pub charge: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResiBond {
    pub a: String,
    pub b: String,
    pub order: u8, // 1=single, 2=double, 3=triple
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResiLonePair {
    pub lp_name: String,
    pub host_name: String,
    pub parent_name: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResiEntry {
    pub name: String,
    pub total_charge: f64,
    pub atoms: Vec<ResiAtom>,
    pub bonds: Vec<ResiBond>,
    #[serde(default)]
    pub lone_pairs: Vec<ResiLonePair>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BondParam {
    pub types: [String; 2],
    pub kb: f64, // kcal/(mol*A^2)
    pub b0: f64, // Angstrom
    pub comment: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AngleParam {
    pub types: [String; 3],
    pub ktheta: f64, // kcal/(mol*rad^2)
    pub theta0: f64, // degrees
    pub kub: f64,    // Urey-Bradley kcal/(mol*A^2)
    pub s0: f64,     // Urey-Bradley Angstrom
    pub comment: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DihedralTerm {
    pub kchi: f64,  // kcal/mol
    pub n: u8,      // multiplicity 1..6
    pub delta: f64, // degrees (0 or 180)
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DihedralGroup {
    pub types: [String; 4],
    pub terms: Vec<DihedralTerm>,
    pub comment: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ImproperParam {
    pub types: [String; 4],
    pub kpsi: f64, // kcal/(mol*rad^2)
    pub psi0: f64, // degrees
    pub comment: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NonbondedParam {
    pub atom_type: String,
    pub epsilon: f64,   // kcal/mol (negative in CHARMM PRM)
    pub rmin_half: f64, // Angstrom (Rmin/2)
    pub eps_14: Option<f64>,
    pub rmin_half_14: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ForceFieldStats {
    pub source_label: String,
    pub mass_count: usize,
    pub resi_count: usize,
    pub bond_count: usize,
    pub angle_count: usize,
    pub dihedral_group_count: usize,
    pub dihedral_term_count: usize,
    pub improper_count: usize,
    pub nonbonded_count: usize,
}

#[derive(Debug, Clone)]
pub struct ForceField {
    pub source_label: String,
    pub masses: HashMap<String, MassEntry>,
    pub residues: Vec<ResiEntry>,
    pub bonds: HashMap<(String, String), BondParam>,
    pub angles: HashMap<(String, String, String), AngleParam>,
    pub dihedrals: HashMap<(String, String, String, String), DihedralGroup>,
    pub impropers: HashMap<(String, String, String, String), ImproperParam>,
    pub nonbonded: HashMap<String, NonbondedParam>,
}

impl ForceField {
    pub fn empty(label: impl Into<String>) -> Self {
        Self {
            source_label: label.into(),
            masses: HashMap::new(),
            residues: Vec::new(),
            bonds: HashMap::new(),
            angles: HashMap::new(),
            dihedrals: HashMap::new(),
            impropers: HashMap::new(),
            nonbonded: HashMap::new(),
        }
    }

    pub fn stats(&self) -> ForceFieldStats {
        let dihedral_term_count: usize = self.dihedrals.values().map(|g| g.terms.len()).sum();
        ForceFieldStats {
            source_label: self.source_label.clone(),
            mass_count: self.masses.len(),
            resi_count: self.residues.len(),
            bond_count: self.bonds.len(),
            angle_count: self.angles.len(),
            dihedral_group_count: self.dihedrals.len(),
            dihedral_term_count,
            improper_count: self.impropers.len(),
            nonbonded_count: self.nonbonded.len(),
        }
    }

    pub fn mass_of(&self, atom_type: &str) -> Option<f64> {
        self.masses.get(atom_type).map(|m| m.mass)
    }

    pub fn canonical_bond_key(a: &str, b: &str) -> (String, String) {
        if a <= b {
            (a.to_string(), b.to_string())
        } else {
            (b.to_string(), a.to_string())
        }
    }

    pub fn canonical_angle_key(a: &str, b: &str, c: &str) -> (String, String, String) {
        if a <= c {
            (a.to_string(), b.to_string(), c.to_string())
        } else {
            (c.to_string(), b.to_string(), a.to_string())
        }
    }

    pub fn canonical_dihedral_key(
        a: &str,
        b: &str,
        c: &str,
        d: &str,
    ) -> (String, String, String, String) {
        let fwd = (a, b, c, d);
        let rev = (d, c, b, a);
        if fwd <= rev {
            (a.to_string(), b.to_string(), c.to_string(), d.to_string())
        } else {
            (d.to_string(), c.to_string(), b.to_string(), a.to_string())
        }
    }

    /// Parse a public CHARMM36 `top_all36_cgenff.rtf` file into this ForceField.
    pub fn load_rtf_str(&mut self, content: &str) {
        let mut current_resi: Option<ResiEntry> = None;

        for raw in content.lines() {
            let (code_part, comment_part) = match raw.split_once('!') {
                Some((c, cm)) => (c.trim(), cm.trim()),
                None => (raw.trim(), ""),
            };
            if code_part.is_empty() {
                continue;
            }
            let tokens: Vec<&str> = code_part.split_whitespace().collect();
            if tokens.is_empty() {
                continue;
            }
            let kw = tokens[0].to_uppercase();

            match kw.as_str() {
                "MASS" => {
                    // MASS -1 CG2R61 12.01100 ! comment
                    if tokens.len() >= 4 {
                        let atype = tokens[2].to_string();
                        if let Ok(mass) = tokens[3].parse::<f64>() {
                            self.masses.insert(
                                atype.clone(),
                                MassEntry {
                                    atom_type: atype,
                                    mass,
                                    comment: comment_part.to_string(),
                                },
                            );
                        }
                    }
                }
                "RESI" => {
                    if let Some(resi) = current_resi.take() {
                        if !resi.atoms.is_empty() {
                            self.residues.push(resi);
                        }
                    }
                    if tokens.len() >= 3 {
                        let name = tokens[1].to_string();
                        let total_charge = tokens[2].parse::<f64>().unwrap_or(0.0);
                        current_resi = Some(ResiEntry {
                            name,
                            total_charge,
                            atoms: Vec::new(),
                            bonds: Vec::new(),
                            lone_pairs: Vec::new(),
                        });
                    }
                }
                "PRES" | "END" => {
                    if let Some(resi) = current_resi.take() {
                        if !resi.atoms.is_empty() {
                            self.residues.push(resi);
                        }
                    }
                }
                "ATOM" => {
                    if let Some(resi) = current_resi.as_mut() {
                        if tokens.len() >= 4 {
                            if let Ok(chg) = tokens[3].parse::<f64>() {
                                resi.atoms.push(ResiAtom {
                                    name: tokens[1].to_string(),
                                    atom_type: tokens[2].to_string(),
                                    charge: chg,
                                });
                            }
                        }
                    }
                }
                "BOND" | "DOUBLE" | "DOUB" | "TRIPLE" | "TRIP" => {
                    if let Some(resi) = current_resi.as_mut() {
                        let order = match kw.as_str() {
                            "DOUBLE" | "DOUB" => 2,
                            "TRIPLE" | "TRIP" => 3,
                            _ => 1,
                        };
                        let mut i = 1;
                        while i + 1 < tokens.len() {
                            resi.bonds.push(ResiBond {
                                a: tokens[i].to_string(),
                                b: tokens[i + 1].to_string(),
                                order,
                            });
                            i += 2;
                        }
                    }
                }
                "LONEPAIR" => {
                    // LONEPAIR COLI LP1 CL1 C1 DIST 1.64 SCAL 0.0
                    if let Some(resi) = current_resi.as_mut() {
                        if tokens.len() >= 5 {
                            resi.lone_pairs.push(ResiLonePair {
                                lp_name: tokens[2].to_string(),
                                host_name: tokens[3].to_string(),
                                parent_name: tokens[4].to_string(),
                            });
                        }
                    }
                }
                _ => {}
            }
        }
        if let Some(resi) = current_resi.take() {
            if !resi.atoms.is_empty() {
                self.residues.push(resi);
            }
        }
    }

    /// Parse a public CHARMM36 `par_all36_cgenff.prm` file into this ForceField.
    pub fn load_prm_str(&mut self, content: &str) {
        let mut section = "";
        for raw in content.lines() {
            let (code_part, comment_part) = match raw.split_once('!') {
                Some((c, cm)) => (c.trim(), cm.trim()),
                None => (raw.trim(), ""),
            };
            if code_part.is_empty() {
                continue;
            }
            let tokens: Vec<&str> = code_part.split_whitespace().collect();
            if tokens.is_empty() {
                continue;
            }
            let first = tokens[0].to_uppercase();
            if matches!(
                first.as_str(),
                "ATOMS"
                    | "BONDS"
                    | "ANGLES"
                    | "DIHEDRALS"
                    | "IMPROPER"
                    | "IMPROPERS"
                    | "NONBONDED"
                    | "NBFIX"
                    | "HBOND"
                    | "END"
            ) {
                section = match first.as_str() {
                    "ATOMS" => "ATOMS",
                    "BONDS" => "BONDS",
                    "ANGLES" => "ANGLES",
                    "DIHEDRALS" => "DIHEDRALS",
                    "IMPROPER" | "IMPROPERS" => "IMPROPER",
                    "NONBONDED" => "NONBONDED",
                    _ => "",
                };
                continue;
            }

            match section {
                "BONDS" => {
                    if tokens.len() >= 4 {
                        if let (Ok(kb), Ok(b0)) =
                            (tokens[2].parse::<f64>(), tokens[3].parse::<f64>())
                        {
                            let key = Self::canonical_bond_key(tokens[0], tokens[1]);
                            self.bonds.insert(
                                key.clone(),
                                BondParam {
                                    types: [key.0, key.1],
                                    kb,
                                    b0,
                                    comment: comment_part.to_string(),
                                },
                            );
                        }
                    }
                }
                "ANGLES" => {
                    if tokens.len() >= 5 {
                        if let (Ok(ktheta), Ok(theta0)) =
                            (tokens[3].parse::<f64>(), tokens[4].parse::<f64>())
                        {
                            let kub = tokens.get(5).and_then(|s| s.parse::<f64>().ok()).unwrap_or(0.0);
                            let s0 = tokens.get(6).and_then(|s| s.parse::<f64>().ok()).unwrap_or(0.0);
                            let key = Self::canonical_angle_key(tokens[0], tokens[1], tokens[2]);
                            self.angles.insert(
                                key.clone(),
                                AngleParam {
                                    types: [key.0, key.1, key.2],
                                    ktheta,
                                    theta0,
                                    kub,
                                    s0,
                                    comment: comment_part.to_string(),
                                },
                            );
                        }
                    }
                }
                "DIHEDRALS" => {
                    if tokens.len() >= 7 {
                        if let (Ok(kchi), Ok(n), Ok(delta)) = (
                            tokens[4].parse::<f64>(),
                            tokens[5].parse::<u8>(),
                            tokens[6].parse::<f64>(),
                        ) {
                            let key = Self::canonical_dihedral_key(
                                tokens[0], tokens[1], tokens[2], tokens[3],
                            );
                            let entry = self.dihedrals.entry(key.clone()).or_insert_with(|| {
                                DihedralGroup {
                                    types: [key.0, key.1, key.2, key.3],
                                    terms: Vec::new(),
                                    comment: comment_part.to_string(),
                                }
                            });
                            if !entry.terms.iter().any(|t| t.n == n && (t.delta - delta).abs() < 1e-3)
                            {
                                entry.terms.push(DihedralTerm { kchi, n, delta });
                                entry.terms.sort_by_key(|t| t.n);
                            }
                        }
                    }
                }
                "IMPROPER" => {
                    if tokens.len() >= 7 {
                        if let (Ok(kpsi), Ok(psi0)) =
                            (tokens[4].parse::<f64>(), tokens[6].parse::<f64>())
                        {
                            let key = (
                                tokens[0].to_string(),
                                tokens[1].to_string(),
                                tokens[2].to_string(),
                                tokens[3].to_string(),
                            );
                            self.impropers.insert(
                                key.clone(),
                                ImproperParam {
                                    types: [key.0, key.1, key.2, key.3],
                                    kpsi,
                                    psi0,
                                    comment: comment_part.to_string(),
                                },
                            );
                        }
                    }
                }
                "NONBONDED" => {
                    if tokens.len() >= 4
                        && !matches!(
                            first.as_str(),
                            "CUTNB" | "E14FAC" | "EPS" | "WMIN" | "NBXMOD" | "ATOM"
                        )
                    {
                        if let (Ok(epsilon), Ok(rmin_half)) =
                            (tokens[2].parse::<f64>(), tokens[3].parse::<f64>())
                        {
                            let eps_14 = tokens.get(5).and_then(|s| s.parse::<f64>().ok());
                            let rmin_half_14 = tokens.get(6).and_then(|s| s.parse::<f64>().ok());
                            self.nonbonded.insert(
                                tokens[0].to_string(),
                                NonbondedParam {
                                    atom_type: tokens[0].to_string(),
                                    epsilon,
                                    rmin_half,
                                    eps_14,
                                    rmin_half_14,
                                },
                            );
                        }
                    }
                }
                _ => {}
            }
        }
    }

    /// Built-in core CHARMM36 CGenFF reference dataset so the engine runs out-of-the-box
    /// and can also be augmented/replaced by official `top_all36_cgenff.rtf` + `par_all36_cgenff.prm`.
    pub fn builtin_cgenff() -> Self {
        let mut ff = Self::empty("Built-in CGenFF Core 4.x Library (RTF + PRM)");
        ff.load_rtf_str(BUILTIN_CGENFF_RTF);
        ff.load_prm_str(BUILTIN_CGENFF_PRM);
        ff
    }
}

const BUILTIN_CGENFF_RTF: &str = r#"
* Built-in Clean-Room CGenFF Core Topology Model Set
*
MASS -1 HGA1    1.00800 ! aliphatic proton, CH
MASS -1 HGA2    1.00800 ! aliphatic proton, CH2
MASS -1 HGA3    1.00800 ! aliphatic proton, CH3
MASS -1 HGA4    1.00800 ! alkene proton, RHC=
MASS -1 HGA5    1.00800 ! alkene proton, H2C=
MASS -1 HGP1    1.00800 ! polar H on neutral N/O/S
MASS -1 HGP2    1.00800 ! polar H on cationic N
MASS -1 HGR51   1.00800 ! 5-ring aromatic CH
MASS -1 HGR52   1.00800 ! 5-ring aromatic CH next to 2 heteroatoms
MASS -1 HGR61   1.00800 ! 6-ring aromatic CH
MASS -1 HGR62   1.00800 ! 6-ring aromatic CH ortho to heteroatom/halogen
MASS -1 CG1N1  12.01100 ! nitrile sp C
MASS -1 CG1T1  12.01100 ! alkyne sp C
MASS -1 CG2D1  12.01100 ! alkene sp2 C
MASS -1 CG2D2  12.01100 ! terminal alkene =CH2
MASS -1 CG2O1  12.01100 ! amide / urea carbonyl C
MASS -1 CG2O2  12.01100 ! ester / carboxylic acid carbonyl C
MASS -1 CG2O3  12.01100 ! carboxylate carbonyl C
MASS -1 CG2O4  12.01100 ! aldehyde carbonyl C
MASS -1 CG2O5  12.01100 ! ketone carbonyl C
MASS -1 CG2R51 12.01100 ! 5-ring aromatic C (pyrrole/furan/thiophene)
MASS -1 CG2R52 12.01100 ! 5-ring aromatic C between 2 heteroatoms
MASS -1 CG2R53 12.01100 ! 5-ring aromatic fused/bridgehead C
MASS -1 CG2RC0 12.01100 ! 5/6-ring aromatic bridgehead C (indole/purine)
MASS -1 CG2R61 12.01100 ! 6-ring aromatic C (phenyl)
MASS -1 CG2R62 12.01100 ! 6-ring aromatic fused/bridgehead C
MASS -1 CG2R66 12.01100 ! 6-ring biphenyl C
MASS -1 CG301  12.01100 ! quaternary aliphatic C
MASS -1 CG311  12.01100 ! methine sp3 C
MASS -1 CG321  12.01100 ! methylene sp3 C
MASS -1 CG324  12.01100 ! methylene adjacent to cationic N
MASS -1 CG331  12.01100 ! methyl sp3 C
MASS -1 CG3C31 12.01100 ! cyclopropyl C
MASS -1 NG1T1  14.00700 ! nitrile N
MASS -1 NG2R50 14.00700 ! 5-ring imine aromatic N
MASS -1 NG2R51 14.00700 ! 5-ring pyrrole aromatic N
MASS -1 NG2R60 14.00700 ! 6-ring pyridine aromatic N
MASS -1 NG2R61 14.00700 ! 6-ring pyridone/xanthine planar N
MASS -1 NG2S0  14.00700 ! tertiary amide N
MASS -1 NG2S1  14.00700 ! secondary amide N
MASS -1 NG2S2  14.00700 ! primary amide N
MASS -1 NG2S3  14.00700 ! aniline / aromatic amine N
MASS -1 NG301  14.00700 ! tertiary aliphatic amine N
MASS -1 NG311  14.00700 ! secondary aliphatic amine N
MASS -1 NG321  14.00700 ! primary aliphatic amine N
MASS -1 NG3P3  14.00700 ! ammonium cationic N
MASS -1 OG2D1  15.99940 ! carbonyl =O
MASS -1 OG2D2  15.99940 ! carboxylate resonant O
MASS -1 OG2R50 15.99940 ! 5-ring furan aromatic O
MASS -1 OG301  15.99940 ! ether -O-
MASS -1 OG302  15.99940 ! ester alkoxy -O-
MASS -1 OG311  15.99940 ! hydroxyl -OH
MASS -1 SG2R50 32.06000 ! 5-ring thiophene S
MASS -1 SG301  32.06000 ! thioether S
MASS -1 SG311  32.06000 ! thiol S
MASS -1 SG3O1  32.06000 ! sulfone/sulfonamide S
MASS -1 PG1    30.97380 ! phosphate P
MASS -1 FGR1   18.99840 ! aromatic F
MASS -1 FGA1   18.99840 ! aliphatic F
MASS -1 CLGR1  35.45000 ! aromatic Cl
MASS -1 CLGA1  35.45000 ! aliphatic Cl
MASS -1 BRGR1  79.90400 ! aromatic Br
MASS -1 BRGA1  79.90400 ! aliphatic Br
MASS -1 IGR1  126.90450 ! aromatic I
MASS -1 IGA1  126.90450 ! aliphatic I
MASS -1 LPH     0.00000 ! halogen sigma-hole lone pair

RESI BENZ  0.000 ! Benzene
ATOM C1 CG2R61 -0.115
ATOM C2 CG2R61 -0.115
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.115
ATOM H1 HGR61   0.115
ATOM H2 HGR61   0.115
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR61   0.115
BOND C1 C2 C3 C4 C5 C6 C1 H1 C2 H2 C3 H3 C4 H4 C5 H5 C6 H6
DOUBLE C2 C3 C4 C5 C6 C1

RESI CHLB  0.000 ! Chlorobenzene (pre-LPH atomic sum on Cl = -0.025)
ATOM C1 CG2R61  0.025
ATOM C2 CG2R61 -0.130
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.130
ATOM CL CLGR1  -0.025
ATOM H2 HGR62   0.130
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR62   0.130
BOND C1 C2 C3 C4 C5 C6 C1 CL C2 H2 C3 H3 C4 H4 C5 H5 C6 H6
DOUBLE C2 C3 C4 C5 C6 C1

RESI BRBZ  0.000 ! Bromobenzene
ATOM C1 CG2R61  0.015
ATOM C2 CG2R61 -0.130
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.130
ATOM BR BRGR1  -0.015
ATOM H2 HGR62   0.130
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR62   0.130
BOND C1 C2 C3 C4 C5 C6 C1 BR C2 H2 C3 H3 C4 H4 C5 H5 C6 H6
DOUBLE C2 C3 C4 C5 C6 C1

RESI FLBZ  0.000 ! Fluorobenzene
ATOM C1 CG2R61  0.220
ATOM C2 CG2R61 -0.130
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.130
ATOM F1 FGR1   -0.220
ATOM H2 HGR62   0.130
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR62   0.130
BOND C1 C2 C3 C4 C5 C6 C1 F1 C2 H2 C3 H3 C4 H4 C5 H5 C6 H6
DOUBLE C2 C3 C4 C5 C6 C1

RESI PYRL  0.000 ! Pyrrole
ATOM N1 NG2R51 -0.450
ATOM C2 CG2R51  0.045
ATOM C3 CG2R51 -0.160
ATOM C4 CG2R51 -0.160
ATOM C5 CG2R51  0.045
ATOM H1 HGP1    0.340
ATOM H2 HGR51   0.110
ATOM H3 HGR51   0.060
ATOM H4 HGR51   0.060
ATOM H5 HGR51   0.110
BOND N1 C2 C3 C4 C5 N1 N1 H1 C2 H2 C3 H3 C4 H4 C5 H5
DOUBLE C2 C3 C4 C5

RESI MPYR  0.000 ! N-methylpyrrole
ATOM N1 NG2R51 -0.260
ATOM C2 CG2R51  0.045
ATOM C3 CG2R51 -0.160
ATOM C4 CG2R51 -0.160
ATOM C5 CG2R51  0.045
ATOM CM CG331  -0.120
ATOM HM1 HGA3   0.090
ATOM HM2 HGA3   0.090
ATOM HM3 HGA3   0.090
ATOM H2 HGR51   0.110
ATOM H3 HGR51   0.060
ATOM H4 HGR51   0.060
ATOM H5 HGR51   0.110
BOND N1 C2 C3 C4 C5 N1 N1 CM CM HM1 CM HM2 CM HM3 C2 H2 C3 H3 C4 H4 C5 H5
DOUBLE C2 C3 C4 C5

RESI 2MPY  0.000 ! 2-methylpyrrole
ATOM N1 NG2R51 -0.450
ATOM H1 HGP1    0.340
ATOM C2 CG2R51  0.155
ATOM C3 CG2R51 -0.160
ATOM C4 CG2R51 -0.160
ATOM C5 CG2R51  0.045
ATOM CM CG331  -0.270
ATOM HM1 HGA3   0.090
ATOM HM2 HGA3   0.090
ATOM HM3 HGA3   0.090
ATOM H3 HGR51   0.060
ATOM H4 HGR51   0.060
ATOM H5 HGR51   0.110
BOND N1 C2 C3 C4 C5 N1 N1 H1 C2 CM CM HM1 CM HM2 CM HM3 C3 H3 C4 H4 C5 H5
DOUBLE C2 C3 C4 C5

RESI NPHP  0.000 ! N-phenylpyrrole
ATOM N1 NG2R51 -0.050
ATOM C2 CG2R51  0.045
ATOM C3 CG2R51 -0.160
ATOM C4 CG2R51 -0.160
ATOM C5 CG2R51  0.045
ATOM H2 HGR51   0.110
ATOM H3 HGR51   0.060
ATOM H4 HGR51   0.060
ATOM H5 HGR51   0.110
ATOM P1 CG2R61 -0.060
ATOM P2 CG2R61 -0.115
ATOM P3 CG2R61 -0.115
ATOM P4 CG2R61 -0.115
ATOM P5 CG2R61 -0.115
ATOM P6 CG2R61 -0.115
ATOM HP2 HGR61  0.115
ATOM HP3 HGR61  0.115
ATOM HP4 HGR61  0.115
ATOM HP5 HGR61  0.115
ATOM HP6 HGR61  0.115
BOND N1 C2 C3 C4 C5 N1 N1 P1 P1 P2 P3 P4 P5 P6 C2 H2 C3 H3 C4 H4 C5 H5 P2 HP2 P3 HP3 P4 HP4 P5 HP5 P6 HP6
DOUBLE C2 C3 C4 C5 P2 P3 P4 P5 P6 P1

RESI 2PHP  0.000 ! 2-phenylpyrrole
ATOM N1 NG2R51 -0.450
ATOM H1 HGP1    0.340
ATOM C2 CG2R51 -0.055
ATOM C3 CG2R51 -0.160
ATOM C4 CG2R51 -0.160
ATOM C5 CG2R51  0.045
ATOM H3 HGR51   0.060
ATOM H4 HGR51   0.060
ATOM H5 HGR51   0.110
ATOM P1 CG2R61  0.210
ATOM P2 CG2R61 -0.115
ATOM P3 CG2R61 -0.115
ATOM P4 CG2R61 -0.115
ATOM P5 CG2R61 -0.115
ATOM P6 CG2R61 -0.115
ATOM HP2 HGR61  0.115
ATOM HP3 HGR61  0.115
ATOM HP4 HGR61  0.115
ATOM HP5 HGR61  0.115
ATOM HP6 HGR61  0.115
BOND N1 C2 C3 C4 C5 N1 N1 H1 C2 P1 P1 P2 P3 P4 P5 P6 C3 H3 C4 H4 C5 H5 P2 HP2 P3 HP3 P4 HP4 P5 HP5 P6 HP6
DOUBLE C2 C3 C4 C5 P2 P3 P4 P5 P6 P1

RESI PYCA  0.000 ! Pyrrole-2-carboxylic acid
ATOM N1 NG2R51 -0.450
ATOM H1 HGP1    0.340
ATOM C2 CG2R51  0.060
ATOM C3 CG2R51 -0.160
ATOM C4 CG2R51 -0.160
ATOM C5 CG2R51  0.045
ATOM H3 HGR51   0.060
ATOM H4 HGR51   0.060
ATOM H5 HGR51   0.110
ATOM CA CG2O2   0.525
ATOM O1 OG2D1  -0.460
ATOM O2 OG311  -0.380
ATOM HO HGP1    0.410
BOND N1 C2 C3 C4 C5 N1 N1 H1 C2 CA CA O2 O2 HO C3 H3 C4 H4 C5 H5
DOUBLE C2 C3 C4 C5 CA O1

RESI EGLY  0.000 ! Ethylene glycol (HO-CH2-CH2-OH)
ATOM O1 OG311  -0.650
ATOM HO1 HGP1   0.420
ATOM C1 CG321   0.050
ATOM H11 HGA2   0.090
ATOM H12 HGA2   0.090
ATOM C2 CG321   0.050
ATOM H21 HGA2   0.090
ATOM H22 HGA2   0.090
ATOM O2 OG311  -0.650
ATOM HO2 HGP1   0.420
BOND O1 HO1 O1 C1 C1 C2 C2 O2 O2 HO2 C1 H11 C1 H12 C2 H21 C2 H22

RESI PYRD  0.000 ! Pyridine
ATOM N1 NG2R60 -0.510
ATOM C2 CG2R61  0.145
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61  0.145
ATOM H2 HGR62   0.110
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR62   0.110
BOND N1 C2 C3 C4 C5 C6 C2 H2 C3 H3 C4 H4 C5 H5 C6 H6
DOUBLE C2 C3 C4 C5 C6 N1

RESI MACE  0.000 ! Methyl acetate (ester)
ATOM C1 CG331  -0.270
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM C2 CG2O2   0.630
ATOM O1 OG2D1  -0.520
ATOM O2 OG302  -0.340
ATOM C3 CG331  -0.040
ATOM H31 HGA3   0.090
ATOM H32 HGA3   0.090
ATOM H33 HGA3   0.090
BOND C1 C2 C2 O2 O2 C3 C1 H11 C1 H12 C1 H13 C3 H31 C3 H32 C3 H33
DOUBLE C2 O1

RESI ETAC  0.000 ! Ethyl acetate (ester + CH2)
ATOM C1 CG331  -0.270
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM C2 CG2O2   0.630
ATOM O1 OG2D1  -0.520
ATOM O2 OG302  -0.340
ATOM C3 CG321   0.050
ATOM H31 HGA2   0.090
ATOM H32 HGA2   0.090
ATOM C4 CG331  -0.270
ATOM H41 HGA3   0.090
ATOM H42 HGA3   0.090
ATOM H43 HGA3   0.090
BOND C1 C2 C2 O2 O2 C3 C3 C4 C1 H11 C1 H12 C1 H13 C3 H31 C3 H32 C4 H41 C4 H42 C4 H43
DOUBLE C2 O1

RESI MBEZ  0.000 ! Methyl benzoate (aromatic ester)
ATOM C1 CG2R61  0.000
ATOM C2 CG2R61 -0.115
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.115
ATOM H2 HGR61   0.115
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR61   0.115
ATOM C7 CG2O2   0.630
ATOM O1 OG2D1  -0.520
ATOM O2 OG302  -0.340
ATOM C8 CG331  -0.040
ATOM H81 HGA3   0.090
ATOM H82 HGA3   0.090
ATOM H83 HGA3   0.090
BOND C1 C2 C3 C4 C5 C6 C1 C7 C7 O2 O2 C8 C2 H2 C3 H3 C4 H4 C5 H5 C6 H6 C8 H81 C8 H82 C8 H83
DOUBLE C2 C3 C4 C5 C6 C1 C7 O1

RESI ACET  0.000 ! Acetic acid
ATOM C1 CG331  -0.270
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM C2 CG2O2   0.750
ATOM O1 OG2D1  -0.550
ATOM O2 OG311  -0.610
ATOM HO HGP1    0.410
BOND C1 C2 C2 O2 O2 HO C1 H11 C1 H12 C1 H13
DOUBLE C2 O1

RESI ACEM  -1.000 ! Acetate anion
ATOM C1 CG331  -0.370
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM C2 CG2O3   0.620
ATOM O1 OG2D2  -0.760
ATOM O2 OG2D2  -0.760
BOND C1 C2 C2 O2 C1 H11 C1 H12 C1 H13
DOUBLE C2 O1

RESI NMA   0.000 ! N-methylacetamide
ATOM C1 CG331  -0.270
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM C2 CG2O1   0.510
ATOM O1 OG2D1  -0.510
ATOM N1 NG2S1  -0.470
ATOM HN HGP1    0.310
ATOM C3 CG331  -0.110
ATOM H31 HGA3   0.090
ATOM H32 HGA3   0.090
ATOM H33 HGA3   0.090
BOND C1 C2 C2 N1 N1 HN N1 C3 C1 H11 C1 H12 C1 H13 C3 H31 C3 H32 C3 H33
DOUBLE C2 O1

RESI ETOH  0.000 ! Ethanol
ATOM C1 CG331  -0.270
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM C2 CG321   0.050
ATOM H21 HGA2   0.090
ATOM H22 HGA2   0.090
ATOM O1 OG311  -0.650
ATOM HO HGP1    0.420
BOND C1 C2 C2 O1 O1 HO C1 H11 C1 H12 C1 H13 C2 H21 C2 H22

RESI DME   0.000 ! Dimethyl ether
ATOM C1 CG331  -0.100
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM O1 OG301  -0.340
ATOM C2 CG331  -0.100
ATOM H21 HGA3   0.090
ATOM H22 HGA3   0.090
ATOM H23 HGA3   0.090
BOND C1 O1 O1 C2 C1 H11 C1 H12 C1 H13 C2 H21 C2 H22 C2 H23

RESI TOLU  0.000 ! Toluene
ATOM C1 CG2R61  0.000
ATOM C2 CG2R61 -0.115
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.115
ATOM H2 HGR61   0.115
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR61   0.115
ATOM C7 CG331  -0.270
ATOM H71 HGA3   0.090
ATOM H72 HGA3   0.090
ATOM H73 HGA3   0.090
BOND C1 C2 C3 C4 C5 C6 C1 C7 C2 H2 C3 H3 C4 H4 C5 H5 C6 H6 C7 H71 C7 H72 C7 H73
DOUBLE C2 C3 C4 C5 C6 C1

RESI PHEN  0.000 ! Phenol
ATOM C1 CG2R61  0.110
ATOM C2 CG2R61 -0.115
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.115
ATOM H2 HGR61   0.115
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR61   0.115
ATOM O1 OG311  -0.540
ATOM HO HGP1    0.430
BOND C1 C2 C3 C4 C5 C6 C1 O1 O1 HO C2 H2 C3 H3 C4 H4 C5 H5 C6 H6
DOUBLE C2 C3 C4 C5 C6 C1

RESI ANIL  0.000 ! Aniline
ATOM C1 CG2R61  0.130
ATOM C2 CG2R61 -0.115
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.115
ATOM H2 HGR61   0.115
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR61   0.115
ATOM N1 NG2S3  -0.750
ATOM HN1 HGP1   0.310
ATOM HN2 HGP1   0.310
BOND C1 C2 C3 C4 C5 C6 C1 N1 N1 HN1 N1 HN2 C2 H2 C3 H3 C4 H4 C5 H5 C6 H6
DOUBLE C2 C3 C4 C5 C6 C1

RESI PHET  0.000 ! Phenyl-ethane (linker CH2)
ATOM C1 CG2R61  0.000
ATOM C2 CG2R61 -0.115
ATOM C3 CG2R61 -0.115
ATOM C4 CG2R61 -0.115
ATOM C5 CG2R61 -0.115
ATOM C6 CG2R61 -0.115
ATOM H2 HGR61   0.115
ATOM H3 HGR61   0.115
ATOM H4 HGR61   0.115
ATOM H5 HGR61   0.115
ATOM H6 HGR61   0.115
ATOM C7 CG321  -0.180
ATOM H71 HGA2   0.090
ATOM H72 HGA2   0.090
ATOM C8 CG331  -0.270
ATOM H81 HGA3   0.090
ATOM H82 HGA3   0.090
ATOM H83 HGA3   0.090
BOND C1 C2 C3 C4 C5 C6 C1 C7 C7 C8 C2 H2 C3 H3 C4 H4 C5 H5 C6 H6 C7 H71 C7 H72 C8 H81 C8 H82 C8 H83
DOUBLE C2 C3 C4 C5 C6 C1

RESI ISOB  0.000 ! Isobutane (methine CG311)
ATOM C1 CG311  -0.090
ATOM H1 HGA1    0.090
ATOM C2 CG331  -0.270
ATOM H21 HGA3   0.090
ATOM H22 HGA3   0.090
ATOM H23 HGA3   0.090
ATOM C3 CG331  -0.270
ATOM H31 HGA3   0.090
ATOM H32 HGA3   0.090
ATOM H33 HGA3   0.090
ATOM C4 CG331  -0.270
ATOM H41 HGA3   0.090
ATOM H42 HGA3   0.090
ATOM H43 HGA3   0.090
BOND C1 H1 C1 C2 C1 C3 C1 C4 C2 H21 C2 H22 C2 H23 C3 H31 C3 H32 C3 H33 C4 H41 C4 H42 C4 H43

RESI IMID  0.000 ! Imidazole (5-ring NG2R50 + NG2R51 + CG2R52)
ATOM N1 NG2R51 -0.360
ATOM H1 HGP1    0.320
ATOM C2 CG2R52  0.220
ATOM H2 HGR52   0.130
ATOM N3 NG2R50 -0.510
ATOM C4 CG2R51  0.090
ATOM H4 HGR51   0.110
ATOM C5 CG2R51 -0.110
ATOM H5 HGR51   0.110
BOND N1 C2 C2 N3 N3 C4 C5 N1 N1 H1 C2 H2 C4 H4 C5 H5
DOUBLE C2 N3 C4 C5

RESI MURI  0.000 ! N-methyluracil fragment (NG2R61 + CG2O1 + CG2R53)
ATOM N1 NG2R61 -0.270
ATOM C2 CG2O1   0.540
ATOM O2 OG2D1  -0.540
ATOM N3 NG2R61 -0.270
ATOM C4 CG2O1   0.540
ATOM O4 OG2D1  -0.540
ATOM C5 CG2R53  0.140
ATOM C6 CG2R53  0.140
ATOM CM1 CG331 -0.140
ATOM HM11 HGA3  0.090
ATOM HM12 HGA3  0.090
ATOM HM13 HGA3  0.090
ATOM CM2 CG331 -0.140
ATOM HM21 HGA3  0.090
ATOM HM22 HGA3  0.090
ATOM HM23 HGA3  0.090
BOND N1 C2 C2 N3 N3 C4 C4 C5 C6 N1 N1 CM1 N3 CM2 CM1 HM11 CM1 HM12 CM1 HM13 CM2 HM21 CM2 HM22 CM2 HM23
DOUBLE C2 O2 C4 O4 C5 C6

RESI ACETN 0.000 ! Acetonitrile
ATOM C1 CG331  -0.270
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM C2 CG1N1   0.430
ATOM N1 NG1T1  -0.430
BOND C1 C2 C1 H11 C1 H12 C1 H13
TRIPLE C2 N1

RESI TMEA  0.000 ! Trimethylamine
ATOM N1 NG301  -0.480
ATOM C1 CG331  -0.110
ATOM H11 HGA3   0.090
ATOM H12 HGA3   0.090
ATOM H13 HGA3   0.090
ATOM C2 CG331  -0.110
ATOM H21 HGA3   0.090
ATOM H22 HGA3   0.090
ATOM H23 HGA3   0.090
ATOM C3 CG331  -0.110
ATOM H31 HGA3   0.090
ATOM H32 HGA3   0.090
ATOM H33 HGA3   0.090
BOND N1 C1 N1 C2 N1 C3 C1 H11 C1 H12 C1 H13 C2 H21 C2 H22 C2 H23 C3 H31 C3 H32 C3 H33

END
"#;

const BUILTIN_CGENFF_PRM: &str = r#"
* Built-in Clean-Room CGenFF Core Parameters
*
BONDS
CG2R61 CG2R61  305.00  1.3750 ! benzene
CG2R61 CG2R62  305.00  1.3900 ! fused 6-ring
CG2R61 CG2R66  280.00  1.4850 ! biphenyl
CG2R61 HGR61   340.00  1.0800 ! benzene CH
CG2R61 HGR62   340.00  1.0800 ! ortho-sub benzene CH
CG2R61 CLGR1   235.00  1.7350 ! chlorobenzene
CG2R61 BRGR1   205.00  1.8950 ! bromobenzene
CG2R61 IGR1    175.00  2.0950 ! iodobenzene
CG2R61 FGR1    350.00  1.3540 ! fluorobenzene
CG2R61 CG2O2   250.00  1.4900 ! methyl benzoate
CG2R61 CG2O1   250.00  1.4950 ! benzamide
CG2R61 CG331   230.00  1.4900 ! toluene
CG2R61 CG321   230.00  1.5000 ! ethylbenzene
CG2R61 CG311   230.00  1.5100 ! isopropylbenzene
CG2R61 OG311   334.30  1.3700 ! phenol
CG2R61 OG301   334.30  1.3700 ! anisole
CG2R61 OG302   320.00  1.3900 ! phenyl acetate
CG2R61 NG2S1   340.00  1.4000 ! acetanilide
CG2R61 NG2S3   360.00  1.3900 ! aniline
CG2R61 NG2R60  305.00  1.3400 ! pyridine
CG2R61 NG2R51  280.00  1.4250 ! N-phenylpyrrole
CG2R61 CG2R51  260.00  1.4600 ! 2-phenylpyrrole
CG2R51 CG2R51  370.00  1.3800 ! pyrrole C=C
CG2R51 CG2R53  340.00  1.4000 ! indole / fused 5-ring
CG2R53 CG2R53  360.00  1.3900 ! xanthine C4=C5
CG2RC0 CG2RC0  360.00  1.3900 ! purine/xanthine C4=C5
CG2R51 NG2R51  345.00  1.3700 ! pyrrole C-N
CG2R53 NG2R51  345.00  1.3750 ! fused pyrrole C-N
CG2RC0 NG2R51  345.00  1.3750 ! purine C-N
CG2R51 NG2R50  390.00  1.3200 ! imidazole C=N
CG2R52 NG2R50  400.00  1.3200 ! imidazole C2=N3
CG2R52 NG2R51  365.00  1.3600 ! imidazole C2-N1
CG2R53 NG2R50  380.00  1.3600 ! purine C-N
CG2RC0 NG2R50  380.00  1.3600 ! purine C-N
CG2R51 HGR51   360.00  1.0800 ! pyrrole CH
CG2R52 HGR52   360.00  1.0800 ! imidazole C2-H
CG2R51 CG2O2   250.00  1.4750 ! pyrrole-2-carboxylate
CG2R51 CG321   230.00  1.4950 ! 2-ethylpyrrole
CG2R51 CG331   230.00  1.4950 ! 2-methylpyrrole
NG2R51 HGP1    460.00  1.0000 ! pyrrole NH
NG2R51 CG331   261.00  1.4550 ! N-methylpyrrole
NG2R51 CG321   261.00  1.4600 ! N-alkylpyrrole
NG2R61 CG2O1   370.00  1.3800 ! uracil/caffeine N-C(=O)
NG2R61 CG2R53  340.00  1.3800 ! caffeine N-C
NG2R61 CG2RC0  340.00  1.3800 ! caffeine N-C
NG2R61 CG331   261.00  1.4650 ! N-methylxanthine
CG2O1  CG2R53  255.00  1.4400 ! caffeine C5-C6(=O)
CG2O1  CG2RC0  255.00  1.4400 ! caffeine C5-C6(=O)
CG2O1  OG2D1   620.00  1.2300 ! amide C=O
CG2O1  NG2S1   370.00  1.3450 ! amide C-N
CG2O1  NG2S2   370.00  1.3450 ! primary amide C-N
CG2O1  NG2S0   370.00  1.3550 ! tertiary amide C-N
CG2O1  CG331   250.00  1.5000 ! NMA C-CH3
CG2O1  CG321   250.00  1.5100 ! amide C-CH2
CG2O2  OG2D1   750.00  1.2200 ! ester/acid C=O
CG2O2  OG302   250.00  1.3340 ! ester C-O
CG2O2  OG311   230.00  1.3600 ! carboxylic acid C-OH
CG2O2  CG331   200.00  1.5220 ! methyl acetate C-CH3
CG2O2  CG321   200.00  1.5220 ! ethyl propanoate
CG2O2  CG311   200.00  1.5220 ! ibuprofen C-CH
CG2O3  OG2D2   525.00  1.2600 ! carboxylate C-O
CG2O3  CG331   200.00  1.5220 ! acetate
CG2O3  CG311   200.00  1.5220 ! ibuprofen anion
OG302  CG331   340.00  1.4300 ! methyl ester O-CH3
OG302  CG321   340.00  1.4340 ! ethyl ester O-CH2
OG301  CG331   360.00  1.4150 ! ether O-CH3
OG301  CG321   360.00  1.4150 ! ether O-CH2
OG311  HGP1    545.00  0.9600 ! hydroxyl O-H
OG311  CG321   428.00  1.4200 ! alcohol C-O
NG2S1  HGP1    440.00  0.9970 ! amide N-H
NG2S1  CG331   320.00  1.4500 ! NMA N-CH3
NG2S1  CG321   320.00  1.4550 ! amide N-CH2
NG301  CG321   263.00  1.4740 ! tertiary amine N-CH2
NG301  CG331   263.00  1.4740 ! tertiary amine N-CH3
CG331  CG321   222.50  1.5280 ! alkane CH3-CH2
CG321  CG321   222.50  1.5300 ! alkane CH2-CH2
CG321  CG311   222.50  1.5380 ! alkane CH2-CH
CG331  CG311   222.50  1.5380 ! isobutane CH3-CH
CG331  HGA3    322.00  1.1110 ! methyl CH
CG321  HGA2    309.00  1.1110 ! methylene CH
CG311  HGA1    309.00  1.1110 ! methine CH
CG1N1  NG1T1  1000.00  1.1580 ! nitrile C#N
CG1N1  CG331   350.00  1.4600 ! acetonitrile

ANGLES
CG2R61 CG2R61 CG2R61   40.00  120.00  35.00  2.4162 ! benzene
CG2R61 CG2R61 HGR61    30.00  120.00  22.00  2.1525 ! benzene
CG2R61 CG2R61 HGR62    30.00  120.00  22.00  2.1525 ! sub benzene
CG2R61 CG2R61 CLGR1    45.00  120.00  35.00  2.6900 ! chlorobenzene
CG2R61 CG2R61 BRGR1    42.00  120.00  35.00  2.8200 ! bromobenzene
CG2R61 CG2R61 FGR1     45.00  120.00  35.00  2.3700 ! fluorobenzene
CG2R61 CG2R61 CG2O2    45.80  120.00   0.00  0.0000 ! methyl benzoate
CG2R61 CG2R61 OG302    45.00  120.00   0.00  0.0000 ! aspirin phenyl-O
CG2R61 CG2R61 OG311    45.20  120.00   0.00  0.0000 ! phenol
CG2R61 CG2R61 CG331    45.80  120.00   0.00  0.0000 ! toluene
CG2R61 CG2R61 CG321    45.80  120.00   0.00  0.0000 ! ethylbenzene
CG2R61 CG2R61 CG311    45.80  120.00   0.00  0.0000 ! ibuprofen
CG2R61 CG2R61 NG2S1    45.80  120.00   0.00  0.0000 ! lidocaine/acetanilide
CG2R61 CG2R61 NG2R51   45.00  120.00   0.00  0.0000 ! N-phenylpyrrole
CG2R61 CG2R61 CG2R51   45.80  120.00   0.00  0.0000 ! 2-phenylpyrrole
CG2R61 CG2R51 NG2R51   45.00  122.00   0.00  0.0000 ! 2-phenylpyrrole
CG2R61 CG2R51 CG2R51   45.00  128.00   0.00  0.0000 ! 2-phenylpyrrole
CG2R51 CG2O2  OG2D1    70.00  123.00  50.00  2.3800 ! pyrrole-2-carboxylate
CG2R51 CG2O2  OG311    55.00  112.00  30.00  2.4000 ! pyrrole-2-carboxylic acid
CG2R51 CG331  HGA3     49.30  109.50   0.00  0.0000 ! 2-methylpyrrole
NG2R51 CG2R51 CG331    45.00  122.00   0.00  0.0000 ! 2-methylpyrrole
OG302  CG321  CG321    75.70  110.10   0.00  0.0000 ! 2-hydroxyethyl ester
CG321  CG321  CG321    58.35  113.60  11.16  2.5610 ! alkane
CG321  CG321  HGA2     26.50  110.10  22.53  2.1790 ! alkane
CG321  CG321  OG311    75.70  110.10   0.00  0.0000 ! ethanol/diol
CG331  CG321  OG311    75.70  110.10   0.00  0.0000 ! ethanol
OG311  CG321  HGA2     45.90  108.89   0.00  0.0000 ! ethanol
CG321  OG311  HGP1     57.50  106.00   0.00  0.0000 ! ethanol C-O-H
CG2R61 CG2O2  OG2D1    70.00  122.00  50.00  2.3800 ! methyl benzoate
CG2R61 CG2O2  OG302    55.00  113.00  30.00  2.4000 ! methyl benzoate
CG2R61 CG2O2  OG311    55.00  112.00  30.00  2.4000 ! benzoic acid
CG2R61 OG302  CG2O2    55.00  118.00   0.00  0.0000 ! phenyl acetate / aspirin
CG2R51 CG2R51 CG2R51  130.00  107.40   0.00  0.0000 ! pyrrole
CG2R51 CG2R51 NG2R51  130.00  107.70   0.00  0.0000 ! pyrrole
CG2R51 NG2R51 CG2R51  130.00  109.80   0.00  0.0000 ! pyrrole
CG2R51 NG2R51 HGP1     35.00  125.10   0.00  0.0000 ! pyrrole NH
CG2R51 NG2R51 CG2R61   45.00  125.10   0.00  0.0000 ! N-phenylpyrrole
CG2R51 NG2R51 CG331    45.00  125.10   0.00  0.0000 ! N-methylpyrrole
CG2R51 CG2R51 HGR51    35.00  126.00   0.00  0.0000 ! pyrrole CH
NG2R51 CG2R51 HGR51    35.00  121.00   0.00  0.0000 ! pyrrole C2-H
CG2R51 CG2R51 CG2O2    45.00  128.00   0.00  0.0000 ! pyrrole ester
NG2R51 CG2R51 CG2O2    45.00  122.00   0.00  0.0000 ! pyrrole-2-ester
CG2R51 CG2R51 CG321    45.00  126.00   0.00  0.0000 ! alkylpyrrole
CG2R51 CG2R51 CG331    45.00  126.00   0.00  0.0000 ! methylpyrrole
NG2R51 CG2R51 CG321    45.00  122.00   0.00  0.0000 ! alkylpyrrole
NG2R50 CG2R52 NG2R51  130.00  111.50   0.00  0.0000 ! imidazole
CG2R52 NG2R50 CG2R53  130.00  104.50   0.00  0.0000 ! purine/caffeine
CG2R52 NG2R50 CG2RC0  130.00  104.50   0.00  0.0000 ! purine/caffeine
CG2R52 NG2R51 CG2R53  130.00  106.50   0.00  0.0000 ! purine/caffeine
CG2R52 NG2R51 CG2RC0  130.00  106.50   0.00  0.0000 ! purine/caffeine
CG2R52 NG2R51 CG331    45.00  125.10   0.00  0.0000 ! caffeine N7-Me
CG2RC0 NG2R51 CG331    45.00  125.10   0.00  0.0000 ! caffeine N7-Me
NG2R51 CG2R52 HGR52    35.00  124.00   0.00  0.0000 ! imidazole CH
NG2R50 CG2R52 HGR52    35.00  124.50   0.00  0.0000 ! imidazole CH
NG2R51 CG2R53 CG2R53  130.00  106.00   0.00  0.0000 ! caffeine
NG2R51 CG2RC0 CG2RC0  130.00  106.00   0.00  0.0000 ! caffeine
NG2R50 CG2R53 CG2R53  130.00  110.00   0.00  0.0000 ! caffeine
NG2R50 CG2RC0 CG2RC0  130.00  110.00   0.00  0.0000 ! caffeine
NG2R61 CG2RC0 CG2RC0   70.00  122.00   0.00  0.0000 ! caffeine
NG2R61 CG2RC0 NG2R50   70.00  128.00   0.00  0.0000 ! caffeine
CG2O1  CG2RC0 CG2RC0   70.00  118.00   0.00  0.0000 ! caffeine
CG2O1  CG2RC0 NG2R51   70.00  132.00   0.00  0.0000 ! caffeine
NG2R61 CG2O1  OG2D1    75.00  122.00   0.00  0.0000 ! caffeine
NG2R61 CG2O1  NG2R61   70.00  116.00   0.00  0.0000 ! caffeine
NG2R61 CG2O1  CG2R53   70.00  115.00   0.00  0.0000 ! caffeine
NG2R61 CG2O1  CG2RC0   70.00  115.00   0.00  0.0000 ! caffeine
CG2O1  NG2R61 CG2O1    70.00  124.00   0.00  0.0000 ! caffeine
CG2O1  NG2R61 CG2R53   70.00  120.00   0.00  0.0000 ! caffeine
CG2O1  NG2R61 CG2RC0   70.00  120.00   0.00  0.0000 ! caffeine
CG2O1  NG2R61 CG331    45.00  118.00   0.00  0.0000 ! caffeine N-Me
CG2R53 NG2R61 CG331    45.00  118.00   0.00  0.0000 ! caffeine N-Me
CG2RC0 NG2R61 CG331    45.00  118.00   0.00  0.0000 ! caffeine N-Me
CG2R53 CG2O1  OG2D1    75.00  123.00   0.00  0.0000 ! caffeine C=O
CG2RC0 CG2O1  OG2D1    75.00  123.00   0.00  0.0000 ! caffeine C=O
CG311  CG321  HGA2     34.60  110.10  22.53  2.1790 ! alkane isobutyl
OG2D1  CG2O2  OG302    90.00  125.90  50.00  2.2400 ! ester O=C-O
OG2D1  CG2O2  OG311    90.00  123.00  50.00  2.2400 ! acid O=C-OH
OG2D1  CG2O2  CG331    70.00  125.00  20.00  2.4420 ! methyl acetate
OG2D1  CG2O2  CG311    70.00  125.00  20.00  2.4420 ! ibuprofen acid
OG302  CG2O2  CG331    55.00  109.00  20.00  2.3260 ! methyl acetate
OG311  CG2O2  CG311    55.00  111.00  20.00  2.3260 ! ibuprofen acid
CG2O2  OG302  CG331    40.00  109.60  30.00  2.2650 ! methyl ester
CG2O2  OG302  CG321    40.00  114.50  30.00  2.2650 ! ethyl ester
CG2O2  OG311  HGP1     55.00  115.00   0.00  0.0000 ! carboxylic acid
OG2D1  CG2O1  NG2S1    80.00  122.50  50.00  2.3700 ! amide
OG2D1  CG2O1  CG321    70.00  121.00   0.00  0.0000 ! amide
NG2S1  CG2O1  CG321    70.00  116.50   0.00  0.0000 ! amide
CG2O1  NG2S1  HGP1     34.00  123.00   0.00  0.0000 ! amide NH
CG2O1  NG2S1  CG2R61   50.00  125.00   0.00  0.0000 ! acetanilide
CG2R61 NG2S1  HGP1     35.00  115.00   0.00  0.0000 ! acetanilide
OG302  CG321  CG331    75.70  110.10   0.00  0.0000 ! ethyl ester
OG302  CG321  HGA2     60.00  109.50   0.00  0.0000 ! ethyl ester
OG302  CG331  HGA3     60.00  109.50   0.00  0.0000 ! methyl ester
CG331  CG321  HGA2     34.60  110.10  22.53  2.1790 ! alkane
CG321  CG331  HGA3     34.60  110.10  22.53  2.1790 ! alkane
CG311  CG331  HGA3     34.60  110.10  22.53  2.1790 ! isobutane
CG331  CG311  CG331    53.35  111.00   8.00  2.5610 ! isobutane
CG321  CG311  CG331    53.35  111.00   8.00  2.5610 ! alkane
CG331  CG311  HGA1     34.50  110.10  22.53  2.1790 ! isobutane
CG321  CG311  HGA1     34.50  110.10  22.53  2.1790 ! alkane
CG2R61 CG311  CG331    51.80  107.50   0.00  0.0000 ! ibuprofen
CG2R61 CG311  CG2O2    51.80  110.00   0.00  0.0000 ! ibuprofen
CG2R61 CG311  HGA1     49.30  107.50   0.00  0.0000 ! ibuprofen
CG2R61 CG321  CG311    51.80  112.00   0.00  0.0000 ! ibuprofen
CG2R61 CG321  HGA2     49.30  107.50   0.00  0.0000 ! ethylbenzene
CG2R61 CG331  HGA3     49.30  107.50   0.00  0.0000 ! toluene
CG2O2  CG311  CG331    52.00  109.50   0.00  0.0000 ! ibuprofen
CG2O2  CG311  HGA1     33.00  109.50   0.00  0.0000 ! ibuprofen
CG2O2  CG331  HGA3     33.00  109.50   0.00  0.0000 ! methyl acetate
NG2R51 CG331  HGA3     48.00  109.50   0.00  0.0000 ! N-Me pyrrole
NG2R61 CG331  HGA3     48.00  109.50   0.00  0.0000 ! N-Me caffeine
NG301  CG321  CG2O1    67.00  112.00   0.00  0.0000 ! lidocaine
NG301  CG321  CG331    67.70  113.00   0.00  0.0000 ! triethylamine
NG301  CG321  HGA2     51.50  109.50   0.00  0.0000 ! amine CH2
CG321  NG301  CG321    50.00  113.00   0.00  0.0000 ! triethylamine
CG2O1  CG321  HGA2     33.00  109.50   0.00  0.0000 ! amide alpha CH2
HGA3   CG331  HGA3     35.50  108.40   5.40  1.8020 ! methyl
HGA2   CG321  HGA2     35.50  109.00   5.40  1.8020 ! methylene

DIHEDRALS
! Benzene & 6-ring aromatics
CG2R61 CG2R61 CG2R61 CG2R61  3.1000  2  180.00 ! benzene
CG2R61 CG2R61 CG2R61 HGR61   4.2000  2  180.00 ! benzene
CG2R61 CG2R61 CG2R61 HGR62   4.2000  2  180.00 ! sub benzene
CG2R61 CG2R61 CG2R61 CLGR1   3.1000  2  180.00 ! chlorobenzene
CG2R61 CG2R61 CG2R61 BRGR1   3.1000  2  180.00 ! bromobenzene
CG2R61 CG2R61 CG2R61 FGR1    3.1000  2  180.00 ! fluorobenzene
HGR61  CG2R61 CG2R61 HGR61   2.4000  2  180.00 ! benzene
HGR61  CG2R61 CG2R61 HGR62   2.4000  2  180.00 ! sub benzene
HGR62  CG2R61 CG2R61 CLGR1   2.4000  2  180.00 ! chlorobenzene
HGR62  CG2R61 CG2R61 BRGR1   2.4000  2  180.00 ! bromobenzene
HGR62  CG2R61 CG2R61 FGR1    2.4000  2  180.00 ! fluorobenzene
CG2R61 CG2R61 CG2R61 CG2O2   3.1000  2  180.00 ! methyl benzoate
CG2R61 CG2R61 CG2R61 OG302   3.1000  2  180.00 ! phenyl acetate
CG2R61 CG2R61 CG2R61 CG331   3.1000  2  180.00 ! toluene
CG2R61 CG2R61 CG2R61 CG321   3.1000  2  180.00 ! ethylbenzene
CG2R61 CG2R61 CG2R61 CG311   3.1000  2  180.00 ! ibuprofen
CG2R61 CG2R61 CG2R61 NG2S1   3.1000  2  180.00 ! acetanilide
CG2R61 CG2R61 CG2R61 NG2R51  3.1000  2  180.00 ! N-phenylpyrrole
HGR61  CG2R61 CG2R61 CG2O2   2.4000  2  180.00 ! methyl benzoate
HGR61  CG2R61 CG2R61 OG302   2.4000  2  180.00 ! aspirin
HGR61  CG2R61 CG2R61 CG331   2.4000  2  180.00 ! toluene
HGR61  CG2R61 CG2R61 CG321   2.4000  2  180.00 ! ethylbenzene
HGR61  CG2R61 CG2R61 CG311   2.4000  2  180.00 ! ibuprofen
HGR61  CG2R61 CG2R61 NG2R51  2.4000  2  180.00 ! N-phenylpyrrole
! Aromatic-ester multi-term Fourier group (demonstrates multi-term copying!)
CG2R61 CG2O2  OG302  CG321   1.4200  1    0.00 ! ethyl benzoate n=1
CG2R61 CG2O2  OG302  CG321   2.9500  2  180.00 ! ethyl benzoate n=2
CG2R61 CG2O2  OG302  CG321   0.1100  6    0.00 ! ethyl benzoate n=6
CG2R61 CG2O2  OG302  CG331   1.4200  1    0.00 ! methyl benzoate n=1
CG2R61 CG2O2  OG302  CG331   2.9500  2  180.00 ! methyl benzoate n=2
CG2R61 CG2R61 CG2O2  OG2D1   1.9000  2  180.00 ! methyl benzoate
CG2R61 CG2R61 CG2O2  OG302   1.9000  2  180.00 ! methyl benzoate
CG2R61 CG2R61 CG2O2  OG311   1.9000  2  180.00 ! benzoic acid
CG2R61 CG2R61 OG302  CG2O2   0.8500  2  180.00 ! phenyl acetate
CG2R61 OG302  CG2O2  OG2D1   2.0500  1  180.00 ! phenyl acetate n=1
CG2R61 OG302  CG2O2  OG2D1   2.6000  2  180.00 ! phenyl acetate n=2
CG2R61 OG302  CG2O2  CG331   1.4200  1    0.00 ! phenyl acetate n=1
CG2R61 OG302  CG2O2  CG331   2.9500  2  180.00 ! phenyl acetate n=2
OG2D1  CG2O2  OG302  CG321   0.9650  1  180.00 ! ethyl ester n=1
OG2D1  CG2O2  OG302  CG321   3.8500  2  180.00 ! ethyl ester n=2
OG2D1  CG2O2  OG302  CG331   0.9650  1  180.00 ! methyl ester n=1
OG2D1  CG2O2  OG302  CG331   3.8500  2  180.00 ! methyl ester n=2
OG2D1  CG2O2  OG311  HGP1    2.3000  1  180.00 ! carboxylic acid n=1
OG2D1  CG2O2  OG311  HGP1    2.0500  2  180.00 ! carboxylic acid n=2
CG2R61 CG2O2  OG311  HGP1    2.0500  2  180.00 ! benzoic acid
CG311  CG2O2  OG311  HGP1    2.0500  2  180.00 ! aliphatic acid
CG2O2  OG302  CG321  CG331   0.3800  1    0.00 ! ethyl ester n=1
CG2O2  OG302  CG321  CG331   0.5200  2  180.00 ! ethyl ester n=2
CG2O2  OG302  CG321  CG331   0.2600  3    0.00 ! ethyl ester n=3
CG2O2  OG302  CG321  HGA2    0.1950  3    0.00 ! ethyl ester
CG2O2  OG302  CG331  HGA3    0.1950  3    0.00 ! methyl ester
OG2D1  CG2O2  CG331  HGA3    0.0800  3  180.00 ! methyl acetate / aspirin Me
OG302  CG2O2  CG331  HGA3    0.0800  3    0.00 ! methyl acetate / aspirin Me
CG2O2  CG2R61 CG2R61 OG301   1.3300  2  180.00 ! methyl salicylate (ortho ester/ether)
! Pyrrole & 5-ring aromatics
CG2R51 CG2R51 CG2R51 CG2R51  8.5000  2  180.00 ! pyrrole ring C-C-C-C
CG2R51 CG2R51 CG2R51 NG2R51  8.5000  2  180.00 ! pyrrole
CG2R51 CG2R51 NG2R51 CG2R51  8.5000  2  180.00 ! pyrrole
CG2R51 CG2R51 CG2R51 HGR51   4.0000  2  180.00 ! pyrrole
NG2R51 CG2R51 CG2R51 HGR51   4.0000  2  180.00 ! pyrrole
HGR51  CG2R51 CG2R51 HGR51   2.4000  2  180.00 ! pyrrole
CG2R51 NG2R51 CG2R51 HGR51   3.0000  2  180.00 ! pyrrole
CG2R51 CG2R51 NG2R51 HGP1    3.0000  2  180.00 ! pyrrole NH
HGR51  CG2R51 NG2R51 HGP1    2.0000  2  180.00 ! pyrrole NH
CG2R61 CG2R61 NG2R51 CG2R51  1.1500  2  180.00 ! N-phenylpyrrole twist n=2
CG2R61 CG2R61 NG2R51 CG2R51  0.1800  4    0.00 ! N-phenylpyrrole twist n=4
CG2R51 CG2R51 NG2R51 CG2R61  3.0000  2  180.00 ! N-phenylpyrrole ring
CG2R61 CG2R61 CG2R61 CG2R51  3.1000  2  180.00 ! 2-phenylpyrrole
CG2R51 CG2R61 CG2R61 HGR61   4.2000  2  180.00 ! 2-phenylpyrrole
CG2R61 CG2R61 CG2R51 NG2R51  1.2500  2  180.00 ! 2-phenylpyrrole twist
CG2R61 CG2R61 CG2R51 CG2R51  1.2500  2  180.00 ! 2-phenylpyrrole twist
CG2R61 CG2R51 CG2R51 CG2R51  3.0000  2  180.00 ! 2-phenylpyrrole ring
CG2R61 CG2R51 CG2R51 HGR51   2.4000  2  180.00 ! 2-phenylpyrrole ring
CG2R61 CG2R51 NG2R51 CG2R51  3.0000  2  180.00 ! 2-phenylpyrrole ring
CG2O1  CG2R51 NG2R51 CG2R61  3.0000  2  180.00 ! N-phenylpyrrole-2-amide (analogy source for CG2R61-CG2R51-NG2R51-CG2R61!)
CG2R51 CG2R51 CG2R51 CG331   3.0000  2  180.00 ! 2-methylpyrrole
CG2R51 NG2R51 CG2R51 CG331   3.0000  2  180.00 ! 2-methylpyrrole
CG321  CG2R51 NG2R51 CG2R62  0.0200  2    0.00 ! 2-alkyl-N-arylpyrrole
NG2R51 CG2R51 CG331  HGA3    0.0500  3    0.00 ! 2-methylpyrrole Me
CG2R51 CG2R51 CG331  HGA3    0.0500  3    0.00 ! 2-methylpyrrole Me
CG2R51 CG2R51 CG2O2  OG2D1   2.2500  2  180.00 ! pyrrole carbonyl
NG2R51 CG2R51 CG2O2  OG2D1   2.2500  2  180.00 ! pyrrole-2-carbonyl
NG2R51 CG2R51 CG2O2  OG302   2.2500  2  180.00 ! pyrrole-2-ester
OG311  CG2O2  CG2R51 CG2R51  1.3300  2  180.00 ! pyrrole-2-carboxylic acid
CG2O5  CG2R51 CG2R51 NG2R51  4.3100  2  180.00 ! pyrrole-2-ketone
CG2O4  CG2R51 CG2R51 HGR51   1.2200  2  180.00 ! pyrrole-2-carbaldehyde
CG2R51 CG2R51 CG2R51 CG2O2   3.0000  2  180.00 ! 3-substituted pyrrole ester
CG331  CG2R51 CG2R51 CG2O2   3.0000  2  180.00 ! 2-methyl-3-ester pyrrole
! Alcohols, Diols & Hydroxyethyl Esters (Ethanol / Ethylene Glycol)
CG321  CG321  OG311  HGP1    0.1800  1    0.00 ! ethanol/diol C-C-O-H n=1
CG321  CG321  OG311  HGP1    0.0900  2    0.00 ! ethanol/diol C-C-O-H n=2
CG321  CG321  OG311  HGP1    0.1600  3    0.00 ! ethanol/diol C-C-O-H n=3
HGA2   CG321  OG311  HGP1    0.1400  3    0.00 ! ethanol H-C-O-H
OG301  CG321  CG321  OG311   0.2000  3    0.00 ! 2-methoxyethanol O-C-C-O
OG311  CG321  CG321  OG311   0.2500  2    0.00 ! ethylene glycol O-C-C-O n=2
OG311  CG321  CG321  OG311   0.2000  3    0.00 ! ethylene glycol O-C-C-O n=3
OG311  CG321  CG321  HGA2    0.1950  3    0.00 ! ethanol/diol
OG302  CG321  CG321  HGA2    0.1950  3    0.00 ! hydroxyethyl ester
HGA2   CG321  CG321  HGA2    0.1950  3    0.00 ! alkane CH2-CH2
CG2O2  OG302  CG321  CG321   0.3800  1    0.00 ! alkyl ester n=1
CG2O2  OG302  CG321  CG321   0.5200  2  180.00 ! alkyl ester n=2
CG2O2  OG302  CG321  CG321   0.2600  3    0.00 ! alkyl ester n=3
! Xanthine / Caffeine / Purine (CG2RC0 bridgehead)
NG2R61 CG2O1  NG2R61 CG2O1   3.5000  2  180.00 ! caffeine
OG2D1  CG2O1  NG2R61 CG2O1   2.5000  2  180.00 ! caffeine
NG2R61 CG2O1  NG2R61 CG331   2.5000  2  180.00 ! caffeine
NG2R61 CG2O1  NG2R61 CG2RC0  3.5000  2  180.00 ! caffeine
OG2D1  CG2O1  NG2R61 CG2RC0  2.5000  2  180.00 ! caffeine
CG2O1  NG2R61 CG2RC0 CG2RC0  3.5000  2  180.00 ! caffeine
CG2O1  NG2R61 CG2RC0 NG2R50  3.5000  2  180.00 ! caffeine
CG2RC0 CG2RC0 NG2R61 CG331   2.5000  2  180.00 ! caffeine
NG2R50 CG2RC0 NG2R61 CG331   2.5000  2  180.00 ! caffeine
NG2R61 CG2RC0 CG2RC0 CG2O1   6.0000  2  180.00 ! caffeine
NG2R61 CG2RC0 CG2RC0 NG2R51  6.0000  2  180.00 ! caffeine
CG2O1  CG2RC0 CG2RC0 NG2R50  6.0000  2  180.00 ! caffeine
NG2R51 CG2RC0 CG2RC0 NG2R50  8.5000  2  180.00 ! caffeine
NG2R61 CG2O1  CG2RC0 CG2RC0  3.5000  2  180.00 ! caffeine
CG2RC0 CG2RC0 CG2O1  OG2D1   2.5000  2  180.00 ! caffeine
NG2R61 CG2O1  CG2RC0 NG2R51  3.5000  2  180.00 ! caffeine
OG2D1  CG2O1  CG2RC0 NG2R51  2.5000  2  180.00 ! caffeine
CG2O1  NG2R61 CG2O1  CG2RC0  3.5000  2  180.00 ! caffeine
CG2RC0 CG2O1  NG2R61 CG331   2.5000  2  180.00 ! caffeine
OG2D1  CG2O1  NG2R61 CG331   2.5000  2  180.00 ! caffeine
CG2RC0 CG2RC0 NG2R51 CG2R52  8.5000  2  180.00 ! caffeine
CG2RC0 CG2RC0 NG2R51 CG331   3.0000  2  180.00 ! caffeine
CG2O1  CG2RC0 NG2R51 CG2R52  4.0000  2  180.00 ! caffeine
CG2O1  CG2RC0 NG2R51 CG331   2.5000  2  180.00 ! caffeine
CG2RC0 NG2R51 CG2R52 NG2R50  8.5000  2  180.00 ! caffeine
CG2RC0 NG2R51 CG2R52 HGR52   3.0000  2  180.00 ! caffeine
NG2R50 CG2R52 NG2R51 CG331   3.0000  2  180.00 ! caffeine
CG331  NG2R51 CG2R52 HGR52   2.0000  2  180.00 ! caffeine
CG2RC0 NG2R50 CG2R52 NG2R51  8.5000  2  180.00 ! caffeine
CG2RC0 NG2R50 CG2R52 HGR52   3.0000  2  180.00 ! caffeine
NG2R61 CG2RC0 NG2R50 CG2R52  4.0000  2  180.00 ! caffeine
CG2RC0 CG2RC0 NG2R50 CG2R52  8.5000  2  180.00 ! caffeine
CG2O1  NG2R61 CG331  HGA3    0.1500  3    0.00 ! caffeine Me
CG2RC0 NG2R61 CG331  HGA3    0.1500  3    0.00 ! caffeine Me
CG2R52 NG2R51 CG331  HGA3    0.1200  3    0.00 ! caffeine 5-ring Me
CG2RC0 NG2R51 CG331  HGA3    0.1200  3    0.00 ! caffeine 5-ring Me
! Aliphatics & Amides
CG2R61 CG331  HGA3   HGA3    0.0000  3    0.00 ! dummy
CG2R61 CG2R61 CG331  HGA3    0.0100  6  180.00 ! toluene methyl rotation
CG2R61 CG2R61 CG321  CG311   0.2300  2  180.00 ! ibuprofen
CG2R61 CG2R61 CG321  HGA2    0.0100  6  180.00 ! ethylbenzene
CG2R61 CG321  CG311  CG331   0.1950  3    0.00 ! isobutylbenzene
CG2R61 CG321  CG311  HGA1    0.1950  3    0.00 ! isobutylbenzene
HGA2   CG321  CG311  HGA1    0.1950  3    0.00 ! alkane
CG2R61 CG2R61 CG311  CG2O2   0.5200  2  180.00 ! ibuprofen
CG2R61 CG2R61 CG311  CG331   0.2300  2  180.00 ! ibuprofen
CG2R61 CG2R61 CG311  HGA1    0.0100  6  180.00 ! isopropylbenzene
CG2R61 CG311  CG331  HGA3    0.1600  3    0.00 ! isopropylbenzene
CG2O2  CG311  CG331  HGA3    0.1600  3    0.00 ! propanoic acid
CG2R61 CG311  CG2O2  OG2D1   0.3500  2  180.00 ! ibuprofen
CG2R61 CG311  CG2O2  OG311   0.3500  2  180.00 ! ibuprofen
CG331  CG311  CG2O2  OG2D1   0.3500  2  180.00 ! propanoic acid
CG331  CG311  CG2O2  OG311   0.3500  2  180.00 ! propanoic acid
OG2D1  CG2O2  CG311  HGA1    0.0800  3  180.00 ! propanoic acid
OG311  CG2O2  CG311  HGA1    0.0800  3    0.00 ! propanoic acid
OG302  CG321  CG331  HGA3    0.1600  3    0.00 ! ethyl ester
HGA2   CG321  CG331  HGA3    0.1600  3    0.00 ! alkane
CG331  CG311  CG321  HGA2    0.1950  3    0.00 ! alkane
CG321  CG311  CG331  HGA3    0.1600  3    0.00 ! alkane
CG331  CG311  CG331  HGA3    0.1600  3    0.00 ! isobutane
HGA1   CG311  CG331  HGA3    0.1600  3    0.00 ! isobutane
OG2D1  CG2O1  NG2S1  HGP1    2.5000  2  180.00 ! amide
OG2D1  CG2O1  NG2S1  CG2R61  2.5000  2  180.00 ! acetanilide
CG321  CG2O1  NG2S1  CG2R61  1.6000  1    0.00 ! acetanilide n=1
CG321  CG2O1  NG2S1  CG2R61  2.5000  2  180.00 ! acetanilide n=2
NG2S1  CG2O1  CG321  NG301   0.8000  1    0.00 ! lidocaine n=1
NG2S1  CG2O1  CG321  NG301   0.4500  2  180.00 ! lidocaine n=2
CG2O1  CG321  NG301  CG321   0.4200  3    0.00 ! lidocaine
CG321  NG301  CG321  CG331   0.3800  3    0.00 ! triethylamine
NG301  CG321  CG331  HGA3    0.1800  3    0.00 ! triethylamine

IMPROPER
CG2O2  CG2R61 OG2D1  OG302   90.0000  0  0.0000 ! aromatic ester planar
CG2O2  CG2R51 OG2D1  OG302   90.0000  0  0.0000 ! pyrrole ester planar
CG2O2  CG2R61 OG2D1  OG311   90.0000  0  0.0000 ! benzoic acid planar
CG2O2  CG331  OG2D1  OG302   96.0000  0  0.0000 ! methyl acetate planar
CG2O2  CG311  OG2D1  OG311   96.0000  0  0.0000 ! carboxylic acid planar
CG2O1  CG321  OG2D1  NG2S1  120.0000  0  0.0000 ! amide carbonyl planar
CG2O1  NG2R61 OG2D1  NG2R61 120.0000  0  0.0000 ! caffeine carbonyl planar
CG2O1  NG2R61 OG2D1  CG2R53 120.0000  0  0.0000 ! caffeine C6=O planar
CG2O1  NG2R61 OG2D1  CG2RC0 120.0000  0  0.0000 ! caffeine C6=O planar
NG2S1  CG2O1  CG2R61 HGP1    20.0000  0  0.0000 ! amide N planar
CG2O3  CG311  OG2D2  OG2D2   96.0000  0  0.0000 ! carboxylate planar

NONBONDED
HGA1    0.0  -0.0450  1.3400
HGA2    0.0  -0.0350  1.3400
HGA3    0.0  -0.0240  1.3400
HGA4    0.0  -0.0310  1.2500
HGA5    0.0  -0.0260  1.2600
HGP1    0.0  -0.0460  0.2245
HGP2    0.0  -0.0460  0.2245
HGR51   0.0  -0.0460  0.9000
HGR52   0.0  -0.0460  0.9000
HGR61   0.0  -0.0300  1.3582
HGR62   0.0  -0.0300  1.3582
CG1N1   0.0  -0.0600  1.8500
CG1T1   0.0  -0.0600  1.8500
CG2D1   0.0  -0.0680  2.0900
CG2D2   0.0  -0.0640  2.0800
CG2O1   0.0  -0.1100  2.0000
CG2O2   0.0  -0.0980  1.7000
CG2O3   0.0  -0.0700  2.0000
CG2O4   0.0  -0.0900  1.8000
CG2O5   0.0  -0.1100  2.0000
CG2R51  0.0  -0.0500  1.8000
CG2R52  0.0  -0.0500  1.8000
CG2R53  0.0  -0.0730  1.9900
CG2RC0  0.0  -0.0730  1.9900
CG2R61  0.0  -0.0700  1.9924
CG2R62  0.0  -0.0700  1.9924
CG2R66  0.0  -0.0700  1.9924
CG301   0.0  -0.0320  2.0000
CG311   0.0  -0.0320  2.0000
CG321   0.0  -0.0560  2.0100
CG324   0.0  -0.0560  2.0100
CG331   0.0  -0.0780  2.0500
CG3C31  0.0  -0.0560  2.0100
NG1T1   0.0  -0.2000  1.8500
NG2R50  0.0  -0.2000  1.8500
NG2R51  0.0  -0.2000  1.8500
NG2R60  0.0  -0.2000  1.8500
NG2R61  0.0  -0.2000  1.8500
NG2S0   0.0  -0.2000  1.8500
NG2S1   0.0  -0.2000  1.8500
NG2S2   0.0  -0.2000  1.8500
NG2S3   0.0  -0.2000  1.8500
NG301   0.0  -0.2000  1.8500
NG311   0.0  -0.2000  1.8500
NG321   0.0  -0.2000  1.8500
NG3P3   0.0  -0.2000  1.8500
OG2D1   0.0  -0.1200  1.7000
OG2D2   0.0  -0.1200  1.7000
OG2R50  0.0  -0.1521  1.7700
OG301   0.0  -0.1000  1.6500
OG302   0.0  -0.1000  1.6500
OG311   0.0  -0.1921  1.7650
SG2R50  0.0  -0.3500  2.0000
SG301   0.0  -0.4500  2.0000
SG311   0.0  -0.4500  2.0000
SG3O1   0.0  -0.4700  2.1000
PG1     0.0  -0.5850  2.1500
FGR1    0.0  -0.0970  1.6000
FGA1    0.0  -0.1350  1.6300
CLGR1   0.0  -0.3430  1.9100
CLGA1   0.0  -0.3430  1.9100
BRGR1   0.0  -0.4200  2.0700
BRGA1   0.0  -0.4200  2.0700
IGR1    0.0  -0.5500  2.2400
IGA1    0.0  -0.5500  2.2400
LPH     0.0   0.0000  0.0000
END
"#;
