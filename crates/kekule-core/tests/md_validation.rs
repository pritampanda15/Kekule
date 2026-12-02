use kekule_core::examples::{
    ASPIRIN_MOL2, CAFFEINE_MOL2, CHLOROBENZENE_MOL2, ETHYL_CHLOROBENZOATE_MOL2, IBUPROFEN_MOL2,
};
use kekule_core::KekuleEngine;
use std::process::Command;

#[test]
fn test_gromacs_and_openmm_topology_invariants() {
    let engine = KekuleEngine::auto_load();
    let cases = [
        ("aspirin.mol2", ASPIRIN_MOL2, 0usize),
        ("caffeine.mol2", CAFFEINE_MOL2, 0usize),
        ("ibuprofen.mol2", IBUPROFEN_MOL2, 0usize),
        ("chlorobenzene.mol2", CHLOROBENZENE_MOL2, 1usize),
        ("ethyl_chlorobenzoate.mol2", ETHYL_CHLOROBENZOATE_MOL2, 1usize),
    ];

    for (name, content, expected_lph) in cases {
        let res = engine
            .parameterize(content, Some(name))
            .unwrap_or_else(|e| panic!("failed {}: {}", name, e));

        // 1. Charge neutrality / integer conservation
        let sum_q: f64 = res.molecule.atoms.iter().map(|a| a.partial_charge).sum();
        assert!(
            (sum_q - res.molecule.total_formal_charge as f64).abs() < 1e-4,
            "{}: total charge mismatch ({} vs {})",
            name,
            sum_q,
            res.molecule.total_formal_charge
        );

        // 2. Virtual site & OpenMM/GROMACS physics invariants
        assert_eq!(res.atom_typing.lone_pairs.len(), expected_lph);
        assert!(res
            .outputs
            .openmm_xml
            .contains("<UseAttributeFromResidue name=\"charge\"/>"));
        assert!(res
            .outputs
            .openmm_xml
            .contains("<LennardJonesForce lj14scale=\"1.0\">"));
        assert!(res
            .outputs
            .openmm_xml
            .contains("<AmoebaUreyBradleyForce>"));
        if !res.bonded.impropers.is_empty() {
            assert!(res.outputs.openmm_xml.contains("<CustomTorsionForce"));
        }
        if expected_lph > 0 {
            assert!(res.outputs.charmm_str.contains("LONEPAIR COLI"));
            assert!(res.outputs.charmm_rtf.contains("LONEPAIR COLI"));
            assert!(res.outputs.gromacs_itp.contains("[ virtual_sites2 ]"));
            assert!(res.outputs.openmm_xml.contains("type=\"average2\""));
            assert!(res.outputs.openmm_xml.contains("weight1="));
            assert!(res.outputs.openmm_xml.contains("weight2="));
        }

        // 2a. Verify standalone CHARMM-GUI .rtf and _charmm.prm outputs
        assert!(res.outputs.charmm_rtf.starts_with('*'));
        assert!(res.outputs.charmm_rtf.contains("36 1"));
        assert!(res.outputs.charmm_rtf.contains("AUTO ANGLES DIHE"));
        assert!(res.outputs.charmm_rtf.contains(&format!("RESI {}", res.molecule.name)));
        assert!(res.outputs.charmm_rtf.contains("PATCHING FIRS NONE LAST NONE"));
        assert!(res.outputs.charmm_rtf.trim_end().ends_with("END"));
        assert!(!res.outputs.charmm_rtf.contains("read rtf card append"));
        assert!(!res.outputs.charmm_rtf.contains("RETURN"));
        assert!(res.outputs.charmm_prm.contains("BONDS"));
        assert!(res.outputs.charmm_prm.contains("ANGLES"));
        assert!(res.outputs.charmm_prm.contains("DIHEDRALS"));
        assert!(res.outputs.charmm_prm.contains("IMPROPERS"));
        assert!(res.outputs.charmm_prm.trim_end().ends_with("END"));
        assert!(!res.outputs.charmm_prm.contains("read param card"));

        // 2a-pdb. Verify strict 78-column PDB v3.3 / CHARMM-GUI .pdb output
        let real_atoms: Vec<_> = res
            .molecule
            .atoms
            .iter()
            .filter(|a| !a.is_lone_pair && a.element != "LP")
            .collect();
        let hetatm_lines: Vec<&str> = res
            .outputs
            .charmm_pdb
            .lines()
            .filter(|l| l.starts_with("HETATM"))
            .collect();
        assert_eq!(
            hetatm_lines.len(),
            real_atoms.len(),
            "{}: .pdb should contain all real atoms and omit LP virtual sites",
            name
        );
        for (line, atom) in hetatm_lines.iter().zip(real_atoms.iter()) {
            assert_eq!(
                line.len(),
                78,
                "{}: PDB HETATM line must be exactly 78 columns: '{}'",
                name,
                line
            );
            assert_eq!(line[12..16].trim(), atom.name);
            assert_eq!(line[17..21].trim(), res.molecule.name);
            let px: f64 = line[30..38].trim().parse().unwrap();
            let py: f64 = line[38..46].trim().parse().unwrap();
            let pz: f64 = line[46..54].trim().parse().unwrap();
            assert!((px - atom.x).abs() < 0.002 && (py - atom.y).abs() < 0.002 && (pz - atom.z).abs() < 0.002);
            assert_eq!(line[76..78].trim(), atom.element.to_uppercase());
        }
        assert!(res.outputs.charmm_pdb.contains("CONECT"));
        assert!(res.outputs.charmm_pdb.trim_end().ends_with("END"));
        // Verify Kekulé's own PDB parser round-trips the generated .pdb with exact atom & bond counts
        let reparsed = kekule_core::graph::parse_pdb(&res.outputs.charmm_pdb).unwrap();
        assert_eq!(reparsed.atoms.len(), real_atoms.len());
        let real_bond_count = res
            .molecule
            .bonds
            .iter()
            .filter(|b| !res.molecule.atoms[b.a].is_lone_pair && !res.molecule.atoms[b.b].is_lone_pair)
            .count();
        assert_eq!(reparsed.bonds.len(), real_bond_count);

        // 2b. Verify .gro coordinates are strictly centered inside the positive cubic box
        for line in res
            .outputs
            .gromacs_gro
            .lines()
            .skip(2)
            .take(res.molecule.atoms.len())
        {
            let x: f64 = line[20..28].trim().parse().unwrap();
            let y: f64 = line[28..36].trim().parse().unwrap();
            let z: f64 = line[36..44].trim().parse().unwrap();
            assert!(
                x > 0.1 && y > 0.1 && z > 0.1,
                "{}: .gro coordinate not centered in positive box: ({}, {}, {})",
                name,
                x,
                y,
                z
            );
        }

        // 2c. Verify Hill-system descriptors
        assert!(!res.descriptors.formula.is_empty());
        assert!(res.descriptors.molecular_weight > 50.0);
        assert_eq!(res.descriptors.disconnected_fragments, 1);

        // 3. GROMACS topol.top snippet references .prm and .itp cleanly
        assert!(res
            .outputs
            .gromacs_top_snippet
            .contains(&format!("#include \"{}.prm\"", res.molecule.name)));
        assert!(res
            .outputs
            .gromacs_top_snippet
            .contains(&format!("#include \"{}.itp\"", res.molecule.name)));

        // 4. Generated SMILES is non-empty and re-parseable by pure-Rust SMILES parser
        assert!(!res.smiles.is_empty());
        let reparsed = engine
            .parameterize(&res.smiles, Some("roundtrip.smi"))
            .unwrap_or_else(|e| panic!("{} SMILES '{}' failed roundtrip: {}", name, res.smiles, e));
        assert_eq!(
            reparsed.molecule.heavy_atom_count(),
            res.molecule.heavy_atom_count(),
            "{}: SMILES roundtrip heavy-atom count mismatch ({})",
            name,
            res.smiles
        );
    }
}

#[test]
fn test_live_gromacs_grompp_if_installed() {
    // Only execute live `gmx grompp` check when GROMACS is installed on the machine
    let gmx_ok = Command::new("gmx").arg("--version").output().is_ok();
    if !gmx_ok {
        return;
    }

    let engine = KekuleEngine::auto_load();
    let tmp = std::env::temp_dir().join("kekule_cargo_gmx_test");
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();

    let mdp = "\
integrator = steep
emtol = 100.0
emstep = 0.01
nsteps = 50
nstlist = 1
cutoff-scheme = Verlet
coulombtype = Cut-off
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
";
    std::fs::write(tmp.join("em.mdp"), mdp).unwrap();

    for (tag, mol2) in [
        ("aspirin", ASPIRIN_MOL2),
        ("chlorobenzene", CHLOROBENZENE_MOL2),
    ] {
        let res = engine.parameterize(mol2, Some(&format!("{}.mol2", tag))).unwrap();
        let rname = &res.molecule.name;
        std::fs::write(tmp.join(format!("{}.prm", rname)), &res.outputs.gromacs_prm).unwrap();
        std::fs::write(tmp.join(format!("{}.itp", rname)), &res.outputs.gromacs_itp).unwrap();
        std::fs::write(tmp.join(format!("{}.gro", rname)), &res.outputs.gromacs_gro).unwrap();

        let top = format!(
            "[ defaults ]\n1 2 yes 1.0 1.0\n\n#include \"{r}.prm\"\n#include \"{r}.itp\"\n\n[ system ]\n{r}\n\n[ molecules ]\n{r} 1\n",
            r = rname
        );
        std::fs::write(tmp.join(format!("{}.top", rname)), top).unwrap();

        let out = Command::new("gmx")
            .current_dir(&tmp)
            .args([
                "grompp",
                "-f",
                "em.mdp",
                "-c",
                &format!("{}.gro", rname),
                "-p",
                &format!("{}.top", rname),
                "-o",
                &format!("{}.tpr", rname),
                "-maxwarn",
                "2",
            ])
            .output()
            .expect("failed to invoke gmx grompp");

        assert!(
            out.status.success(),
            "gmx grompp failed for {}:\n{}",
            tag,
            String::from_utf8_lossy(&out.stderr)
        );
    }

    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn test_molecular_descriptors_and_smiles_edge_cases() {
    let engine = KekuleEngine::auto_load();

    let asp = engine.parameterize(ASPIRIN_MOL2, Some("aspirin.mol2")).unwrap();
    assert_eq!(asp.descriptors.formula, "C9H8O4");
    assert!((asp.descriptors.molecular_weight - 180.16).abs() < 0.2);

    let caff = engine.parameterize(CAFFEINE_MOL2, Some("caffeine.mol2")).unwrap();
    assert_eq!(caff.descriptors.formula, "C8H10N4O2");
    assert!((caff.descriptors.molecular_weight - 194.19).abs() < 0.2);

    let chlb = engine.parameterize(CHLOROBENZENE_MOL2, Some("chlb.mol2")).unwrap();
    assert_eq!(chlb.descriptors.formula, "C6H5Cl");
    assert!((chlb.descriptors.molecular_weight - 112.56).abs() < 0.2);

    // Charged carboxylate SMILES triggers net-charge MD warning and exact -1.000 e conservation
    let acetate = engine.parameterize("CC(=O)[O-] ACET", Some("acet.smi")).unwrap();
    assert!((acetate.charges.total_charge - (-1.0)).abs() < 1e-4);
    assert!(acetate
        .descriptors
        .warnings
        .iter()
        .any(|w| w.contains("formal charge")));

    // Disconnected salt SMILES triggers fragment warning
    let salt = engine.parameterize("CC(=O)[O-].[NH4+] SALT", Some("salt.smi")).unwrap();
    assert_eq!(salt.descriptors.disconnected_fragments, 2);
    assert!(salt
        .descriptors
        .warnings
        .iter()
        .any(|w| w.contains("disconnected fragments")));

    // Linear sp nitrile (C#N) skips collinear 180° singular dihedrals while keeping 1-4 [ pairs ]
    let cyp = engine.parameterize("N#Cc1cccnc1 3CYP", Some("3cyp.smi")).unwrap();
    assert!(
        !cyp.bonded
            .dihedrals
            .iter()
            .any(|d| d.types[1] == "CG1N1" || d.types[2] == "CG1N1"),
        "collinear 180° nitrile dihedral should be skipped"
    );
    assert!(cyp.outputs.gromacs_itp.contains("[ pairs ]"));
    assert!(cyp.charges.total_charge.abs() < 1e-4);
}

#[test]
fn test_closed_loop_fourier_torsion_refinement() {
    let engine = KekuleEngine::auto_load();
    let mut res = engine.parameterize(ASPIRIN_MOL2, Some("aspirin.mol2")).unwrap();

    // Synthesize a clean 18-point QM torsion scan (ORCA .relaxscanact.dat style in kcal/mol)
    // True curve: V(phi) = 2.5*(1 - cos(2*phi)) + 0.9*(1 + cos(phi))
    let mut scan_txt = String::new();
    for deg in (-180..180).step_by(20) {
        let r = (deg as f64).to_radians();
        let e = 2.5 * (1.0 - (2.0 * r).cos()) + 0.9 * (1.0 + r.cos());
        scan_txt.push_str(&format!("{:.1}  {:.6}\n", deg as f64, e));
    }

    let dih = res
        .bonded
        .dihedrals
        .iter()
        .max_by(|a, b| a.penalty.total_cmp(&b.penalty))
        .unwrap()
        .clone();

    let pts = kekule_core::refine::parse_qm_scan(&scan_txt, &res.molecule, dih.atoms).unwrap();
    assert_eq!(pts.len(), 18);

    let report =
        kekule_core::refine::fit_fourier_torsion(&res.molecule, &res.bonded, &dih, &pts).unwrap();
    assert!(
        report.rmse_after_kcal < 0.05,
        "Fourier fit RMSE should be near-exact on synthetic cosine curve, got {}",
        report.rmse_after_kcal
    );

    kekule_core::refine::apply_refined_dihedral(
        &mut res,
        &dih.types,
        report.fitted_terms.clone(),
    );

    let updated = res
        .bonded
        .dihedrals
        .iter()
        .find(|d| d.atoms == dih.atoms)
        .unwrap();
    assert_eq!(updated.penalty, 0.0);
    assert!(updated.exact);
    assert!(!res.outputs.gromacs_itp.is_empty());
    assert!(!res.outputs.openmm_xml.is_empty());
}
