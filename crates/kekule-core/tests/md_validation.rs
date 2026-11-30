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

        // 2. Virtual site invariants across CHARMM .str, GROMACS .itp, and OpenMM .xml
        assert_eq!(res.atom_typing.lone_pairs.len(), expected_lph);
        if expected_lph > 0 {
            assert!(res.outputs.charmm_str.contains("LONEPAIR COLI"));
            assert!(res.outputs.gromacs_itp.contains("[ virtual_sites2 ]"));
            assert!(res.outputs.openmm_xml.contains("type=\"average2\""));
            assert!(res.outputs.openmm_xml.contains("weight1="));
            assert!(res.outputs.openmm_xml.contains("weight2="));
        }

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
