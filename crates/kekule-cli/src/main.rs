use clap::Parser;
use kekule_core::benchmark::benchmark_against_loaded_rtf;
use kekule_core::examples::builtin_examples;
use kekule_core::toppar::fetch_official_cgenff_toppar;
use kekule_core::KekuleEngine;
use std::fs;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(
    name = "kekule",
    version,
    about = "Kekulé: Open-source, clean-room 7-stage CHARMM36-compatible ligand parameterization engine in Rust"
)]
struct Cli {
    /// Input ligand file (.mol2, .sdf, .pdb), preset (ethyl_chlorobenzoate, aspirin, caffeine, ibuprofen, chlorobenzene),
    /// or special command: 'fetch-toppar' or 'benchmark'
    input: String,

    /// Output directory where .str, .kekule.mol2, .itp, .prm, .gro, and .xml files will be written
    #[arg(short, long, default_value = "kekule_out")]
    out_dir: PathBuf,

    /// Optional path to official CHARMM36 top_all36_cgenff.rtf
    #[arg(long)]
    rtf: Option<PathBuf>,

    /// Optional path to official CHARMM36 par_all36_cgenff.prm
    #[arg(long)]
    prm: Option<PathBuf>,

    /// Force re-download when running `fetch-toppar`
    #[arg(long)]
    force: bool,

    /// Emit full 7-stage telemetry JSON alongside output files
    #[arg(long)]
    json: bool,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cli = Cli::parse();

    if cli.input.eq_ignore_ascii_case("fetch-toppar") {
        println!("Fetching official public MacKerell Lab CHARMM36 toppar…");
        let cached = fetch_official_cgenff_toppar(cli.force)?;
        println!("Cached {} -> {}", cached.label, cached.cache_dir.display());
        let engine = KekuleEngine::auto_load();
        let st = engine.forcefield.stats();
        println!(
            "Loaded: {} MASS, {} RESI, {} bonds, {} angles, {} dihedral groups ({} terms), {} impropers, {} nonbonded",
            st.mass_count,
            st.resi_count,
            st.bond_count,
            st.angle_count,
            st.dihedral_group_count,
            st.dihedral_term_count,
            st.improper_count,
            st.nonbonded_count
        );
        return Ok(());
    }

    let rtf_str = cli.rtf.as_ref().map(fs::read_to_string).transpose()?;
    let prm_str = cli.prm.as_ref().map(fs::read_to_string).transpose()?;

    let engine = if rtf_str.is_some() || prm_str.is_some() {
        KekuleEngine::from_rtf_and_prm(
            "Custom CHARMM36 RTF/PRM",
            rtf_str.as_deref(),
            prm_str.as_deref(),
        )
    } else {
        KekuleEngine::auto_load()
    };

    if cli.input.eq_ignore_ascii_case("benchmark") {
        let rep = benchmark_against_loaded_rtf(&engine);
        println!("=== Kekulé Self-Validation Benchmark ===");
        println!("Force Field:       {}", rep.forcefield_label);
        println!("Residues tested:   {}", rep.residues_tested);
        println!(
            "All-atom typing:   {}/{} ({:.2}%)",
            rep.exact_type_matches, rep.total_atoms_tested, rep.atom_type_accuracy_pct
        );
        println!(
            "Heavy-atom typing: {}/{} ({:.2}%)",
            rep.heavy_type_matches, rep.heavy_atoms_tested, rep.heavy_type_accuracy_pct
        );
        println!(
            "BCI Charge Error:  MAE = {:.4} e | RMSE = {:.4} e",
            rep.charge_mae, rep.charge_rmse
        );
        if !rep.top_confusions.is_empty() {
            println!("Top atom-type confusions (expected -> predicted):");
            for c in &rep.top_confusions {
                println!("  {:8} -> {:8}  ({} atoms)", c.expected, c.predicted, c.count);
            }
        }
        return Ok(());
    }

    let (content, filename) = if PathBuf::from(&cli.input).exists() {
        let txt = fs::read_to_string(&cli.input)?;
        (txt, Some(cli.input.clone()))
    } else if let Some(ex) = builtin_examples()
        .into_iter()
        .find(|e| e.id.eq_ignore_ascii_case(&cli.input))
    {
        (ex.content.to_string(), Some(format!("{}.{}", ex.id, ex.format)))
    } else {
        return Err(format!(
            "Input '{}' not found as file, preset (ethyl_chlorobenzoate, aspirin, caffeine, ibuprofen, chlorobenzene), or command (fetch-toppar, benchmark)",
            cli.input
        )
        .into());
    };

    let res = engine.parameterize(&content, filename.as_deref())?;
    fs::create_dir_all(&cli.out_dir)?;

    let stem = res.molecule.name.clone();
    fs::write(cli.out_dir.join(format!("{}.str", stem)), &res.outputs.charmm_str)?;
    fs::write(
        cli.out_dir.join(format!("{}.kekule.mol2", stem)),
        &res.outputs.cgenff_mol2,
    )?;
    fs::write(cli.out_dir.join(format!("{}.itp", stem)), &res.outputs.gromacs_itp)?;
    fs::write(cli.out_dir.join(format!("{}.prm", stem)), &res.outputs.gromacs_prm)?;
    fs::write(cli.out_dir.join(format!("{}.gro", stem)), &res.outputs.gromacs_gro)?;
    fs::write(cli.out_dir.join(format!("{}.xml", stem)), &res.outputs.openmm_xml)?;
    if cli.json {
        fs::write(
            cli.out_dir.join(format!("{}.telemetry.json", stem)),
            serde_json::to_string_pretty(&res)?,
        )?;
    }

    println!(
        "Kekulé [{}] parameterized '{}' in {:.2} ms ({} atoms, {} bonds, {} LPH sites)",
        res.forcefield_stats.source_label,
        res.molecule.name,
        res.total_duration_us as f64 / 1000.0,
        res.molecule.atoms.len(),
        res.molecule.bonds.len(),
        res.atom_typing.lone_pairs.len()
    );
    for st in &res.stages {
        println!(
            "  Stage {}: {:<24} [{:4} µs]  {}",
            st.stage, st.title, st.duration_us, st.highlight
        );
    }
    println!(
        "Wrote {}.{{str,kekule.mol2,itp,prm,gro,xml}} -> {}",
        stem,
        cli.out_dir.display()
    );
    Ok(())
}
