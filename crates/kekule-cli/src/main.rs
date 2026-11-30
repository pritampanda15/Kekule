use clap::Parser;
use flate2::read::MultiGzDecoder;
use kekule_core::benchmark::benchmark_against_loaded_rtf;
use kekule_core::examples::builtin_examples;
use kekule_core::toppar::fetch_official_cgenff_toppar;
use kekule_core::{BatchItemStats, KekuleEngine};
use rayon::prelude::*;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Parser, Debug)]
#[command(
    name = "kekule",
    version,
    about = "Kekulé: Open-source, clean-room 7-stage CHARMM36-compatible ligand parameterization engine in Rust"
)]
struct Cli {
    /// Input ligand file (.mol2, .sdf, .pdb), preset (ethyl_chlorobenzoate, aspirin, caffeine, ibuprofen, chlorobenzene),
    /// or command: 'fetch-toppar', 'benchmark', or 'bench-sdf'
    input: String,

    /// Additional SDF/SDF.GZ input paths when running `bench-sdf`
    extra_files: Vec<PathBuf>,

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

    /// Maximum molecules to process in `bench-sdf` (0 = unlimited)
    #[arg(long, default_value_t = 0)]
    limit: usize,

    /// Also serialize full GROMACS .itp output for every molecule during `bench-sdf`
    #[arg(long)]
    emit_itp: bool,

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

    if cli.input.eq_ignore_ascii_case("bench-sdf") {
        if cli.extra_files.is_empty() {
            return Err("Usage: kekule bench-sdf <file1.sdf[.gz]> [file2.sdf[.gz] ...] [--limit N] [--emit-itp]".into());
        }
        run_sdf_benchmark(&engine, &cli.extra_files, cli.limit, cli.emit_itp)?;
        return Ok(());
    }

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
            "Input '{}' not found as file, preset (ethyl_chlorobenzoate, aspirin, caffeine, ibuprofen, chlorobenzene), or command (fetch-toppar, benchmark, bench-sdf)",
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

fn run_sdf_benchmark(
    engine: &KekuleEngine,
    files: &[PathBuf],
    limit: usize,
    emit_itp: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let threads = rayon::current_num_threads();
    println!("=== Kekulé High-Throughput SDF Benchmark ===");
    println!("Force Field:  {}", engine.forcefield.stats().source_label);
    println!("CPU Threads:  {}", threads);
    println!("Emit .itp:    {}", emit_itp);
    println!("Input files:  {}", files.len());

    let wall_start = Instant::now();
    let mut total_seen = 0usize;
    let mut total_ok = 0u64;
    let mut total_skipped = 0u64;
    let mut agg = BatchItemStats::default();
    let mut compute_ns = 0u128;

    const BATCH_SIZE: usize = 8192;
    let mut batch: Vec<String> = Vec::with_capacity(BATCH_SIZE);

    let mut flush_batch = |batch: &mut Vec<String>| -> u64 {
        if batch.is_empty() {
            return total_ok;
        }
        let t0 = Instant::now();
        let (ok, skipped, stats) = batch
            .par_iter()
            .fold(
                || (0u64, 0u64, BatchItemStats::default()),
                |(mut ok, mut sk, mut st), rec| {
                    match engine.parameterize_batch_sdf(rec, emit_itp) {
                        Ok(item) => {
                            ok += 1;
                            st.atoms += item.atoms;
                            st.bonds += item.bonds;
                            st.rings += item.rings;
                            st.lph_sites += item.lph_sites;
                            st.dihedrals += item.dihedrals;
                            st.output_bytes += item.output_bytes;
                        }
                        Err(_) => sk += 1,
                    }
                    (ok, sk, st)
                },
            )
            .reduce(
                || (0u64, 0u64, BatchItemStats::default()),
                |a, b| {
                    (
                        a.0 + b.0,
                        a.1 + b.1,
                        BatchItemStats {
                            atoms: a.2.atoms + b.2.atoms,
                            bonds: a.2.bonds + b.2.bonds,
                            rings: a.2.rings + b.2.rings,
                            lph_sites: a.2.lph_sites + b.2.lph_sites,
                            dihedrals: a.2.dihedrals + b.2.dihedrals,
                            output_bytes: a.2.output_bytes + b.2.output_bytes,
                        },
                    )
                },
            );
        compute_ns += t0.elapsed().as_nanos();
        total_ok += ok;
        total_skipped += skipped;
        agg.atoms += stats.atoms;
        agg.bonds += stats.bonds;
        agg.rings += stats.rings;
        agg.lph_sites += stats.lph_sites;
        agg.dihedrals += stats.dihedrals;
        agg.output_bytes += stats.output_bytes;
        batch.clear();
        total_ok
    };

    'outer: for path in files {
        let file = File::open(path)?;
        let is_gz = path
            .extension()
            .and_then(|s| s.to_str())
            .map(|s| s.eq_ignore_ascii_case("gz"))
            .unwrap_or(false);

        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(file)))
        } else {
            Box::new(BufReader::with_capacity(1 << 20, file))
        };

        let mut rec = String::with_capacity(4096);
        let mut in_molblock = true;

        for line_res in reader.lines() {
            let line = line_res?;
            if line.starts_with("$$$$") {
                if !rec.is_empty() {
                    batch.push(std::mem::take(&mut rec));
                    total_seen += 1;
                    if batch.len() >= BATCH_SIZE {
                        let done_ok = flush_batch(&mut batch);
                        if total_seen % 100_000 < BATCH_SIZE {
                            let secs = wall_start.elapsed().as_secs_f64();
                            eprintln!(
                                "  progress: {:>9} mols | {:.1}s wall | {:.0} mol/s",
                                done_ok,
                                secs,
                                done_ok as f64 / secs.max(1e-6)
                            );
                        }
                    }
                    if limit > 0 && total_seen >= limit {
                        break 'outer;
                    }
                }
                in_molblock = true;
                continue;
            }
            if in_molblock {
                rec.push_str(&line);
                rec.push('\n');
                if line.starts_with("M  END") {
                    // Skip trailing PubChem SD metadata tags (> <PUBCHEM_...>) to save IO memory
                    in_molblock = false;
                }
            }
        }
    }
    flush_batch(&mut batch);

    let wall_secs = wall_start.elapsed().as_secs_f64();
    let compute_secs = compute_ns as f64 / 1e9;
    let wall_rate = total_ok as f64 / wall_secs.max(1e-9);
    let compute_rate = total_ok as f64 / compute_secs.max(1e-9);

    println!("\n--- Results ---");
    println!("Molecules parameterized: {} (skipped: {})", total_ok, total_skipped);
    println!("Total atoms processed:   {}", agg.atoms);
    println!("Total bonds processed:   {}", agg.bonds);
    println!("Total rings perceived:   {}", agg.rings);
    println!("Total LPH σ-hole sites:  {}", agg.lph_sites);
    println!("Total dihedrals typed:   {}", agg.dihedrals);
    if emit_itp {
        println!(
            "GROMACS .itp generated:  {:.2} GB",
            agg.output_bytes as f64 / (1024.0 * 1024.0 * 1024.0)
        );
    }
    println!(
        "End-to-end wall time:    {:.2} s  ({:.0} mol/s incl. gzip decompression)",
        wall_secs, wall_rate
    );
    println!(
        "Pure Rust engine time:   {:.2} s  ({:.0} mol/s | {:.1} µs/mol effective | {:.2}M atoms/s)",
        compute_secs,
        compute_rate,
        1e6 / compute_rate.max(1.0),
        (agg.atoms as f64 / compute_secs.max(1e-9)) / 1e6
    );
    Ok(())
}
