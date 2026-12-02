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

    /// Generate ORCA & GFN2-xTB relaxed torsion-scan inputs for high-penalty (>50) or top-penalty dihedrals
    #[arg(long)]
    qm_scan: bool,

    /// Penalty threshold for `kekule refine` (refines rotatable dihedrals with penalty >= threshold; default 50.0)
    #[arg(long, default_value_t = 50.0)]
    threshold: f64,

    /// Number of relaxed scan steps for `kekule refine` (default 18 = every 20 deg)
    #[arg(long, default_value_t = 18)]
    steps: usize,

    /// Optional pre-computed QM scan file (`xtbscan.log`, ORCA `.relaxscanact.dat`, or 2-col CSV) for `kekule refine`
    #[arg(long)]
    scan_file: Option<PathBuf>,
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

    if cli.input.eq_ignore_ascii_case("refine") {
        let Some(target_path) = cli.extra_files.first() else {
            return Err("Usage: kekule refine <ligand.sdf|mol2|pdb|smiles> [--threshold 50] [--steps 18] [--scan-file xtbscan.log] [-o out_dir]".into());
        };
        let target_str = target_path.to_string_lossy().to_string();
        run_refine_command(&engine, &target_str, &cli)?;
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
    } else if kekule_core::smiles::looks_like_smiles(cli.input.trim()) {
        (cli.input.trim().to_string(), Some("input.smi".to_string()))
    } else {
        return Err(format!(
            "Input '{}' not found as file, SMILES string, preset (ethyl_chlorobenzoate, aspirin, caffeine, ibuprofen, chlorobenzene), or command (fetch-toppar, benchmark, bench-sdf)",
            cli.input
        )
        .into());
    };

    let res = engine.parameterize(&content, filename.as_deref())?;
    fs::create_dir_all(&cli.out_dir)?;

    let stem = res.molecule.name.clone();
    fs::write(cli.out_dir.join(format!("{}.str", stem)), &res.outputs.charmm_str)?;
    fs::write(cli.out_dir.join(format!("{}.rtf", stem)), &res.outputs.charmm_rtf)?;
    fs::write(
        cli.out_dir.join(format!("{}_charmm.prm", stem)),
        &res.outputs.charmm_prm,
    )?;
    fs::write(cli.out_dir.join(format!("{}.pdb", stem)), &res.outputs.charmm_pdb)?;
    fs::write(
        cli.out_dir.join(format!("{}.kekule.mol2", stem)),
        &res.outputs.cgenff_mol2,
    )?;
    fs::write(cli.out_dir.join(format!("{}.itp", stem)), &res.outputs.gromacs_itp)?;
    fs::write(cli.out_dir.join(format!("{}.prm", stem)), &res.outputs.gromacs_prm)?;
    fs::write(cli.out_dir.join(format!("{}.gro", stem)), &res.outputs.gromacs_gro)?;
    fs::write(
        cli.out_dir.join(format!("{}_topol.top", stem)),
        &res.outputs.gromacs_top_snippet,
    )?;
    fs::write(cli.out_dir.join(format!("{}.xml", stem)), &res.outputs.openmm_xml)?;
    if cli.json {
        fs::write(
            cli.out_dir.join(format!("{}.telemetry.json", stem)),
            serde_json::to_string_pretty(&res)?,
        )?;
    }

    if cli.qm_scan {
        let high_pen: Vec<_> = res
            .bonded
            .dihedrals
            .iter()
            .filter(|d| d.penalty > 50.0)
            .collect();
        let targets: Vec<_> = if !high_pen.is_empty() {
            high_pen
        } else {
            res.bonded
                .dihedrals
                .iter()
                .max_by(|a, b| a.penalty.total_cmp(&b.penalty))
                .into_iter()
                .collect()
        };
        for (idx, dih) in targets.iter().enumerate() {
            let bundle = kekule_core::qm::generate_qm_torsion_scan(
                &res.molecule,
                dih.atoms,
                dih.types.clone(),
                24,
            );
            let tag = format!("{}_dih{}", stem, idx + 1);
            fs::write(cli.out_dir.join(format!("{}_orca.inp", tag)), &bundle.orca_inp)?;
            fs::write(cli.out_dir.join(format!("{}_xtb.inp", tag)), &bundle.xtb_inp)?;
            fs::write(cli.out_dir.join(format!("{}.xyz", tag)), &bundle.xyz)?;
            println!(
                "  QM Scan #{}: {}-{}-{}-{} (penalty {:.1}) -> {}_orca.inp, {}_xtb.inp, {}.xyz",
                idx + 1,
                bundle.dihedral_names[0],
                bundle.dihedral_names[1],
                bundle.dihedral_names[2],
                bundle.dihedral_names[3],
                dih.penalty,
                tag,
                tag,
                tag
            );
        }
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
    println!(
        "  Formula: {} | MW: {:.2} Da | HBD: {} | HBA: {} | RotBonds: {} | SMILES: {}",
        res.descriptors.formula,
        res.descriptors.molecular_weight,
        res.descriptors.hbd,
        res.descriptors.hba,
        res.descriptors.rotatable_bonds,
        res.smiles
    );
    for w in &res.descriptors.warnings {
        println!("  [WARN] {}", w);
    }
    if !res.rotatable_torsions.is_empty() {
        let t_str = res
            .rotatable_torsions
            .iter()
            .map(|t| format!("{}={:+.1}° (ΔE={:.1} kcal/mol)", t.label, t.angle_deg, t.barrier_kcal))
            .collect::<Vec<_>>()
            .join(" | ");
        println!("  Torsions: {}", t_str);
    }
    for st in &res.stages {
        println!(
            "  Stage {}: {:<24} [{:4} µs]  {}",
            st.stage, st.title, st.duration_us, st.highlight
        );
    }
    println!(
        "Wrote {}.{{str,rtf,pdb,kekule.mol2,itp,prm,gro,xml}} + {}_charmm.prm + {}_topol.top -> {}",
        stem,
        stem,
        stem,
        cli.out_dir.display()
    );
    Ok(())
}

fn run_refine_command(
    engine: &KekuleEngine,
    target: &str,
    cli: &Cli,
) -> Result<(), Box<dyn std::error::Error>> {
    let (content, filename) = if PathBuf::from(target).exists() {
        (fs::read_to_string(target)?, Some(target.to_string()))
    } else if let Some(ex) = builtin_examples()
        .into_iter()
        .find(|e| e.id.eq_ignore_ascii_case(target))
    {
        (ex.content.to_string(), Some(format!("{}.{}", ex.id, ex.format)))
    } else if kekule_core::smiles::looks_like_smiles(target.trim()) {
        (target.trim().to_string(), Some("input.smi".to_string()))
    } else {
        return Err(format!("Refine input '{}' not found as file, preset, or SMILES", target).into());
    };

    let mut res = engine.parameterize(&content, filename.as_deref())?;
    println!("=== Kekulé Closed-Loop QM Torsion Refiner ===");
    println!(
        "Ligand: {} ({}) | Initial max param penalty: {:.1} | Exact: {:.1}%",
        res.molecule.name,
        res.descriptors.formula,
        res.bonded.max_param_penalty,
        res.bonded.exact_match_ratio * 100.0
    );

    let mut seen_keys = std::collections::HashSet::new();
    let mut targets: Vec<kekule_core::analogy::AssignedDihedral> = Vec::new();
    let mut sorted_dihs = res.bonded.dihedrals.clone();
    sorted_dihs.sort_by(|a, b| b.penalty.total_cmp(&a.penalty));

    for d in &sorted_dihs {
        let is_rot = !res
            .molecule
            .bond_between(d.atoms[1], d.atoms[2])
            .map(|b| b.in_ring)
            .unwrap_or(true);
        if !is_rot || d.penalty < cli.threshold {
            continue;
        }
        let k = kekule_core::forcefield::ForceField::canonical_dihedral_key(
            &d.types[0], &d.types[1], &d.types[2], &d.types[3],
        );
        if seen_keys.insert(k) {
            targets.push(d.clone());
        }
    }
    if targets.is_empty() {
        if let Some(top) = sorted_dihs.iter().find(|d| {
            !res.molecule
                .bond_between(d.atoms[1], d.atoms[2])
                .map(|b| b.in_ring)
                .unwrap_or(true)
        }) {
            println!(
                "No rotatable dihedrals >= threshold {:.1}; refining top rotatable dihedral {}-{}-{}-{} (penalty {:.1})…",
                cli.threshold,
                top.atom_names[0],
                top.atom_names[1],
                top.atom_names[2],
                top.atom_names[3],
                top.penalty
            );
            targets.push(top.clone());
        } else {
            println!("No rotatable non-ring dihedrals to refine.");
            return Ok(());
        }
    }

    let mut reports: Vec<kekule_core::refine::TorsionRefinementReport> = Vec::new();
    if let Some(scan_path) = &cli.scan_file {
        let scan_text = fs::read_to_string(scan_path)?;
        let dih = &targets[0];
        let pts = kekule_core::refine::parse_qm_scan(&scan_text, &res.molecule, dih.atoms)?;
        let mut report = kekule_core::refine::fit_fourier_torsion(&res.molecule, &res.bonded, dih, &pts)?;
        report.raw_scan_log = Some(scan_text);
        print_refinement_report(&report);
        kekule_core::refine::apply_refined_dihedral_for_bond(
            &mut res,
            &dih.types,
            Some([dih.atoms[1], dih.atoms[2]]),
            report.fitted_terms.clone(),
        );
        reports.push(report);
    } else {
        for (idx, dih) in targets.iter().enumerate() {
            println!(
                "\n[{}/{}] Running GFN2-xTB relaxed scan ({} steps) on {}-{}-{}-{} ({})…",
                idx + 1,
                targets.len(),
                cli.steps,
                dih.atom_names[0],
                dih.atom_names[1],
                dih.atom_names[2],
                dih.atom_names[3],
                dih.types.join("-")
            );
            let report = kekule_core::refine::run_local_xtb_refinement(
                &res.molecule,
                &res.bonded,
                dih,
                cli.steps,
            )?;
            print_refinement_report(&report);
            kekule_core::refine::apply_refined_dihedral_for_bond(
            &mut res,
            &dih.types,
            Some([dih.atoms[1], dih.atoms[2]]),
            report.fitted_terms.clone(),
        );
            reports.push(report);
        }
    }

    fs::create_dir_all(&cli.out_dir)?;
    let stem = res.molecule.name.clone();
    fs::write(cli.out_dir.join(format!("{}.str", stem)), &res.outputs.charmm_str)?;
    fs::write(cli.out_dir.join(format!("{}.rtf", stem)), &res.outputs.charmm_rtf)?;
    fs::write(
        cli.out_dir.join(format!("{}_charmm.prm", stem)),
        &res.outputs.charmm_prm,
    )?;
    fs::write(cli.out_dir.join(format!("{}.pdb", stem)), &res.outputs.charmm_pdb)?;
    fs::write(cli.out_dir.join(format!("{}.kekule.mol2", stem)), &res.outputs.cgenff_mol2)?;
    fs::write(cli.out_dir.join(format!("{}.itp", stem)), &res.outputs.gromacs_itp)?;
    fs::write(cli.out_dir.join(format!("{}.prm", stem)), &res.outputs.gromacs_prm)?;
    fs::write(cli.out_dir.join(format!("{}.gro", stem)), &res.outputs.gromacs_gro)?;
    fs::write(cli.out_dir.join(format!("{}_topol.top", stem)), &res.outputs.gromacs_top_snippet)?;
    fs::write(cli.out_dir.join(format!("{}.xml", stem)), &res.outputs.openmm_xml)?;
    for (idx, rep) in reports.iter().enumerate() {
        let tag = format!("qm_torsion_{}_{}", idx + 1, rep.dihedral_names.join("-"));
        let mut csv = String::from("angle_deg,qm_target_kcal,mm_before_kcal,mm_after_kcal\n");
        for p in &rep.curve {
            csv.push_str(&format!(
                "{:.2},{:.4},{:.4},{:.4}\n",
                p.angle_deg, p.target_kcal, p.mm_before_kcal, p.mm_after_kcal
            ));
        }
        fs::write(cli.out_dir.join(format!("{}_fit_curve.csv", tag)), csv)?;
        if let Some(raw) = &rep.raw_scan_log {
            fs::write(cli.out_dir.join(format!("{}_xtbscan.log", tag)), raw)?;
        }
    }
    fs::write(
        cli.out_dir.join(format!("{}_qm_refinement_report.json", stem)),
        serde_json::to_string_pretty(&reports)?,
    )?;
    println!(
        "\nRefined max param penalty: {:.1} | Exact: {:.1}% -> wrote refined topologies, fit CSV, report JSON & scan log to {}",
        res.bonded.max_param_penalty,
        res.bonded.exact_match_ratio * 100.0,
        cli.out_dir.display()
    );
    Ok(())
}

fn print_refinement_report(rep: &kekule_core::refine::TorsionRefinementReport) {
    println!(
        "  Mode: {} ({} scan points)",
        rep.mode, rep.scan_points_used
    );
    println!(
        "  RMSE: {:.3} kcal/mol (before) -> {:.3} kcal/mol (QM-fitted)",
        rep.rmse_before_kcal, rep.rmse_after_kcal
    );
    let terms_str = rep
        .fitted_terms
        .iter()
        .map(|t| format!("n={}: k={:.4}, δ={:.0}°", t.n, t.kchi, t.delta))
        .collect::<Vec<_>>()
        .join(" | ");
    println!("  Fitted CHARMM36 terms: {}", terms_str);
}

#[derive(Default, Clone)]
struct PenaltyAgg {
    atoms: u64,
    bonds: u64,
    rings: u64,
    lph_sites: u64,
    dihedrals: u64,
    output_bytes: u64,
    exact_ratio_sum: f64,
    // Parameter penalty distribution
    param_sum: f64,
    param_zero: u64,
    param_lt10: u64,
    param_10_50: u64,
    param_gt50: u64,
    // Charge penalty distribution
    charge_sum: f64,
    charge_zero: u64,
    charge_lt10: u64,
    charge_10_50: u64,
    charge_gt50: u64,
    // Combined max(param, charge) penalty distribution
    comb_lt10: u64,
    comb_10_50: u64,
    comb_gt50: u64,
    // 1-unit histogram [0..500] for exact median/p90 computation
    param_hist: Vec<u64>,
    charge_hist: Vec<u64>,
}

impl PenaltyAgg {
    fn new() -> Self {
        Self {
            param_hist: vec![0u64; 501],
            charge_hist: vec![0u64; 501],
            ..Self::default()
        }
    }

    fn record(&mut self, item: &BatchItemStats) {
        self.atoms += item.atoms;
        self.bonds += item.bonds;
        self.rings += item.rings;
        self.lph_sites += item.lph_sites;
        self.dihedrals += item.dihedrals;
        self.output_bytes += item.output_bytes;
        self.exact_ratio_sum += item.exact_match_ratio;

        let pp = item.max_param_penalty;
        let cp = item.max_charge_penalty;
        let comb = pp.max(cp);

        self.param_sum += pp;
        if pp < 1e-6 {
            self.param_zero += 1;
        }
        if pp < 10.0 {
            self.param_lt10 += 1;
        } else if pp <= 50.0 {
            self.param_10_50 += 1;
        } else {
            self.param_gt50 += 1;
        }

        self.charge_sum += cp;
        if cp < 1e-6 {
            self.charge_zero += 1;
        }
        if cp < 10.0 {
            self.charge_lt10 += 1;
        } else if cp <= 50.0 {
            self.charge_10_50 += 1;
        } else {
            self.charge_gt50 += 1;
        }

        if comb < 10.0 {
            self.comb_lt10 += 1;
        } else if comb <= 50.0 {
            self.comb_10_50 += 1;
        } else {
            self.comb_gt50 += 1;
        }

        let pb = (pp.round() as usize).min(500);
        let cb = (cp.round() as usize).min(500);
        self.param_hist[pb] += 1;
        self.charge_hist[cb] += 1;
    }

    fn merge(&mut self, other: &Self) {
        self.atoms += other.atoms;
        self.bonds += other.bonds;
        self.rings += other.rings;
        self.lph_sites += other.lph_sites;
        self.dihedrals += other.dihedrals;
        self.output_bytes += other.output_bytes;
        self.exact_ratio_sum += other.exact_ratio_sum;
        self.param_sum += other.param_sum;
        self.param_zero += other.param_zero;
        self.param_lt10 += other.param_lt10;
        self.param_10_50 += other.param_10_50;
        self.param_gt50 += other.param_gt50;
        self.charge_sum += other.charge_sum;
        self.charge_zero += other.charge_zero;
        self.charge_lt10 += other.charge_lt10;
        self.charge_10_50 += other.charge_10_50;
        self.charge_gt50 += other.charge_gt50;
        self.comb_lt10 += other.comb_lt10;
        self.comb_10_50 += other.comb_10_50;
        self.comb_gt50 += other.comb_gt50;
        for i in 0..self.param_hist.len() {
            self.param_hist[i] += other.param_hist[i];
            self.charge_hist[i] += other.charge_hist[i];
        }
    }

    fn percentile(hist: &[u64], total: u64, frac: f64) -> usize {
        if total == 0 {
            return 0;
        }
        let target = ((total as f64) * frac).ceil() as u64;
        let mut acc = 0u64;
        for (bin, &cnt) in hist.iter().enumerate() {
            acc += cnt;
            if acc >= target {
                return bin;
            }
        }
        500
    }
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
    let mut agg = PenaltyAgg::new();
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
                || (0u64, 0u64, PenaltyAgg::new()),
                |(mut ok, mut sk, mut st), rec| {
                    match engine.parameterize_batch_sdf(rec, emit_itp) {
                        Ok(item) => {
                            ok += 1;
                            st.record(&item);
                        }
                        Err(_) => sk += 1,
                    }
                    (ok, sk, st)
                },
            )
            .reduce(
                || (0u64, 0u64, PenaltyAgg::new()),
                |mut a, b| {
                    a.0 += b.0;
                    a.1 += b.1;
                    a.2.merge(&b.2);
                    a
                },
            );
        compute_ns += t0.elapsed().as_nanos();
        total_ok += ok;
        total_skipped += skipped;
        agg.merge(&stats);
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

    let n_f = total_ok.max(1) as f64;
    let pct = |c: u64| (c as f64 / n_f) * 100.0;
    println!("\n--- Max-Penalty Quality Distribution ({} Real Molecules) ---", total_ok);
    println!(
        "Mean Exact Bonded Match: {:.2}%",
        (agg.exact_ratio_sum / n_f) * 100.0
    );
    println!(
        "Max Parameter Penalty:   median = {} | p90 = {} | mean = {:.1}",
        PenaltyAgg::percentile(&agg.param_hist, total_ok, 0.50),
        PenaltyAgg::percentile(&agg.param_hist, total_ok, 0.90),
        agg.param_sum / n_f
    );
    println!(
        "  • Exact (0.0):         {:>8} ({:5.2}%)",
        agg.param_zero,
        pct(agg.param_zero)
    );
    println!(
        "  • Good (< 10):         {:>8} ({:5.2}%)  [ready to simulate]",
        agg.param_lt10,
        pct(agg.param_lt10)
    );
    println!(
        "  • Fair (10–50):        {:>8} ({:5.2}%)  [basic validation]",
        agg.param_10_50,
        pct(agg.param_10_50)
    );
    println!(
        "  • High (> 50):         {:>8} ({:5.2}%)  [QM validation]",
        agg.param_gt50,
        pct(agg.param_gt50)
    );
    println!(
        "Max Charge Penalty:      median = {} | p90 = {} | mean = {:.1}",
        PenaltyAgg::percentile(&agg.charge_hist, total_ok, 0.50),
        PenaltyAgg::percentile(&agg.charge_hist, total_ok, 0.90),
        agg.charge_sum / n_f
    );
    println!(
        "  • Exact (0.0):         {:>8} ({:5.2}%)",
        agg.charge_zero,
        pct(agg.charge_zero)
    );
    println!(
        "  • Good (< 10):         {:>8} ({:5.2}%)",
        agg.charge_lt10,
        pct(agg.charge_lt10)
    );
    println!(
        "  • Fair (10–50):        {:>8} ({:5.2}%)",
        agg.charge_10_50,
        pct(agg.charge_10_50)
    );
    println!(
        "  • High (> 50):         {:>8} ({:5.2}%)",
        agg.charge_gt50,
        pct(agg.charge_gt50)
    );
    println!(
        "Overall Combined Tier:   Good (<10): {:.2}% | Fair (10–50): {:.2}% | High (>50): {:.2}%",
        pct(agg.comb_lt10),
        pct(agg.comb_10_50),
        pct(agg.comb_gt50)
    );
    Ok(())
}
