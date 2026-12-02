use axum::{
    extract::State,
    http::{header, StatusCode},
    response::{Html, IntoResponse, Response},
    routing::{get, post},
    Json, Router,
};
use clap::Parser;
use kekule_core::{
    benchmark::benchmark_against_loaded_rtf, examples::builtin_examples,
    toppar::fetch_official_cgenff_toppar, KekuleEngine,
};
use serde::{Deserialize, Serialize};
use std::fs;
use std::net::SocketAddr;
use std::path::PathBuf;
use std::sync::{Arc, RwLock};

const INDEX_HTML: &str = include_str!("../assets/index.html");
const STYLES_CSS: &str = include_str!("../assets/styles.css");
const APP_JS: &str = include_str!("../assets/app.js");
const LOGO_PNG: &[u8] = include_bytes!("../../../assets/kekule-logo.png");

#[derive(Parser, Debug)]
#[command(
    name = "kekule-web",
    version,
    about = "Kekulé Web: Interactive 3D/2D motion-graphics interface for CHARMM36-compatible ligand parameterization"
)]
struct Cli {
    /// Port to bind the local web server
    #[arg(short, long, default_value_t = 8787)]
    port: u16,

    /// Optional path to official CHARMM36 top_all36_cgenff.rtf
    #[arg(long)]
    rtf: Option<PathBuf>,

    /// Optional path to official CHARMM36 par_all36_cgenff.prm
    #[arg(long)]
    prm: Option<PathBuf>,

    /// Directory where Refine QM runs automatically save patched topologies, fit CSV, JSON report, and xtbscan.log
    #[arg(long, default_value = "kekule_refined")]
    refine_dir: PathBuf,
}

struct AppState {
    engine: RwLock<KekuleEngine>,
    refine_dir: PathBuf,
}

#[derive(Deserialize)]
struct ParameterizeRequest {
    content: String,
    filename: Option<String>,
}

#[derive(Deserialize)]
struct LoadForceFieldRequest {
    label: Option<String>,
    rtf: Option<String>,
    prm: Option<String>,
}

#[derive(Deserialize)]
struct QmScanRequest {
    molecule: kekule_core::graph::Molecule,
    atoms: [usize; 4],
    types: [String; 4],
    steps: Option<usize>,
}

#[derive(Deserialize)]
struct RefineFitRequest {
    result: kekule_core::ParameterizationResult,
    dihedral_atoms: [usize; 4],
    scan_text: String,
}

#[derive(Deserialize)]
struct RefineXtbRequest {
    result: kekule_core::ParameterizationResult,
    dihedral_atoms: [usize; 4],
    steps: Option<usize>,
}

#[derive(Serialize)]
struct RefineResponse {
    report: kekule_core::refine::TorsionRefinementReport,
    updated_result: kekule_core::ParameterizationResult,
    #[serde(skip_serializing_if = "Option::is_none")]
    saved_dir: Option<String>,
}

#[derive(Serialize)]
struct CapabilitiesResponse {
    xtb_available: bool,
}

#[derive(Serialize)]
struct ErrorBody {
    error: String,
}

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cli = Cli::parse();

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

    let stats = engine.forcefield.stats();
    let state = Arc::new(AppState {
        engine: RwLock::new(engine),
        refine_dir: cli.refine_dir,
    });

    let app = Router::new()
        .route("/", get(serve_index))
        .route("/styles.css", get(serve_css))
        .route("/app.js", get(serve_js))
        .route("/logo.png", get(serve_logo))
        .route("/api/examples", get(get_examples))
        .route("/api/forcefield", get(get_forcefield_stats))
        .route("/api/forcefield/load", post(load_custom_forcefield))
        .route("/api/forcefield/fetch-official", post(fetch_official_handler))
        .route("/api/benchmark", get(run_benchmark_handler))
        .route("/api/capabilities", get(capabilities_handler))
        .route("/api/parameterize", post(parameterize_handler))
        .route("/api/qm-scan", post(qm_scan_handler))
        .route("/api/refine/fit", post(refine_fit_handler))
        .route("/api/refine/xtb", post(refine_xtb_handler))
        .with_state(state);

    let addr = SocketAddr::from(([127, 0, 0, 1], cli.port));
    println!(
        "Kekulé Web running at http://{} ({} MASS, {} RESI, {} bonds, {} angles, {} dihedral groups)",
        addr,
        stats.mass_count,
        stats.resi_count,
        stats.bond_count,
        stats.angle_count,
        stats.dihedral_group_count
    );

    let listener = tokio::net::TcpListener::bind(addr).await?;
    axum::serve(listener, app).await?;
    Ok(())
}

async fn serve_index() -> Html<&'static str> {
    Html(INDEX_HTML)
}

async fn serve_css() -> Response {
    (
        [(header::CONTENT_TYPE, "text/css; charset=utf-8")],
        STYLES_CSS,
    )
        .into_response()
}

async fn serve_js() -> Response {
    (
        [(
            header::CONTENT_TYPE,
            "application/javascript; charset=utf-8",
        )],
        APP_JS,
    )
        .into_response()
}

async fn serve_logo() -> Response {
    ([(header::CONTENT_TYPE, "image/png")], LOGO_PNG).into_response()
}

async fn get_examples() -> impl IntoResponse {
    Json(builtin_examples())
}

async fn get_forcefield_stats(State(state): State<Arc<AppState>>) -> impl IntoResponse {
    let eng = state.engine.read().unwrap();
    Json(eng.forcefield.stats())
}

async fn load_custom_forcefield(
    State(state): State<Arc<AppState>>,
    Json(req): Json<LoadForceFieldRequest>,
) -> impl IntoResponse {
    let label = req
        .label
        .unwrap_or_else(|| "Custom CHARMM36 RTF/PRM".to_string());
    let new_engine = KekuleEngine::from_rtf_and_prm(
        label,
        req.rtf.as_deref(),
        req.prm.as_deref(),
    );
    let stats = new_engine.forcefield.stats();
    *state.engine.write().unwrap() = new_engine;
    Json(stats)
}

async fn fetch_official_handler(State(state): State<Arc<AppState>>) -> Response {
    let fetched = tokio::task::spawn_blocking(|| {
        let cached = fetch_official_cgenff_toppar(false)?;
        let rtf = fs::read_to_string(&cached.rtf_path).map_err(|e| {
            kekule_core::toppar::TopparFetchError::Io(cached.rtf_path.display().to_string(), e)
        })?;
        let prm = fs::read_to_string(&cached.prm_path).map_err(|e| {
            kekule_core::toppar::TopparFetchError::Io(cached.prm_path.display().to_string(), e)
        })?;
        Ok::<_, kekule_core::toppar::TopparFetchError>(KekuleEngine::from_official_rtf_and_prm(
            cached.label,
            &rtf,
            &prm,
        ))
    })
    .await;

    match fetched {
        Ok(Ok(new_engine)) => {
            let stats = new_engine.forcefield.stats();
            *state.engine.write().unwrap() = new_engine;
            Json(stats).into_response()
        }
        Ok(Err(e)) => (
            StatusCode::BAD_GATEWAY,
            Json(ErrorBody {
                error: e.to_string(),
            }),
        )
            .into_response(),
        Err(e) => (
            StatusCode::INTERNAL_SERVER_ERROR,
            Json(ErrorBody {
                error: e.to_string(),
            }),
        )
            .into_response(),
    }
}

async fn run_benchmark_handler(State(state): State<Arc<AppState>>) -> impl IntoResponse {
    let eng = state.engine.read().unwrap();
    Json(benchmark_against_loaded_rtf(&eng))
}

async fn parameterize_handler(
    State(state): State<Arc<AppState>>,
    Json(req): Json<ParameterizeRequest>,
) -> Response {
    let eng = state.engine.read().unwrap();
    match eng.parameterize(&req.content, req.filename.as_deref()) {
        Ok(res) => Json(res).into_response(),
        Err(err) => (
            StatusCode::BAD_REQUEST,
            Json(ErrorBody {
                error: err.to_string(),
            }),
        )
            .into_response(),
    }
}

async fn qm_scan_handler(Json(req): Json<QmScanRequest>) -> impl IntoResponse {
    let bundle = kekule_core::qm::generate_qm_torsion_scan(
        &req.molecule,
        req.atoms,
        req.types,
        req.steps.unwrap_or(24),
    );
    Json(bundle)
}

async fn capabilities_handler() -> impl IntoResponse {
    Json(CapabilitiesResponse {
        xtb_available: kekule_core::refine::find_xtb_binary().is_some(),
    })
}

async fn refine_fit_handler(
    State(state): State<Arc<AppState>>,
    Json(req): Json<RefineFitRequest>,
) -> Response {
    let mut res = req.result;
    let Some(dih) = res
        .bonded
        .dihedrals
        .iter()
        .find(|d| d.atoms == req.dihedral_atoms)
        .cloned()
    else {
        return (
            StatusCode::BAD_REQUEST,
            Json(ErrorBody {
                error: "Target dihedral not found in topology".into(),
            }),
        )
            .into_response();
    };
    let pts = match kekule_core::refine::parse_qm_scan(&req.scan_text, &res.molecule, dih.atoms) {
        Ok(p) => p,
        Err(e) => {
            return (StatusCode::BAD_REQUEST, Json(ErrorBody { error: e })).into_response();
        }
    };
    match kekule_core::refine::fit_fourier_torsion(&res.molecule, &res.bonded, &dih, &pts) {
        Ok(mut report) => {
            report.raw_scan_log = Some(req.scan_text);
            kekule_core::refine::apply_refined_dihedral_for_bond(
                &mut res,
                &dih.types,
                Some([dih.atoms[1], dih.atoms[2]]),
                report.fitted_terms.clone(),
            );
            let saved_dir = save_refined_bundle_to_disk(&state.refine_dir, &res, &report);
            Json(RefineResponse {
                report,
                updated_result: res,
                saved_dir,
            })
            .into_response()
        }
        Err(e) => (StatusCode::BAD_REQUEST, Json(ErrorBody { error: e })).into_response(),
    }
}

async fn refine_xtb_handler(
    State(state): State<Arc<AppState>>,
    Json(req): Json<RefineXtbRequest>,
) -> Response {
    let mut res = req.result;
    let Some(dih) = res
        .bonded
        .dihedrals
        .iter()
        .find(|d| d.atoms == req.dihedral_atoms)
        .cloned()
    else {
        return (
            StatusCode::BAD_REQUEST,
            Json(ErrorBody {
                error: "Target dihedral not found in topology".into(),
            }),
        )
            .into_response();
    };
    let steps = req.steps.unwrap_or(18).clamp(8, 36);
    let mol_c = res.molecule.clone();
    let bonded_c = res.bonded.clone();
    let dih_c = dih.clone();

    let run = tokio::task::spawn_blocking(move || {
        kekule_core::refine::run_local_xtb_refinement(&mol_c, &bonded_c, &dih_c, steps)
    })
    .await;

    match run {
        Ok(Ok(report)) => {
            kekule_core::refine::apply_refined_dihedral_for_bond(
                &mut res,
                &dih.types,
                Some([dih.atoms[1], dih.atoms[2]]),
                report.fitted_terms.clone(),
            );
            let saved_dir = save_refined_bundle_to_disk(&state.refine_dir, &res, &report);
            Json(RefineResponse {
                report,
                updated_result: res,
                saved_dir,
            })
            .into_response()
        }
        Ok(Err(e)) => (StatusCode::BAD_REQUEST, Json(ErrorBody { error: e })).into_response(),
        Err(e) => (
            StatusCode::INTERNAL_SERVER_ERROR,
            Json(ErrorBody {
                error: e.to_string(),
            }),
        )
            .into_response(),
    }
}

fn sanitize_path_token(raw: &str) -> String {
    let s: String = raw
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' })
        .collect();
    let trimmed = s.trim_matches('_');
    if trimmed.is_empty() {
        "ligand".into()
    } else {
        trimmed.to_string()
    }
}

fn save_refined_bundle_to_disk(
    base_dir: &std::path::Path,
    res: &kekule_core::ParameterizationResult,
    report: &kekule_core::refine::TorsionRefinementReport,
) -> Option<String> {
    let stem = sanitize_path_token(&res.molecule.name);
    let dih_tag = sanitize_path_token(&report.dihedral_names.join("-"));
    let out_dir = base_dir.join(format!("{}_{}", stem, dih_tag));
    if fs::create_dir_all(&out_dir).is_err() {
        return None;
    }

    let _ = fs::write(out_dir.join(format!("{}.str", stem)), &res.outputs.charmm_str);
    let _ = fs::write(out_dir.join(format!("{}.rtf", stem)), &res.outputs.charmm_rtf);
    let _ = fs::write(
        out_dir.join(format!("{}_charmm.prm", stem)),
        &res.outputs.charmm_prm,
    );
    let _ = fs::write(out_dir.join(format!("{}.pdb", stem)), &res.outputs.charmm_pdb);
    let _ = fs::write(
        out_dir.join(format!("{}.kekule.mol2", stem)),
        &res.outputs.cgenff_mol2,
    );
    let _ = fs::write(out_dir.join(format!("{}.itp", stem)), &res.outputs.gromacs_itp);
    let _ = fs::write(out_dir.join(format!("{}.prm", stem)), &res.outputs.gromacs_prm);
    let _ = fs::write(out_dir.join(format!("{}.gro", stem)), &res.outputs.gromacs_gro);
    let _ = fs::write(
        out_dir.join(format!("{}_topol.top", stem)),
        &res.outputs.gromacs_top_snippet,
    );
    let _ = fs::write(out_dir.join(format!("{}.xml", stem)), &res.outputs.openmm_xml);

    let mut csv = String::from("angle_deg,qm_target_kcal,mm_before_kcal,mm_after_kcal\n");
    for p in &report.curve {
        csv.push_str(&format!(
            "{:.2},{:.4},{:.4},{:.4}\n",
            p.angle_deg, p.target_kcal, p.mm_before_kcal, p.mm_after_kcal
        ));
    }
    let _ = fs::write(out_dir.join(format!("{}_qm_fit_{}.csv", stem, dih_tag)), csv);
    if let Ok(rep_json) = serde_json::to_string_pretty(report) {
        let _ = fs::write(
            out_dir.join(format!("{}_qm_refinement_report.json", stem)),
            rep_json,
        );
    }
    if let Some(raw) = &report.raw_scan_log {
        let _ = fs::write(out_dir.join(format!("{}_{}_xtbscan.log", stem, dih_tag)), raw);
    }

    let abs = fs::canonicalize(&out_dir).unwrap_or(out_dir);
    let abs_str = abs.display().to_string();
    println!("Saved QM-refined outputs -> {}", abs_str);
    Some(abs_str)
}
