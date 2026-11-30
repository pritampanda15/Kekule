use kekule_core::{examples::builtin_examples, KekuleEngine};
use wasm_bindgen::prelude::*;

/// Client-side WebAssembly Kekulé engine for GitHub Pages and offline browser usage.
#[wasm_bindgen]
pub struct KekuleWasm {
    engine: KekuleEngine,
}

impl Default for KekuleWasm {
    fn default() -> Self {
        Self::new()
    }
}

#[wasm_bindgen]
impl KekuleWasm {
    #[wasm_bindgen(constructor)]
    pub fn new() -> Self {
        Self {
            engine: KekuleEngine::builtin(),
        }
    }

    #[wasm_bindgen]
    pub fn examples_json(&self) -> String {
        serde_json::to_string(&builtin_examples()).unwrap_or_else(|_| "[]".into())
    }

    #[wasm_bindgen]
    pub fn forcefield_stats_json(&self) -> String {
        serde_json::to_string(&self.engine.forcefield.stats()).unwrap_or_else(|_| "{}".into())
    }

    #[wasm_bindgen]
    pub fn load_custom_forcefield(
        &mut self,
        label: String,
        rtf: Option<String>,
        prm: Option<String>,
    ) -> String {
        self.engine =
            KekuleEngine::from_rtf_and_prm(label, rtf.as_deref(), prm.as_deref());
        self.forcefield_stats_json()
    }

    #[wasm_bindgen]
    pub fn parameterize(&self, content: &str, filename: Option<String>) -> Result<String, JsValue> {
        let res = self
            .engine
            .parameterize(content, filename.as_deref())
            .map_err(|e| JsValue::from_str(&e.to_string()))?;
        serde_json::to_string(&res).map_err(|e| JsValue::from_str(&e.to_string()))
    }

    #[wasm_bindgen]
    #[allow(clippy::too_many_arguments)]
    pub fn generate_qm_scan(
        &self,
        molecule_json: &str,
        a: usize,
        b: usize,
        c: usize,
        d: usize,
        types_json: &str,
        steps: usize,
    ) -> Result<String, JsValue> {
        let mol: kekule_core::graph::Molecule = serde_json::from_str(molecule_json)
            .map_err(|e| JsValue::from_str(&e.to_string()))?;
        let types: [String; 4] = serde_json::from_str(types_json)
            .map_err(|e| JsValue::from_str(&e.to_string()))?;
        let bundle = kekule_core::qm::generate_qm_torsion_scan(&mol, [a, b, c, d], types, steps);
        serde_json::to_string(&bundle).map_err(|e| JsValue::from_str(&e.to_string()))
    }

    #[wasm_bindgen]
    #[allow(clippy::too_many_arguments)]
    pub fn refine_from_scan(
        &self,
        result_json: &str,
        a: usize,
        b: usize,
        c: usize,
        d: usize,
        scan_text: &str,
    ) -> Result<String, JsValue> {
        let mut res: kekule_core::ParameterizationResult = serde_json::from_str(result_json)
            .map_err(|e| JsValue::from_str(&e.to_string()))?;
        let target_atoms = [a, b, c, d];
        let dih = res
            .bonded
            .dihedrals
            .iter()
            .find(|x| x.atoms == target_atoms)
            .cloned()
            .ok_or_else(|| JsValue::from_str("Target dihedral not found"))?;
        let pts = kekule_core::refine::parse_qm_scan(scan_text, &res.molecule, dih.atoms)
            .map_err(|e| JsValue::from_str(&e))?;
        let mut report = kekule_core::refine::fit_fourier_torsion(&res.molecule, &res.bonded, &dih, &pts)
            .map_err(|e| JsValue::from_str(&e))?;
        report.raw_scan_log = Some(scan_text.to_string());
        kekule_core::refine::apply_refined_dihedral_for_bond(
            &mut res,
            &dih.types,
            Some([dih.atoms[1], dih.atoms[2]]),
            report.fitted_terms.clone(),
        );
        let payload = serde_json::json!({
            "report": report,
            "updated_result": res,
        });
        serde_json::to_string(&payload).map_err(|e| JsValue::from_str(&e.to_string()))
    }
}
