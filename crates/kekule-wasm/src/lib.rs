use kekule_core::{examples::builtin_examples, KekuleEngine};
use wasm_bindgen::prelude::*;

/// Client-side WebAssembly Kekulé engine for GitHub Pages and offline browser usage.
#[wasm_bindgen]
pub struct KekuleWasm {
    engine: KekuleEngine,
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
}
