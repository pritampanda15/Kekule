use kekule_core::qm::generate_qm_torsion_scan;
use kekule_core::{KekuleEngine, ParameterizationResult};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use rayon::prelude::*;

#[pyclass(name = "ParameterizationOutput")]
pub struct PyParamOutput {
    inner: ParameterizationResult,
}

#[pymethods]
impl PyParamOutput {
    #[getter]
    fn name(&self) -> &str {
        &self.inner.molecule.name
    }

    #[getter]
    fn smiles(&self) -> &str {
        &self.inner.smiles
    }

    #[getter]
    fn formula(&self) -> &str {
        &self.inner.descriptors.formula
    }

    #[getter]
    fn molecular_weight(&self) -> f64 {
        self.inner.descriptors.molecular_weight
    }

    #[getter]
    fn rotatable_bonds(&self) -> usize {
        self.inner.descriptors.rotatable_bonds
    }

    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.inner.descriptors.warnings.clone()
    }

    #[getter]
    fn atom_count(&self) -> usize {
        self.inner.molecule.atoms.len()
    }

    #[getter]
    fn bond_count(&self) -> usize {
        self.inner.molecule.bonds.len()
    }

    #[getter]
    fn total_charge(&self) -> f64 {
        self.inner.charges.total_charge
    }

    #[getter]
    fn max_param_penalty(&self) -> f64 {
        self.inner.bonded.max_param_penalty
    }

    #[getter]
    fn max_charge_penalty(&self) -> f64 {
        self.inner.charges.max_charge_penalty
    }

    #[getter]
    fn exact_match_ratio(&self) -> f64 {
        self.inner.bonded.exact_match_ratio
    }

    #[getter]
    fn charmm_str(&self) -> &str {
        &self.inner.outputs.charmm_str
    }

    #[getter]
    fn charmm_rtf(&self) -> &str {
        &self.inner.outputs.charmm_rtf
    }

    #[getter]
    fn charmm_prm(&self) -> &str {
        &self.inner.outputs.charmm_prm
    }

    #[getter]
    fn charmm_pdb(&self) -> &str {
        &self.inner.outputs.charmm_pdb
    }

    #[getter]
    fn pdb(&self) -> &str {
        &self.inner.outputs.charmm_pdb
    }

    #[getter]
    fn gromacs_itp(&self) -> &str {
        &self.inner.outputs.gromacs_itp
    }

    #[getter]
    fn gromacs_prm(&self) -> &str {
        &self.inner.outputs.gromacs_prm
    }

    #[getter]
    fn gromacs_gro(&self) -> &str {
        &self.inner.outputs.gromacs_gro
    }

    #[getter]
    fn gromacs_top_snippet(&self) -> &str {
        &self.inner.outputs.gromacs_top_snippet
    }

    #[getter]
    fn openmm_xml(&self) -> &str {
        &self.inner.outputs.openmm_xml
    }

    #[getter]
    fn cgenff_mol2(&self) -> &str {
        &self.inner.outputs.cgenff_mol2
    }

    /// Return the full 7-stage parameterization telemetry as a JSON string.
    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.inner).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Generate ORCA & GFN2-xTB relaxed torsion-scan inputs for the dihedral at `dihedral_idx`
    /// (defaults to the highest-penalty dihedral if `dihedral_idx` is None).
    #[pyo3(signature = (dihedral_idx=None, steps=24))]
    fn qm_scan<'py>(
        &self,
        py: Python<'py>,
        dihedral_idx: Option<usize>,
        steps: usize,
    ) -> PyResult<Bound<'py, PyDict>> {
        let dih = if let Some(idx) = dihedral_idx {
            self.inner
                .bonded
                .dihedrals
                .get(idx)
                .ok_or_else(|| PyValueError::new_err("dihedral_idx out of range"))?
        } else {
            self.inner
                .bonded
                .dihedrals
                .iter()
                .max_by(|a, b| a.penalty.total_cmp(&b.penalty))
                .ok_or_else(|| PyValueError::new_err("molecule has no dihedrals"))?
        };
        let bundle = generate_qm_torsion_scan(
            &self.inner.molecule,
            dih.atoms,
            dih.types.clone(),
            steps,
        );
        let d = PyDict::new(py);
        d.set_item("dihedral_names", bundle.dihedral_names.to_vec())?;
        d.set_item("dihedral_types", bundle.dihedral_types.to_vec())?;
        d.set_item("current_angle_deg", bundle.current_angle_deg)?;
        d.set_item("orca_inp", bundle.orca_inp)?;
        d.set_item("xtb_inp", bundle.xtb_inp)?;
        d.set_item("xyz", bundle.xyz)?;
        Ok(d)
    }

    fn __repr__(&self) -> String {
        format!(
            "ParameterizationOutput(name='{}', smiles='{}', atoms={}, max_param_penalty={:.1}, max_charge_penalty={:.1})",
            self.inner.molecule.name,
            self.inner.smiles,
            self.inner.molecule.atoms.len(),
            self.inner.bonded.max_param_penalty,
            self.inner.charges.max_charge_penalty
        )
    }
}

#[pyclass(name = "KekuleEngine")]
pub struct PyKekuleEngine {
    engine: KekuleEngine,
}

#[pymethods]
impl PyKekuleEngine {
    /// Create an engine using the built-in clean-room core CHARMM36 library.
    #[staticmethod]
    fn builtin() -> Self {
        Self {
            engine: KekuleEngine::builtin(),
        }
    }

    /// Auto-load official cached CHARMM36 CGenFF toppar (`~/.cache/kekule/toppar/`) if present,
    /// falling back gracefully to the built-in core library.
    #[staticmethod]
    fn auto_load() -> Self {
        Self {
            engine: KekuleEngine::auto_load(),
        }
    }

    /// Create an engine directly from official `top_all36_cgenff.rtf` & `par_all36_cgenff.prm` text.
    #[staticmethod]
    #[pyo3(signature = (label, rtf=None, prm=None))]
    fn from_rtf_and_prm(label: &str, rtf: Option<&str>, prm: Option<&str>) -> Self {
        Self {
            engine: KekuleEngine::from_rtf_and_prm(label, rtf, prm),
        }
    }

    /// Return loaded force-field statistics as a JSON string.
    fn forcefield_stats_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.engine.forcefield.stats())
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Parameterize a ligand from MOL2, SDF, PDB, or SMILES text.
    #[pyo3(signature = (content, filename=None))]
    fn parameterize(
        &self,
        content: &str,
        filename: Option<&str>,
    ) -> PyResult<PyParamOutput> {
        let res = self
            .engine
            .parameterize(content, filename)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(PyParamOutput { inner: res })
    }

    /// Parameterize a ligand directly from a SMILES string (pure Rust, zero RDKit dependency).
    fn parameterize_smiles(&self, smiles: &str) -> PyResult<PyParamOutput> {
        let res = self
            .engine
            .parameterize(smiles, Some("input.smi"))
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(PyParamOutput { inner: res })
    }

    /// High-throughput parallel Rayon parameterization of a multi-record SDF string.
    #[pyo3(signature = (sdf_text, emit_itp=false))]
    fn batch_sdf<'py>(
        &self,
        py: Python<'py>,
        sdf_text: &str,
        emit_itp: bool,
    ) -> PyResult<Bound<'py, PyList>> {
        let records: Vec<&str> = sdf_text
            .split("$$$$")
            .map(str::trim)
            .filter(|s| s.contains("M  END"))
            .collect();

        let stats: Vec<_> = py.allow_threads(|| {
            records
                .par_iter()
                .filter_map(|rec| self.engine.parameterize_batch_sdf(rec, emit_itp).ok())
                .collect()
        });

        let out = PyList::empty(py);
        for st in stats {
            let d = PyDict::new(py);
            d.set_item("atoms", st.atoms)?;
            d.set_item("bonds", st.bonds)?;
            d.set_item("rings", st.rings)?;
            d.set_item("lph_sites", st.lph_sites)?;
            d.set_item("dihedrals", st.dihedrals)?;
            d.set_item("max_param_penalty", st.max_param_penalty)?;
            d.set_item("max_charge_penalty", st.max_charge_penalty)?;
            d.set_item("exact_match_ratio", st.exact_match_ratio)?;
            d.set_item("output_bytes", st.output_bytes)?;
            out.append(d)?;
        }
        Ok(out)
    }
}

/// Kekulé Python module (`import kekule_ff`)
#[pymodule]
fn kekule_ff(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyKekuleEngine>()?;
    m.add_class::<PyParamOutput>()?;
    Ok(())
}
