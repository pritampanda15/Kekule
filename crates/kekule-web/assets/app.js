/* Kekulé · 7-Stage Motion Graphics Engine (3D + 2D Skeletal Diagram)
 * Supports both native local server (kekule-web) and 100% client-side Rust WebAssembly (GitHub Pages).
 */

const STAGE_DURATION_MS = 1450; // per stage at 1.0x speed
const ELEMENT_COLORS_DARK = {
  C: '#8e97a8',
  H: '#e5e7eb',
  N: '#3b82f6',
  O: '#ff453a',
  S: '#ffd60a',
  P: '#ff9f0a',
  F: '#30d158',
  Cl: '#34d399',
  Br: '#f59e0b',
  I: '#bf5af2',
  LP: '#64d2ff',
};

const ELEMENT_COLORS_LIGHT = {
  C: '#334155',
  H: '#64748b',
  N: '#1d4ed8',
  O: '#dc2626',
  S: '#b45309',
  P: '#c2410c',
  F: '#15803d',
  Cl: '#059669',
  Br: '#b45309',
  I: '#7c3aed',
  LP: '#6d28d9',
};

const state = {
  runtimeMode: 'api', // 'api' | 'wasm'
  wasmEngine: null,
  examples: [],
  uploaded: [],
  activeExampleId: null,
  lastInput: { content: '', filename: 'ligand.mol2' },
  result: null,

  // Motion graphics choreography state
  speed: 1.0,
  playing: false,
  currentStage: 1, // 1..7
  stageProgress: 0, // 0..1 within current stage
  stageStartTime: 0,
  elapsedGlobal: 0,
  completedUpTo: 0,

  // View mode ('3d' | '2d') & camera state
  viewMode: '3d',
  rotY: 0.25,
  rotX: 0.18,
  panX: 0,
  panY: 0,
  zoom: 1.0,
  turntable: true,
  showLabels: true,
  showTorsions: true,
  dragging: false,
  dragLast: { x: 0, y: 0 },
  dragMoved: false,
  hoveredAtomIdx: -1,
  projectedAtoms: [],
  torsionHitboxes: [],

  // Inspector UI state
  activeBondedSubtab: 'dihedrals',
  activeExportFmt: 'charmm_str',
  activeExportExt: 'str',
  highlightedDihedral: null,
  selectedBonded: null, // { kind, key, atoms, label, detail, penalty, obj }
  fourierScrubFrac: null, // null = animated sweep; 0..1 = user scrub position
  xtbAvailable: false,
  refineTargetDih: null,
  lastRefineReport: null,
  lastRefineSavedDir: null,
};

// DOM References
const canvas = document.getElementById('mol-canvas');
const ctx = canvas.getContext('2d');
const fourierCanvas = document.getElementById('fourier-canvas');
const fctx = fourierCanvas.getContext('2d');
const tooltipEl = document.getElementById('atom-tooltip');

// Initialize (auto-detects local kekule-web server vs static GitHub Pages WASM runtime)
window.addEventListener('DOMContentLoaded', async () => {
  bindUI();
  resizeCanvas();
  window.addEventListener('resize', resizeCanvas);
  await initRuntime();
  await Promise.all([loadForceFieldStats(), loadExamples()]);
  requestAnimationFrame(renderLoop);
});

async function initRuntime() {
  // Check if local Rust HTTP API is available
  try {
    const probe = await fetch('./api/forcefield');
    const ct = probe.headers.get('content-type') || '';
    if (probe.ok && ct.includes('application/json')) {
      state.runtimeMode = 'api';
      try {
        const capRes = await fetch('./api/capabilities');
        if (capRes.ok) {
          const caps = await capRes.json();
          state.xtbAvailable = Boolean(caps.xtb_available);
        }
      } catch (_) {}
      return;
    }
  } catch (_) {}

  // Fall back seamlessly to 100% client-side Rust WebAssembly (GitHub Pages!)
  try {
    const statusEl = document.getElementById('ff-stats-text');
    if (statusEl) statusEl.textContent = 'Loading CHARMM36 (WASM)…';
    const wasmMod = await import('./pkg/kekule_wasm.js');
    await wasmMod.default();
    state.wasmEngine = new wasmMod.KekuleWasm();
    state.runtimeMode = 'wasm';
    const fetchBtn = document.getElementById('btn-fetch-official');
    if (fetchBtn) fetchBtn.style.display = 'none';

    // Load full official CHARMM36 toppar deployed alongside the GitHub Pages site!
    try {
      const [rtfRes, prmRes] = await Promise.all([
        fetch('./toppar/top_all36_cgenff.rtf'),
        fetch('./toppar/par_all36_cgenff.prm'),
      ]);
      if (rtfRes.ok && prmRes.ok) {
        const [rtfTxt, prmTxt] = await Promise.all([rtfRes.text(), prmRes.text()]);
        state.wasmEngine.load_custom_forcefield(
          'Official CHARMM36 CGenFF 5.0',
          rtfTxt,
          prmTxt
        );
      }
    } catch (topparErr) {
      console.warn('Official toppar fetch skipped, using built-in core:', topparErr);
    }
  } catch (err) {
    console.error('Failed to initialize Kekulé WASM engine:', err);
  }
}

function resizeCanvas() {
  const rect = canvas.parentElement.getBoundingClientRect();
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  canvas.width = Math.max(1, Math.floor(rect.width * dpr));
  canvas.height = Math.max(1, Math.floor(rect.height * dpr));
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
}

async function loadForceFieldStats() {
  try {
    let stats;
    if (state.runtimeMode === 'wasm' && state.wasmEngine) {
      stats = JSON.parse(state.wasmEngine.forcefield_stats_json());
    } else {
      const res = await fetch('./api/forcefield');
      stats = await res.json();
    }
    const modeSuffix = state.runtimeMode === 'wasm' ? ' · WASM' : '';
    document.getElementById('ff-stats-text').textContent =
      `${stats.resi_count} RESI · ${stats.dihedral_group_count} Dihedrals${modeSuffix}`;
    document.getElementById('ff-stats-pill').title =
      `${stats.source_label}: ${stats.mass_count} MASS, ${stats.resi_count} RESI, ${stats.bond_count} bonds, ${stats.angle_count} angles, ${stats.dihedral_term_count} dihedral terms`;
  } catch (e) {
    console.error(e);
  }
}

async function loadExamples() {
  if (state.runtimeMode === 'wasm' && state.wasmEngine) {
    state.examples = JSON.parse(state.wasmEngine.examples_json());
  } else {
    const res = await fetch('./api/examples');
    state.examples = await res.json();
  }
  const list = document.getElementById('ligand-list');
  list.innerHTML = '';

  for (const ex of state.examples) {
    const btn = document.createElement('button');
    btn.className = 'ligand-item';
    btn.dataset.id = ex.id;
    btn.innerHTML = `
      <div class="lig-top">
        <span class="lig-name">${escapeHtml(ex.name)}</span>
        <span class="lig-formula mono">${escapeHtml(ex.formula)}</span>
      </div>
      <div class="lig-sub">${escapeHtml(ex.subtitle)}</div>
    `;
    btn.addEventListener('click', () => selectExample(ex));
    list.appendChild(btn);
  }

  if (state.examples.length > 0) {
    selectExample(state.examples[0]);
  }
}

function selectExample(ex) {
  state.activeExampleId = ex.id;
  document.querySelectorAll('.ligand-item').forEach((el) => {
    el.classList.toggle('active', el.dataset.id === ex.id);
  });
  runParameterization(ex.content, `${ex.id}.${ex.format}`);
}

function splitUploadedRecords(content, filename) {
  const lower = (filename || '').toLowerCase();
  const trimmed = content.trim();
  if (!trimmed) return [];

  // Multi-molecule SDF (`$$$$` delimited)
  if (lower.endsWith('.sdf') || lower.endsWith('.mol') || trimmed.includes('M  END')) {
    const parts = trimmed.split(/\$\$\$\$/).map((s) => s.trim()).filter((s) => s.length > 0 && s.includes('M  END'));
    if (parts.length > 0) {
      return parts.map((rec, idx) => {
        const firstLine = (rec.split(/\r?\n/)[0] || '').trim();
        const name = firstLine || `${filename.replace(/\.[^.]+$/, '')}_${idx + 1}`;
        const lines = rec.split(/\r?\n/);
        const counts = lines[3] || '';
        const natoms = parseInt(counts.slice(0, 3).trim(), 10) || 0;
        return {
          id: `up_${Date.now()}_${idx}`,
          name,
          subtitle: `${filename}${parts.length > 1 ? ` · #${idx + 1}/${parts.length}` : ''}`,
          formula: natoms > 0 ? `${natoms} atoms` : 'SDF',
          format: 'sdf',
          filename,
          content: `${rec}\n$$$$\n`,
        };
      });
    }
  }

  // Multi-molecule MOL2 (`@<TRIPOS>MOLECULE`)
  if (lower.endsWith('.mol2') || trimmed.includes('@<TRIPOS>MOLECULE')) {
    const chunks = trimmed.split(/(?=@<TRIPOS>MOLECULE)/).map((s) => s.trim()).filter(Boolean);
    if (chunks.length > 0) {
      return chunks.map((rec, idx) => {
        const lines = rec.split(/\r?\n/);
        const name = (lines[1] || '').trim() || `${filename.replace(/\.[^.]+$/, '')}_${idx + 1}`;
        return {
          id: `up_${Date.now()}_${idx}`,
          name,
          subtitle: `${filename}${chunks.length > 1 ? ` · #${idx + 1}/${chunks.length}` : ''}`,
          formula: 'MOL2',
          format: 'mol2',
          filename,
          content: rec,
        };
      });
    }
  }

  // Multi-line or single-line SMILES (.smi / .smiles or raw single-line SMILES)
  if (lower.endsWith('.smi') || lower.endsWith('.smiles') || (!trimmed.includes('\n') && !trimmed.startsWith('ATOM') && !trimmed.startsWith('HETATM'))) {
    const lines = trimmed
      .split(/\r?\n/)
      .map((l) => l.trim())
      .filter((l) => l.length > 0 && !l.startsWith('#') && !l.startsWith('//'));
    return lines.map((line, idx) => {
      const parts = line.split(/\s+/);
      const smi = parts[0];
      const name = parts[1] || (smi.length > 14 ? `${smi.slice(0, 12)}…` : smi);
      return {
        id: `up_${Date.now()}_${idx}`,
        name,
        subtitle: lines.length > 1 ? `${filename} · #${idx + 1}/${lines.length}` : 'SMILES · 2D/3D Rust layout',
        formula: 'SMILES',
        format: 'smi',
        filename: 'input.smi',
        content: line,
        maxPenalty: null,
      };
    });
  }

  // Single PDB / generic upload
  const baseName = (filename || 'Uploaded').replace(/\.[^.]+$/, '');
  return [{
    id: `up_${Date.now()}_0`,
    name: baseName,
    subtitle: filename || 'Uploaded structure',
    formula: lower.endsWith('.pdb') ? 'PDB' : 'LIG',
    format: lower.endsWith('.pdb') ? 'pdb' : 'mol2',
    filename: filename || 'uploaded.mol2',
    content: trimmed,
    maxPenalty: null,
  }];
}

function renderUploadedList() {
  const section = document.getElementById('uploaded-section');
  const list = document.getElementById('uploaded-list');
  const label = document.getElementById('uploaded-label');
  if (!section || !list) return;

  if (state.uploaded.length === 0) {
    section.classList.add('hidden');
    list.innerHTML = '';
    return;
  }

  section.classList.remove('hidden');
  label.textContent = `Uploaded Ligands (${state.uploaded.length})`;
  list.innerHTML = '';

  for (const item of state.uploaded) {
    const btn = document.createElement('button');
    btn.className = 'ligand-item';
    btn.dataset.id = item.id;
    btn.classList.toggle('active', state.activeExampleId === item.id);
    let penHtml = '';
    if (typeof item.maxPenalty === 'number') {
      const pClass = item.maxPenalty < 10 ? 'pen-low' : item.maxPenalty < 50 ? 'pen-mid' : 'pen-high';
      penHtml = `<span class="pen-pill ${pClass}">${item.maxPenalty === 0 ? '0.0' : item.maxPenalty.toFixed(1)}</span>`;
    }
    btn.innerHTML = `
      <div class="lig-top">
        <span class="lig-name">${escapeHtml(item.name)}</span>
        <span class="lig-badges">
          ${penHtml}
          <span class="lig-formula mono">${escapeHtml(item.formula)}</span>
        </span>
      </div>
      <div class="lig-sub">${escapeHtml(item.subtitle)}</div>
    `;
    btn.addEventListener('click', () => selectUploaded(item));
    list.appendChild(btn);
  }
}

function selectUploaded(item) {
  state.activeExampleId = item.id;
  document.querySelectorAll('.ligand-item').forEach((el) => {
    el.classList.toggle('active', el.dataset.id === item.id);
  });
  runParameterization(item.content, item.filename);
}

function handleUploadedStructure(content, filename) {
  const records = splitUploadedRecords(content, filename);
  if (records.length === 0) return;
  // Prepend new records so they appear right at the top of the left sidebar
  state.uploaded = [...records, ...state.uploaded];
  renderUploadedList();
  selectUploaded(records[0]);
}

async function runParameterization(content, filename) {
  state.lastInput = { content, filename };
  try {
    let data;
    if (state.runtimeMode === 'wasm' && state.wasmEngine) {
      const t0 = performance.now();
      const jsonStr = state.wasmEngine.parameterize(content, filename);
      const elapsedUs = Math.max(10, Math.round((performance.now() - t0) * 1000));
      data = JSON.parse(jsonStr);
      data.total_duration_us = elapsedUs;
    } else {
      const res = await fetch('./api/parameterize', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ content, filename }),
      });
      data = await res.json();
      if (!res.ok) {
        alert(data.error || 'Failed to parameterize ligand');
        return;
      }
    }
    state.result = data;
    state.selectedBonded = null;
    updateClearFocusButton();
    state.highlightedDihedral = pickFeaturedDihedral(data);
    state.panX = 0;
    state.panY = 0;

    // Stamp live max penalty badge & formula onto matching uploaded sidebar item
    const activeUpload = state.uploaded.find((u) => u.id === state.activeExampleId);
    if (activeUpload) {
      activeUpload.maxPenalty = Math.max(data.charges.max_charge_penalty, data.bonded.max_param_penalty);
      if (data.descriptors?.formula) {
        activeUpload.formula = data.descriptors.formula;
      }
      renderUploadedList();
    }

    state.lastRefineReport = null;
    state.lastRefineSavedDir = null;
    updateSidebarMetrics(data);
    renderSmilesAndTorsionsBar(data);
    buildTimelineRibbon(data);
    renderAtomsTable(data);
    renderBondedList(data);
    renderExportCode(data);
    startChoreography();
  } catch (err) {
    alert(String(err));
    console.error(err);
  }
}

function pickFeaturedDihedral(res) {
  const multiAnalog = res.bonded.dihedrals.find((d) => !d.exact && d.terms.length >= 2);
  if (multiAnalog) return multiAnalog;
  const anyMulti = res.bonded.dihedrals.find((d) => d.terms.length >= 2);
  if (anyMulti) return anyMulti;
  return res.bonded.dihedrals[0] || null;
}

function startChoreography() {
  if (!state.result) return;
  if (state.speed === 0) {
    state.playing = false;
    state.currentStage = 7;
    state.stageProgress = 1;
    state.completedUpTo = 7;
    syncStageHUD();
    return;
  }
  state.playing = true;
  state.currentStage = 1;
  state.stageProgress = 0;
  state.completedUpTo = 0;
  state.stageStartTime = performance.now();
  syncStageHUD();
}

function jumpToStage(stageNum) {
  state.playing = false;
  state.currentStage = stageNum;
  state.stageProgress = 1;
  state.completedUpTo = Math.max(state.completedUpTo, stageNum);
  syncStageHUD();
}

function syncStageHUD() {
  const res = state.result;
  if (!res) return;
  const st = res.stages[state.currentStage - 1];
  if (!st) return;

  document.getElementById('hud-stage-num').textContent = `STAGE ${st.stage} / 7`;
  document.getElementById('hud-stage-title').textContent = st.title;
  document.getElementById('hud-stage-highlight').textContent = st.highlight;
  document.getElementById('hud-stage-details').textContent = st.details.slice(0, 3).join('  ·  ');

  document.querySelectorAll('.stage-card').forEach((card) => {
    const n = Number(card.dataset.stage);
    card.classList.toggle('active', n === state.currentStage);
    card.classList.toggle('done', n < state.currentStage || (n === 7 && state.stageProgress >= 0.99));
  });

  const overall = ((state.currentStage - 1) + state.stageProgress) / 7;
  document.getElementById('stage-progress-fill').style.width = `${(overall * 100).toFixed(1)}%`;

  // Show Fourier torsion HUD in Stages 6 & 7
  const fhud = document.getElementById('fourier-hud');
  if (state.currentStage >= 6 && state.highlightedDihedral) {
    fhud.classList.add('visible');
    const nTerms = state.highlightedDihedral.terms.length;
    fhud.querySelector('.fourier-tag').textContent =
      nTerms > 1 ? `MULTI-TERM FOURIER (${nTerms}×)` : 'TORSION POTENTIAL (1×)';
    document.getElementById('fourier-types').textContent =
      state.highlightedDihedral.types.join('–');
  } else {
    fhud.classList.remove('visible');
  }
}

function buildTimelineRibbon(res) {
  const ribbon = document.getElementById('timeline-ribbon');
  ribbon.innerHTML = '';
  for (const st of res.stages) {
    const card = document.createElement('button');
    card.className = 'stage-card';
    card.dataset.stage = st.stage;
    card.innerHTML = `
      <div class="sc-top">
        <span class="sc-num">${st.stage}</span>
        <span class="sc-time">${st.duration_us}µs</span>
      </div>
      <div class="sc-name">${escapeHtml(st.title)}</div>
      <div class="sc-key">${escapeHtml(st.key)}</div>
    `;
    card.addEventListener('click', () => jumpToStage(st.stage));
    ribbon.appendChild(card);
  }
}

function updateSidebarMetrics(res) {
  document.getElementById('metric-rust-time').textContent =
    `${(res.total_duration_us / 1000).toFixed(2)} ms`;
  document.getElementById('metric-qtot').textContent =
    `${res.charges.total_charge >= 0 ? '+' : ''}${res.charges.total_charge.toFixed(3)} e`;
  const maxPen = Math.max(res.charges.max_charge_penalty, res.bonded.max_param_penalty);
  const penEl = document.getElementById('metric-max-pen');
  penEl.textContent = maxPen.toFixed(1);
  penEl.style.color = maxPen < 10 ? 'var(--green)' : maxPen < 50 ? 'var(--amber)' : 'var(--red)';
}

function renderAtomsTable(res) {
  const chips = document.getElementById('atom-summary-chips');
  const desc = res.descriptors;
  chips.innerHTML = `
    ${desc ? `<span class="chip mono"><strong>${escapeHtml(desc.formula)}</strong></span>` : ''}
    ${desc ? `<span class="chip"><strong>${desc.molecular_weight.toFixed(1)}</strong> Da</span>` : ''}
    ${desc ? `<span class="chip">HBD <strong>${desc.hbd}</strong> · HBA <strong>${desc.hba}</strong></span>` : ''}
    ${desc ? `<span class="chip"><strong>${desc.rotatable_bonds}</strong> rot</span>` : ''}
    <span class="chip"><strong>${res.atom_typing.lone_pairs.length}</strong> LPH</span>
    <span class="chip">BCI RMS <strong>${res.charges.solver_residual_rms.toFixed(3)}e</strong></span>
  `;

  const warnEl = document.getElementById('warnings-banner');
  if (warnEl) {
    const warns = desc?.warnings || [];
    if (warns.length > 0) {
      let html = warns.map((w) => `<div>⚠ ${escapeHtml(w)}</div>`).join('');
      const highDihs = [...(res.bonded?.dihedrals || [])]
        .filter((d) => d.penalty > 50)
        .sort((a, b) => {
          const ra = isInRingCentralBond(res.molecule, a.atoms) ? 1 : 0;
          const rb = isInRingCentralBond(res.molecule, b.atoms) ? 1 : 0;
          if (ra !== rb) return ra - rb;
          return b.penalty - a.penalty;
        });
      const topHighDih = highDihs[0];
      if (topHighDih) {
        const inRing = isInRingCentralBond(res.molecule, topHighDih.atoms);
        html += `<div style="color:var(--text-secondary)">Top offending dihedral: <strong class="mono">${topHighDih.atom_names.join('–')}</strong> (${inRing ? 'rigid ring' : 'rotatable bond — critical for MD'}).</div>`;
        html += `<button class="ui-btn primary sm advisor-cta" id="btn-advisor-refine">Inspect &amp; Refine Top Dihedral →</button>`;
      }
      warnEl.innerHTML = html;
      warnEl.classList.remove('hidden');
      warnEl.querySelector('#btn-advisor-refine')?.addEventListener('click', () => {
        if (!topHighDih) return;
        const liveAng = computeDihedralAngleDeg(res.molecule, topHighDih.atoms);
        setSelectedBonded({
          kind: 'dihedral',
          key: `dih:${topHighDih.atoms.join('-')}`,
          atoms: topHighDih.atoms,
          label: `φ = ${liveAng >= 0 ? '+' : ''}${liveAng.toFixed(1)}°`,
          detail: `${topHighDih.atom_names.join('–')} (${topHighDih.types.join('–')})`,
          penalty: topHighDih.penalty,
          dihedralObj: topHighDih,
        });
        openRefineModal(topHighDih);
      });
    } else {
      warnEl.classList.add('hidden');
      warnEl.innerHTML = '';
    }
  }

  const tbody = document.getElementById('atoms-tbody');
  tbody.innerHTML = '';
  for (const a of res.molecule.atoms) {
    const tr = document.createElement('tr');
    const penClass = a.charge_penalty < 10 ? 'pen-low' : a.charge_penalty < 50 ? 'pen-mid' : 'pen-high';
    const qColor = a.partial_charge > 0.05 ? 'var(--blue)' : a.partial_charge < -0.05 ? 'var(--red)' : 'var(--text)';
    tr.innerHTML = `
      <td class="mono"><strong>${escapeHtml(a.name)}</strong></td>
      <td><span class="type-badge ${a.is_lone_pair ? 'lph' : ''}">${escapeHtml(a.cgenff_type)}</span></td>
      <td class="num mono" style="color:${qColor}">${a.partial_charge >= 0 ? '+' : ''}${a.partial_charge.toFixed(3)}</td>
      <td class="num"><span class="pen-pill ${penClass}">${a.charge_penalty.toFixed(1)}</span></td>
    `;
    tr.addEventListener('mouseenter', () => { state.hoveredAtomIdx = a.index; });
    tr.addEventListener('mouseleave', () => { state.hoveredAtomIdx = -1; });
    tbody.appendChild(tr);
  }
}

function updateClearFocusButton() {
  const btn = document.getElementById('btn-clear-focus');
  if (btn) btn.classList.toggle('hidden', !state.selectedBonded);
}

function setSelectedBonded(sel) {
  if (sel && state.selectedBonded && state.selectedBonded.key === sel.key) {
    state.selectedBonded = null;
  } else {
    state.selectedBonded = sel;
  }
  updateClearFocusButton();
  if (state.selectedBonded) {
    if (state.currentStage < 6) {
      jumpToStage(7);
    }
    if (state.selectedBonded.dihedralObj) {
      state.highlightedDihedral = state.selectedBonded.dihedralObj;
      syncStageHUD();
      document.getElementById('fourier-hud').classList.add('visible');
    }
  }
  if (state.result) {
    renderBondedList(state.result);
    renderSmilesAndTorsionsBar(state.result);
  }
}

function findDihedralForAtoms(res, atoms4) {
  if (!res || !res.bonded || !res.bonded.dihedrals) return null;
  const [a, b, c, d] = atoms4;
  return (
    res.bonded.dihedrals.find(
      (x) =>
        (x.atoms[0] === a && x.atoms[1] === b && x.atoms[2] === c && x.atoms[3] === d) ||
        (x.atoms[3] === a && x.atoms[2] === b && x.atoms[1] === c && x.atoms[0] === d)
    ) ||
    res.bonded.dihedrals.find(
      (x) => (x.atoms[1] === b && x.atoms[2] === c) || (x.atoms[1] === c && x.atoms[2] === b)
    ) ||
    null
  );
}

function renderSmilesAndTorsionsBar(res) {
  const smiEl = document.getElementById('smiles-display');
  if (smiEl) {
    smiEl.textContent = res.smiles || '—';
    smiEl.title = res.smiles || '';
  }
  const chipsEl = document.getElementById('torsion-chips');
  if (!chipsEl) return;
  chipsEl.innerHTML = '';
  const torsions = res.rotatable_torsions || [];
  if (torsions.length === 0) {
    chipsEl.innerHTML = '<span class="mono" style="font-size:10px;color:var(--text-tertiary)">Rigid ring system (0 rotatable torsions)</span>';
    return;
  }
  for (const tor of torsions) {
    const key = `tor:${tor.atoms.join('-')}`;
    const btn = document.createElement('button');
    btn.className = 'torsion-chip';
    btn.classList.toggle('active', state.selectedBonded?.key === key);
    btn.title = `${tor.label} (${tor.atom_names.join('–')}) · ${tor.role} · ΔE = ${tor.barrier_kcal.toFixed(1)} kcal/mol`;
    btn.textContent = `${tor.label} ${tor.angle_deg >= 0 ? '+' : ''}${tor.angle_deg.toFixed(0)}°`;
    btn.addEventListener('click', () => {
      const dihObj = findDihedralForAtoms(res, tor.atoms);
      setSelectedBonded({
        kind: 'dihedral',
        key,
        atoms: tor.atoms,
        label: `${tor.label} = ${tor.angle_deg >= 0 ? '+' : ''}${tor.angle_deg.toFixed(1)}°`,
        detail: `${tor.role} · ΔE ${tor.barrier_kcal.toFixed(1)} kcal/mol`,
        penalty: tor.penalty,
        dihedralObj: dihObj,
      });
    });
    chipsEl.appendChild(btn);
  }
}

async function exportQmScan(atoms, types, engineKind) {
  if (!state.result) return;
  try {
    let bundle;
    if (state.runtimeMode === 'wasm' && state.wasmEngine) {
      const jsonStr = state.wasmEngine.generate_qm_scan(
        JSON.stringify(state.result.molecule),
        atoms[0],
        atoms[1],
        atoms[2],
        atoms[3],
        JSON.stringify(types),
        24
      );
      bundle = JSON.parse(jsonStr);
    } else {
      const res = await fetch('./api/qm-scan', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          molecule: state.result.molecule,
          atoms,
          types,
          steps: 24,
        }),
      });
      bundle = await res.json();
    }
    const tag = `${state.result.molecule.name}_${bundle.dihedral_names.join('_')}`;
    if (engineKind === 'orca') {
      downloadTextFile(`${tag}_orca_scan.inp`, bundle.orca_inp);
    } else {
      const blob = buildZipBlob([
        { name: `${tag}_xtb_scan.inp`, content: bundle.xtb_inp },
        { name: `${tag}_scan.xyz`, content: bundle.xyz },
      ]);
      downloadBlob(`${tag}_xtb_scan.zip`, blob);
    }
  } catch (err) {
    alert(`QM scan export failed: ${err}`);
  }
}

function isQmRefinedDihedral(d) {
  const tag = d?.source_types?.[0];
  return tag === 'QM-FITTED' || tag === 'QM-VALIDATED';
}

function isInRingCentralBond(mol, atoms4) {
  if (!mol || !mol.bonds || !atoms4 || atoms4.length < 4) return false;
  const b1 = atoms4[1];
  const b2 = atoms4[2];
  return mol.bonds.some(
    (b) => b.in_ring && ((b.a === b1 && b.b === b2) || (b.a === b2 && b.b === b1))
  );
}

function renderBondedList(res) {
  const container = document.getElementById('bonded-list');
  container.innerHTML = '';
  const mode = state.activeBondedSubtab;

  if (mode === 'torsions') {
    const torsions = res.rotatable_torsions || [];
    if (torsions.length === 0) {
      container.innerHTML = '<div class="bonded-card"><div class="bc-atoms">No rotatable non-ring single bonds in this rigid scaffold.</div></div>';
      return;
    }
    for (const tor of torsions) {
      const key = `tor:${tor.atoms.join('-')}`;
      const dihObj = findDihedralForAtoms(res, tor.atoms);
      const qmDone = isQmRefinedDihedral(dihObj);
      const card = document.createElement('div');
      card.className = 'bonded-card';
      card.classList.toggle('qm-refined', qmDone);
      card.classList.toggle('selected', state.selectedBonded?.key === key);
      const pClass = tor.penalty < 10 ? 'pen-low' : tor.penalty < 50 ? 'pen-mid' : 'pen-high';
      const warnClass = tor.penalty > 50 ? 'warn' : '';
      const badgeLabel = qmDone ? 'QM-REFINED · 0.0' : `PEN ${tor.penalty.toFixed(1)}`;
      card.innerHTML = `
        <div class="bc-top">
          <span class="bc-types">${escapeHtml(tor.label)} · ${tor.atom_names.join('–')}</span>
          <span class="pen-pill ${pClass}">${badgeLabel}</span>
        </div>
        <div class="bc-atoms">${escapeHtml(tor.role)} · ${tor.types.join('–')}</div>
        <div class="bc-vals">Angle = ${tor.angle_deg >= 0 ? '+' : ''}${tor.angle_deg.toFixed(1)}° · Barrier ΔE = ${tor.barrier_kcal.toFixed(2)} kcal/mol</div>
        <div class="bc-actions">
          <button class="qm-btn refine" data-qm="refine">Refine QM</button>
          <button class="qm-btn ${warnClass}" data-qm="orca">ORCA Scan</button>
          <button class="qm-btn ${warnClass}" data-qm="xtb">xTB Scan</button>
        </div>
      `;
      card.querySelector('[data-qm="refine"]').addEventListener('click', (e) => {
        e.stopPropagation();
        const dih = findDihedralForAtoms(res, tor.atoms);
        if (dih) openRefineModal(dih);
      });
      card.querySelector('[data-qm="orca"]').addEventListener('click', (e) => {
        e.stopPropagation();
        exportQmScan(tor.atoms, tor.types, 'orca');
      });
      card.querySelector('[data-qm="xtb"]').addEventListener('click', (e) => {
        e.stopPropagation();
        exportQmScan(tor.atoms, tor.types, 'xtb');
      });
      card.addEventListener('click', () => {
        const dih = findDihedralForAtoms(res, tor.atoms);
        setSelectedBonded({
          kind: 'dihedral',
          key,
          atoms: tor.atoms,
          label: `${tor.label} = ${tor.angle_deg >= 0 ? '+' : ''}${tor.angle_deg.toFixed(1)}°`,
          detail: `${tor.role} · ΔE ${tor.barrier_kcal.toFixed(1)} kcal/mol`,
          penalty: tor.penalty,
          dihedralObj: dih,
        });
      });
      container.appendChild(card);
    }
  } else if (mode === 'dihedrals') {
    const qmCount = res.bonded.dihedrals.filter(isQmRefinedDihedral).length;
    const maxDihPen = res.bonded.dihedrals.reduce((m, d) => Math.max(m, d.penalty), 0);
    const bar = document.createElement('div');
    bar.className = 'bonded-summary-bar mono';
    bar.innerHTML = `<span>Max dihedral penalty: <strong>${maxDihPen.toFixed(1)}</strong></span>${qmCount > 0 ? `<span class="qm-count">${qmCount} QM-refined (0.0)</span>` : `<span>${res.bonded.dihedrals.length} dihedrals</span>`}`;
    container.appendChild(bar);

    // Sort order: QM-refined pinned at top -> rotatable non-exact by penalty desc -> in-ring non-exact by penalty desc -> exact
    const sorted = [...res.bonded.dihedrals].sort((a, b) => {
      const qa = isQmRefinedDihedral(a) ? 1 : 0;
      const qb = isQmRefinedDihedral(b) ? 1 : 0;
      if (qa !== qb) return qb - qa;
      const ha = a.penalty > 0 ? 1 : 0;
      const hb = b.penalty > 0 ? 1 : 0;
      if (ha !== hb) return hb - ha;
      if (ha === 1) {
        const ra = isInRingCentralBond(res.molecule, a.atoms) ? 1 : 0;
        const rb = isInRingCentralBond(res.molecule, b.atoms) ? 1 : 0;
        if (ra !== rb) return ra - rb;
      }
      return b.penalty - a.penalty;
    });
    for (const d of sorted) {
      const key = `dih:${d.atoms.join('-')}`;
      const qmTag = d.source_types?.[0];
      const qmDone = qmTag === 'QM-FITTED' || qmTag === 'QM-VALIDATED';
      const inRing = isInRingCentralBond(res.molecule, d.atoms);
      const card = document.createElement('div');
      card.className = 'bonded-card';
      card.classList.toggle('qm-refined', qmDone);
      card.classList.toggle('selected', state.selectedBonded?.key === key);
      const pClass = d.penalty < 10 ? 'pen-low' : d.penalty < 50 ? 'pen-mid' : 'pen-high';
      const warnClass = d.penalty > 50 ? 'warn' : '';
      const termsStr = d.terms.map((t) => `n=${t.n}: k=${t.kchi.toFixed(2)}, δ=${t.delta.toFixed(0)}°`).join('  |  ');
      const liveAng = computeDihedralAngleDeg(res.molecule, d.atoms);
      const pillText =
        qmTag === 'QM-FITTED'
          ? 'QM-REFINED · 0.0'
          : qmTag === 'QM-VALIDATED'
            ? 'QM-BOND · 0.0'
            : d.exact
              ? 'EXACT'
              : `PEN ${d.penalty.toFixed(1)}`;
      const sourceLine =
        qmTag === 'QM-FITTED'
          ? '<div class="bc-analog qm-ok">QM-fitted CHARMM36 Fourier terms · penalty → 0.0</div>'
          : qmTag === 'QM-VALIDATED'
            ? '<div class="bc-analog qm-ok">QM-validated via scanned central bond · penalty → 0.0</div>'
            : d.source_types
              ? `<div class="bc-analog">Analog ← ${d.source_types.join('–')}</div>`
              : '';
      const ringBadge = inRing
        ? '<span class="ring-tag" title="Central bond is inside a ring — 360° torsion scans are intended for rotatable bonds">in-ring</span>'
        : '';
      card.innerHTML = `
        <div class="bc-top">
          <span class="bc-types">${d.types.join(' – ')}</span>
          <span class="pen-pill ${pClass}">${pillText}</span>
        </div>
        <div class="bc-atoms">${d.atom_names.join('–')}${ringBadge} · φ = ${liveAng >= 0 ? '+' : ''}${liveAng.toFixed(1)}° · ${d.terms.length} term(s)</div>
        <div class="bc-vals">${termsStr}</div>
        ${sourceLine}
        <div class="bc-actions">
          <button class="qm-btn refine ${inRing ? 'in-ring-muted' : ''}" data-qm="refine" title="${inRing ? 'Rigid ring bond — prefer rotatable bonds for 360° QM scans' : 'Refit this rotatable torsion against QM (GFN2-xTB / ORCA)'}">Refine QM</button>
          <button class="qm-btn ${warnClass}" data-qm="orca">ORCA Scan</button>
          <button class="qm-btn ${warnClass}" data-qm="xtb">xTB Scan</button>
        </div>
      `;
      card.querySelector('[data-qm="refine"]').addEventListener('click', (e) => {
        e.stopPropagation();
        openRefineModal(d);
      });
      card.querySelector('[data-qm="orca"]').addEventListener('click', (e) => {
        e.stopPropagation();
        exportQmScan(d.atoms, d.types, 'orca');
      });
      card.querySelector('[data-qm="xtb"]').addEventListener('click', (e) => {
        e.stopPropagation();
        exportQmScan(d.atoms, d.types, 'xtb');
      });
      card.addEventListener('click', () => {
        setSelectedBonded({
          kind: 'dihedral',
          key,
          atoms: d.atoms,
          label: `φ = ${liveAng >= 0 ? '+' : ''}${liveAng.toFixed(1)}°`,
          detail: `${d.atom_names.join('–')} (${d.types.join('–')})`,
          penalty: d.penalty,
          dihedralObj: d,
        });
      });
      container.appendChild(card);
    }
  } else if (mode === 'angles') {
    const sorted = [...res.bonded.angles].sort((a, b) => b.penalty - a.penalty);
    for (const a of sorted) {
      const key = `ang:${a.atoms.join('-')}`;
      const card = document.createElement('div');
      card.className = 'bonded-card';
      card.classList.toggle('selected', state.selectedBonded?.key === key);
      const pClass = a.penalty < 10 ? 'pen-low' : a.penalty < 50 ? 'pen-mid' : 'pen-high';
      card.innerHTML = `
        <div class="bc-top">
          <span class="bc-types">${a.types.join(' – ')}</span>
          <span class="pen-pill ${pClass}">${a.exact ? 'EXACT' : `PEN ${a.penalty.toFixed(1)}`}</span>
        </div>
        <div class="bc-atoms">${a.atom_names.join('–')}</div>
        <div class="bc-vals">θ₀=${a.theta0.toFixed(1)}° · kθ=${a.ktheta.toFixed(1)}${a.kub > 0 ? ` · UB(${a.kub.toFixed(1)}, ${a.s0.toFixed(3)}Å)` : ''}</div>
        ${a.source_types ? `<div class="bc-analog">Analog ← ${a.source_types.join('–')}</div>` : ''}
      `;
      card.addEventListener('click', () => {
        setSelectedBonded({
          kind: 'angle',
          key,
          atoms: a.atoms,
          label: `θ₀ = ${a.theta0.toFixed(1)}°`,
          detail: `${a.atom_names.join('–')} · kθ=${a.ktheta.toFixed(1)}`,
          penalty: a.penalty,
        });
      });
      container.appendChild(card);
    }
  } else if (mode === 'bonds') {
    const sorted = [...res.bonded.bonds].sort((a, b) => b.penalty - a.penalty);
    for (const b of sorted) {
      const key = `bnd:${b.atoms.join('-')}`;
      const card = document.createElement('div');
      card.className = 'bonded-card';
      card.classList.toggle('selected', state.selectedBonded?.key === key);
      const pClass = b.penalty < 10 ? 'pen-low' : b.penalty < 50 ? 'pen-mid' : 'pen-high';
      card.innerHTML = `
        <div class="bc-top">
          <span class="bc-types">${b.types.join(' – ')}</span>
          <span class="pen-pill ${pClass}">${b.exact ? 'EXACT' : `PEN ${b.penalty.toFixed(1)}`}</span>
        </div>
        <div class="bc-atoms">${b.atom_names.join('–')}</div>
        <div class="bc-vals">b₀=${b.b0.toFixed(4)} Å · kb=${b.kb.toFixed(1)} kcal/mol/Å²</div>
        ${b.source_types ? `<div class="bc-analog">Analog ← ${b.source_types.join('–')}</div>` : ''}
      `;
      card.addEventListener('click', () => {
        setSelectedBonded({
          kind: 'bond',
          key,
          atoms: b.atoms,
          label: `b₀ = ${b.b0.toFixed(3)} Å`,
          detail: `${b.atom_names.join('–')} · kb=${b.kb.toFixed(1)}`,
          penalty: b.penalty,
        });
      });
      container.appendChild(card);
    }
  } else {
    for (const im of res.bonded.impropers) {
      const key = `imp:${im.atoms.join('-')}`;
      const card = document.createElement('div');
      card.className = 'bonded-card';
      card.classList.toggle('selected', state.selectedBonded?.key === key);
      const pClass = im.penalty < 10 ? 'pen-low' : im.penalty < 50 ? 'pen-mid' : 'pen-high';
      card.innerHTML = `
        <div class="bc-top">
          <span class="bc-types">${im.types.join(' – ')}</span>
          <span class="pen-pill ${pClass}">${im.exact ? 'EXACT' : `PEN ${im.penalty.toFixed(1)}`}</span>
        </div>
        <div class="bc-atoms">Planar sp² center: ${im.atom_names.join(' ')}</div>
        <div class="bc-vals">kψ=${im.kpsi.toFixed(1)} · ψ₀=${im.psi0.toFixed(1)}°</div>
      `;
      card.addEventListener('click', () => {
        setSelectedBonded({
          kind: 'improper',
          key,
          atoms: im.atoms,
          label: `ψ₀ = ${im.psi0.toFixed(1)}°`,
          detail: `Planar center ${im.atom_names[0]} (${im.types.join('–')})`,
          penalty: im.penalty,
        });
      });
      container.appendChild(card);
    }
  }
}

function computeDihedralAngleDeg(mol, atoms4) {
  const [i, j, k, l] = atoms4;
  const p0 = mol.atoms[i], p1 = mol.atoms[j], p2 = mol.atoms[k], p3 = mol.atoms[l];
  if (!p0 || !p1 || !p2 || !p3) return 0;
  const b0 = [p0.x - p1.x, p0.y - p1.y, p0.z - p1.z];
  const b1 = [p2.x - p1.x, p2.y - p1.y, p2.z - p1.z];
  const b2 = [p3.x - p2.x, p3.y - p2.y, p3.z - p2.z];
  const len = Math.hypot(b1[0], b1[1], b1[2]) || 1e-8;
  const u1 = [b1[0] / len, b1[1] / len, b1[2] / len];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const d0 = dot(b0, u1), d2 = dot(b2, u1);
  const v = [b0[0] - d0 * u1[0], b0[1] - d0 * u1[1], b0[2] - d0 * u1[2]];
  const w = [b2[0] - d2 * u1[0], b2[1] - d2 * u1[1], b2[2] - d2 * u1[2]];
  return (Math.atan2(dot(cross(u1, v), w), dot(v, w)) * 180) / Math.PI;
}

function exportFilename(molName, fmt, ext) {
  if (fmt === 'charmm_prm') return `${molName}_charmm.prm`;
  if (fmt === 'gromacs_top_snippet') return `${molName}_topol.top`;
  return `${molName}.${ext}`;
}

function renderExportCode(res) {
  if (!res) return;
  const text = res.outputs[state.activeExportFmt] || '';
  document.getElementById('code-viewer').textContent = text;
  const lines = text.split('\n').length;
  const suffix = state.lastRefineReport ? ' · QM-Refined' : '';
  const fname = exportFilename(res.molecule.name, state.activeExportFmt, state.activeExportExt);
  document.getElementById('export-meta').textContent =
    `${fname} · ${lines} lines${suffix}`;

  const banner = document.getElementById('export-refined-banner');
  if (banner) {
    const rep = state.lastRefineReport;
    if (rep) {
      banner.classList.remove('hidden');
      const dirHint = state.lastRefineSavedDir
        ? `<div class="mono" style="font-size:10px;opacity:0.88;margin-top:2px;word-break:break-all">Saved: ${escapeHtml(state.lastRefineSavedDir)}</div>`
        : '';
      banner.innerHTML = `<div><div>QM-Refined <strong>${escapeHtml(rep.dihedral_names.join('–'))}</strong> · RMSE ${rep.rmse_before_kcal.toFixed(2)} → ${rep.rmse_after_kcal.toFixed(2)} kcal/mol</div>${dirHint}</div><span class="mono" style="flex-shrink:0">ZIP incl. CSV${rep.raw_scan_log ? ' + log' : ''}</span>`;
    } else {
      banner.classList.add('hidden');
    }
  }
}

function buildRefineCurveCsv(rep) {
  const rows = ['angle_deg,qm_target_kcal,mm_before_kcal,mm_after_kcal'];
  for (const p of rep.curve || []) {
    rows.push(
      `${p.angle_deg.toFixed(2)},${p.target_kcal.toFixed(4)},${p.mm_before_kcal.toFixed(4)},${p.mm_after_kcal.toFixed(4)}`
    );
  }
  return rows.join('\n') + '\n';
}

function downloadCurrentTopologyZip() {
  if (!state.result) return;
  const n = state.result.molecule.name;
  const o = state.result.outputs;
  const entries = [
    { name: `${n}.str`, content: o.charmm_str },
    { name: `${n}.rtf`, content: o.charmm_rtf },
    { name: `${n}_charmm.prm`, content: o.charmm_prm },
    { name: `${n}.pdb`, content: o.charmm_pdb },
    { name: `${n}.kekule.mol2`, content: o.cgenff_mol2 },
    { name: `${n}.itp`, content: o.gromacs_itp },
    { name: `${n}.prm`, content: o.gromacs_prm },
    { name: `${n}.gro`, content: o.gromacs_gro },
    { name: `${n}_topol.top`, content: o.gromacs_top_snippet },
    { name: `${n}.xml`, content: o.openmm_xml },
  ];
  const rep = state.lastRefineReport;
  if (rep) {
    const tag = rep.dihedral_names.join('-');
    entries.push(
      { name: `${n}_qm_fit_${tag}.csv`, content: buildRefineCurveCsv(rep) },
      { name: `${n}_qm_refinement_report.json`, content: JSON.stringify(rep, null, 2) }
    );
    if (rep.raw_scan_log) {
      entries.push({ name: `${n}_${tag}_xtbscan.log`, content: rep.raw_scan_log });
    }
  }
  const blob = buildZipBlob(entries);
  downloadBlob(rep ? `${n}_kekule_qm_refined.zip` : `${n}_kekule_ff.zip`, blob);
}

// =========================================================================
// 60FPS MOTION GRAPHICS RENDER LOOP (3D ORBIT & 2D SKELETAL DIAGRAM)
// =========================================================================
function renderLoop(now) {
  state.elapsedGlobal = now * 0.001;

  if (state.playing && state.result) {
    const dur = STAGE_DURATION_MS / Math.max(0.25, state.speed);
    const dt = now - state.stageStartTime;
    state.stageProgress = Math.min(1, dt / dur);
    if (dt >= dur) {
      if (state.currentStage < 7) {
        state.completedUpTo = Math.max(state.completedUpTo, state.currentStage);
        state.currentStage += 1;
        state.stageProgress = 0;
        state.stageStartTime = now;
      } else {
        state.playing = false;
        state.stageProgress = 1;
        state.completedUpTo = 7;
      }
    }
    syncStageHUD();
  }

  if (state.viewMode === '3d' && state.turntable && !state.dragging) {
    state.rotY += 0.0042;
  }

  drawScene();
  if (state.currentStage >= 6 && state.highlightedDihedral) {
    drawFourierOscilloscope(state.highlightedDihedral, state.elapsedGlobal);
  }

  requestAnimationFrame(renderLoop);
}

function springOut(t) {
  if (t <= 0) return 0;
  if (t >= 1) return 1;
  return 1 - Math.pow(2, -10 * t) * Math.cos((t * 10 - 0.75) * ((2 * Math.PI) / 3));
}

function easeOutCubic(t) {
  return 1 - Math.pow(1 - Math.max(0, Math.min(1, t)), 3);
}

function getThemePalette(isLight) {
  if (isLight) {
    return {
      isLight: true,
      elemColors: ELEMENT_COLORS_LIGHT,
      gridDot: 'rgba(15, 23, 42, 0.09)',
      bondDefault: 'rgba(30, 41, 59, 0.78)',
      bondStage1: 'rgba(0, 113, 227, 0.85)',
      bondArom: 'rgba(180, 83, 9, 0.90)',
      bondExact: 'rgba(21, 128, 61, 0.85)',
      bondAnalog: 'rgba(217, 119, 6, 0.92)',
      ringFillArom: (a) => `rgba(217, 119, 6, ${(0.12 * a).toFixed(3)})`,
      ringFillAliph: (a) => `rgba(3, 105, 161, ${(0.11 * a).toFixed(3)})`,
      ringDashArom: (a) => `rgba(180, 83, 9, ${(0.78 * a).toFixed(3)})`,
      ringDashRest: 'rgba(180, 83, 9, 0.62)',
      ringLabelArom: '#92400e',
      ringLabelAliph: '#0369a1',
      sonarStroke: (a) => `rgba(0, 113, 227, ${(0.75 * a).toFixed(3)})`,
      piPhoton: '#d97706',
      torsionGlow: (a) => `rgba(217, 119, 6, ${(0.45 * a).toFixed(3)})`,
      bciParticleExact: '#0071e3',
      bciParticleAnalog: '#d97706',
      tagBg: 'rgba(255, 255, 255, 0.94)',
      tagText: '#111827',
      tagShadow: 'rgba(15, 23, 42, 0.14)',
      haloClear: 'rgba(248, 250, 253, 0.94)',
      canvasAccentBlue: '#0071e3',
      canvasAccentRed: '#dc2626',
      canvasAccentPurple: '#7c3aed',
      lphBeamStart: 'rgba(5, 150, 105, 0.92)',
      lphBeamEnd: 'rgba(124, 58, 237, 0.95)',
    };
  }
  return {
    isLight: false,
    elemColors: ELEMENT_COLORS_DARK,
    gridDot: 'rgba(255, 255, 255, 0.06)',
    bondDefault: 'rgba(215, 226, 248, 0.50)',
    bondStage1: 'rgba(100, 210, 255, 0.78)',
    bondArom: 'rgba(255, 196, 61, 0.85)',
    bondExact: 'rgba(48, 209, 88, 0.80)',
    bondAnalog: 'rgba(255, 159, 10, 0.90)',
    ringFillArom: (a) => `rgba(255, 159, 10, ${(0.14 * a).toFixed(3)})`,
    ringFillAliph: (a) => `rgba(100, 210, 255, ${(0.13 * a).toFixed(3)})`,
    ringDashArom: (a) => `rgba(255, 196, 61, ${(0.88 * a).toFixed(3)})`,
    ringDashRest: 'rgba(255, 196, 61, 0.48)',
    ringLabelArom: 'rgba(255, 214, 102, 0.95)',
    ringLabelAliph: 'rgba(100, 210, 255, 0.90)',
    sonarStroke: (a) => `rgba(100, 210, 255, ${(0.75 * a).toFixed(3)})`,
    piPhoton: '#ffd60a',
    torsionGlow: (a) => `rgba(255, 159, 10, ${(0.72 * a).toFixed(3)})`,
    bciParticleExact: '#64d2ff',
    bciParticleAnalog: '#ff9f0a',
    tagBg: 'rgba(14, 16, 22, 0.84)',
    tagText: '#f5f5f7',
    tagShadow: 'rgba(0, 0, 0, 0.35)',
    haloClear: 'rgba(15, 17, 24, 0.92)',
    canvasAccentBlue: '#0a84ff',
    canvasAccentRed: '#ff453a',
    canvasAccentPurple: '#bf5af2',
    lphBeamStart: 'rgba(52, 211, 153, 0.92)',
    lphBeamEnd: 'rgba(191, 90, 242, 0.96)',
  };
}

function drawScene() {
  const rect = canvas.parentElement.getBoundingClientRect();
  const w = rect.width;
  const h = rect.height;
  ctx.clearRect(0, 0, w, h);

  const isLight = document.documentElement.dataset.theme === 'light';
  const pal = getThemePalette(isLight);
  drawSubtleGrid(w, h, pal);

  const res = state.result;
  if (!res) return;

  const mol = res.molecule;
  const stage = state.currentStage;
  const prog = state.stageProgress;
  const t = state.elapsedGlobal;
  const is2D = state.viewMode === '2d';

  const centerX = w * 0.5 + (is2D ? state.panX : 0);
  const centerY = h * 0.5 + (is2D ? state.panY : 0);

  // Project atoms (either clean PCA 2D plane or perspective 3D orbit)
  let proj;
  if (is2D) {
    const scale2d = Math.min(w, h) * 0.35 * state.zoom;
    proj = mol.atoms.map((a) => ({
      atom: a,
      sx: centerX + a.vis_x * scale2d,
      sy: centerY - a.vis_y * scale2d,
      depth: 0,
      persp: 1,
    }));
  } else {
    let cx = 0, cy = 0, cz = 0;
    let realCount = 0;
    for (const a of mol.atoms) {
      if (!a.is_lone_pair) {
        cx += a.x; cy += a.y; cz += a.z; realCount++;
      }
    }
    cx /= Math.max(1, realCount);
    cy /= Math.max(1, realCount);
    cz /= Math.max(1, realCount);

    let maxD = 1.0;
    for (const a of mol.atoms) {
      const d = Math.hypot(a.x - cx, a.y - cy, a.z - cz);
      if (d > maxD) maxD = d;
    }

    const scale = (Math.min(w, h) * 0.34 / maxD) * state.zoom;
    const cosY = Math.cos(state.rotY), sinY = Math.sin(state.rotY);
    const cosX = Math.cos(state.rotX), sinX = Math.sin(state.rotX);

    proj = mol.atoms.map((a) => {
      const dx = a.x - cx;
      const dy = a.y - cy;
      const dz = a.z - cz;
      const x1 = dx * cosY + dz * sinY;
      const z1 = -dx * sinY + dz * cosY;
      const y2 = dy * cosX - z1 * sinX;
      const z2 = dy * sinX + z1 * cosX;
      const persp = 1 / (1 - z2 * 0.032);
      return {
        atom: a,
        sx: centerX + x1 * scale * persp,
        sy: centerY - y2 * scale * persp,
        depth: z2,
        persp,
      };
    });
  }
  state.projectedAtoms = proj;

  // Build ring-centroid lookup for inward-oriented double bonds in 2D Diagram mode
  const bondRingCenter = new Map();
  const ringCentroids = res.rings.map((ring) => {
    let rcx = 0, rcy = 0;
    for (const aIdx of ring.atoms) {
      rcx += proj[aIdx].sx;
      rcy += proj[aIdx].sy;
    }
    rcx /= Math.max(1, ring.atoms.length);
    rcy /= Math.max(1, ring.atoms.length);
    for (const bIdx of ring.bonds) {
      bondRingCenter.set(bIdx, { x: rcx, y: rcy });
    }
    return { x: rcx, y: rcy };
  });

  // STAGE 7: Subtle synthesis completion radial aura
  if (stage === 7) {
    const pulse = easeOutCubic(prog);
    const r = Math.min(w, h) * (0.28 + 0.14 * pulse);
    const grad = ctx.createRadialGradient(centerX, centerY, 10, centerX, centerY, r);
    const greenA = isLight ? 0.11 : 0.18;
    const blueA = isLight ? 0.07 : 0.10;
    grad.addColorStop(0, `rgba(48, 209, 88, ${(greenA * (1 - pulse * 0.5)).toFixed(3)})`);
    grad.addColorStop(0.6, `rgba(10, 132, 255, ${(blueA * (1 - pulse * 0.4)).toFixed(3)})`);
    grad.addColorStop(1, 'rgba(0, 0, 0, 0)');
    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.arc(centerX, centerY, r, 0, Math.PI * 2);
    ctx.fill();
  }

  // STAGE 2+: Ring Perception Polygons, High-Contrast Aromatic Halo & Sonar Waves
  if (stage >= 2) {
    const ringAlpha = stage === 2 ? easeOutCubic(prog) : 1;
    res.rings.forEach((ring, rIdx) => {
      if (ring.atoms.length < 3) return;
      const { x: rcx, y: rcy } = ringCentroids[rIdx];

      ctx.beginPath();
      ring.atoms.forEach((aIdx, i) => {
        const p = proj[aIdx];
        if (i === 0) ctx.moveTo(p.sx, p.sy);
        else ctx.lineTo(p.sx, p.sy);
      });
      ctx.closePath();

      const isArom = stage >= 3 && ring.is_aromatic;
      ctx.fillStyle = isArom ? pal.ringFillArom(ringAlpha) : pal.ringFillAliph(ringAlpha);
      ctx.fill();

      // Stage 2 sonar ripple
      if (stage === 2) {
        const sonarR = 14 + prog * 68;
        ctx.strokeStyle = pal.sonarStroke(1 - prog);
        ctx.lineWidth = 2;
        ctx.beginPath();
        ctx.arc(rcx, rcy, sonarR, 0, Math.PI * 2);
        ctx.stroke();
      }

      // Stage 3+: High-contrast aromatic pi-ring circle (now crystal-clear on BOTH Light & Dark!)
      if (isArom) {
        const ringRad =
          (ring.atoms.reduce((acc, id) => acc + Math.hypot(proj[id].sx - rcx, proj[id].sy - rcy), 0) /
            ring.atoms.length) *
          0.56;
        ctx.save();
        ctx.strokeStyle = stage === 3 ? pal.ringDashArom(easeOutCubic(prog)) : pal.ringDashRest;
        ctx.lineWidth = stage === 3 ? 2.4 : isLight ? 1.8 : 1.5;
        ctx.setLineDash([5, 4]);
        ctx.lineDashOffset = -t * 28;
        ctx.beginPath();
        ctx.arc(rcx, rcy, ringRad, 0, Math.PI * 2);
        ctx.stroke();
        ctx.restore();

        if (stage === 3) {
          for (let e = 0; e < 6; e++) {
            const ang = t * 2.4 + (e * Math.PI * 2) / 6;
            const ex = rcx + Math.cos(ang) * ringRad;
            const ey = rcy + Math.sin(ang) * ringRad;
            ctx.fillStyle = pal.piPhoton;
            ctx.beginPath();
            ctx.arc(ex, ey, 3.4, 0, Math.PI * 2);
            ctx.fill();
          }
        }
      }

      // High-contrast ring badge pill
      ctx.font = '700 12px "SF Mono", monospace';
      ctx.textAlign = 'center';
      ctx.fillStyle = isArom ? pal.ringLabelArom : pal.ringLabelAliph;
      ctx.fillText(isArom ? `${ring.size}-ring · 6π` : `${ring.size}-ring`, rcx, rcy + 4);
    });
  }

  // Build active bonded focus lookup set (when user clicks any Bond / Angle / Dihedral / Improper / φ-ψ Torsion)
  const focusSel = state.selectedBonded;
  const focusAtomSet = focusSel ? new Set(focusSel.atoms) : null;

  // STAGE 6+ subtle ambient featured dihedral glow (only when NO explicit bonded selection is active)
  if (!focusSel && stage >= 6 && state.highlightedDihedral) {
    const [i0, i1, i2, i3] = state.highlightedDihedral.atoms;
    if (proj[i0] && proj[i1] && proj[i2] && proj[i3]) {
      const glow = stage === 6 ? 0.72 + 0.28 * Math.sin(t * 6) : 0.42;
      ctx.save();
      ctx.strokeStyle = pal.torsionGlow(glow);
      ctx.lineWidth = is2D ? 9 : 8;
      ctx.lineCap = 'round';
      ctx.lineJoin = 'round';
      ctx.beginPath();
      ctx.moveTo(proj[i0].sx, proj[i0].sy);
      ctx.lineTo(proj[i1].sx, proj[i1].sy);
      ctx.lineTo(proj[i2].sx, proj[i2].sy);
      ctx.lineTo(proj[i3].sx, proj[i3].sy);
      ctx.stroke();
      ctx.restore();
    }
  }

  // STAGE 5+ in 2D Mode: Subtle watercolor electrostatic halos behind atoms
  if (is2D && stage >= 5) {
    const blend = stage === 5 ? easeOutCubic(prog) : 0.78;
    for (const p of proj) {
      const a = p.atom;
      if (a.is_lone_pair || (a.element === 'H' && !state.showLabels)) continue;
      if (Math.abs(a.partial_charge) < 0.06) continue;
      const haloR = (a.element === 'H' ? 14 : 24) + Math.min(18, Math.abs(a.partial_charge) * 26);
      const col = a.partial_charge > 0
        ? `rgba(10, 132, 255, ${(0.22 * blend).toFixed(3)})`
        : `rgba(220, 38, 38, ${(0.22 * blend).toFixed(3)})`;
      const g = ctx.createRadialGradient(p.sx, p.sy, 2, p.sx, p.sy, haloR);
      g.addColorStop(0, col);
      g.addColorStop(1, 'rgba(0,0,0,0)');
      ctx.fillStyle = g;
      ctx.beginPath();
      ctx.arc(p.sx, p.sy, haloR, 0, Math.PI * 2);
      ctx.fill();
    }
  }

  // Draw Bonds
  const bondsSorted = mol.bonds
    .map((b) => ({
      b,
      depth: (proj[b.a].depth + proj[b.b].depth) * 0.5,
    }))
    .sort((x, y) => x.depth - y.depth);

  for (let idx = 0; idx < bondsSorted.length; idx++) {
    const { b } = bondsSorted[idx];
    const atomA = mol.atoms[b.a];
    const atomB = mol.atoms[b.b];

    // In 2D Skeletal Mode when Labels are off, hide nonpolar C-H sticks for pure ChemDraw skeletal elegance
    if (
      is2D &&
      !state.showLabels &&
      ((atomA.element === 'H' && atomB.element === 'C') ||
        (atomB.element === 'H' && atomA.element === 'C'))
    ) {
      continue;
    }

    const pa = proj[b.a];
    const pb = proj[b.b];
    const bondT =
      stage === 1
        ? easeOutCubic(prog * 1.4 - (idx / Math.max(1, bondsSorted.length)) * 0.4)
        : 1;
    if (bondT <= 0.01) continue;

    const ex = pa.sx + (pb.sx - pa.sx) * bondT;
    const ey = pa.sy + (pb.sy - pa.sy) * bondT;

    const dx = pb.sx - pa.sx;
    const dy = pb.sy - pa.sy;
    const len = Math.hypot(dx, dy) || 1;
    let nx = -dy / len;
    let ny = dx / len;

    const useKekule = stage >= 3 && (stage > 3 || prog > 0.38);
    const order = useKekule ? b.kekule_order : b.input_order;

    let strokeColor = pal.bondDefault;
    if (stage === 1) strokeColor = pal.bondStage1;
    if (stage === 3 && b.is_aromatic) strokeColor = pal.bondArom;
    if (stage === 6) {
      const assigned = res.bonded.bonds[b.index];
      if (assigned) {
        strokeColor = assigned.exact ? pal.bondExact : pal.bondAnalog;
      }
    }

    // Subtle lighter tone for C-H sticks in 2D mode
    const isCH =
      (atomA.element === 'H' && atomB.element === 'C') ||
      (atomB.element === 'H' && atomA.element === 'C');

    ctx.strokeStyle = strokeColor;
    ctx.lineCap = 'round';
    const bondInFocus = focusAtomSet ? (focusAtomSet.has(b.a) && focusAtomSet.has(b.b)) : true;
    if (focusAtomSet && !bondInFocus) {
      ctx.globalAlpha = 0.22;
    } else if (is2D && isCH) {
      ctx.globalAlpha = 0.48;
    }

    if (order === 'Double') {
      const rc = bondRingCenter.get(b.index);
      if (is2D && rc) {
        // ACS-style inward-offset double bond for rings!
        const mx = (pa.sx + pb.sx) * 0.5;
        const my = (pa.sy + pb.sy) * 0.5;
        const dot = (rc.x - mx) * nx + (rc.y - my) * ny;
        if (dot < 0) {
          nx = -nx;
          ny = -ny;
        }
        ctx.lineWidth = 2.6;
        ctx.beginPath();
        ctx.moveTo(pa.sx, pa.sy);
        ctx.lineTo(ex, ey);
        ctx.stroke();

        // Inner parallel bar shortened by 14% at each end
        const off = 5.5;
        const inset = 0.14;
        const ix0 = pa.sx + dx * inset + nx * off;
        const iy0 = pa.sy + dy * inset + ny * off;
        const ix1 = pa.sx + dx * (bondT * (1 - inset)) + nx * off;
        const iy1 = pa.sy + dy * (bondT * (1 - inset)) + ny * off;
        ctx.lineWidth = 2.2;
        ctx.beginPath();
        ctx.moveTo(ix0, iy0);
        ctx.lineTo(ix1, iy1);
        ctx.stroke();
      } else {
        const off = is2D ? 3.5 : 3.2;
        ctx.lineWidth = is2D ? 2.4 : 2.3;
        ctx.beginPath();
        ctx.moveTo(pa.sx + nx * off, pa.sy + ny * off);
        ctx.lineTo(ex + nx * off, ey + ny * off);
        ctx.moveTo(pa.sx - nx * off, pa.sy - ny * off);
        ctx.lineTo(ex - nx * off, ey - ny * off);
        ctx.stroke();
      }
    } else if (order === 'Triple') {
      const off = 4.4;
      ctx.lineWidth = 2.0;
      for (const s of [-1, 0, 1]) {
        ctx.beginPath();
        ctx.moveTo(pa.sx + nx * off * s, pa.sy + ny * off * s);
        ctx.lineTo(ex + nx * off * s, ey + ny * off * s);
        ctx.stroke();
      }
    } else if (order === 'Aromatic') {
      ctx.lineWidth = 2.6;
      ctx.beginPath();
      ctx.moveTo(pa.sx, pa.sy);
      ctx.lineTo(ex, ey);
      ctx.stroke();
      ctx.save();
      ctx.setLineDash([4, 4]);
      ctx.lineWidth = 1.6;
      ctx.beginPath();
      ctx.moveTo(pa.sx + nx * 3.8, pa.sy + ny * 3.8);
      ctx.lineTo(ex + nx * 3.8, ey + ny * 3.8);
      ctx.stroke();
      ctx.restore();
    } else {
      ctx.lineWidth = is2D ? (isCH ? 1.8 : 2.6) : 2.8;
      ctx.beginPath();
      ctx.moveTo(pa.sx, pa.sy);
      ctx.lineTo(ex, ey);
      ctx.stroke();
    }
    ctx.globalAlpha = 1;

    // STAGE 5: BCI Charge-Flow Particles along bonds
    if (stage === 5) {
      const contrib = res.charges.contributions[b.index];
      if (contrib && Math.abs(contrib.delta_q_on_a) > 0.008) {
        const dir = contrib.delta_q_on_a < 0 ? -1 : 1;
        const speed = 0.65 + Math.min(1.4, Math.abs(contrib.delta_q_on_a) * 3.5);
        for (let k = 0; k < 2; k++) {
          let u = (t * speed + k * 0.5) % 1;
          if (dir < 0) u = 1 - u;
          const px = pa.sx + dx * u;
          const py = pa.sy + dy * u;
          ctx.fillStyle = contrib.penalty > 0.5 ? pal.bciParticleAnalog : pal.bciParticleExact;
          ctx.beginPath();
          ctx.arc(px, py, 3.0, 0, Math.PI * 2);
          ctx.fill();
        }
      }
    }
  }

  // STAGE 4+: Halogen σ-Hole Collinear LPH Beams
  if (stage >= 4) {
    const lpAnim = stage === 4 ? springOut(Math.max(0, (prog - 0.25) / 0.75)) : 1;
    for (const lp of mol.atoms) {
      if (!lp.is_lone_pair || !lp.lone_pair_spec) continue;
      const hostP = proj[lp.lone_pair_spec.host_index];
      const lpP = proj[lp.index];
      const tx = hostP.sx + (lpP.sx - hostP.sx) * lpAnim;
      const ty = hostP.sy + (lpP.sy - hostP.sy) * lpAnim;

      const grad = ctx.createLinearGradient(hostP.sx, hostP.sy, tx, ty);
      grad.addColorStop(0, pal.lphBeamStart);
      grad.addColorStop(1, pal.lphBeamEnd);
      ctx.save();
      ctx.strokeStyle = grad;
      ctx.lineWidth = 3.0;
      ctx.setLineDash([5, 3]);
      ctx.lineDashOffset = -t * 24;
      ctx.beginPath();
      ctx.moveTo(hostP.sx, hostP.sy);
      ctx.lineTo(tx, ty);
      ctx.stroke();
      ctx.restore();

      const haloR = (10 + 3 * Math.sin(t * 5)) * lpAnim;
      const hGrad = ctx.createRadialGradient(tx, ty, 1, tx, ty, haloR * 2.2);
      hGrad.addColorStop(0, isLight ? 'rgba(124, 58, 237, 0.45)' : 'rgba(191, 90, 242, 0.75)');
      hGrad.addColorStop(0.5, isLight ? 'rgba(0, 113, 227, 0.20)' : 'rgba(100, 210, 255, 0.35)');
      hGrad.addColorStop(1, 'rgba(100, 210, 255, 0)');
      ctx.fillStyle = hGrad;
      ctx.beginPath();
      ctx.arc(tx, ty, haloR * 2.2, 0, Math.PI * 2);
      ctx.fill();
    }
  }

  // Draw Ultra-Vivid Bonded Parameter Highlight UNDER atoms (neon ribbons, angle sector, planarity triangle)
  if (focusSel) {
    drawSelectedBondedHighlightUnder(proj, mol, focusSel, t, pal);
  }

  // Draw Atoms: 2D Skeletal Publication Style vs 3D Glassy Spheres
  if (is2D) {
    drawAtoms2DSkeletal(proj, mol, stage, prog, pal, focusAtomSet);
  } else {
    drawAtoms3DSpheres(proj, mol, stage, prog, pal, focusAtomSet);
  }

  // Draw On-Canvas Rotatable Torsion Overlay (φ, ψ, χ) & Bonded Highlight Badges ABOVE atoms
  state.torsionHitboxes = [];
  if (state.showTorsions && !focusSel && stage >= 4 && res.rotatable_torsions && res.rotatable_torsions.length > 0) {
    drawRotatableTorsionsOverlay(proj, res, t, pal, focusSel);
  }
  if (focusSel) {
    drawSelectedBondedHighlightOver(proj, mol, focusSel, t, pal);
  }
}

function drawGlowingRibbonPath(pts, colorOuter, colorMid, colorCore, t, widthScale = 1.0) {
  if (pts.length < 2) return;
  const pulse = 0.84 + 0.16 * Math.sin(t * 6.5);
  ctx.save();
  ctx.lineCap = 'round';
  ctx.lineJoin = 'round';

  // Layer 1: Wide outer neon halo
  ctx.shadowColor = colorOuter;
  ctx.shadowBlur = 22 * pulse;
  ctx.strokeStyle = colorOuter;
  ctx.lineWidth = 22 * widthScale * pulse;
  ctx.beginPath();
  pts.forEach((p, idx) => (idx === 0 ? ctx.moveTo(p.sx, p.sy) : ctx.lineTo(p.sx, p.sy)));
  ctx.stroke();

  // Layer 2: Crisp vivid mid ribbon
  ctx.shadowBlur = 10;
  ctx.strokeStyle = colorMid;
  ctx.lineWidth = 10.5 * widthScale;
  ctx.beginPath();
  pts.forEach((p, idx) => (idx === 0 ? ctx.moveTo(p.sx, p.sy) : ctx.lineTo(p.sx, p.sy)));
  ctx.stroke();

  // Layer 3: Hot bright inner core
  ctx.shadowBlur = 0;
  ctx.strokeStyle = colorCore;
  ctx.lineWidth = 3.8 * widthScale;
  ctx.beginPath();
  pts.forEach((p, idx) => (idx === 0 ? ctx.moveTo(p.sx, p.sy) : ctx.lineTo(p.sx, p.sy)));
  ctx.stroke();

  // Layer 4: Animated flowing energy dashes
  ctx.strokeStyle = '#ffffff';
  ctx.lineWidth = 2.0;
  ctx.setLineDash([7, 9]);
  ctx.lineDashOffset = -t * 42;
  ctx.beginPath();
  pts.forEach((p, idx) => (idx === 0 ? ctx.moveTo(p.sx, p.sy) : ctx.lineTo(p.sx, p.sy)));
  ctx.stroke();

  ctx.restore();
}

function drawSelectedBondedHighlightUnder(proj, mol, sel, t, pal) {
  const pts = sel.atoms.map((idx) => proj[idx]).filter(Boolean);
  if (pts.length < 2) return;

  if (sel.kind === 'bond' && pts.length >= 2) {
    drawGlowingRibbonPath(
      [pts[0], pts[1]],
      'rgba(10, 132, 255, 0.42)',
      'rgba(56, 189, 248, 0.88)',
      '#e0f2fe',
      t,
      1.05
    );
  } else if (sel.kind === 'angle' && pts.length >= 3) {
    // Draw translucent glowing angle sector wedge at vertex pts[1]
    const v = pts[1], a = pts[0], b = pts[2];
    const ang1 = Math.atan2(a.sy - v.sy, a.sx - v.sx);
    const ang2 = Math.atan2(b.sy - v.sy, b.sx - v.sx);
    let diff = ang2 - ang1;
    while (diff > Math.PI) diff -= Math.PI * 2;
    while (diff < -Math.PI) diff += Math.PI * 2;
    const rad = Math.max(22, Math.min(46, Math.min(Math.hypot(a.sx - v.sx, a.sy - v.sy), Math.hypot(b.sx - v.sx, b.sy - v.sy)) * 0.55));
    ctx.save();
    ctx.fillStyle = pal.isLight ? 'rgba(0, 113, 227, 0.24)' : 'rgba(100, 210, 255, 0.28)';
    ctx.beginPath();
    ctx.moveTo(v.sx, v.sy);
    ctx.arc(v.sx, v.sy, rad, ang1, ang1 + diff, diff < 0);
    ctx.closePath();
    ctx.fill();
    ctx.strokeStyle = '#38bdf8';
    ctx.lineWidth = 3.0;
    ctx.beginPath();
    ctx.arc(v.sx, v.sy, rad, ang1, ang1 + diff, diff < 0);
    ctx.stroke();
    ctx.restore();

    drawGlowingRibbonPath(
      [pts[0], pts[1], pts[2]],
      'rgba(14, 165, 233, 0.42)',
      'rgba(56, 189, 248, 0.90)',
      '#ffffff',
      t,
      1.0
    );
  } else if (sel.kind === 'dihedral' && pts.length >= 4) {
    // Full 4-atom path in electric amber/gold + central bond extra intense magenta-orange!
    drawGlowingRibbonPath(
      [pts[0], pts[1], pts[2], pts[3]],
      'rgba(255, 159, 10, 0.42)',
      'rgba(255, 159, 10, 0.92)',
      '#fff7ed',
      t,
      1.0
    );
    drawGlowingRibbonPath(
      [pts[1], pts[2]],
      'rgba(255, 55, 95, 0.52)',
      'rgba(255, 55, 95, 0.95)',
      '#ffffff',
      t,
      1.2
    );
  } else if (sel.kind === 'improper' && pts.length >= 4) {
    // Shaded planarity triangle connecting flanking atoms pts[1], pts[2], pts[3] around center pts[0]
    ctx.save();
    ctx.fillStyle = 'rgba(191, 90, 242, 0.24)';
    ctx.strokeStyle = 'rgba(191, 90, 242, 0.92)';
    ctx.lineWidth = 2.6;
    ctx.setLineDash([6, 4]);
    ctx.beginPath();
    ctx.moveTo(pts[1].sx, pts[1].sy);
    ctx.lineTo(pts[2].sx, pts[2].sy);
    ctx.lineTo(pts[3].sx, pts[3].sy);
    ctx.closePath();
    ctx.fill();
    ctx.stroke();
    ctx.restore();
    for (let k = 1; k <= 3; k++) {
      drawGlowingRibbonPath(
        [pts[0], pts[k]],
        'rgba(191, 90, 242, 0.36)',
        'rgba(191, 90, 242, 0.88)',
        '#f5f3ff',
        t,
        0.85
      );
    }
  }
}

function drawSelectedBondedHighlightOver(proj, mol, sel, t, pal) {
  const pts = sel.atoms.map((idx) => proj[idx]).filter(Boolean);
  if (pts.length < 2) return;
  const pulse = 1 + 0.14 * Math.sin(t * 7);
  const accent =
    sel.kind === 'dihedral'
      ? '#ff9f0a'
      : sel.kind === 'improper'
        ? '#bf5af2'
        : '#0a84ff';

  // Pulsing concentric target rings + crisp index badges (1, 2, 3, 4) on involved atoms
  pts.forEach((p, idx) => {
    ctx.save();
    ctx.strokeStyle = accent;
    ctx.lineWidth = 2.8;
    ctx.shadowColor = accent;
    ctx.shadowBlur = 12;
    ctx.beginPath();
    ctx.arc(p.sx, p.sy, 19 * pulse, 0, Math.PI * 2);
    ctx.stroke();

    // Outer subtle second pulse ring
    ctx.globalAlpha = 0.45;
    ctx.lineWidth = 1.4;
    ctx.beginPath();
    ctx.arc(p.sx, p.sy, 26 * pulse, 0, Math.PI * 2);
    ctx.stroke();
    ctx.globalAlpha = 1;

    // Role index badge (1..4) at top-right of atom
    const bx = p.sx + 17;
    const by = p.sy - 17;
    ctx.shadowBlur = 6;
    ctx.fillStyle = accent;
    ctx.beginPath();
    ctx.arc(bx, by, 10, 0, Math.PI * 2);
    ctx.fill();
    ctx.shadowBlur = 0;
    ctx.fillStyle = '#ffffff';
    ctx.font = '800 11px "SF Mono", monospace';
    ctx.textAlign = 'center';
    ctx.fillText(String(idx + 1), bx, by + 3.8);
    ctx.restore();
  });

  // Curved torsion rotation arrow around central bond j-k for Dihedrals!
  if (sel.kind === 'dihedral' && pts.length >= 4) {
    drawTorsionCurvedArrow(pts[1], pts[2], '#ff375f', '#ff9f0a', t, true);
  }

  // Prominent floating parameter callout pill at geometric anchor
  let anchorX = 0, anchorY = 0;
  if (sel.kind === 'dihedral' && pts.length >= 4) {
    anchorX = (pts[1].sx + pts[2].sx) * 0.5;
    anchorY = (pts[1].sy + pts[2].sy) * 0.5 - 32;
  } else if (sel.kind === 'angle' && pts.length >= 3) {
    anchorX = pts[1].sx;
    anchorY = pts[1].sy - 34;
  } else if (sel.kind === 'bond' && pts.length >= 2) {
    anchorX = (pts[0].sx + pts[1].sx) * 0.5;
    anchorY = (pts[0].sy + pts[1].sy) * 0.5 - 28;
  } else {
    anchorX = pts[0].sx;
    anchorY = pts[0].sy - 34;
  }

  drawCalloutPill(anchorX, anchorY, sel.label, accent, pal);
}

function drawTorsionCurvedArrow(p1, p2, col1, col2, t, bold = false) {
  const mx = (p1.sx + p2.sx) * 0.5;
  const my = (p1.sy + p2.sy) * 0.5;
  const ang = Math.atan2(p2.sy - p1.sy, p2.sx - p1.sx);
  const rx = bold ? 11 : 7.5;
  const ry = bold ? 22 : 15;

  ctx.save();
  ctx.translate(mx, my);
  ctx.rotate(ang);

  const grad = ctx.createLinearGradient(0, -ry, 0, ry);
  grad.addColorStop(0, col1);
  grad.addColorStop(1, col2);
  ctx.strokeStyle = grad;
  ctx.lineWidth = bold ? 3.0 : 2.0;
  if (bold) {
    ctx.shadowColor = col1;
    ctx.shadowBlur = 10;
  }

  // Draw elliptical curved arc looping around the central bond axis
  const startA = -Math.PI * 0.72;
  const endA = Math.PI * 0.72;
  ctx.beginPath();
  ctx.ellipse(0, 0, rx, ry, 0, startA, endA);
  ctx.stroke();

  // Arrowhead at endA
  const ax = Math.cos(endA) * rx;
  const ay = Math.sin(endA) * ry;
  const tx = -Math.sin(endA) * rx;
  const ty = Math.cos(endA) * ry;
  const tang = Math.atan2(ty, tx);
  const hs = bold ? 7.5 : 5.5;
  ctx.fillStyle = col2;
  ctx.beginPath();
  ctx.moveTo(ax, ay);
  ctx.lineTo(ax - hs * Math.cos(tang - 0.55), ay - hs * Math.sin(tang - 0.55));
  ctx.lineTo(ax - hs * Math.cos(tang + 0.55), ay - hs * Math.sin(tang + 0.55));
  ctx.closePath();
  ctx.fill();

  ctx.restore();
}

function drawRotatableTorsionsOverlay(proj, res, t, pal, focusSel) {
  for (const tor of res.rotatable_torsions) {
    const p1 = proj[tor.atoms[1]];
    const p2 = proj[tor.atoms[2]];
    if (!p1 || !p2) continue;
    const key = `tor:${tor.atoms.join('-')}`;
    const isFocused = focusSel && focusSel.key === key;
    if (isFocused) continue; // Already drawn with ultra-vivid highlight!

    const mx = (p1.sx + p2.sx) * 0.5;
    const my = (p1.sy + p2.sy) * 0.5;
    const dx = p2.sx - p1.sx;
    const dy = p2.sy - p1.sy;
    const len = Math.hypot(dx, dy) || 1;
    const nx = -dy / len;
    const ny = dx / len;

    drawTorsionCurvedArrow(
      p1,
      p2,
      pal.isLight ? 'rgba(124, 58, 237, 0.85)' : 'rgba(191, 90, 242, 0.90)',
      pal.isLight ? 'rgba(0, 113, 227, 0.85)' : 'rgba(100, 210, 255, 0.90)',
      t,
      false
    );

    const lx = mx + nx * 21;
    const ly = my + ny * 21;
    const labelText = `${tor.label} ${tor.angle_deg >= 0 ? '+' : ''}${tor.angle_deg.toFixed(0)}°`;
    const box = drawCalloutPill(lx, ly, labelText, pal.canvasAccentPurple, pal, true);
    state.torsionHitboxes.push({ tor, x: box.x, y: box.y, w: box.w, h: box.h });
  }
}

function drawCalloutPill(x, y, text, accent, pal, compact = false) {
  ctx.save();
  ctx.font = compact ? '700 11.5px "SF Mono", monospace' : '700 13.5px "SF Mono", monospace';
  const tw = ctx.measureText(text).width + (compact ? 16 : 24);
  const th = compact ? 22 : 28;
  const rx = x - tw / 2;
  const ry = y - th / 2;

  ctx.shadowColor = compact ? pal.tagShadow : accent;
  ctx.shadowBlur = compact ? 8 : 16;
  ctx.fillStyle = compact
    ? pal.isLight
      ? 'rgba(255, 255, 255, 0.94)'
      : 'rgba(18, 22, 34, 0.90)'
    : accent;
  roundRect(ctx, rx, ry, tw, th, th / 2);
  ctx.fill();
  ctx.shadowBlur = 0;

  ctx.strokeStyle = compact ? accent : 'rgba(255, 255, 255, 0.70)';
  ctx.lineWidth = compact ? 1.3 : 1.6;
  ctx.stroke();

  ctx.fillStyle = compact ? pal.tagText : '#ffffff';
  ctx.textAlign = 'center';
  ctx.fillText(text, x, y + (compact ? 4.0 : 4.8));
  ctx.restore();
  return { x: rx, y: ry, w: tw, h: th };
}

function drawAtoms2DSkeletal(proj, mol, stage, prog, pal, focusAtomSet = null) {
  for (const p of proj) {
    const a = p.atom;
    if (a.is_lone_pair && stage < 4) continue;
    const inFocus = focusAtomSet ? focusAtomSet.has(a.index) : true;
    if (a.element === 'H' && !state.showLabels && a.index !== state.hoveredAtomIdx && !inFocus) continue;

    let pop = 1;
    if (stage === 1) {
      const delay = (a.index / Math.max(1, mol.atoms.length)) * 0.45;
      pop = springOut((prog - delay) / (1 - delay));
    } else if (a.is_lone_pair && stage === 4) {
      pop = springOut(Math.max(0, (prog - 0.35) / 0.65));
    }
    if (pop <= 0.02) continue;

    ctx.save();
    if (focusAtomSet && !inFocus) ctx.globalAlpha = 0.28;

    const isHovered = a.index === state.hoveredAtomIdx;
    const isCarbon = a.element === 'C';
    const isH = a.element === 'H';
    const baseCol = pal.elemColors[a.element] || '#64748b';

    if (isCarbon && !isHovered && !(focusAtomSet && inFocus)) {
      // Clean skeletal vertex dot (subtle, ACS-inspired)
      const vr = stage >= 5 ? 4.4 : 3.4;
      const fill = stage >= 5 ? mixChargeColor(baseCol, a.partial_charge, 0.72) : baseCol;
      ctx.fillStyle = fill;
      ctx.beginPath();
      ctx.arc(p.sx, p.sy, vr * pop, 0, Math.PI * 2);
      ctx.fill();

      if (state.showLabels) {
        if (stage === 4) {
          drawMicroTag(p.sx, p.sy + 18, a.cgenff_type, pal.canvasAccentBlue, pal);
        } else if (stage === 5 && Math.abs(a.partial_charge) > 0.04) {
          const qStr = `${a.partial_charge >= 0 ? '+' : ''}${a.partial_charge.toFixed(2)}`;
          drawMicroTag(
            p.sx,
            p.sy + 18,
            qStr,
            a.partial_charge >= 0 ? pal.canvasAccentBlue : pal.canvasAccentRed,
            pal
          );
        } else if (stage >= 6) {
          drawMicroTag(p.sx, p.sy + 18, a.cgenff_type, pal.canvasAccentBlue, pal);
        }
      }
      ctx.restore();
      continue;
    }

    // Heteroatoms, LPH, hovered/focused carbons, or shown Hydrogens: crisp knockout halo + bold element symbol
    const clearR = isH ? 10 : a.is_lone_pair ? 13 : 14.5;
    ctx.fillStyle = pal.haloClear;
    ctx.beginPath();
    ctx.arc(p.sx, p.sy, clearR * pop, 0, Math.PI * 2);
    ctx.fill();

    if (isHovered || a.is_lone_pair || (focusAtomSet && inFocus)) {
      ctx.strokeStyle = a.is_lone_pair ? pal.canvasAccentPurple : pal.canvasAccentBlue;
      ctx.lineWidth = 1.8;
      ctx.stroke();
    }

    ctx.textAlign = 'center';
    ctx.font = isH
      ? '600 12px system-ui, sans-serif'
      : '700 15.5px system-ui, sans-serif';
    ctx.fillStyle = a.is_lone_pair ? pal.canvasAccentPurple : baseCol;
    const sym = a.is_lone_pair ? a.name : isHovered || (focusAtomSet && inFocus) ? a.name : a.element;
    ctx.fillText(sym, p.sx, p.sy + (isH ? 4.2 : 5.4));

    if (state.showLabels && (!isH || isHovered || (focusAtomSet && inFocus))) {
      if (stage === 4) {
        drawMicroTag(
          p.sx,
          p.sy + clearR + 12,
          a.cgenff_type,
          a.is_lone_pair ? pal.canvasAccentPurple : pal.canvasAccentBlue,
          pal
        );
      } else if (stage >= 5 && (Math.abs(a.partial_charge) > 0.04 || a.is_lone_pair || (focusAtomSet && inFocus))) {
        const qStr = `${a.partial_charge >= 0 ? '+' : ''}${a.partial_charge.toFixed(2)}`;
        drawMicroTag(
          p.sx,
          p.sy + clearR + 12,
          stage === 5 ? qStr : a.cgenff_type,
          a.partial_charge >= 0 ? pal.canvasAccentBlue : pal.canvasAccentRed,
          pal
        );
      }
    }
    ctx.restore();
  }
}

function drawAtoms3DSpheres(proj, mol, stage, prog, pal, focusAtomSet = null) {
  const atomsSorted = [...proj].sort((a, b) => a.depth - b.depth);
  for (let i = 0; i < atomsSorted.length; i++) {
    const p = atomsSorted[i];
    const a = p.atom;

    if (a.is_lone_pair && stage < 4) continue;
    const inFocus = focusAtomSet ? focusAtomSet.has(a.index) : true;

    let pop = 1;
    if (stage === 1) {
      const delay = (a.index / Math.max(1, mol.atoms.length)) * 0.45;
      pop = springOut((prog - delay) / (1 - delay));
    } else if (a.is_lone_pair && stage === 4) {
      pop = springOut(Math.max(0, (prog - 0.35) / 0.65));
    }
    if (pop <= 0.02) continue;

    ctx.save();
    if (focusAtomSet && !inFocus) ctx.globalAlpha = 0.28;

    const baseR = a.is_lone_pair
      ? 9.2
      : a.element === 'H'
        ? 8.8
        : a.element === 'Cl' || a.element === 'Br'
          ? 16.5
          : 14.0;
    const focusBoost = focusAtomSet && inFocus ? 1.18 : 1.0;
    const radius = baseR * p.persp * pop * (a.index === state.hoveredAtomIdx ? 1.28 : focusBoost);

    let fillColor = pal.elemColors[a.element] || '#94a3b8';
    if (stage >= 5 && !a.is_lone_pair) {
      const blend = stage === 5 ? easeOutCubic(prog) : 0.72;
      fillColor = mixChargeColor(fillColor, a.partial_charge, blend);
    }

    if (stage >= 5 && Math.abs(a.partial_charge) > 0.14) {
      const auraR = radius * (1.8 + Math.min(1.2, Math.abs(a.partial_charge) * 2.0));
      const auraCol =
        a.partial_charge > 0
          ? pal.isLight
            ? 'rgba(0, 113, 227, 0.22)'
            : 'rgba(10, 132, 255, 0.28)'
          : pal.isLight
            ? 'rgba(220, 38, 38, 0.22)'
            : 'rgba(255, 69, 58, 0.28)';
      const ag = ctx.createRadialGradient(p.sx, p.sy, radius * 0.4, p.sx, p.sy, auraR);
      ag.addColorStop(0, auraCol);
      ag.addColorStop(1, 'rgba(0,0,0,0)');
      ctx.fillStyle = ag;
      ctx.beginPath();
      ctx.arc(p.sx, p.sy, auraR, 0, Math.PI * 2);
      ctx.fill();
    }

    const sg = ctx.createRadialGradient(
      p.sx - radius * 0.32,
      p.sy - radius * 0.32,
      radius * 0.12,
      p.sx,
      p.sy,
      radius
    );
    sg.addColorStop(0, '#ffffff');
    sg.addColorStop(0.28, fillColor);
    sg.addColorStop(1, shadeHex(fillColor, -42));

    ctx.fillStyle = sg;
    ctx.beginPath();
    ctx.arc(p.sx, p.sy, radius, 0, Math.PI * 2);
    ctx.fill();

    ctx.strokeStyle =
      a.index === state.hoveredAtomIdx
        ? pal.isLight
          ? '#0f172a'
          : '#ffffff'
        : a.is_lone_pair
          ? pal.canvasAccentPurple
          : pal.isLight
            ? 'rgba(15, 23, 42, 0.20)'
            : 'rgba(255, 255, 255, 0.35)';
    ctx.lineWidth = a.index === state.hoveredAtomIdx ? 2.4 : 1.0;
    ctx.stroke();

    if (state.showLabels && (a.element !== 'H' || a.index === state.hoveredAtomIdx || a.is_lone_pair)) {
      ctx.textAlign = 'center';
      ctx.font = '700 11.5px system-ui, sans-serif';
      ctx.fillStyle = '#ffffff';
      ctx.fillText(a.name, p.sx, p.sy + 4.0);

      if (stage === 4) {
        drawMicroTag(
          p.sx,
          p.sy + radius + 13,
          a.cgenff_type,
          a.is_lone_pair ? pal.canvasAccentPurple : pal.canvasAccentBlue,
          pal
        );
      } else if (stage >= 5 && (Math.abs(a.partial_charge) > 0.04 || a.is_lone_pair || (focusAtomSet && inFocus))) {
        const qStr = `${a.partial_charge >= 0 ? '+' : ''}${a.partial_charge.toFixed(2)}`;
        drawMicroTag(
          p.sx,
          p.sy + radius + 13,
          stage === 5 ? qStr : a.cgenff_type,
          a.partial_charge >= 0 ? pal.canvasAccentBlue : pal.canvasAccentRed,
          pal
        );
      }
    }
    ctx.restore();
  }
}

function drawMicroTag(x, y, text, accent, pal) {
  ctx.save();
  ctx.font = '700 11.5px "SF Mono", monospace';
  const tw = ctx.measureText(text).width + 13;
  const th = 18;
  ctx.shadowColor = pal.tagShadow;
  ctx.shadowBlur = pal.isLight ? 7 : 10;
  ctx.shadowOffsetY = 2;
  ctx.fillStyle = pal.tagBg;
  roundRect(ctx, x - tw / 2, y - th / 2, tw, th, 6.5);
  ctx.fill();
  ctx.shadowColor = 'transparent';
  ctx.strokeStyle = accent;
  ctx.lineWidth = pal.isLight ? 1.2 : 1.0;
  ctx.stroke();
  ctx.fillStyle = pal.tagText;
  ctx.textAlign = 'center';
  ctx.fillText(text, x, y + 3.8);
  ctx.restore();
}

function drawSubtleGrid(w, h, pal) {
  ctx.save();
  ctx.fillStyle = pal.gridDot;
  const step = 28;
  for (let x = step; x < w; x += step) {
    for (let y = step; y < h; y += step) {
      ctx.fillRect(x, y, 1.2, 1.2);
    }
  }
  ctx.restore();
}

function drawFourierOscilloscope(dihedral, timeSec) {
  const w = fourierCanvas.width;
  const h = fourierCanvas.height;
  const isLight = document.documentElement.dataset.theme === 'light';
  fctx.clearRect(0, 0, w, h);

  const samples = 120;
  const vals = [];
  let maxV = 0.5;
  for (let i = 0; i <= samples; i++) {
    const phi = (i / samples) * Math.PI * 2 - Math.PI;
    let v = 0;
    for (const term of dihedral.terms) {
      const deltaRad = (term.delta * Math.PI) / 180;
      v += term.kchi * (1 + Math.cos(term.n * phi - deltaRad));
    }
    vals.push(v);
    if (v > maxV) maxV = v;
  }

  fctx.strokeStyle = isLight ? 'rgba(15, 23, 42, 0.16)' : 'rgba(255, 255, 255, 0.14)';
  fctx.lineWidth = 1;
  fctx.beginPath();
  fctx.moveTo(4, h - 10);
  fctx.lineTo(w - 4, h - 10);
  fctx.stroke();

  const grad = fctx.createLinearGradient(0, 0, w, 0);
  if (isLight) {
    grad.addColorStop(0, '#0071e3');
    grad.addColorStop(0.5, '#7c3aed');
    grad.addColorStop(1, '#d97706');
  } else {
    grad.addColorStop(0, '#64d2ff');
    grad.addColorStop(0.5, '#bf5af2');
    grad.addColorStop(1, '#ff9f0a');
  }

  fctx.strokeStyle = grad;
  fctx.lineWidth = 2.3;
  fctx.beginPath();
  for (let i = 0; i <= samples; i++) {
    const x = 6 + (i / samples) * (w - 12);
    const y = h - 12 - (vals[i] / maxV) * (h - 22);
    if (i === 0) fctx.moveTo(x, y);
    else fctx.lineTo(x, y);
  }
  fctx.stroke();

  const cursor = state.fourierScrubFrac !== null ? state.fourierScrubFrac : (timeSec * 0.28) % 1;
  const idx = Math.max(0, Math.min(samples, Math.round(cursor * samples)));
  const bx = 6 + cursor * (w - 12);
  const by = h - 12 - (vals[idx] / maxV) * (h - 22);

  // Subtle vertical scrubber hairline when user hovers
  if (state.fourierScrubFrac !== null) {
    fctx.strokeStyle = isLight ? 'rgba(0, 113, 227, 0.35)' : 'rgba(100, 210, 255, 0.42)';
    fctx.lineWidth = 1;
    fctx.beginPath();
    fctx.moveTo(bx, 4);
    fctx.lineTo(bx, h - 10);
    fctx.stroke();
  }

  fctx.fillStyle = isLight ? '#0f172a' : '#ffffff';
  fctx.beginPath();
  fctx.arc(bx, by, state.fourierScrubFrac !== null ? 4.2 : 3.2, 0, Math.PI * 2);
  fctx.fill();

  const readEl = document.getElementById('fourier-readout');
  if (readEl) {
    const phiDeg = Math.round(cursor * 360 - 180);
    readEl.textContent = `φ=${phiDeg >= 0 ? '+' : ''}${phiDeg}° · V=${vals[idx].toFixed(2)} kcal/mol`;
  }
}

function roundRect(c, x, y, w, h, r) {
  c.beginPath();
  c.moveTo(x + r, y);
  c.arcTo(x + w, y, x + w, y + h, r);
  c.arcTo(x + w, y + h, x, y + h, r);
  c.arcTo(x, y + h, x, y, r);
  c.arcTo(x, y, x + w, y, r);
  c.closePath();
}

function mixChargeColor(hex, charge, blend) {
  const c0 = hexToRgb(hex);
  const target = charge >= 0 ? { r: 10, g: 132, b: 255 } : { r: 235, g: 55, b: 48 };
  const mag = Math.min(1, Math.abs(charge) * 2.1) * blend;
  const r = Math.round(c0.r + (target.r - c0.r) * mag);
  const g = Math.round(c0.g + (target.g - c0.g) * mag);
  const b = Math.round(c0.b + (target.b - c0.b) * mag);
  return rgbToHex(r, g, b);
}

function hexToRgb(hex) {
  const h = hex.replace('#', '');
  return {
    r: parseInt(h.slice(0, 2), 16) || 150,
    g: parseInt(h.slice(2, 4), 16) || 150,
    b: parseInt(h.slice(4, 6), 16) || 160,
  };
}

function rgbToHex(r, g, b) {
  return (
    '#' +
    [r, g, b]
      .map((v) => Math.max(0, Math.min(255, v)).toString(16).padStart(2, '0'))
      .join('')
  );
}

function shadeHex(hex, delta) {
  const { r, g, b } = hexToRgb(hex);
  return rgbToHex(r + delta, g + delta, b + delta);
}

function escapeHtml(s) {
  return String(s).replace(
    /[&<>"']/g,
    (m) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[m])
  );
}

// =========================================================================
// UI INTERACTIONS & EVENT BINDINGS
// =========================================================================
function bindUI() {
  // Speed segmented control
  document.querySelectorAll('#speed-control .seg-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#speed-control .seg-btn').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.speed = Number(btn.dataset.speed);
      startChoreography();
    });
  });

  // Replay button
  document.getElementById('btn-replay').addEventListener('click', () => {
    if (state.speed === 0) state.speed = 1.0;
    startChoreography();
  });

  // Dark / Light Theme Segmented Switch
  document.querySelectorAll('#theme-control .seg-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#theme-control .seg-btn').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      document.documentElement.dataset.theme = btn.dataset.themeVal;
    });
  });

  // 3D / 2D Diagram View Mode Segmented Switch
  const orbitBtn = document.getElementById('btn-turntable');
  document.querySelectorAll('#view-mode-control .seg-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#view-mode-control .seg-btn').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.viewMode = btn.dataset.view;
      orbitBtn.style.display = state.viewMode === '3d' ? '' : 'none';
    });
  });

  // Canvas controls
  orbitBtn.addEventListener('click', (e) => {
    state.turntable = !state.turntable;
    e.currentTarget.classList.toggle('active', state.turntable);
  });
  document.getElementById('btn-labels').addEventListener('click', (e) => {
    state.showLabels = !state.showLabels;
    e.currentTarget.classList.toggle('active', state.showLabels);
  });
  document.getElementById('btn-torsions')?.addEventListener('click', (e) => {
    state.showTorsions = !state.showTorsions;
    e.currentTarget.classList.toggle('active', state.showTorsions);
  });
  document.getElementById('btn-clear-focus')?.addEventListener('click', () => {
    setSelectedBonded(null);
  });
  window.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && state.selectedBonded) {
      setSelectedBonded(null);
    }
  });
  document.getElementById('btn-reset-cam').addEventListener('click', () => {
    state.rotX = 0.18;
    state.rotY = 0.25;
    state.panX = 0;
    state.panY = 0;
    state.zoom = 1.0;
  });

  // Canvas pointer orbit (3D) / pan (2D), clickable φ/ψ torsion pills & atom hover tooltip
  canvas.addEventListener('pointerdown', (e) => {
    state.dragging = true;
    state.dragMoved = false;
    state.dragLast = { x: e.clientX, y: e.clientY };
    canvas.setPointerCapture(e.pointerId);
  });
  canvas.addEventListener('pointermove', (e) => {
    const rect = canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const my = e.clientY - rect.top;

    if (state.dragging) {
      const dx = e.clientX - state.dragLast.x;
      const dy = e.clientY - state.dragLast.y;
      if (Math.hypot(dx, dy) > 2) state.dragMoved = true;
      if (state.viewMode === '2d') {
        state.panX += dx;
        state.panY += dy;
      } else {
        state.rotY += dx * 0.008;
        state.rotX = Math.max(-1.4, Math.min(1.4, state.rotX + dy * 0.008));
      }
      state.dragLast = { x: e.clientX, y: e.clientY };
      tooltipEl.classList.add('hidden');
      return;
    }

    // Show pointer cursor over clickable φ/ψ torsion pills
    const overTor = state.torsionHitboxes.some(
      (hb) => mx >= hb.x && mx <= hb.x + hb.w && my >= hb.y && my <= hb.y + hb.h
    );
    canvas.style.cursor = overTor ? 'pointer' : 'grab';

    let hit = null;
    let bestD = 20;
    for (const p of state.projectedAtoms) {
      if (p.atom.is_lone_pair && state.currentStage < 4) continue;
      const d = Math.hypot(p.sx - mx, p.sy - my);
      if (d < bestD) {
        bestD = d;
        hit = p;
      }
    }
    if (hit) {
      state.hoveredAtomIdx = hit.atom.index;
      const a = hit.atom;
      tooltipEl.innerHTML = `
        <div style="display:flex;justify-content:space-between;gap:12px;align-items:center">
          <strong>${escapeHtml(a.name)} (${escapeHtml(a.element)})</strong>
          <span class="type-badge ${a.is_lone_pair ? 'lph' : ''}">${escapeHtml(a.cgenff_type)}</span>
        </div>
        <div class="mono" style="font-size:10.5px;color:var(--text-secondary);margin-top:4px">
          q = ${a.partial_charge >= 0 ? '+' : ''}${a.partial_charge.toFixed(3)} e · pen = ${a.charge_penalty.toFixed(1)}
        </div>
      `;
      tooltipEl.style.left = `${Math.min(rect.width - 190, mx + 14)}px`;
      tooltipEl.style.top = `${Math.max(10, my - 24)}px`;
      tooltipEl.classList.remove('hidden');
    } else {
      state.hoveredAtomIdx = -1;
      tooltipEl.classList.add('hidden');
    }
  });
  canvas.addEventListener('pointerup', (e) => {
    const wasClick = !state.dragMoved;
    state.dragging = false;
    if (wasClick && state.result) {
      const rect = canvas.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const my = e.clientY - rect.top;
      const hitTor = state.torsionHitboxes.find(
        (hb) => mx >= hb.x && mx <= hb.x + hb.w && my >= hb.y && my <= hb.y + hb.h
      );
      if (hitTor) {
        const tor = hitTor.tor;
        const dihObj = findDihedralForAtoms(state.result, tor.atoms);
        setSelectedBonded({
          kind: 'dihedral',
          key: `tor:${tor.atoms.join('-')}`,
          atoms: tor.atoms,
          label: `${tor.label} = ${tor.angle_deg >= 0 ? '+' : ''}${tor.angle_deg.toFixed(1)}°`,
          detail: `${tor.role} · ΔE ${tor.barrier_kcal.toFixed(1)} kcal/mol`,
          penalty: tor.penalty,
          dihedralObj: dihObj,
        });
      }
    }
  });
  canvas.addEventListener('wheel', (e) => {
    e.preventDefault();
    state.zoom = Math.max(0.55, Math.min(2.6, state.zoom * (e.deltaY > 0 ? 0.93 : 1.07)));
  }, { passive: false });

  // Inspector Tabs
  document.querySelectorAll('#inspector-tabs .seg-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#inspector-tabs .seg-btn').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      const target = btn.dataset.tab;
      document.querySelectorAll('.tab-panel').forEach((p) => {
        p.classList.toggle('active', p.id === `tab-${target}`);
      });
    });
  });

  // Bonded Sub-tabs
  document.querySelectorAll('#bonded-subtabs .sub-pill').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#bonded-subtabs .sub-pill').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.activeBondedSubtab = btn.dataset.btype;
      if (state.result) renderBondedList(state.result);
    });
  });

  // Export Format Chips
  document.querySelectorAll('#export-formats .fmt-chip').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#export-formats .fmt-chip').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.activeExportFmt = btn.dataset.fmt;
      state.activeExportExt = btn.dataset.ext;
      if (state.result) renderExportCode(state.result);
    });
  });

  document.getElementById('btn-copy-cli')?.addEventListener('click', async (e) => {
    if (!state.result) return;
    const smi = state.result.smiles || '';
    const name = state.result.molecule.name || 'LIG';
    const cmd = smi
      ? `kekule "${smi} ${name}" --qm-scan --out-dir out_${name.toLowerCase()}`
      : `kekule ${state.lastInput.filename || 'ligand.mol2'} --qm-scan --out-dir out_${name.toLowerCase()}`;
    await navigator.clipboard.writeText(cmd);
    const btn = e.currentTarget;
    btn.textContent = 'Copied!';
    setTimeout(() => { btn.textContent = 'CLI'; }, 1200);
  });

  // Interactive Fourier torsion oscilloscope scrubber
  fourierCanvas.addEventListener('pointermove', (e) => {
    const rect = fourierCanvas.getBoundingClientRect();
    const frac = Math.max(0, Math.min(1, (e.clientX - rect.left - 6) / Math.max(1, rect.width - 12)));
    state.fourierScrubFrac = frac;
  });
  fourierCanvas.addEventListener('pointerleave', () => {
    state.fourierScrubFrac = null;
  });

  document.getElementById('btn-copy-out').addEventListener('click', async (e) => {
    if (!state.result) return;
    await navigator.clipboard.writeText(state.result.outputs[state.activeExportFmt] || '');
    const btn = e.currentTarget;
    btn.textContent = 'Copied!';
    setTimeout(() => { btn.textContent = 'Copy'; }, 1200);
  });

  document.getElementById('btn-dl-out').addEventListener('click', () => {
    if (!state.result) return;
    const text = state.result.outputs[state.activeExportFmt] || '';
    const fname = exportFilename(state.result.molecule.name, state.activeExportFmt, state.activeExportExt);
    downloadTextFile(fname, text);
  });

  document.getElementById('btn-dl-zip')?.addEventListener('click', downloadCurrentTopologyZip);

  // Copy generated SMILES
  document.getElementById('btn-copy-smiles')?.addEventListener('click', async (e) => {
    if (!state.result || !state.result.smiles) return;
    await navigator.clipboard.writeText(state.result.smiles);
    const btn = e.currentTarget;
    btn.textContent = 'Copied!';
    setTimeout(() => { btn.textContent = 'Copy'; }, 1200);
  });

  // Pure-Rust SMILES input bar
  const runSmilesInput = () => {
    const inp = document.getElementById('smiles-input');
    const val = (inp?.value || '').trim();
    if (!val) return;
    handleUploadedStructure(val, 'smiles.smi');
    inp.value = '';
  };
  document.getElementById('btn-run-smiles')?.addEventListener('click', runSmilesInput);
  document.getElementById('smiles-input')?.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') {
      e.preventDefault();
      runSmilesInput();
    }
  });

  // Batch parameterize & ZIP export all uploaded ligands (with summary.csv & per-ligand penalty badges)
  document.getElementById('btn-batch-zip')?.addEventListener('click', async (e) => {
    if (state.uploaded.length === 0) return;
    const btn = e.currentTarget;
    const orig = btn.textContent;
    btn.textContent = 'Exporting…';
    btn.disabled = true;
    try {
      const files = [];
      const csvRows = ['name,smiles,atoms,bonds,lph_sites,total_charge,max_param_penalty,max_charge_penalty,exact_match_pct'];
      for (let i = 0; i < state.uploaded.length; i++) {
        const item = state.uploaded[i];
        let res;
        if (state.runtimeMode === 'wasm' && state.wasmEngine) {
          res = JSON.parse(state.wasmEngine.parameterize(item.content, item.filename));
        } else {
          const r = await fetch('./api/parameterize', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ content: item.content, filename: item.filename }),
          });
          if (!r.ok) continue;
          res = await r.json();
        }
        const maxPen = Math.max(res.charges.max_charge_penalty, res.bonded.max_param_penalty);
        item.maxPenalty = maxPen;
        const folder = `${String(i + 1).padStart(3, '0')}_${res.molecule.name}`;
        const o = res.outputs;
        files.push(
          { name: `${folder}/${res.molecule.name}.str`, content: o.charmm_str },
          { name: `${folder}/${res.molecule.name}.rtf`, content: o.charmm_rtf },
          { name: `${folder}/${res.molecule.name}_charmm.prm`, content: o.charmm_prm },
          { name: `${folder}/${res.molecule.name}.pdb`, content: o.charmm_pdb },
          { name: `${folder}/${res.molecule.name}.itp`, content: o.gromacs_itp },
          { name: `${folder}/${res.molecule.name}.prm`, content: o.gromacs_prm },
          { name: `${folder}/${res.molecule.name}.gro`, content: o.gromacs_gro },
          { name: `${folder}/${res.molecule.name}_topol.top`, content: o.gromacs_top_snippet },
          { name: `${folder}/${res.molecule.name}.xml`, content: o.openmm_xml }
        );
        csvRows.push(
          `"${item.name.replace(/"/g, '""')}","${(res.smiles || '').replace(/"/g, '""')}",${res.molecule.atoms.length},${res.molecule.bonds.length},${res.atom_typing.lone_pairs.length},${res.charges.total_charge.toFixed(3)},${res.bonded.max_param_penalty.toFixed(2)},${res.charges.max_charge_penalty.toFixed(2)},${(res.bonded.exact_match_ratio * 100).toFixed(1)}`
        );
      }
      renderUploadedList();
      files.unshift({ name: 'summary.csv', content: csvRows.join('\n') + '\n' });
      const blob = buildZipBlob(files);
      downloadBlob(`kekule_batch_${state.uploaded.length}_ligands.zip`, blob);
    } catch (err) {
      alert(`Batch ZIP export failed: ${err}`);
    } finally {
      btn.textContent = orig;
      btn.disabled = false;
    }
  });

  // Drag & Drop Ligand Upload
  const dropZone = document.getElementById('drop-zone');
  const fileInput = document.getElementById('file-input');
  dropZone.addEventListener('click', () => fileInput.click());
  dropZone.addEventListener('dragover', (e) => { e.preventDefault(); dropZone.classList.add('dragover'); });
  dropZone.addEventListener('dragleave', () => dropZone.classList.remove('dragover'));
  dropZone.addEventListener('drop', async (e) => {
    e.preventDefault();
    dropZone.classList.remove('dragover');
    const file = e.dataTransfer.files[0];
    if (file) {
      const txt = await file.text();
      handleUploadedStructure(txt, file.name);
    }
  });
  fileInput.addEventListener('change', async () => {
    const file = fileInput.files[0];
    if (file) {
      const txt = await file.text();
      handleUploadedStructure(txt, file.name);
      fileInput.value = '';
    }
  });
  document.getElementById('btn-clear-uploaded')?.addEventListener('click', () => {
    state.uploaded = [];
    renderUploadedList();
    if (state.examples.length > 0) selectExample(state.examples[0]);
  });

  // Modals
  document.getElementById('btn-paste-modal').addEventListener('click', () => {
    document.getElementById('paste-modal').classList.remove('hidden');
  });
  document.getElementById('btn-load-ff').addEventListener('click', () => {
    document.getElementById('ff-modal').classList.remove('hidden');
  });
  document.querySelectorAll('[data-close]').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.getElementById(btn.dataset.close).classList.add('hidden');
    });
  });

  document.getElementById('btn-run-paste').addEventListener('click', () => {
    const txt = document.getElementById('paste-textarea').value.trim();
    if (!txt) return;
    document.getElementById('paste-modal').classList.add('hidden');
    handleUploadedStructure(txt, 'pasted.mol2');
  });

  document.getElementById('btn-fetch-official').addEventListener('click', async (e) => {
    const btn = e.currentTarget;
    const orig = btn.textContent;
    btn.disabled = true;
    btn.textContent = 'Downloading official CHARMM36 toppar…';
    try {
      const res = await fetch('./api/forcefield/fetch-official', { method: 'POST' });
      const data = await res.json();
      if (!res.ok) {
        alert(data.error || 'Download failed');
        return;
      }
      await loadForceFieldStats();
      document.getElementById('ff-modal').classList.add('hidden');
      if (state.lastInput.content) {
        runParameterization(state.lastInput.content, state.lastInput.filename);
      }
    } finally {
      btn.disabled = false;
      btn.textContent = orig;
    }
  });

  document.getElementById('btn-apply-ff').addEventListener('click', async () => {
    const rtfFile = document.getElementById('rtf-file-input').files[0];
    const prmFile = document.getElementById('prm-file-input').files[0];
    const rtf = rtfFile ? await rtfFile.text() : null;
    const prm = prmFile ? await prmFile.text() : null;
    if (!rtf && !prm) {
      alert('Please choose an RTF and/or PRM file.');
      return;
    }
    const label = [rtfFile?.name, prmFile?.name].filter(Boolean).join(' + ') || 'Custom Toppar';
    if (state.runtimeMode === 'wasm' && state.wasmEngine) {
      state.wasmEngine.load_custom_forcefield(label, rtf, prm);
      await loadForceFieldStats();
      document.getElementById('ff-modal').classList.add('hidden');
      if (state.lastInput.content) {
        runParameterization(state.lastInput.content, state.lastInput.filename);
      }
      return;
    }
    const res = await fetch('./api/forcefield/load', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ label, rtf, prm }),
    });
    if (res.ok) {
      await loadForceFieldStats();
      document.getElementById('ff-modal').classList.add('hidden');
      if (state.lastInput.content) {
        runParameterization(state.lastInput.content, state.lastInput.filename);
      }
    }
  });

  // QM Torsion Refiner Modal handlers
  const refineFileInput = document.getElementById('refine-file-input');
  document.getElementById('btn-refine-browse')?.addEventListener('click', () => refineFileInput?.click());
  refineFileInput?.addEventListener('change', async () => {
    const f = refineFileInput.files[0];
    if (f) {
      document.getElementById('refine-scan-text').value = await f.text();
      refineFileInput.value = '';
    }
  });
  document.getElementById('btn-refine-demo')?.addEventListener('click', () => {
    // Realistic 18-point asymmetric barrier scan (deg, kcal/mol) for instant preview
    const rows = [];
    for (let deg = -180; deg < 180; deg += 20) {
      const r = (deg * Math.PI) / 180;
      const e = 2.4 * (1 - Math.cos(2 * r)) + 0.85 * (1 + Math.cos(r)) + 0.35 * (1 + Math.cos(3 * r));
      rows.push(`${deg.toFixed(1)}  ${e.toFixed(4)}`);
    }
    document.getElementById('refine-scan-text').value = rows.join('\n');
  });
  document.getElementById('btn-run-refine-fit')?.addEventListener('click', runRefineFromText);
  document.getElementById('btn-run-xtb-live')?.addEventListener('click', runRefineLiveXtb);

  // Direct output download buttons inside QM Torsion Refiner modal
  document.getElementById('btn-refine-dl-zip')?.addEventListener('click', downloadCurrentTopologyZip);
  document.querySelectorAll('[data-refine-fmt]').forEach((btn) => {
    btn.addEventListener('click', () => {
      if (!state.result) return;
      const fmt = btn.dataset.refineFmt;
      const ext = btn.dataset.refineExt;
      const text = state.result.outputs[fmt] || '';
      downloadTextFile(exportFilename(`${state.result.molecule.name}_refined`, fmt, ext), text);
    });
  });
  document.getElementById('btn-refine-dl-csv')?.addEventListener('click', () => {
    if (!state.result || !state.lastRefineReport) return;
    const tag = state.lastRefineReport.dihedral_names.join('-');
    downloadTextFile(
      `${state.result.molecule.name}_qm_fit_${tag}.csv`,
      buildRefineCurveCsv(state.lastRefineReport)
    );
  });
  document.getElementById('btn-refine-dl-scan')?.addEventListener('click', () => {
    if (!state.result || !state.lastRefineReport?.raw_scan_log) return;
    const tag = state.lastRefineReport.dihedral_names.join('-');
    downloadTextFile(
      `${state.result.molecule.name}_${tag}_xtbscan.log`,
      state.lastRefineReport.raw_scan_log
    );
  });
  document.getElementById('btn-copy-saved-dir')?.addEventListener('click', async (e) => {
    if (!state.lastRefineSavedDir) return;
    await navigator.clipboard.writeText(state.lastRefineSavedDir);
    const btn = e.currentTarget;
    btn.textContent = 'Copied!';
    setTimeout(() => { btn.textContent = 'Copy Path'; }, 1200);
  });
  document.getElementById('btn-refine-open-exports')?.addEventListener('click', () => {
    document.getElementById('refine-modal').classList.add('hidden');
    document.querySelectorAll('#inspector-tabs .seg-btn').forEach((b) => {
      b.classList.toggle('active', b.dataset.tab === 'outputs');
    });
    document.querySelectorAll('.tab-panel').forEach((p) => {
      p.classList.toggle('active', p.id === 'tab-outputs');
    });
    renderExportCode(state.result);
  });
}

function openRefineModal(dih) {
  state.refineTargetDih = dih;
  document.getElementById('refine-target-label').textContent =
    `${dih.atom_names.join('–')}  ·  ${dih.types.join('–')}  (current penalty: ${dih.penalty.toFixed(1)})`;
  const ringWarn = document.getElementById('refine-ring-warning');
  if (ringWarn) {
    const inRing = state.result && isInRingCentralBond(state.result.molecule, dih.atoms);
    if (inRing) {
      ringWarn.innerHTML = `<div>⚠ <strong>Rigid ring bond (${escapeHtml(dih.atom_names[1])}–${escapeHtml(dih.atom_names[2])}):</strong> Driving an in-ring bond through a 360° torsion scan distorts or ruptures the ring. Prefer refining rotatable non-ring bonds (listed first in <strong>Dihedrals</strong> and under the <strong>φ/ψ</strong> tab).</div>`;
      ringWarn.classList.remove('hidden');
    } else {
      ringWarn.classList.add('hidden');
      ringWarn.innerHTML = '';
    }
  }
  document.getElementById('refine-xtb-row').classList.toggle('hidden', !(state.runtimeMode === 'api' && state.xtbAvailable));
  document.getElementById('refine-scan-text').value = '';
  document.getElementById('refine-saved-dir-row')?.classList.add('hidden');
  document.getElementById('refine-plot-wrap').classList.add('hidden');
  document.getElementById('refine-modal').classList.remove('hidden');
}

function applyRefinedPayload(payload) {
  const { report, updated_result, saved_dir } = payload;
  state.result = updated_result;
  state.lastRefineReport = report;
  state.lastRefineSavedDir = saved_dir || null;

  // Auto-fill the QM scan output textarea so users immediately see the xtbscan.log / scan data without manually importing it
  if (report.raw_scan_log) {
    const scanBox = document.getElementById('refine-scan-text');
    if (scanBox) {
      scanBox.value = report.raw_scan_log;
      scanBox.scrollTop = 0;
    }
  }

  // Update sidebar max-penalty badge if an uploaded molecule is active
  const activeUpload = state.uploaded.find((u) => u.id === state.activeExampleId);
  if (activeUpload) {
    activeUpload.maxPenalty = Math.max(
      updated_result.charges.max_charge_penalty,
      updated_result.bonded.max_param_penalty
    );
    renderUploadedList();
  }

  // Keep the refined dihedral highlighted in Fourier HUD
  const refreshedDih = updated_result.bonded.dihedrals.find(
    (d) =>
      d.atoms[0] === report.dihedral_atoms[0] &&
      d.atoms[1] === report.dihedral_atoms[1] &&
      d.atoms[2] === report.dihedral_atoms[2] &&
      d.atoms[3] === report.dihedral_atoms[3]
  );
  if (refreshedDih) {
    state.highlightedDihedral = refreshedDih;
    state.refineTargetDih = refreshedDih;
  }

  updateSidebarMetrics(updated_result);
  buildTimelineRibbon(updated_result);
  renderSmilesAndTorsionsBar(updated_result);
  renderAtomsTable(updated_result);
  renderBondedList(updated_result);
  const bondedEl = document.getElementById('bonded-list');
  if (bondedEl) bondedEl.scrollTop = 0;
  renderExportCode(updated_result);
  syncStageHUD();

  // Render QM vs Before vs Fitted chart inside the modal
  document.getElementById('refine-plot-wrap').classList.remove('hidden');
  document.getElementById('refine-rmse-label').textContent =
    `RMSE: ${report.rmse_before_kcal.toFixed(2)} → ${report.rmse_after_kcal.toFixed(2)} kcal/mol (${report.scan_points_used} pts · penalty → 0.0)`;
  document.getElementById('refine-terms-label').textContent =
    'CHARMM36 Fitted: ' +
    report.fitted_terms.map((t) => `n=${t.n}: k=${t.kchi.toFixed(3)}, δ=${t.delta.toFixed(0)}°`).join('  |  ');
  document.getElementById('refine-target-label').textContent =
    `${report.dihedral_names.join('–')}  ·  ${report.dihedral_types.join('–')}  (QM-FITTED · penalty 0.0)`;
  const dlScanBtn = document.getElementById('btn-refine-dl-scan');
  if (dlScanBtn) {
    dlScanBtn.classList.toggle('hidden', !report.raw_scan_log);
  }
  const savedDirRow = document.getElementById('refine-saved-dir-row');
  const savedDirPath = document.getElementById('refine-saved-dir-path');
  if (savedDirRow && savedDirPath) {
    if (saved_dir) {
      savedDirPath.textContent = saved_dir;
      savedDirPath.title = saved_dir;
      savedDirRow.classList.remove('hidden');
    } else {
      savedDirRow.classList.add('hidden');
    }
  }
  drawRefineChart(report.curve);
}

async function runRefineFromText() {
  if (!state.result || !state.refineTargetDih) return;
  const txt = document.getElementById('refine-scan-text').value.trim();
  if (!txt) {
    alert('Paste or browse a QM scan file (xtbscan.log, ORCA .dat, or CSV), or click Sample.');
    return;
  }
  try {
    let payload;
    if (state.runtimeMode === 'wasm' && state.wasmEngine) {
      const a = state.refineTargetDih.atoms;
      const outJson = state.wasmEngine.refine_from_scan(
        JSON.stringify(state.result),
        a[0], a[1], a[2], a[3],
        txt
      );
      payload = JSON.parse(outJson);
    } else {
      const res = await fetch('./api/refine/fit', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          result: state.result,
          dihedral_atoms: state.refineTargetDih.atoms,
          scan_text: txt,
        }),
      });
      payload = await res.json();
      if (!res.ok) {
        alert(payload.error || 'Torsion fit failed');
        return;
      }
    }
    applyRefinedPayload(payload);
  } catch (err) {
    alert(`Refinement failed: ${err}`);
  }
}

async function runRefineLiveXtb(e) {
  if (!state.result || !state.refineTargetDih) return;
  const btn = e.currentTarget;
  const orig = btn.textContent;
  btn.disabled = true;
  btn.textContent = 'Running GFN2-xTB relaxed scan (18 pts)… please wait';
  try {
    const res = await fetch('./api/refine/xtb', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        result: state.result,
        dihedral_atoms: state.refineTargetDih.atoms,
        steps: 18,
      }),
    });
    const payload = await res.json();
    if (!res.ok) {
      alert(payload.error || 'GFN2-xTB scan failed');
      return;
    }
    applyRefinedPayload(payload);
  } catch (err) {
    alert(`GFN2-xTB scan failed: ${err}`);
  } finally {
    btn.disabled = false;
    btn.textContent = orig;
  }
}

function drawRefineChart(curve) {
  const c = document.getElementById('refine-chart');
  if (!c || !curve || curve.length < 2) return;
  const g = c.getContext('2d');
  const w = c.width, h = c.height;
  g.clearRect(0, 0, w, h);

  const padL = 36, padR = 12, padT = 12, padB = 22;
  const vals = curve.flatMap((p) => [p.target_kcal, p.mm_before_kcal, p.mm_after_kcal]);
  const minY = Math.min(...vals);
  const maxY = Math.max(minY + 0.5, ...vals);
  const toX = (deg) => padL + ((deg + 180) / 360) * (w - padL - padR);
  const toY = (v) => h - padB - ((v - minY) / (maxY - minY)) * (h - padT - padB);

  // Axes
  g.strokeStyle = 'rgba(148, 163, 184, 0.32)';
  g.lineWidth = 1;
  g.beginPath();
  g.moveTo(padL, padT);
  g.lineTo(padL, h - padB);
  g.lineTo(w - padR, h - padB);
  g.stroke();

  g.fillStyle = 'rgba(148, 163, 184, 0.85)';
  g.font = '10px "SF Mono", monospace';
  g.textAlign = 'right';
  g.fillText(`${maxY.toFixed(1)}`, padL - 5, padT + 8);
  g.fillText(`${minY.toFixed(1)}`, padL - 5, h - padB);
  g.textAlign = 'center';
  for (const deg of [-180, -90, 0, 90, 180]) {
    g.fillText(`${deg}°`, toX(deg), h - 6);
  }

  // MM Before (dashed gray)
  g.save();
  g.strokeStyle = '#94a3b8';
  g.lineWidth = 1.8;
  g.setLineDash([4, 4]);
  g.beginPath();
  curve.forEach((p, i) => (i === 0 ? g.moveTo(toX(p.angle_deg), toY(p.mm_before_kcal)) : g.lineTo(toX(p.angle_deg), toY(p.mm_before_kcal))));
  g.stroke();
  g.restore();

  // MM After / QM-Fitted (vivid green)
  g.strokeStyle = '#30d158';
  g.lineWidth = 2.6;
  g.beginPath();
  curve.forEach((p, i) => (i === 0 ? g.moveTo(toX(p.angle_deg), toY(p.mm_after_kcal)) : g.lineTo(toX(p.angle_deg), toY(p.mm_after_kcal))));
  g.stroke();

  // QM Target dots (amber)
  g.fillStyle = '#ff9f0a';
  for (const p of curve) {
    g.beginPath();
    g.arc(toX(p.angle_deg), toY(p.target_kcal), 3.6, 0, Math.PI * 2);
    g.fill();
  }
}

// =========================================================================
// ZERO-DEPENDENCY PURE-JS ZIP ARCHIVE BUILDER (PKZIP STORE + IEEE CRC-32)
// =========================================================================
function downloadTextFile(filename, text) {
  downloadBlob(filename, new Blob([text], { type: 'text/plain;charset=utf-8' }));
}

function downloadBlob(filename, blob) {
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  a.click();
  URL.revokeObjectURL(url);
}

const CRC32_TABLE = (() => {
  const t = new Uint32Array(256);
  for (let i = 0; i < 256; i++) {
    let c = i;
    for (let k = 0; k < 8; k++) c = (c & 1) ? (0xedb88320 ^ (c >>> 1)) : (c >>> 1);
    t[i] = c >>> 0;
  }
  return t;
})();

function crc32(bytes) {
  let c = 0xffffffff;
  for (let i = 0; i < bytes.length; i++) c = CRC32_TABLE[(c ^ bytes[i]) & 0xff] ^ (c >>> 8);
  return (c ^ 0xffffffff) >>> 0;
}

function buildZipBlob(entries) {
  const enc = new TextEncoder();
  const localParts = [];
  const centralParts = [];
  let offset = 0;

  for (const entry of entries) {
    const nameBytes = enc.encode(entry.name);
    const dataBytes = enc.encode(entry.content || '');
    const crc = crc32(dataBytes);
    const size = dataBytes.length;

    const lfh = new ArrayBuffer(30 + nameBytes.length);
    const lv = new DataView(lfh);
    lv.setUint32(0, 0x04034b50, true);
    lv.setUint16(4, 20, true);
    lv.setUint16(6, 0, true);
    lv.setUint16(8, 0, true);
    lv.setUint16(10, 0, true);
    lv.setUint16(12, 0, true);
    lv.setUint32(14, crc, true);
    lv.setUint32(18, size, true);
    lv.setUint32(22, size, true);
    lv.setUint16(26, nameBytes.length, true);
    lv.setUint16(28, 0, true);
    new Uint8Array(lfh, 30).set(nameBytes);
    localParts.push(new Uint8Array(lfh), dataBytes);

    const cdh = new ArrayBuffer(46 + nameBytes.length);
    const cv = new DataView(cdh);
    cv.setUint32(0, 0x02014b50, true);
    cv.setUint16(4, 20, true);
    cv.setUint16(6, 20, true);
    cv.setUint16(8, 0, true);
    cv.setUint16(10, 0, true);
    cv.setUint16(12, 0, true);
    cv.setUint16(14, 0, true);
    cv.setUint32(16, crc, true);
    cv.setUint32(20, size, true);
    cv.setUint32(24, size, true);
    cv.setUint16(28, nameBytes.length, true);
    cv.setUint16(30, 0, true);
    cv.setUint16(32, 0, true);
    cv.setUint16(34, 0, true);
    cv.setUint16(36, 0, true);
    cv.setUint32(38, 0, true);
    cv.setUint32(42, offset, true);
    new Uint8Array(cdh, 46).set(nameBytes);
    centralParts.push(new Uint8Array(cdh));

    offset += 30 + nameBytes.length + size;
  }

  const cdSize = centralParts.reduce((acc, p) => acc + p.length, 0);
  const eocd = new ArrayBuffer(22);
  const ev = new DataView(eocd);
  ev.setUint32(0, 0x06054b50, true);
  ev.setUint16(4, 0, true);
  ev.setUint16(6, 0, true);
  ev.setUint16(8, entries.length, true);
  ev.setUint16(10, entries.length, true);
  ev.setUint32(12, cdSize, true);
  ev.setUint32(16, offset, true);
  ev.setUint16(20, 0, true);

  return new Blob([...localParts, ...centralParts, new Uint8Array(eocd)], {
    type: 'application/zip',
  });
}
