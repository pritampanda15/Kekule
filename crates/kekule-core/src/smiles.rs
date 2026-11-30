use crate::graph::{
    element_properties, sanitize_resname, Atom, Bond, BondOrder, InputFormat, Molecule, ParseError,
};
use crate::rings::perceive_rings;
use std::collections::{HashMap, HashSet, VecDeque};

#[derive(Debug, Clone)]
struct ParsedAtomMeta {
    bracketed: bool,
    explicit_h: Option<usize>,
}

/// Pure-Rust SMILES parser with automatic 2D/3D coordinate layout and explicit hydrogen placement.
/// Supports organic subset, aromatic lowercase, bracket atoms (`[nH]`, `[O-]`, `[NH3+]`, `[C@@H]`),
/// branches `(...)`, ring closures `1..9` and `%10..%99`, explicit bonds (`-`, `=`, `#`, `:`, `/`, `\`),
/// disconnected fragments `.`, and optional whitespace-separated molecule name.
pub fn parse_smiles(input: &str) -> Result<Molecule, ParseError> {
    let trimmed = input.trim();
    if trimmed.is_empty() {
        return Err(ParseError::InvalidSmiles("empty SMILES string".into()));
    }

    // Split optional trailing name (e.g. "CC(=O)Oc1ccccc1C(=O)O aspirin")
    let mut parts = trimmed.split_whitespace();
    let smiles_str = parts
        .next()
        .ok_or_else(|| ParseError::InvalidSmiles("missing SMILES token".into()))?;
    let mol_name = parts
        .next()
        .map(sanitize_resname)
        .unwrap_or_else(|| "SMI".to_string());

    let bytes = smiles_str.as_bytes();
    let len = bytes.len();
    let mut pos = 0usize;

    let mut atoms: Vec<Atom> = Vec::new();
    let mut atom_metas: Vec<ParsedAtomMeta> = Vec::new();
    let mut bonds: Vec<Bond> = Vec::new();
    let mut element_counts: HashMap<String, usize> = HashMap::new();

    let mut branch_stack: Vec<Option<usize>> = Vec::new();
    let mut current_atom: Option<usize> = None;
    let mut pending_bond: Option<BondOrder> = None;
    let mut ring_openings: HashMap<u32, (usize, Option<BondOrder>)> = HashMap::new();

    while pos < len {
        let ch = bytes[pos] as char;
        match ch {
            '(' => {
                branch_stack.push(current_atom);
                pos += 1;
            }
            ')' => {
                current_atom = branch_stack.pop().ok_or_else(|| {
                    ParseError::InvalidSmiles("unmatched closing parenthesis ')'".into())
                })?;
                pending_bond = None;
                pos += 1;
            }
            '.' => {
                current_atom = None;
                pending_bond = None;
                pos += 1;
            }
            '-' | '/' | '\\' => {
                pending_bond = Some(BondOrder::Single);
                pos += 1;
            }
            '=' => {
                pending_bond = Some(BondOrder::Double);
                pos += 1;
            }
            '#' => {
                pending_bond = Some(BondOrder::Triple);
                pos += 1;
            }
            ':' => {
                pending_bond = Some(BondOrder::Aromatic);
                pos += 1;
            }
            '0'..='9' | '%' => {
                let ring_num = if ch == '%' {
                    if pos + 2 >= len {
                        return Err(ParseError::InvalidSmiles("truncated %ring closure".into()));
                    }
                    let d1 = bytes[pos + 1] as char;
                    let d2 = bytes[pos + 2] as char;
                    if !d1.is_ascii_digit() || !d2.is_ascii_digit() {
                        return Err(ParseError::InvalidSmiles("invalid %ring digits".into()));
                    }
                    pos += 3;
                    (d1 as u32 - '0' as u32) * 10 + (d2 as u32 - '0' as u32)
                } else {
                    pos += 1;
                    ch as u32 - '0' as u32
                };

                let cur = current_atom.ok_or_else(|| {
                    ParseError::InvalidSmiles("ring closure without preceding atom".into())
                })?;

                if let Some((open_atom, open_bond)) = ring_openings.remove(&ring_num) {
                    if open_atom == cur {
                        return Err(ParseError::InvalidSmiles("self-loop ring closure".into()));
                    }
                    let order = pending_bond
                        .or(open_bond)
                        .unwrap_or_else(|| {
                            if atoms[open_atom].is_aromatic && atoms[cur].is_aromatic {
                                BondOrder::Aromatic
                            } else {
                                BondOrder::Single
                            }
                        });
                    bonds.push(Bond {
                        index: bonds.len(),
                        a: open_atom,
                        b: cur,
                        input_order: order,
                        kekule_order: order,
                        is_aromatic: order == BondOrder::Aromatic,
                        in_ring: true,
                    });
                } else {
                    ring_openings.insert(ring_num, (cur, pending_bond));
                }
                pending_bond = None;
            }
            '[' => {
                let end = smiles_str[pos..]
                    .find(']')
                    .map(|rel| pos + rel)
                    .ok_or_else(|| ParseError::InvalidSmiles("unclosed bracket atom '['".into()))?;
                let inner = &smiles_str[pos + 1..end];
                let (el, is_ar, fchg, exp_h) = parse_bracket_atom(inner)?;
                let idx = push_atom(
                    &mut atoms,
                    &mut element_counts,
                    &el,
                    is_ar,
                    fchg,
                );
                atom_metas.push(ParsedAtomMeta {
                    bracketed: true,
                    explicit_h: Some(exp_h),
                });
                if let Some(prev) = current_atom {
                    let order = pending_bond.unwrap_or_else(|| {
                        if atoms[prev].is_aromatic && atoms[idx].is_aromatic {
                            BondOrder::Aromatic
                        } else {
                            BondOrder::Single
                        }
                    });
                    bonds.push(Bond {
                        index: bonds.len(),
                        a: prev,
                        b: idx,
                        input_order: order,
                        kekule_order: order,
                        is_aromatic: order == BondOrder::Aromatic,
                        in_ring: false,
                    });
                }
                current_atom = Some(idx);
                pending_bond = None;
                pos = end + 1;
            }
            _ => {
                // Organic subset or aromatic lowercase atom
                let (el, is_ar, advance) = parse_organic_atom(&smiles_str[pos..])?;
                let idx = push_atom(&mut atoms, &mut element_counts, &el, is_ar, 0);
                atom_metas.push(ParsedAtomMeta {
                    bracketed: false,
                    explicit_h: None,
                });
                if let Some(prev) = current_atom {
                    let order = pending_bond.unwrap_or_else(|| {
                        if atoms[prev].is_aromatic && atoms[idx].is_aromatic {
                            BondOrder::Aromatic
                        } else {
                            BondOrder::Single
                        }
                    });
                    bonds.push(Bond {
                        index: bonds.len(),
                        a: prev,
                        b: idx,
                        input_order: order,
                        kekule_order: order,
                        is_aromatic: order == BondOrder::Aromatic,
                        in_ring: false,
                    });
                }
                current_atom = Some(idx);
                pending_bond = None;
                pos += advance;
            }
        }
    }

    if !ring_openings.is_empty() {
        return Err(ParseError::InvalidSmiles("unclosed ring digit".into()));
    }
    if atoms.is_empty() {
        return Err(ParseError::InvalidSmiles("no atoms parsed from SMILES".into()));
    }

    let total_formal_charge: i32 = atoms.iter().map(|a| a.formal_charge as i32).sum();
    let mut mol = Molecule {
        name: mol_name,
        format: InputFormat::Smiles,
        atoms,
        bonds,
        renames: Vec::new(),
        total_formal_charge,
    };

    mol.recompute_degrees_and_valence();

    // Generate clean 2D heavy-atom coordinates first
    layout_heavy_atom_coords(&mut mol);

    // Add explicit hydrogens (honoring bracket explicit H counts and organic-subset valences)
    add_smiles_hydrogens(&mut mol, &atom_metas);

    mol.recompute_degrees_and_valence();
    mol.compute_vis_projection();
    Ok(mol)
}

fn push_atom(
    atoms: &mut Vec<Atom>,
    counts: &mut HashMap<String, usize>,
    el: &str,
    is_aromatic: bool,
    formal_charge: i8,
) -> usize {
    let idx = atoms.len();
    let c = counts.entry(el.to_string()).or_insert(0);
    *c += 1;
    let name = format!("{}{}", el.to_uppercase(), *c);
    let (z, mass) = element_properties(el);
    atoms.push(Atom {
        index: idx,
        original_name: name.clone(),
        name,
        element: el.to_string(),
        atomic_number: z,
        x: 0.0,
        y: 0.0,
        z: 0.0,
        vis_x: 0.0,
        vis_y: 0.0,
        input_type: if is_aromatic {
            format!("{}.ar", el)
        } else {
            el.to_string()
        },
        formal_charge,
        degree: 0,
        valence: 0.0,
        is_aromatic,
        in_ring: false,
        ring_sizes: Vec::new(),
        is_bridgehead: false,
        cgenff_type: String::new(),
        mass,
        partial_charge: 0.0,
        charge_penalty: 0.0,
        is_lone_pair: false,
        lone_pair_spec: None,
    });
    idx
}

fn parse_organic_atom(s: &str) -> Result<(String, bool, usize), ParseError> {
    let bytes = s.as_bytes();
    if bytes.is_empty() {
        return Err(ParseError::InvalidSmiles("unexpected end of SMILES".into()));
    }
    if bytes.len() >= 2 {
        match &s[..2] {
            "Cl" => return Ok(("Cl".into(), false, 2)),
            "Br" => return Ok(("Br".into(), false, 2)),
            _ => {}
        }
    }
    match bytes[0] as char {
        'B' => Ok(("B".into(), false, 1)),
        'C' => Ok(("C".into(), false, 1)),
        'N' => Ok(("N".into(), false, 1)),
        'O' => Ok(("O".into(), false, 1)),
        'P' => Ok(("P".into(), false, 1)),
        'S' => Ok(("S".into(), false, 1)),
        'F' => Ok(("F".into(), false, 1)),
        'I' => Ok(("I".into(), false, 1)),
        'b' => Ok(("B".into(), true, 1)),
        'c' => Ok(("C".into(), true, 1)),
        'n' => Ok(("N".into(), true, 1)),
        'o' => Ok(("O".into(), true, 1)),
        'p' => Ok(("P".into(), true, 1)),
        's' => Ok(("S".into(), true, 1)),
        other => Err(ParseError::InvalidSmiles(format!(
            "unexpected SMILES token '{}'",
            other
        ))),
    }
}

fn parse_bracket_atom(inner: &str) -> Result<(String, bool, i8, usize), ParseError> {
    let bytes = inner.as_bytes();
    let len = bytes.len();
    let mut p = 0usize;

    // Skip optional isotope digits
    while p < len && (bytes[p] as char).is_ascii_digit() {
        p += 1;
    }
    if p >= len {
        return Err(ParseError::InvalidSmiles(format!(
            "missing element in bracket atom [{}]",
            inner
        )));
    }

    // Parse element symbol
    let first = bytes[p] as char;
    let is_ar = first.is_ascii_lowercase();
    let mut el = String::new();
    el.push(first.to_ascii_uppercase());
    p += 1;
    if !is_ar && p < len && (bytes[p] as char).is_ascii_lowercase() {
        let second = bytes[p] as char;
        // Careful: 'h' is never a 2nd letter of element unless Rh/Th, whereas 'H' is uppercase
        let two = format!("{}{}", el, second);
        if matches!(
            two.as_str(),
            "Cl" | "Br" | "Si" | "Na" | "Mg" | "Ca" | "Fe" | "Zn" | "Se" | "Li" | "Al" | "Cu" | "Mn"
        ) {
            el = two;
            p += 1;
        }
    }

    // Skip chirality (@ / @@)
    while p < len && bytes[p] == b'@' {
        p += 1;
    }

    // Parse optional explicit H count (H, H2, H3)
    let mut exp_h = 0usize;
    if p < len && bytes[p] == b'H' {
        p += 1;
        if p < len && (bytes[p] as char).is_ascii_digit() {
            exp_h = (bytes[p] - b'0') as usize;
            p += 1;
        } else {
            exp_h = 1;
        }
    }

    // Parse optional formal charge (+, -, +2, -2, ++, --)
    let mut fchg: i8 = 0;
    if p < len && (bytes[p] == b'+' || bytes[p] == b'-') {
        let sign: i8 = if bytes[p] == b'+' { 1 } else { -1 };
        let sym = bytes[p];
        p += 1;
        if p < len && (bytes[p] as char).is_ascii_digit() {
            let mag = (bytes[p] - b'0') as i8;
            fchg = sign * mag;
        } else {
            let mut count = 1i8;
            while p < len && bytes[p] == sym {
                count += 1;
                p += 1;
            }
            fchg = sign * count;
        }
    }

    Ok((el, is_ar, fchg, exp_h))
}

/// Pure-Rust 2D coordinate layout for heavy atoms:
/// 1) Places rings as regular polygons (stitching fused rings along shared edges)
/// 2) Fans out acyclic substituents along open angles
/// 3) Relaxes bond lengths & resolves overlaps with gentle force-directed refinement
fn layout_heavy_atom_coords(mol: &mut Molecule) {
    let n = mol.atoms.len();
    if n == 0 {
        return;
    }
    if n == 1 {
        return;
    }

    let bond_len = 1.45f64;
    let rings = perceive_rings(mol);
    let mut placed = vec![false; n];
    let mut pos = vec![(0.0f64, 0.0f64); n];

    // Helper: place a ring polygon given optional 2 already-placed adjacent vertices (shared fused edge)
    let place_ring = |ring_atoms: &[usize],
                      placed: &mut [bool],
                      pos: &mut [(f64, f64)],
                      mol: &Molecule| {
        let k = ring_atoms.len();
        let radius = bond_len / (2.0 * (std::f64::consts::PI / k as f64).sin());
        let step = std::f64::consts::TAU / (k as f64);

        // Check if two consecutive vertices are already placed (fused ring!)
        let mut shared_edge: Option<(usize, usize)> = None;
        for i in 0..k {
            let a = ring_atoms[i];
            let b = ring_atoms[(i + 1) % k];
            if placed[a] && placed[b] {
                shared_edge = Some((i, (i + 1) % k));
                break;
            }
        }

        if let Some((i0, i1)) = shared_edge {
            let (x0, y0) = pos[ring_atoms[i0]];
            let (x1, y1) = pos[ring_atoms[i1]];
            let mx = 0.5 * (x0 + x1);
            let my = 0.5 * (y0 + y1);
            let dx = x1 - x0;
            let dy = y1 - y0;
            let edge_len = (dx * dx + dy * dy).sqrt().max(1e-6);
            let apothem = (radius * radius - 0.25 * edge_len * edge_len)
                .max(0.1)
                .sqrt();
            // Choose normal pointing away from existing placed centroid
            let (nx1, ny1) = (-dy / edge_len, dx / edge_len);
            let (nx2, ny2) = (dy / edge_len, -dx / edge_len);
            let c1 = (mx + nx1 * apothem, my + ny1 * apothem);
            let c2 = (mx + nx2 * apothem, my + ny2 * apothem);

            let score = |cand: (f64, f64)| -> f64 {
                let mut min_d = f64::INFINITY;
                for idx in 0..placed.len() {
                    if placed[idx] && idx != ring_atoms[i0] && idx != ring_atoms[i1] {
                        let d = ((pos[idx].0 - cand.0).powi(2) + (pos[idx].1 - cand.1).powi(2))
                            .sqrt();
                        if d < min_d {
                            min_d = d;
                        }
                    }
                }
                min_d
            };
            let (cx, cy) = if score(c1) >= score(c2) { c1 } else { c2 };
            let a0 = (y0 - cy).atan2(x0 - cx);
            let a1 = (y1 - cy).atan2(x1 - cx);
            let mut diff = a1 - a0;
            while diff > std::f64::consts::PI {
                diff -= std::f64::consts::TAU;
            }
            while diff < -std::f64::consts::PI {
                diff += std::f64::consts::TAU;
            }
            let dir = if diff >= 0.0 { 1.0 } else { -1.0 };

            for offset in 0..k {
                let idx_in_ring = (i0 + offset) % k;
                let a_idx = ring_atoms[idx_in_ring];
                if !placed[a_idx] {
                    let ang = a0 + dir * step * (offset as f64);
                    pos[a_idx] = (cx + radius * ang.cos(), cy + radius * ang.sin());
                    placed[a_idx] = true;
                }
            }
            return;
        }

        // Check if 1 atom of the ring is already placed (spiro / linked ring)
        let mut anchor_pos: Option<usize> = None;
        for (i, &a) in ring_atoms.iter().enumerate() {
            if placed[a] {
                anchor_pos = Some(i);
                break;
            }
        }
        if let Some(ai) = anchor_pos {
            let a_idx = ring_atoms[ai];
            let (ax, ay) = pos[a_idx];
            // Point ring center away from placed neighbors of a_idx
            let mut sx = 0.0;
            let mut sy = 0.0;
            let mut cnt = 0;
            for &(nb, _) in &mol.neighbors(a_idx) {
                if placed[nb] {
                    sx += pos[nb].0 - ax;
                    sy += pos[nb].1 - ay;
                    cnt += 1;
                }
            }
            let out_ang = if cnt > 0 {
                (-sy).atan2(-sx)
            } else {
                0.0
            };
            let cx = ax + radius * out_ang.cos();
            let cy = ay + radius * out_ang.sin();
            let start_ang = (ay - cy).atan2(ax - cx);
            for offset in 1..k {
                let a = ring_atoms[(ai + offset) % k];
                if !placed[a] {
                    let ang = start_ang + step * (offset as f64);
                    pos[a] = (cx + radius * ang.cos(), cy + radius * ang.sin());
                    placed[a] = true;
                }
            }
            return;
        }

        // Fresh ring: place centered at next free x-offset
        let max_x = placed
            .iter()
            .enumerate()
            .filter(|&(_, &p)| p)
            .map(|(i, _)| pos[i].0)
            .fold(f64::NEG_INFINITY, f64::max);
        let cx = if max_x.is_finite() { max_x + 4.0 } else { 0.0 };
        let cy = 0.0;
        for (offset, &a) in ring_atoms.iter().enumerate() {
            let ang = step * (offset as f64);
            pos[a] = (cx + radius * ang.cos(), cy + radius * ang.sin());
            placed[a] = true;
        }
    };

    // Place rings (largest aromatic first, then fused neighbors iteratively)
    let mut ring_placed = vec![false; rings.len()];
    if !rings.is_empty() {
        // Seed with first 6-ring or largest ring
        let seed_ring = rings
            .iter()
            .enumerate()
            .max_by_key(|(_, r)| (r.size == 6, r.size))
            .map(|(i, _)| i)
            .unwrap_or(0);
        place_ring(&rings[seed_ring].atoms, &mut placed, &mut pos, mol);
        ring_placed[seed_ring] = true;

        // Iteratively place any ring sharing atoms with already placed atoms
        loop {
            let mut progress = false;
            for (ri, ring) in rings.iter().enumerate() {
                if ring_placed[ri] {
                    continue;
                }
                let shared = ring.atoms.iter().filter(|&&a| placed[a]).count();
                if shared >= 2 {
                    place_ring(&ring.atoms, &mut placed, &mut pos, mol);
                    ring_placed[ri] = true;
                    progress = true;
                }
            }
            if !progress {
                break;
            }
        }
    }

    // BFS outward from all placed atoms (or seed atom 0) placing acyclic atoms & remaining rings
    let mut queue: VecDeque<usize> = VecDeque::new();
    for (i, &is_placed) in placed.iter().enumerate() {
        if is_placed {
            queue.push_back(i);
        }
    }
    if queue.is_empty() {
        pos[0] = (0.0, 0.0);
        placed[0] = true;
        queue.push_back(0);
    }

    while placed.iter().any(|&p| !p) {
        if let Some(u) = queue.pop_front() {
            // Check if u belongs to an unplaced ring
            for (ri, ring) in rings.iter().enumerate() {
                if !ring_placed[ri] && ring.atoms.contains(&u) {
                    place_ring(&ring.atoms, &mut placed, &mut pos, mol);
                    ring_placed[ri] = true;
                    for &ra in &ring.atoms {
                        queue.push_back(ra);
                    }
                }
            }

            let nbrs = mol.neighbors(u);
            let unplaced_nbrs: Vec<usize> = nbrs
                .iter()
                .map(|&(nb, _)| nb)
                .filter(|&nb| !placed[nb])
                .collect();
            if unplaced_nbrs.is_empty() {
                continue;
            }

            // Compute average direction of already-placed neighbors of u
            let (ux, uy) = pos[u];
            let placed_nbrs: Vec<usize> = nbrs
                .iter()
                .map(|&(nb, _)| nb)
                .filter(|&nb| placed[nb])
                .collect();

            let base_angle = if placed_nbrs.is_empty() {
                0.0
            } else {
                let mut sx = 0.0;
                let mut sy = 0.0;
                for &pnb in &placed_nbrs {
                    let dx = pos[pnb].0 - ux;
                    let dy = pos[pnb].1 - uy;
                    let l = (dx * dx + dy * dy).sqrt().max(1e-6);
                    sx += dx / l;
                    sy += dy / l;
                }
                (-sy).atan2(-sx)
            };

            let m = unplaced_nbrs.len();
            for (k, &nb) in unplaced_nbrs.iter().enumerate() {
                let offset = if m == 1 {
                    if placed_nbrs.len() == 1 {
                        // Zig-zag chain alternating ±60° (120° bond angle)
                        if u % 2 == 0 {
                            std::f64::consts::FRAC_PI_3
                        } else {
                            -std::f64::consts::FRAC_PI_3
                        }
                    } else {
                        0.0
                    }
                } else {
                    let spread = std::f64::consts::PI * 0.72;
                    let frac = (k as f64) / ((m - 1) as f64) - 0.5;
                    frac * spread
                };
                let ang = base_angle + offset;
                pos[nb] = (ux + bond_len * ang.cos(), uy + bond_len * ang.sin());
                placed[nb] = true;
                queue.push_back(nb);
            }
        } else {
            // Disconnected component
            if let Some(next_unplaced) = placed.iter().position(|&p| !p) {
                let max_x = pos.iter().map(|p| p.0).fold(0.0f64, f64::max);
                pos[next_unplaced] = (max_x + 3.5, 0.0);
                placed[next_unplaced] = true;
                queue.push_back(next_unplaced);
            }
        }
    }

    // Gentle 2D spring + non-bonded repulsion relaxation (80 iterations) to prevent any collisions
    let mut adj_set: HashSet<(usize, usize)> = HashSet::new();
    for b in &mol.bonds {
        adj_set.insert((b.a.min(b.b), b.a.max(b.b)));
    }
    for iter in 0..80 {
        let mut forces = vec![(0.0f64, 0.0f64); n];
        let step_scale = 0.14 * (1.0 - (iter as f64) / 100.0);

        // Bond springs
        for b in &mol.bonds {
            let (ax, ay) = pos[b.a];
            let (bx, by) = pos[b.b];
            let dx = bx - ax;
            let dy = by - ay;
            let d = (dx * dx + dy * dy).sqrt().max(1e-4);
            let target = if b.input_order == BondOrder::Triple {
                1.22
            } else if b.input_order == BondOrder::Double {
                1.34
            } else {
                bond_len
            };
            let f = (d - target) * 0.6;
            let fx = (dx / d) * f;
            let fy = (dy / d) * f;
            forces[b.a].0 += fx;
            forces[b.a].1 += fy;
            forces[b.b].0 -= fx;
            forces[b.b].1 -= fy;
        }

        // Non-bonded repulsion for atoms closer than 2.2 Å
        for i in 0..n {
            for j in (i + 1)..n {
                if adj_set.contains(&(i, j)) {
                    continue;
                }
                let dx = pos[j].0 - pos[i].0;
                let dy = pos[j].1 - pos[i].1;
                let d2 = dx * dx + dy * dy;
                if d2 < 4.84 {
                    let d = d2.sqrt().max(0.05);
                    let rep = (2.2 - d) * 0.45 / d;
                    let fx = dx * rep;
                    let fy = dy * rep;
                    forces[i].0 -= fx;
                    forces[i].1 -= fy;
                    forces[j].0 += fx;
                    forces[j].1 += fy;
                }
            }
        }

        for i in 0..n {
            let fx = forces[i].0.clamp(-0.6, 0.6);
            let fy = forces[i].1.clamp(-0.6, 0.6);
            pos[i].0 += fx * step_scale;
            pos[i].1 += fy * step_scale;
        }
    }

    // Center coordinates around origin and add subtle 3D depth for sp3 atoms
    let cx = pos.iter().map(|p| p.0).sum::<f64>() / (n as f64);
    let cy = pos.iter().map(|p| p.1).sum::<f64>() / (n as f64);
    for (i, &(px, py)) in pos.iter().enumerate() {
        mol.atoms[i].x = px - cx;
        mol.atoms[i].y = py - cy;
        mol.atoms[i].z = if mol.atoms[i].is_aromatic {
            0.0
        } else {
            // Subtle realistic 3D puckering for aliphatic atoms
            (((i as f64) * 1.7).sin()) * 0.18
        };
    }
}

fn add_smiles_hydrogens(mol: &mut Molecule, metas: &[ParsedAtomMeta]) {
    let mut h_counter = 0usize;

    for (i, meta) in metas.iter().enumerate() {
        let el = mol.atoms[i].element.clone();
        if el == "H" || el == "LP" {
            continue;
        }

        let need_h = if meta.bracketed {
            meta.explicit_h.unwrap_or(0)
        } else {
            // Organic-subset implicit H calculation
            let mut bo_sum = 0.0f64;
            let mut ar_bonds = 0usize;
            for b in &mol.bonds {
                if b.a == i || b.b == i {
                    match b.input_order {
                        BondOrder::Single => bo_sum += 1.0,
                        BondOrder::Double => bo_sum += 2.0,
                        BondOrder::Triple => bo_sum += 3.0,
                        BondOrder::Aromatic | BondOrder::Amide => {
                            bo_sum += 1.5;
                            ar_bonds += 1;
                        }
                    }
                }
            }
            let fc = mol.atoms[i].formal_charge;
            if mol.atoms[i].is_aromatic && ar_bonds >= 2 {
                // In aromatic rings:
                // - c with 2 aromatic bonds and 0 exocyclic bonds needs 1 H (total deg 3)
                // - c with exocyclic double bond (e.g. c(=O)) needs 0 H
                // - n (unbracketed) in SMILES is pyridine-like =N- -> 0 H (pyrrole NH is written [nH])
                // - o, s -> 0 H
                match el.as_str() {
                    "C" => {
                        let non_ar_bo = bo_sum - (ar_bonds as f64) * 1.5;
                        if non_ar_bo < 0.5 && ar_bonds == 2 {
                            1
                        } else {
                            0
                        }
                    }
                    _ => 0,
                }
            } else {
                let target: f64 = match (el.as_str(), fc) {
                    ("C", 0) => 4.0,
                    ("C", _) => 3.0,
                    ("N", 0) => {
                        if bo_sum > 3.5 {
                            5.0
                        } else {
                            3.0
                        }
                    }
                    ("N", f) if f > 0 => 4.0,
                    ("N", f) if f < 0 => 2.0,
                    ("O", 0) => 2.0,
                    ("O", f) if f > 0 => 3.0,
                    ("O", f) if f < 0 => 1.0,
                    ("S", 0) => {
                        if bo_sum <= 2.0 {
                            2.0
                        } else if bo_sum <= 4.0 {
                            4.0
                        } else {
                            6.0
                        }
                    }
                    ("P", 0) => {
                        if bo_sum <= 3.0 {
                            3.0
                        } else {
                            5.0
                        }
                    }
                    ("B", 0) => 3.0,
                    ("F" | "Cl" | "Br" | "I", 0) => 1.0,
                    _ => 0.0,
                };
                let diff = target - bo_sum;
                if diff > 0.49 {
                    diff.round() as usize
                } else {
                    0
                }
            }
        };

        if need_h == 0 {
            continue;
        }

        let (ax, ay, az) = (mol.atoms[i].x, mol.atoms[i].y, mol.atoms[i].z);
        let nbrs = mol.neighbors(i);
        let mut sx = 0.0;
        let mut sy = 0.0;
        let mut sz = 0.0;
        for &(nb, _) in &nbrs {
            let dx = mol.atoms[nb].x - ax;
            let dy = mol.atoms[nb].y - ay;
            let dz = mol.atoms[nb].z - az;
            let l = (dx * dx + dy * dy + dz * dz).sqrt().max(1e-6);
            sx += dx / l;
            sy += dy / l;
            sz += dz / l;
        }
        let (ox, oy, oz) = {
            let l = (sx * sx + sy * sy + sz * sz).sqrt();
            if l > 1e-4 {
                (-sx / l, -sy / l, -sz / l)
            } else {
                (1.0, 0.0, 0.0)
            }
        };

        // Orthonormal basis perpendicular to (ox, oy, oz)
        let (rx, ry, rz) = if oz.abs() < 0.85 {
            (0.0, 0.0, 1.0)
        } else {
            (0.0, 1.0, 0.0)
        };
        let ux = oy * rz - oz * ry;
        let uy = oz * rx - ox * rz;
        let uz = ox * ry - oy * rx;
        let ul = (ux * ux + uy * uy + uz * uz).sqrt().max(1e-6);
        let (ux, uy, uz) = (ux / ul, uy / ul, uz / ul);
        let vx = oy * uz - oz * uy;
        let vy = oz * ux - ox * uz;
        let vz = ox * uy - oy * ux;

        let h_len = match el.as_str() {
            "O" | "N" => 0.99,
            "S" => 1.34,
            _ => 1.09,
        };

        for k in 0..need_h {
            h_counter += 1;
            let (dx, dy, dz) = if need_h == 1 {
                (ox, oy, oz)
            } else if need_h == 2 {
                let sign = if k == 0 { 1.0 } else { -1.0 };
                (
                    ox * 0.72 + ux * 0.45 * sign + vx * 0.52 * sign,
                    oy * 0.72 + uy * 0.45 * sign + vy * 0.52 * sign,
                    oz * 0.72 + uz * 0.45 * sign + vz * 0.52 * sign,
                )
            } else {
                let ang = (k as f64) * std::f64::consts::TAU / (need_h as f64);
                let ca = ang.cos() * 0.82;
                let sa = ang.sin() * 0.82;
                (
                    ox * 0.58 + ux * ca + vx * sa,
                    oy * 0.58 + uy * ca + vy * sa,
                    oz * 0.58 + uz * ca + vz * sa,
                )
            };
            let dlen = (dx * dx + dy * dy + dz * dz).sqrt().max(1e-6);
            let h_idx = mol.atoms.len();
            let h_name = format!("H{}", h_counter);
            let (_, h_mass) = element_properties("H");
            mol.atoms.push(Atom {
                index: h_idx,
                original_name: h_name.clone(),
                name: h_name,
                element: "H".into(),
                atomic_number: 1,
                x: ax + (dx / dlen) * h_len,
                y: ay + (dy / dlen) * h_len,
                z: az + (dz / dlen) * h_len,
                vis_x: 0.0,
                vis_y: 0.0,
                input_type: "H".into(),
                formal_charge: 0,
                degree: 1,
                valence: 1.0,
                is_aromatic: false,
                in_ring: false,
                ring_sizes: Vec::new(),
                is_bridgehead: false,
                cgenff_type: String::new(),
                mass: h_mass,
                partial_charge: 0.0,
                charge_penalty: 0.0,
                is_lone_pair: false,
                lone_pair_spec: None,
            });
            mol.bonds.push(Bond {
                index: mol.bonds.len(),
                a: i,
                b: h_idx,
                input_order: BondOrder::Single,
                kekule_order: BondOrder::Single,
                is_aromatic: false,
                in_ring: false,
            });
        }
    }
}

/// Generate a clean, valid SMILES string from any Kekulé `Molecule` (MOL2, SDF, PDB, or SMILES).
pub fn molecule_to_smiles(mol: &Molecule) -> String {
    let heavy_indices: Vec<usize> = mol
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| !a.is_lone_pair && a.element != "H")
        .map(|(i, _)| i)
        .collect();

    if heavy_indices.is_empty() {
        return String::new();
    }

    let is_heavy: HashSet<usize> = heavy_indices.iter().copied().collect();

    // Build heavy-atom adjacency list: node -> Vec<(neighbor, bond_index)>
    let mut adj: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
    for &i in &heavy_indices {
        adj.insert(i, Vec::new());
    }
    for (bi, b) in mol.bonds.iter().enumerate() {
        if is_heavy.contains(&b.a) && is_heavy.contains(&b.b) {
            adj.entry(b.a).or_default().push((b.b, bi));
            adj.entry(b.b).or_default().push((b.a, bi));
        }
    }
    // Sort neighbor lists deterministically (non-ring / low-degree branches first, then index)
    for list in adj.values_mut() {
        list.sort_by_key(|&(nb, _)| (mol.atoms[nb].in_ring as u8, nb));
    }

    // Count explicit attached hydrogens per heavy atom (for [nH], [NH3+], etc.)
    let mut h_counts: HashMap<usize, usize> = HashMap::new();
    for b in &mol.bonds {
        if is_heavy.contains(&b.a) && mol.atoms[b.b].element == "H" {
            *h_counts.entry(b.a).or_insert(0) += 1;
        } else if is_heavy.contains(&b.b) && mol.atoms[b.a].element == "H" {
            *h_counts.entry(b.b).or_insert(0) += 1;
        }
    }

    // DFS spanning tree to identify ring-closure (back) edges
    let mut visited: HashSet<usize> = HashSet::new();
    let mut tree_children: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
    let mut ring_closures: HashMap<usize, Vec<(u32, Option<char>)>> = HashMap::new();
    let mut seen_back_bonds: HashSet<usize> = HashSet::new();
    let mut next_ring_id: u32 = 1;
    let mut roots: Vec<usize> = Vec::new();

    // Order candidate roots: terminal (degree 1) non-ring heavy atoms first for readable SMILES
    let mut ordered_starts = heavy_indices.clone();
    ordered_starts.sort_by_key(|&i| {
        let hdeg = adj.get(&i).map(|v| v.len()).unwrap_or(0);
        (
            if hdeg == 1 { 0 } else { 1 },
            mol.atoms[i].in_ring as u8,
            hdeg,
            i,
        )
    });

    #[allow(clippy::too_many_arguments)]
    fn dfs_build(
        u: usize,
        parent: Option<usize>,
        mol: &Molecule,
        adj: &HashMap<usize, Vec<(usize, usize)>>,
        visited: &mut HashSet<usize>,
        tree_children: &mut HashMap<usize, Vec<(usize, usize)>>,
        ring_closures: &mut HashMap<usize, Vec<(u32, Option<char>)>>,
        seen_back_bonds: &mut HashSet<usize>,
        next_ring_id: &mut u32,
    ) {
        visited.insert(u);
        if let Some(nbrs) = adj.get(&u) {
            for &(v, bi) in nbrs {
                if Some(v) == parent {
                    continue;
                }
                if !visited.contains(&v) {
                    tree_children.entry(u).or_default().push((v, bi));
                    dfs_build(
                        v,
                        Some(u),
                        mol,
                        adj,
                        visited,
                        tree_children,
                        ring_closures,
                        seen_back_bonds,
                        next_ring_id,
                    );
                } else if seen_back_bonds.insert(bi) {
                    let rid = *next_ring_id;
                    *next_ring_id += 1;
                    let bsym = smiles_bond_symbol(mol, bi);
                    ring_closures.entry(u).or_default().push((rid, bsym));
                    ring_closures.entry(v).or_default().push((rid, None));
                }
            }
        }
    }

    for &start in &ordered_starts {
        if !visited.contains(&start) {
            roots.push(start);
            dfs_build(
                start,
                None,
                mol,
                &adj,
                &mut visited,
                &mut tree_children,
                &mut ring_closures,
                &mut seen_back_bonds,
                &mut next_ring_id,
            );
        }
    }

    fn emit_dfs(
        u: usize,
        mol: &Molecule,
        h_counts: &HashMap<usize, usize>,
        tree_children: &HashMap<usize, Vec<(usize, usize)>>,
        ring_closures: &HashMap<usize, Vec<(u32, Option<char>)>>,
        out: &mut String,
    ) {
        out.push_str(&format_smiles_atom(&mol.atoms[u], *h_counts.get(&u).unwrap_or(&0)));
        if let Some(closures) = ring_closures.get(&u) {
            for &(rid, bsym) in closures {
                if let Some(c) = bsym {
                    out.push(c);
                }
                if rid < 10 {
                    out.push_str(&rid.to_string());
                } else {
                    out.push_str(&format!("%{}", rid));
                }
            }
        }
        if let Some(children) = tree_children.get(&u) {
            for (idx, &(v, bi)) in children.iter().enumerate() {
                let is_last = idx + 1 == children.len();
                if !is_last {
                    out.push('(');
                }
                if let Some(c) = smiles_bond_symbol(mol, bi) {
                    out.push(c);
                }
                emit_dfs(v, mol, h_counts, tree_children, ring_closures, out);
                if !is_last {
                    out.push(')');
                }
            }
        }
    }

    let mut out = String::new();
    for (ci, &root) in roots.iter().enumerate() {
        if ci > 0 {
            out.push('.');
        }
        emit_dfs(
            root,
            mol,
            &h_counts,
            &tree_children,
            &ring_closures,
            &mut out,
        );
    }
    out
}

fn smiles_bond_symbol(mol: &Molecule, bond_idx: usize) -> Option<char> {
    let b = &mol.bonds[bond_idx];
    if b.is_aromatic && mol.atoms[b.a].is_aromatic && mol.atoms[b.b].is_aromatic {
        return None;
    }
    match b.kekule_order {
        BondOrder::Double => Some('='),
        BondOrder::Triple => Some('#'),
        _ => None,
    }
}

fn format_smiles_atom(atom: &Atom, h_count: usize) -> String {
    let el = atom.element.as_str();
    let fc = atom.formal_charge;
    if atom.is_aromatic && matches!(el, "C" | "N" | "O" | "S" | "P" | "B") {
        let lower = el.to_lowercase();
        if fc != 0 || (el == "N" && h_count > 0) {
            let mut s = format!("[{}", lower);
            if h_count == 1 {
                s.push('H');
            } else if h_count > 1 {
                s.push_str(&format!("H{}", h_count));
            }
            if fc > 0 {
                s.push('+');
                if fc > 1 {
                    s.push_str(&fc.to_string());
                }
            } else if fc < 0 {
                s.push('-');
                if fc < -1 {
                    s.push_str(&(-fc).to_string());
                }
            }
            s.push(']');
            return s;
        }
        return lower;
    }

    let is_organic = matches!(el, "B" | "C" | "N" | "O" | "P" | "S" | "F" | "Cl" | "Br" | "I");
    if is_organic && fc == 0 {
        return el.to_string();
    }

    let mut s = format!("[{}", el);
    if h_count == 1 {
        s.push('H');
    } else if h_count > 1 {
        s.push_str(&format!("H{}", h_count));
    }
    if fc > 0 {
        s.push('+');
        if fc > 1 {
            s.push_str(&fc.to_string());
        }
    } else if fc < 0 {
        s.push('-');
        if fc < -1 {
            s.push_str(&(-fc).to_string());
        }
    }
    s.push(']');
    s
}

/// Heuristic check: does this single-line input look like a SMILES string?
pub fn looks_like_smiles(trimmed: &str) -> bool {
    if trimmed.is_empty() || trimmed.contains('\n') {
        return false;
    }
    if trimmed.starts_with("ATOM")
        || trimmed.starts_with("HETATM")
        || trimmed.starts_with("@<TRIPOS>")
    {
        return false;
    }
    let token = trimmed.split_whitespace().next().unwrap_or("");
    if token.is_empty() || token.len() > 2048 {
        return false;
    }
    // Must contain at least one element letter and only valid SMILES characters
    let has_chem = token.chars().any(|c| matches!(c, 'C' | 'c' | 'N' | 'n' | 'O' | 'o' | 'S' | 's' | 'P' | 'B'));
    let all_valid = token.chars().all(|c| {
        c.is_ascii_alphanumeric()
            || matches!(
                c,
                '(' | ')' | '[' | ']' | '=' | '#' | ':' | '-' | '+' | '@' | '/' | '\\' | '%' | '.'
            )
    });
    has_chem && all_valid
}
