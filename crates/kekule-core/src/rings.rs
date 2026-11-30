use crate::graph::Molecule;
use serde::{Deserialize, Serialize};
use std::collections::{HashSet, VecDeque};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Ring {
    pub id: usize,
    pub atoms: Vec<usize>,
    pub atom_names: Vec<String>,
    pub bonds: Vec<usize>,
    pub size: usize,
    pub is_aromatic: bool,
    pub fused_with: Vec<usize>,
}

impl Ring {
    pub fn charmm_comment(&self) -> String {
        let marker = if self.is_aromatic { "*" } else { " " };
        format!("!RING {} {} {}", marker, self.size, self.atom_names.join(" "))
    }
}

/// Stage 2: Ring Perception (`ringper`).
/// Discovers SSSR / relevant small rings up to size 8, annotates ring membership,
/// fused ring pairs, and bridgehead atoms.
pub fn perceive_rings(mol: &mut Molecule) -> Vec<Ring> {
    let n = mol.atoms.len();
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for bond in &mol.bonds {
        adj[bond.a].push((bond.b, bond.index));
        adj[bond.b].push((bond.a, bond.index));
    }

    // Collect shortest cycles passing through each bond (relevant ring set up to size 8)
    let mut candidate_cycles: Vec<Vec<usize>> = Vec::new();
    let mut seen_sets: HashSet<Vec<usize>> = HashSet::new();

    for bond in &mol.bonds {
        // BFS from bond.a to bond.b without using `bond.index`
        let mut queue: VecDeque<usize> = VecDeque::new();
        let mut parent: Vec<Option<usize>> = vec![None; n];
        let mut dist: Vec<usize> = vec![usize::MAX; n];

        dist[bond.a] = 0;
        queue.push_back(bond.a);

        while let Some(u) = queue.pop_front() {
            if dist[u] >= 7 {
                continue;
            }
            if u == bond.b {
                break;
            }
            for &(v, b_idx) in &adj[u] {
                if b_idx == bond.index {
                    continue;
                }
                if dist[v] == usize::MAX {
                    dist[v] = dist[u] + 1;
                    parent[v] = Some(u);
                    queue.push_back(v);
                }
            }
        }

        if dist[bond.b] != usize::MAX && dist[bond.b] + 1 <= 8 {
            // Reconstruct ordered ring path
            let mut path = Vec::new();
            let mut cur = Some(bond.b);
            while let Some(node) = cur {
                path.push(node);
                cur = parent[node];
            }
            if path.len() >= 3 && path.len() <= 8 {
                let mut key = path.clone();
                key.sort_unstable();
                if seen_sets.insert(key) {
                    candidate_cycles.push(canonicalize_cycle(path));
                }
            }
        }
    }

    // Sort smallest rings first so chorded macrocycles can be filtered out if they are unions of smaller rings
    candidate_cycles.sort_by_key(|c| c.len());

    // Keep elementary cycles (no proper subset of vertices already forming a smaller ring + chord)
    let mut kept_cycles: Vec<Vec<usize>> = Vec::new();
    let mut covered_bond_sets: Vec<HashSet<usize>> = Vec::new();

    for cycle in candidate_cycles {
        let mut bset = HashSet::new();
        let len = cycle.len();
        for i in 0..len {
            let u = cycle[i];
            let v = cycle[(i + 1) % len];
            if let Some(b) = mol.bond_between(u, v) {
                bset.insert(b.index);
            }
        }
        // Check if this larger cycle is purely the symmetric difference of two smaller rings
        let mut is_composite = false;
        if len >= 7 {
            for i in 0..covered_bond_sets.len() {
                for j in (i + 1)..covered_bond_sets.len() {
                    let sym: HashSet<usize> = covered_bond_sets[i]
                        .symmetric_difference(&covered_bond_sets[j])
                        .copied()
                        .collect();
                    if sym == bset {
                        is_composite = true;
                        break;
                    }
                }
                if is_composite {
                    break;
                }
            }
        }
        if !is_composite {
            kept_cycles.push(cycle);
            covered_bond_sets.push(bset);
        }
    }

    // Build Ring structures
    let mut rings: Vec<Ring> = kept_cycles
        .into_iter()
        .enumerate()
        .map(|(id, atoms)| {
            let mut bonds = Vec::with_capacity(atoms.len());
            for i in 0..atoms.len() {
                let u = atoms[i];
                let v = atoms[(i + 1) % atoms.len()];
                if let Some(b) = mol.bond_between(u, v) {
                    bonds.push(b.index);
                }
            }
            let atom_names = atoms.iter().map(|&idx| mol.atoms[idx].name.clone()).collect();
            let size = atoms.len();
            Ring {
                id,
                atoms,
                atom_names,
                bonds,
                size,
                is_aromatic: false,
                fused_with: Vec::new(),
            }
        })
        .collect();

    // Detect fused rings (sharing >= 2 atoms)
    for i in 0..rings.len() {
        for j in (i + 1)..rings.len() {
            let shared = rings[i]
                .atoms
                .iter()
                .filter(|a| rings[j].atoms.contains(a))
                .count();
            if shared >= 2 {
                rings[i].fused_with.push(j);
                rings[j].fused_with.push(i);
            }
        }
    }

    // Annotate atoms and bonds
    for atom in &mut mol.atoms {
        atom.in_ring = false;
        atom.ring_sizes.clear();
        atom.is_bridgehead = false;
    }
    for bond in &mut mol.bonds {
        bond.in_ring = false;
    }

    let mut atom_ring_count = vec![0usize; n];
    for ring in &rings {
        for &a_idx in &ring.atoms {
            mol.atoms[a_idx].in_ring = true;
            if !mol.atoms[a_idx].ring_sizes.contains(&ring.size) {
                mol.atoms[a_idx].ring_sizes.push(ring.size);
            }
            atom_ring_count[a_idx] += 1;
        }
        for &b_idx in &ring.bonds {
            mol.bonds[b_idx].in_ring = true;
        }
    }
    for (idx, &count) in atom_ring_count.iter().enumerate() {
        if count >= 2 {
            // Bridgehead or ring-fusion junction
            mol.atoms[idx].is_bridgehead = true;
        }
    }

    rings
}

fn canonicalize_cycle(mut cycle: Vec<usize>) -> Vec<usize> {
    if cycle.is_empty() {
        return cycle;
    }
    let min_pos = cycle
        .iter()
        .enumerate()
        .min_by_key(|&(_, &v)| v)
        .map(|(i, _)| i)
        .unwrap_or(0);
    cycle.rotate_left(min_pos);
    if cycle.len() > 2 && cycle[1] > cycle[cycle.len() - 1] {
        cycle[1..].reverse();
    }
    cycle
}
