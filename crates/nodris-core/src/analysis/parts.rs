//! Connected parts of the equation graph.
//!
//! Each equation is a vertex. The equations of one element are joined, and
//! a tied degree of freedom joins its masters. Two equations in one part
//! have a path of such joins between them. Two parts have none, so neither
//! part can move the other. The parts are found with union-find before the
//! factorisation, and each part is solved on its own. A part with no
//! support still fails, but the failure names the joints of that part. A
//! pivot number names nothing a user can find.
//!
//! The joins come from the elements, not from the stored values. A frame
//! element has exact zeros between some of its degrees of freedom, and a
//! value-based split would cut one frame into pieces. The joins say which
//! equations one element can move together, which is the coupling the graph
//! needs.

use std::collections::BTreeMap;

use crate::element::DOF_PER_NODE;
use crate::math::SparseMatrix;
use crate::model::NodeId;

use super::assemble::{ElementSet, StiffnessMatrix};

/// One connected part of the solved system.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SolvePart {
    /// Equations in this part, in global equation numbering.
    pub(crate) equations: Vec<usize>,
    /// Joint ids in this part, in model order.
    nodes: Vec<NodeId>,
}

impl SolvePart {
    /// Joint ids of this part. A mesh node has no document id, so a part
    /// that holds only mesh nodes has an empty list here.
    pub fn nodes(&self) -> &[NodeId] {
        &self.nodes
    }

}

/// Union-find over equations. Path halving keeps a root lookup near constant.
mod union_find {
    pub struct UnionFind {
        parent: Vec<usize>,
    }

    impl UnionFind {
        pub fn new(count: usize) -> Self {
            Self {
                parent: (0..count).collect(),
            }
        }

        pub fn find(&mut self, mut item: usize) -> usize {
            while self.parent[item] != item {
                self.parent[item] = self.parent[self.parent[item]];
                item = self.parent[item];
            }
            item
        }

        pub fn union(&mut self, first: usize, second: usize) {
            let (first, second) = (self.find(first), self.find(second));
            if first != second {
                self.parent[second] = first;
            }
        }
    }
}

/// Joint ids of the given equations, in model order, each once.
fn nodes_of(set: &ElementSet, equations: &[usize]) -> Vec<NodeId> {
    let mut nodes: Vec<NodeId> = Vec::new();
    for &equation in equations {
        let Some(dof) = set.equations().dof(equation) else {
            continue;
        };
        let Some(id) = set.node_id(dof / DOF_PER_NODE) else {
            continue;
        };
        if !nodes.contains(&id) {
            nodes.push(id);
        }
    }
    nodes
}

/// The connected parts of the equation graph of a set.
///
/// The graph joins the expanded equations of each element: itself for a
/// plain degree of freedom, its masters for a tied one, and nothing for a
/// held or empty one. So a tie joins the parts it connects, and a held
/// joint is not an equation and joins nothing.
///
/// Parts are ordered by their first equation. Joints are in model order and
/// appear once each, even when a joint has several equations in the part.
pub fn parts_of(set: &ElementSet) -> Vec<SolvePart> {
    let count = set.equations().equation_count();
    if count == 0 {
        return Vec::new();
    }
    let mut union_find = union_find::UnionFind::new(count);

    for instance in set.elements() {
        let mut joined: Vec<usize> = Vec::new();
        for &dof in instance.element().dofs() {
            for (equation, _) in set.expansion(dof) {
                joined.push(equation);
            }
        }
        joined.sort_unstable();
        joined.dedup();
        for pair in joined.windows(2) {
            union_find.union(pair[0], pair[1]);
        }
    }

    // Group equations by root. A map in equation order keeps the parts in
    // order of their first equation without a second sort.
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut by_root: BTreeMap<usize, usize> = BTreeMap::new();
    for equation in 0..count {
        let root = union_find.find(equation);
        match by_root.get(&root) {
            Some(&slot) => groups[slot].push(equation),
            None => {
                by_root.insert(root, groups.len());
                groups.push(vec![equation]);
            }
        }
    }

    groups
        .into_iter()
        .map(|equations| {
            let nodes = nodes_of(set, &equations);
            SolvePart { equations, nodes }
        })
        .collect()
}

/// The submatrix of one part, in the part's own numbering.
///
/// Only the lower triangle is stored, so each stored entry of the full
/// matrix in the part is written once, under the local numbers of the part.
/// An entry outside the part cannot occur: the part is a connected
/// component of the element joins, and every stored entry comes from one.
pub(crate) fn submatrix(
    matrix: &StiffnessMatrix,
    part: &SolvePart,
    local_of: &[usize],
) -> StiffnessMatrix {
    let assembled = matrix.matrix();
    let mut sub = SparseMatrix::new(part.equations.len());
    let mut widest = 1usize;
    for (local_row, &equation) in part.equations.iter().enumerate() {
        for &(column, value) in assembled.row(equation) {
            let Some(&local_column) = local_of.get(column) else {
                debug_assert!(false, "coupling leaves its part");
                continue;
            };
            if value == 0.0 && local_column != local_row {
                // An explicit zero joins the part by its element, but it
                // stores no stiffness and needs no slot in the submatrix.
                continue;
            }
            sub.add_symmetric(local_row, local_column, value);
            widest = widest.max(local_row.abs_diff(local_column) + 1);
        }
    }
    StiffnessMatrix::from_parts(sub, widest)
}
