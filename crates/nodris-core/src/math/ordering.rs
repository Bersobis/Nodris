//! Elimination orderings for the sparse factorisation.
//!
//! A symmetric matrix factors without pivoting once its equations are ordered
//! so that eliminating one joins few of the remaining ones. The two rules here
//! are a local rule and a divide-and-conquer rule. Neither is always smaller,
//! so the factor counts the entries each one needs and keeps the cheaper. The
//! count and the fill pattern come from one elimination pass per ordering, so
//! the choice costs one pass each and no extra pattern build.
//!
//! [`minimum_degree`] takes the equation with the fewest remaining neighbours.
//! [`nested_dissection`] splits the graph by a level cut narrowed to the nodes
//! that join both sides, orders each side the same way, and numbers the
//! separator last. A part with no small separator is ordered by minimum degree,
//! so the recursion always ends.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::index::OldIndex;

/// A part at or below this size is ordered by minimum degree inside nested
/// dissection, because a separator would be most of the part.
const SMALL_PART: usize = 64;

/// A part is not split when its best separator holds more than this share of
/// its nodes: a separator that large buys nothing.
const SEPARATOR_SHARE: usize = 4;

/// An elimination ordering a factor can use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ordering {
    /// Place the equation with the fewest remaining neighbours next.
    MinimumDegree,
    /// Split the graph, order each side, then number the separator last.
    NestedDissection,
}

impl Ordering {
    /// Stable name, for a report.
    pub fn name(self) -> &'static str {
        match self {
            Self::MinimumDegree => "minimum degree",
            Self::NestedDissection => "nested dissection",
        }
    }

    pub(crate) fn index(self) -> usize {
        match self {
            Self::MinimumDegree => 0,
            Self::NestedDissection => 1,
        }
    }
}

/// An ordering together with the exact fill pattern of its factor.
pub(crate) struct Elimination {
    pub ordering: Ordering,
    pub permutation: Vec<OldIndex>,
    pub pattern: Vec<Vec<usize>>,
    pub stored: usize,
}

/// Both orderings in the order of [`Ordering::index`], for a factor that keeps
/// the smaller.
pub(crate) fn candidates(graph: &[Vec<usize>]) -> [Elimination; 2] {
    [
        elimination(graph, Ordering::MinimumDegree),
        elimination(graph, Ordering::NestedDissection),
    ]
}

/// One ordering and the row pattern of its factor.
///
/// Each rule runs one elimination pass that both numbers the graph and builds
/// its fill pattern, so a comparison does not pay for a separate pattern pass.
pub(crate) fn elimination(graph: &[Vec<usize>], ordering: Ordering) -> Elimination {
    match ordering {
        Ordering::MinimumDegree => minimum_degree_elimination(graph),
        Ordering::NestedDissection => with_pattern(ordering, nested_dissection(graph), graph),
    }
}

fn with_pattern(
    ordering: Ordering,
    permutation: Vec<OldIndex>,
    graph: &[Vec<usize>],
) -> Elimination {
    let pattern = pattern(graph, &permutation);
    let stored = pattern.iter().map(Vec::len).sum();
    Elimination {
        ordering,
        permutation,
        pattern,
        stored,
    }
}

/// Minimum degree with its fill counted and its pattern built in the same pass.
///
/// The elimination that chooses the next equation also joins the neighbours of
/// the eliminated equation. Those joins are the fill, so the pass records each
/// one in the rows of the equations that remain.
fn minimum_degree_elimination(graph: &[Vec<usize>]) -> Elimination {
    let mut working = graph.to_vec();
    let (order, rows) = minimum_degree_local(&mut working, true);
    let stored = rows.iter().map(Vec::len).sum();
    let mut pattern: Vec<Vec<usize>> = vec![Vec::new(); order.len()];
    let mut rows = rows;
    for (new_index, &old) in order.iter().enumerate() {
        pattern[new_index] = std::mem::take(&mut rows[old]);
    }
    Elimination {
        ordering: Ordering::MinimumDegree,
        permutation: order.into_iter().map(OldIndex::new).collect(),
        pattern,
        stored,
    }
}

/// The elimination order of a graph, by the named rule.
///
/// Ties go to the lowest number, so the order is a function of the graph and
/// not of the run.
pub(crate) fn permutation(graph: &[Vec<usize>], ordering: Ordering) -> Vec<OldIndex> {
    match ordering {
        Ordering::MinimumDegree => {
            let mut working = graph.to_vec();
            minimum_degree_local(&mut working, false)
                .0
                .into_iter()
                .map(OldIndex::new)
                .collect()
        }
        Ordering::NestedDissection => nested_dissection(graph),
    }
}

/// The fill pattern of one permutation, by symbolic elimination.
///
/// `pattern[p]` lists the columns `q < p` that row `p` of `L` can hold, in
/// ascending order. Eliminating a node joins its remaining neighbours, and the
/// join is the fill: this pass follows the graph exactly once.
fn pattern(graph: &[Vec<usize>], permutation: &[OldIndex]) -> Vec<Vec<usize>> {
    let n = graph.len();
    let mut position = vec![0usize; n];
    for (new_index, &old) in permutation.iter().enumerate() {
        position[old.get()] = new_index;
    }
    let mut adjacency: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (old, neighbours) in graph.iter().enumerate() {
        let mut row: Vec<usize> = neighbours.iter().map(|&other| position[other]).collect();
        row.sort_unstable();
        adjacency[position[old]] = row;
    }

    let mut pattern = vec![Vec::new(); n];
    for p in 0..n {
        // An entry left behind by an eliminated neighbour has a lower new
        // number and takes no part in the elimination.
        let mut neighbours = std::mem::take(&mut adjacency[p]);
        neighbours.retain(|&q| q > p);
        for &q in &neighbours {
            pattern[q].push(p);
        }
        for (index, &a) in neighbours.iter().enumerate() {
            for &b in &neighbours[index + 1..] {
                insert(&mut adjacency[a], b);
                insert(&mut adjacency[b], a);
            }
        }
    }
    pattern
}

fn insert(row: &mut Vec<usize>, value: usize) {
    if let Err(at) = row.binary_search(&value) {
        row.insert(at, value);
    }
}

/// Minimum-degree order of a local graph, with its local indices.
///
/// When `keep_pattern` is set, `rows[node]` also collects the elimination
/// positions of the earlier neighbours of `node`: those are exactly the
/// columns its factor row holds.
fn minimum_degree_local(
    graph: &mut [Vec<usize>],
    keep_pattern: bool,
) -> (Vec<usize>, Vec<Vec<usize>>) {
    let n = graph.len();
    let mut active = vec![true; n];
    let mut heap: BinaryHeap<(Reverse<usize>, Reverse<usize>)> = graph
        .iter()
        .enumerate()
        .map(|(node, neighbours)| (Reverse(neighbours.len()), Reverse(node)))
        .collect();
    let mut order = Vec::with_capacity(n);
    let mut rows: Vec<Vec<usize>> = if keep_pattern {
        vec![Vec::new(); n]
    } else {
        Vec::new()
    };
    while let Some((Reverse(degree), Reverse(node))) = heap.pop() {
        if !active[node] || degree != graph[node].len() {
            continue;
        }
        active[node] = false;
        let position = order.len();
        order.push(node);
        let neighbours = std::mem::take(&mut graph[node]);
        if keep_pattern {
            for &neighbour in &neighbours {
                rows[neighbour].push(position);
            }
        }
        for &neighbour in &neighbours {
            graph[neighbour].retain(|&value| value != node);
        }
        for (index, &a) in neighbours.iter().enumerate() {
            for &b in &neighbours[index + 1..] {
                insert(&mut graph[a], b);
                insert(&mut graph[b], a);
            }
        }
        for &neighbour in &neighbours {
            heap.push((Reverse(graph[neighbour].len()), Reverse(neighbour)));
        }
    }
    (order, rows)
}

/// Nested-dissection order of a whole graph.
fn nested_dissection(graph: &[Vec<usize>]) -> Vec<OldIndex> {
    let n = graph.len();
    let nodes: Vec<usize> = (0..n).collect();
    let mut order = Vec::with_capacity(n);
    let mut scratch = Scratch {
        part: vec![usize::MAX; n],
        local: vec![usize::MAX; n],
        seen: vec![usize::MAX; n],
        level: vec![0; n],
        part_stamp: 0,
        visit_stamp: 0,
    };
    dissect(graph, &nodes, &mut order, &mut scratch);
    debug_assert_eq!(order.len(), n, "every node is numbered once");
    order.into_iter().map(OldIndex::new).collect()
}

/// Membership and visit marks reused across the recursion, so a part costs its
/// own size rather than a fresh allocation per call.
struct Scratch {
    /// The part id each node was last labelled with.
    part: Vec<usize>,
    /// The node's position inside that part.
    local: Vec<usize>,
    /// The breadth-first visit that last reached the node.
    seen: Vec<usize>,
    /// The level of that visit at which the node was reached.
    level: Vec<usize>,
    part_stamp: usize,
    visit_stamp: usize,
}

fn dissect(graph: &[Vec<usize>], nodes: &[usize], order: &mut Vec<usize>, scratch: &mut Scratch) {
    scratch.part_stamp += 1;
    let part = scratch.part_stamp;
    for (local, &node) in nodes.iter().enumerate() {
        scratch.part[node] = part;
        scratch.local[node] = local;
    }

    if nodes.len() <= SMALL_PART {
        order.extend(minimum_degree_part(graph, nodes, scratch));
        return;
    }
    let Some((first, separator, second)) = split(graph, nodes, scratch) else {
        order.extend(minimum_degree_part(graph, nodes, scratch));
        return;
    };
    dissect(graph, &first, order, scratch);
    dissect(graph, &second, order, scratch);
    order.extend(separator);
}

/// Splits a part into two sides and the separator between them.
///
/// The levels come from a breadth-first search started at a far node, so a cut
/// runs across the long direction of the part. The cut is not the whole level:
/// a node of that level with neighbours on one side only stays with that side.
/// Only the nodes that join both sides are removed. The cut near the middle
/// with the fewest such nodes and the best balance wins. `None` means the part
/// has no useful separator and minimum degree has to order it.
fn split(
    graph: &[Vec<usize>],
    nodes: &[usize],
    scratch: &mut Scratch,
) -> Option<(Vec<usize>, Vec<usize>, Vec<usize>)> {
    let part = scratch.part[nodes[0]];
    let corner = peripheral(graph, nodes[0], part, scratch);
    let levels = breadth_first(graph, corner, part, scratch);
    // A part can fall into several pieces when an earlier separator is
    // removed. The level split cannot describe that, so minimum degree orders
    // the part instead.
    if levels.iter().map(Vec::len).sum::<usize>() != nodes.len() || levels.len() < 3 {
        return None;
    }

    // Look near the half-way point: a cut at an end is a single node and would
    // barely split the part.
    let window = (levels.len() / 8).max(1);
    let half = levels.len() / 2;
    let low = half.saturating_sub(window).max(1);
    let high = (half + window).min(levels.len() - 2).max(low);

    let mut chosen: Option<Cut> = None;
    let mut rank = (usize::MAX, usize::MAX);
    for level in low..=high {
        let (separator, lower, upper) = shrink(graph, part, &levels, level, scratch);
        let first = levels[..level].iter().map(Vec::len).sum::<usize>() + lower.len();
        let second = levels[level + 1..].iter().map(Vec::len).sum::<usize>() + upper.len();
        if first == 0 || second == 0 {
            continue;
        }
        let value = (separator.len(), first.abs_diff(second));
        if value < rank {
            rank = value;
            chosen = Some(Cut {
                level,
                separator,
                lower,
                upper,
            });
        }
    }
    let cut = chosen?;
    if rank.0 * SEPARATOR_SHARE > nodes.len() {
        return None;
    }

    let mut first: Vec<usize> = levels[..cut.level].iter().flatten().copied().collect();
    first.extend(cut.lower);
    let mut second: Vec<usize> = levels[cut.level + 1..].iter().flatten().copied().collect();
    second.extend(cut.upper);
    Some((first, cut.separator, second))
}

/// One candidate cut near the middle of a part.
struct Cut {
    /// The level whose nodes are split between the two sides and the separator.
    level: usize,
    separator: Vec<usize>,
    lower: Vec<usize>,
    upper: Vec<usize>,
}

/// Cuts one level down to the nodes that join both sides of it.
///
/// A node of the level with neighbours below only goes to the lower side, and
/// one with neighbours above only goes to the upper side. Both are safe: an
/// edge joins only nodes of the same or adjacent levels, so such a node touches
/// nothing on the other side. The rest of the level is the separator.
fn shrink(
    graph: &[Vec<usize>],
    part: usize,
    levels: &[Vec<usize>],
    level: usize,
    scratch: &Scratch,
) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
    let mut separator = Vec::new();
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    for &node in &levels[level] {
        let mut below = false;
        let mut above = false;
        for &other in &graph[node] {
            if scratch.part[other] != part {
                continue;
            }
            below |= scratch.level[other] < level;
            above |= scratch.level[other] > level;
        }
        match (below, above) {
            (true, true) => separator.push(node),
            (false, true) => upper.push(node),
            _ => lower.push(node),
        }
    }
    (separator, lower, upper)
}

/// A node near the far end of the part, found by moving up to three times to a
/// low-degree node of the last breadth-first level.
fn peripheral(graph: &[Vec<usize>], start: usize, part: usize, scratch: &mut Scratch) -> usize {
    let mut root = start;
    for _ in 0..3 {
        let levels = breadth_first(graph, root, part, scratch);
        let Some(last) = levels.last() else {
            break;
        };
        let Some(&candidate) = last.iter().min_by_key(|&&node| (graph[node].len(), node)) else {
            break;
        };
        if candidate == root {
            break;
        }
        root = candidate;
    }
    root
}

/// Breadth-first levels of a part, each level sorted, starting at `root`.
///
/// The level of each node reached is kept in `scratch`, so a later step can
/// compare two neighbours without another search.
fn breadth_first(
    graph: &[Vec<usize>],
    root: usize,
    part: usize,
    scratch: &mut Scratch,
) -> Vec<Vec<usize>> {
    scratch.visit_stamp += 1;
    let visit = scratch.visit_stamp;
    scratch.seen[root] = visit;
    scratch.level[root] = 0;

    let mut levels = Vec::new();
    let mut frontier = vec![root];
    while !frontier.is_empty() {
        let depth = levels.len() + 1;
        let mut next = Vec::new();
        for &node in &frontier {
            for &other in &graph[node] {
                if scratch.part[other] == part && scratch.seen[other] != visit {
                    scratch.seen[other] = visit;
                    scratch.level[other] = depth;
                    next.push(other);
                }
            }
        }
        next.sort_unstable();
        levels.push(frontier);
        frontier = next;
    }
    levels
}

/// Minimum-degree order of one part, mapped back to whole-graph numbers.
fn minimum_degree_part(graph: &[Vec<usize>], nodes: &[usize], scratch: &Scratch) -> Vec<usize> {
    let part = scratch.part[nodes[0]];
    let mut local: Vec<Vec<usize>> = vec![Vec::new(); nodes.len()];
    for (u, &node) in nodes.iter().enumerate() {
        for &other in &graph[node] {
            if scratch.part[other] == part {
                local[u].push(scratch.local[other]);
            }
        }
        local[u].sort_unstable();
    }
    minimum_degree_local(&mut local, false)
        .0
        .into_iter()
        .map(|u| nodes[u])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(m: usize) -> Vec<Vec<usize>> {
        let mut graph = vec![Vec::new(); m * m];
        for i in 0..m {
            for j in 0..m {
                let node = i * m + j;
                let mut neighbours = Vec::new();
                if j + 1 < m {
                    neighbours.push(node + 1);
                }
                if i + 1 < m {
                    neighbours.push(node + m);
                }
                for other in neighbours {
                    graph[node].push(other);
                    graph[other].push(node);
                }
            }
        }
        for row in graph.iter_mut() {
            row.sort_unstable();
        }
        graph
    }

    #[test]
    fn both_orderings_number_every_node_once() {
        let graph = grid(12);
        for ordering in [Ordering::MinimumDegree, Ordering::NestedDissection] {
            let mut seen = vec![false; graph.len()];
            for old in permutation(&graph, ordering) {
                assert!(!seen[old.get()], "{} repeated a node", ordering.name());
                seen[old.get()] = true;
            }
            assert!(
                seen.iter().all(|&flag| flag),
                "{} lost a node",
                ordering.name()
            );
        }
    }

    #[test]
    fn each_ordering_reports_the_pattern_it_factors() {
        let graph = grid(16);
        for ordering in [Ordering::MinimumDegree, Ordering::NestedDissection] {
            let candidate = elimination(&graph, ordering);
            assert_eq!(
                candidate.stored,
                candidate.pattern.iter().map(Vec::len).sum::<usize>(),
                "{} counts the pattern it factors",
                ordering.name()
            );
            assert!(candidate.stored > 0);
            // The pattern is a genuine fill pattern: ascending, and only
            // earlier columns in a row.
            for (p, row) in candidate.pattern.iter().enumerate() {
                assert!(
                    row.windows(2).all(|pair| pair[0] < pair[1]),
                    "row {p} is not ascending"
                );
                assert!(row.iter().all(|&q| q < p), "row {p} holds a later column");
            }
        }
    }

    #[test]
    fn the_pattern_matches_a_reference_elimination() {
        fn reference(graph: &[Vec<usize>], permutation: &[OldIndex]) -> Vec<Vec<usize>> {
            let n = graph.len();
            let mut position = vec![0; n];
            for (new_index, &old) in permutation.iter().enumerate() {
                position[old.get()] = new_index;
            }
            let mut sets: Vec<std::collections::BTreeSet<usize>> = vec![Default::default(); n];
            for (old, row) in graph.iter().enumerate() {
                sets[position[old]] = row.iter().map(|&other| position[other]).collect();
            }
            let mut pattern = vec![Vec::new(); n];
            for p in 0..n {
                let neighbours: Vec<usize> = sets[p].iter().copied().filter(|&q| q > p).collect();
                for &q in &neighbours {
                    pattern[q].push(p);
                }
                for &q in &neighbours {
                    sets[q].remove(&p);
                }
                for (i, &a) in neighbours.iter().enumerate() {
                    for &b in &neighbours[i + 1..] {
                        sets[a].insert(b);
                        sets[b].insert(a);
                    }
                }
            }
            pattern
        }

        let n = 25;
        let mut seed = 12345u64;
        let mut next = move || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 33) as usize
        };
        let mut graph = vec![Vec::new(); n];
        for a in 0..n {
            for b in (a + 1)..n {
                if next() % 4 == 0 {
                    graph[a].push(b);
                    graph[b].push(a);
                }
            }
        }
        for ordering in [Ordering::MinimumDegree, Ordering::NestedDissection] {
            let permutation = permutation(&graph, ordering);
            assert_eq!(
                pattern(&graph, &permutation),
                reference(&graph, &permutation)
            );
        }
    }

    #[test]
    fn a_node_that_touches_one_side_leaves_the_separator() {
        // 0-1-2-3 is a path, and 4 hangs off 1. At the middle level (2 and 4)
        // only 2 joins both sides, so 4 stays with the lower side.
        let graph = vec![vec![1], vec![0, 2, 4], vec![1, 3], vec![2], vec![1]];
        let part = 1;
        let mut scratch = Scratch {
            part: vec![part; graph.len()],
            local: vec![0; graph.len()],
            seen: vec![usize::MAX; graph.len()],
            level: vec![0; graph.len()],
            part_stamp: 0,
            visit_stamp: 0,
        };
        let levels = breadth_first(&graph, 0, part, &mut scratch);
        assert_eq!(levels[2], vec![2, 4]);

        let (separator, lower, upper) = shrink(&graph, part, &levels, 2, &scratch);
        assert_eq!(separator, vec![2]);
        assert_eq!(lower, vec![4]);
        assert!(upper.is_empty());
    }

    #[test]
    fn each_candidate_pattern_matches_its_permutation() {
        // The minimum-degree pass builds its pattern while it eliminates; that
        // pattern must equal the one a separate pass would build.
        let graph = grid(14);
        for ordering in [Ordering::MinimumDegree, Ordering::NestedDissection] {
            let candidate = elimination(&graph, ordering);
            assert_eq!(
                candidate.pattern,
                pattern(&graph, &candidate.permutation),
                "{} built a different pattern",
                ordering.name()
            );
        }
    }

    #[test]
    fn a_part_without_a_separator_falls_back_to_minimum_degree() {
        // A complete graph has no level beyond the first, so the level rule
        // has nothing to split and minimum degree orders the part.
        let n = 70;
        let mut graph = vec![Vec::new(); n];
        for (node, neighbours) in graph.iter_mut().enumerate() {
            for other in 0..n {
                if other != node {
                    neighbours.push(other);
                }
            }
        }
        assert_eq!(
            permutation(&graph, Ordering::NestedDissection),
            permutation(&graph, Ordering::MinimumDegree)
        );
    }
}
