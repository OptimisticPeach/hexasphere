use alloc::vec::Vec;

use crate::definitions::UInt;

/// Converts a triangle mesh into a linestrip mesh for wireframe rendering.
///
/// The `triangles` parameter is spiritually a `&[[u32; 3]]`.
///
/// Uses the vertex at `num_vertices` as a spacer. I.e. if you have 3 vertices,
/// then this will use vertex #3 (whereas your mesh is expected to use vertices
/// 0, 1, and 2).
pub fn mesh_to_linestrip(triangles: &[UInt], num_vertices: usize) -> Vec<UInt> {
    // First, find all the edges.
    let mut edges = Vec::<(UInt, UInt)>::new();

    for tri in triangles.chunks_exact(3) {
        let &[a, b, c] = tri else { unreachable!() };

        edges.extend_from_slice(&[(a, b), (b, a), (b, c), (c, b), (a, c), (c, a)]);
    }

    edges.sort_unstable();
    edges.dedup();

    edges_to_linestrip(&edges, num_vertices)
}

/// Converts a list of edges into a linestrip mesh for wireframe rendering.
///
/// Uses Hierholzer's algorithm internally.
///
/// Uses the vertex at `num_vertices` as a spacer.
///
/// Requires that `edges` be sorted, deduplicated, and bidirectional.
pub fn edges_to_linestrip(edges: &[(UInt, UInt)], num_vertices: usize) -> Vec<UInt> {
    // Make sure all edges have parity 2, and simultaneously
    // build a list of <beginning, len> so we can "pop" edges off as
    // needed.
    let mut extra_edges = Vec::new();

    let mut outgoing_indices = vec![0; num_vertices + 1];
    let mut outgoing_lens = vec![0; num_vertices + 1];

    let mut total_len = 0;

    let mut with_fake_edges = Vec::new();

    for chunk in edges.chunk_by(|(a, _), (b, _)| *a == *b) {
        let idx = chunk[0].0;
        let chunk_len = chunk.len().next_multiple_of(2);

        outgoing_indices[idx as usize] = total_len;
        outgoing_lens[idx as usize] = chunk_len;

        total_len += chunk_len;

        for &(_, x) in chunk {
            with_fake_edges.push(x);
        }

        if chunk_len != chunk.len() {
            with_fake_edges.push(num_vertices as UInt);
            extra_edges.push(idx);
        }
    }

    outgoing_indices[num_vertices] = total_len;
    outgoing_lens[num_vertices] = extra_edges.len();

    with_fake_edges.extend_from_slice(&extra_edges);

    // Now, we can run Hierholzer's algorithm.
    let mut tour = Vec::new();

    let mut pop_any = |from| {
        if outgoing_lens[from] == 0 {
            return None;
        }

        outgoing_lens[from] -= 1;

        let index = outgoing_indices[from];

        outgoing_indices[from] += 1;

        let to = with_fake_edges[index];

        // remove `from` from `to`'s list.
        for i in 0..outgoing_lens[to as usize] {
            if with_fake_edges[outgoing_indices[to as usize] + i] == from as UInt {
                // essentially `swap_remove`, i.e. swap with last element
                // and decrement length.
                with_fake_edges.swap(
                    outgoing_indices[to as usize] + i,
                    outgoing_indices[to as usize] + outgoing_lens[to as usize] - 1,
                );

                outgoing_lens[to as usize] -= 1;

                break;
            }
        }

        Some(with_fake_edges[index])
    };

    for i in 0..num_vertices + 1 {
        let Some(mut idx) = pop_any(i) else {
            continue;
        };

        let first_idx = i as UInt;

        // In the real Hierholzer's algorithm, we'd now find a way to "combine"
        // the new tour into the existing big one. But, that's expensive, and just
        // adding a new edge to the degenerate vertex is cheap.
        if tour.len() != 0 {
            tour.push(num_vertices as UInt);
        }

        tour.push(i as UInt);

        loop {
            tour.push(idx);

            let next = pop_any(idx as usize);

            match next {
                Some(x) => idx = x,
                None => {
                    debug_assert_eq!(idx, first_idx);

                    break;
                }
            }
        }
    }

    tour
}
