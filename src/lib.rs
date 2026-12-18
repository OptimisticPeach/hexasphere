//!
//! Library for subdividing shapes made of triangles.
//!
//! This library defines [`Subdivided<T, S>`](Subdivided). This struct
//! allows one to define a base shape using `S` and the
//! [`BaseShape`] trait, and to subdivide it using the
//! interpolation functions defined as part of `S`.
//!
//! Shapes define the starting vertices and triangles, as well as
//! the type of interpolation used and thus the smooth shape that is approximated.
//! These provided shapes generate **spheres**:
//!
//! - [`shapes::CubeSphere`] (cube)
//! - [`shapes::IcoSphere`] (icosahedron)
//! - [`shapes::NormIcoSphere`] (icosahedron)
//! - [`shapes::TetraSphere`] (tetrahedron)
//!
//! Two flat shapes are also provided:
//!
//! - [`shapes::SquarePlane`]
//! - [`shapes::TrianglePlane`]
//!
//! ## Example usage
//!
//! ```rust
//! use hexasphere::shapes::IcoSphere;
//!
//! // Create a new sphere with 20 subdivisions
//! // an no data associated with the vertices.
//! let sphere = IcoSphere::new(20, |_| ());
//!
//! let points = sphere.raw_points();
//! for p in points {
//!     println!("{:?} is a point on the sphere!", p);
//! }
//! let indices = sphere.get_all_indices();
//! for triangle in indices.chunks(3) {
//!     println!(
//!         "[{}, {}, {}] is a triangle on the resulting shape",
//!         triangle[0],
//!         triangle[1],
//!         triangle[2],
//!     );
//! }
//! ```
//!
//! # Features
//! - `adjacency` allows the user to create neighbour maps from
//!   the indices provided by the `Subdivided` struct.
//!
#![cfg_attr(not(feature = "std"), no_std)]

#[cfg(all(not(feature = "std"), not(feature = "libm")))]
compile_error!("`libm` feature is required to be enabled in no-std environment");

#[doc(hidden)]
#[macro_use]
extern crate alloc;

#[cfg(feature = "std")]
type Set<T> = rustc_hash::FxHashSet<T>;
#[cfg(feature = "std")]
type Map<K, V> = rustc_hash::FxHashMap<K, V>;

#[cfg(not(feature = "std"))]
type Set<T> = alloc::collections::BTreeSet<T>;
#[cfg(not(feature = "std"))]
type Map<K, V> = alloc::collections::BTreeMap<K, V>;

use alloc::vec::Vec;

use crate::barycentric_generators::BaryIndex;

pub mod barycentric_generators;
pub mod interpolation;
pub mod shapes;
mod stripify;

// Fields stored relative to the neighbour who would be looking for them.
#[derive(Copy, Clone, Hash, PartialEq, Eq, PartialOrd, Ord)]
struct SeenEdge {
    start: u32,
    end: u32,

    // glam's IVec2 doesn't have Ord/PartialOrd for no-std environments,
    // and since I don't want to re-roll all of that I'll just break it
    // into its fields here.
    index_x: i32,
    index_y: i32,
}

impl SeenEdge {
    fn new_relative_to(
        idx: BaryIndex,
        related: barycentric_generators::RelatedVertex,
        [i0, i1, i2]: [u32; 3],
    ) -> Self {
        match related {
            barycentric_generators::RelatedVertex::P0 => SeenEdge {
                start: i1,
                end: i2,

                index_x: idx.x,
                index_y: idx.y,
            },

            barycentric_generators::RelatedVertex::P1 => SeenEdge {
                start: i2,
                end: i0,
                index_x: idx.x,
                index_y: idx.y,
            },

            barycentric_generators::RelatedVertex::P2 => SeenEdge {
                start: i0,
                end: i1,
                index_x: idx.x,
                index_y: idx.y,
            },
        }
    }

    /// Swaps start and end, and reindexes the indices to reflect that.
    fn transpose(self, interpolation_params: barycentric_generators::BaryGen) -> Self {
        let existing = BaryIndex::new(self.index_x, self.index_y);

        // let swapped = interpolation_params.reindex_permutation([1, 0, 2], existing);
        let swapped = interpolation_params.reindex_permutation([0, 2, 1], existing);

        Self {
            start: self.end,
            end: self.start,

            index_x: swapped.x,
            index_y: swapped.y,
        }
    }
    fn transpose_start_end(self) -> Self {
        Self {
            start: self.end,
            end: self.start,
            ..self
        }
    }
}

/// Makes it so that the indices used are relative to the
/// two edges baside `related`, while keeping the same chirality
/// of the indices.
fn normalize_index(
    idx: BaryIndex,
    interpolation_params: barycentric_generators::BaryGen,
    related: barycentric_generators::RelatedVertex,
) -> BaryIndex {
    match related {
        // We use P0 by default, i.e. we use edges relative to P1 and P2.
        barycentric_generators::RelatedVertex::P0 => idx,

        barycentric_generators::RelatedVertex::P1 => {
            interpolation_params.reindex_permutation([1, 2, 0], idx)
        }
        barycentric_generators::RelatedVertex::P2 => {
            interpolation_params.reindex_permutation([2, 0, 1], idx)
        }
    }
}

pub fn generate_subdivided_points<I: interpolation::Interpolator<T>, T: Clone>(
    values: &[T],
    triangles: &[[u32; 3]],
    interpolation_params: barycentric_generators::BaryGen,
) -> Vec<T> {
    let mut seen_edges = Set::<SeenEdge>::default();

    let mut interior_coords = Vec::new();
    let mut edge_data = Vec::new();

    for (idx, mode, related) in interpolation_params.all_indices_with_relations() {
        match mode {
            barycentric_generators::RelationMode::Mine => {
                interior_coords.push(interpolation_params.bary_index_to_coord(idx))
            }

            // To be able to reliably find shared edges, we'll remap the indices
            // we use to do the search into indices relative to the two edges not
            // used by this one.
            barycentric_generators::RelationMode::SharedEdge => {
                let normalized_idx = normalize_index(idx, interpolation_params, related.unwrap());

                edge_data.push((
                    normalized_idx,
                    interpolation_params.bary_index_to_coord(idx),
                    related.unwrap(),
                ))
            }
            _ => {}
        }
    }

    let mut points = values.to_vec();

    for &tri @ [i0, i1, i2] in triangles {
        let interpolator = I::new(
            values[i0 as usize].clone(),
            values[i1 as usize].clone(),
            values[i2 as usize].clone(),
        );

        for &coords in &interior_coords {
            points.push(interpolator.interpolate(coords));
        }

        for &(normalized_idx, coords, related) in &edge_data {
            let entry = SeenEdge::new_relative_to(normalized_idx, related, tri);

            if seen_edges.contains(&entry) {
                continue;
            } else {
                seen_edges.insert(entry.transpose(interpolation_params));
            }

            points.push(interpolator.interpolate(coords));
        }
    }

    points
}

pub fn generate_indexed_points<I: interpolation::Interpolator<T>, T: Clone>(
    values: &[T],
    triangles: &[[u32; 3]],
    interpolation_params: barycentric_generators::BaryGen,
) -> (Vec<T>, Vec<[u32; 3]>) {
    const NEIGHBOURING_DELTAS: [BaryIndex; 6] = [
        BaryIndex::new(-1, 1),
        BaryIndex::new(0, 1),
        BaryIndex::new(1, 0),
        BaryIndex::new(1, -1),
        BaryIndex::new(0, -1),
        BaryIndex::new(-1, 0),
    ];

    let mut seen_edges = Map::<SeenEdge, u32>::default();
    let mut seen_vertices = Map::<u32, u32>::default();

    let mut pending_across_edges = Map::<SeenEdge, u32>::default();

    #[derive(Copy, Clone)]
    enum SeenOrConcrete {
        Seen(SeenEdge),
        Concrete(u32),
    }

    let mut pending_triangles = Vec::<(u32, SeenOrConcrete, SeenOrConcrete)>::new();

    let mut interior_coords_indices = Vec::new();
    let mut edge_data = Vec::new();

    let make_u64 = |v: BaryIndex| (v.x.cast_unsigned() as u64) << 32 | v.y.cast_unsigned() as u64;
    let from_u64 = |v| {
        BaryIndex::new(
            ((v >> 32) as u32).cast_signed() as i32,
            (v as u32).cast_signed() as i32,
        )
    };

    for (idx, mode, related) in interpolation_params.all_indices_with_relations() {
        match mode {
            barycentric_generators::RelationMode::Mine => {
                interior_coords_indices
                    .push((interpolation_params.bary_index_to_coord(idx), make_u64(idx)));
            }

            // To be able to reliably find shared edges, we'll remap the indices
            // we use to do the search into indices relative to the two edges not
            // used by this one.
            barycentric_generators::RelationMode::SharedEdge => {
                let normalized_idx = normalize_index(idx, interpolation_params, related.unwrap());

                edge_data.push((
                    normalized_idx,
                    interpolation_params.bary_index_to_coord(idx),
                    related.unwrap(),
                    make_u64(idx),
                ))
            }
            _ => {}
        }
    }

    let mut points = Vec::new();

    // Map from "bary index" into point index in buffer
    let mut indices_map = Map::<u64, u32>::default();

    let mut result_triangles = Vec::new();

    for &tri @ [i0, i1, i2] in triangles {
        indices_map.clear();

        let interpolator = I::new(
            values[i0 as usize].clone(),
            values[i1 as usize].clone(),
            values[i2 as usize].clone(),
        );

        for &(coords, idx) in &interior_coords_indices {
            let point_idx = points.len() as u32;

            points.push(interpolator.interpolate(coords));

            indices_map.insert(idx, point_idx);
        }

        for &(normalized_idx, coords, related, orig_idx) in &edge_data {
            let entry = SeenEdge::new_relative_to(normalized_idx, related, tri);

            if let Some(&idx) = seen_edges.get(&entry) {
                indices_map.insert(orig_idx, idx);
                continue;
            }

            let point_idx = points.len() as u32;

            seen_edges.insert(entry.transpose(interpolation_params), point_idx);

            points.push(interpolator.interpolate(coords));

            indices_map.insert(orig_idx, point_idx);
        }

        let i0_index;
        if let Some(&idx) = seen_vertices.get(&i0) {
            i0_index = idx;
        } else {
            i0_index = points.len() as u32;
            seen_vertices.insert(i0, i0_index);
            points.push(values[i0 as usize].clone());
        }

        let i1_index;
        if let Some(&idx) = seen_vertices.get(&i1) {
            i1_index = idx;
        } else {
            i1_index = points.len() as u32;
            seen_vertices.insert(i1, i1_index);
            points.push(values[i1 as usize].clone());
        }

        let i2_index;
        if let Some(&idx) = seen_vertices.get(&i2) {
            i2_index = idx;
        } else {
            i2_index = points.len() as u32;
            seen_vertices.insert(i2, i2_index);
            points.push(values[i2 as usize].clone());
        }

        let (bary_index_0, bary_index_1, bary_index_2) = interpolation_params.all_vertex_indices();

        indices_map.insert(make_u64(bary_index_0), i0_index);
        indices_map.insert(make_u64(bary_index_1), i1_index);
        indices_map.insert(make_u64(bary_index_2), i2_index);

        let vertex_idxs = [bary_index_0, bary_index_1, bary_index_2].map(|v| make_u64(v));

        for idx in interior_coords_indices
            .iter()
            .map(|v| &v.1)
            .chain(edge_data.iter().map(|v| &v.3))
            .chain(vertex_idxs.iter())
        {
            let &my_place = indices_map.get(idx).unwrap();

            let idx = from_u64(*idx);
            let neighbours = NEIGHBOURING_DELTAS.map(|v| idx + v);

            let mut to_add = [false, false, false];

            let mut make_query = |idx: BaryIndex| {
                let relation = interpolation_params.index_relation(idx);

                assert!(matches!(
                    relation.mode,
                    barycentric_generators::RelationMode::Vertex
                        | barycentric_generators::RelationMode::BeyondEdge
                ));

                let vtx = relation.vertex.unwrap();

                to_add[vtx as usize] |= true;

                SeenEdge::new_relative_to(
                    normalize_index(relation.index, interpolation_params, vtx),
                    vtx,
                    tri,
                )
            };

            for i in 0..6 {
                let j = (i + 1) % 6;

                match (
                    indices_map.get(&make_u64(neighbours[i])),
                    indices_map.get(&make_u64(neighbours[j])),
                ) {
                    (Some(&first), Some(&second)) => {
                        if i < 2 {
                            result_triangles.push([my_place, first, second]);
                        }
                    }
                    (Some(&i), None) => pending_triangles.push((
                        my_place,
                        SeenOrConcrete::Concrete(i),
                        SeenOrConcrete::Seen(make_query(neighbours[j])),
                    )),
                    (None, Some(&j)) => pending_triangles.push((
                        my_place,
                        SeenOrConcrete::Seen(make_query(neighbours[i])),
                        SeenOrConcrete::Concrete(j),
                    )),
                    (None, None) => pending_triangles.push((
                        my_place,
                        SeenOrConcrete::Seen(make_query(neighbours[i])),
                        SeenOrConcrete::Seen(make_query(neighbours[j])),
                    )),
                }
            }

            use barycentric_generators::RelatedVertex::*;

            // If I am needed relative to any of the three edges,
            // add my info into `pending_across_edges`.
            for (&related, &doit) in [P0, P1, P2].iter().zip(to_add.iter()) {
                if !doit {
                    continue;
                };
                let me_normalized = normalize_index(idx, interpolation_params, related);
                let query = SeenEdge::new_relative_to(me_normalized, related, tri);
                pending_across_edges.insert(query.transpose_start_end(), my_place);
            }
        }
    }

    let mut triangles_to_dedup = Set::default();
    let sort_to_smallest = |[i0, i1, i2]: [u32; 3]| {
        let min = i0.min(i1).min(i2);
        let max = i0.max(i1).max(i2);
        let med = (i0 + i1 + i2) - (min + max);

        [min, med, max]
    };

    for (first, second, third) in pending_triangles {
        let second = match second {
            SeenOrConcrete::Concrete(x) => x,
            SeenOrConcrete::Seen(x) => {
                let Some(&x) = pending_across_edges.get(&x) else {
                    continue;
                };
                x
            }
        };

        let third = match third {
            SeenOrConcrete::Concrete(x) => x,
            SeenOrConcrete::Seen(x) => {
                let Some(&x) = pending_across_edges.get(&x) else {
                    continue;
                };
                x
            }
        };

        let triangle = [first, second, third];

        if triangles_to_dedup.insert(sort_to_smallest(triangle)) {
            result_triangles.push(triangle);
        }
    }

    (points, result_triangles)
}

pub fn generate_indexed_strips<I: interpolation::Interpolator<T>, T: Clone>(
    values: &[T],
    triangles: &[[u32; 3]],
    interpolation_params: barycentric_generators::BaryGen,
) -> (Vec<T>, Vec<u32>) {
    let (vals, tris) = generate_indexed_points::<I, T>(values, triangles, interpolation_params);

    let tris = tris.as_flattened();

    let lines = stripify::mesh_to_linestrip(&tris, vals.len());

    (vals, lines)
}
