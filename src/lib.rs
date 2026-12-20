//! Library for subdividing shapes made of triangles.
//!
//! This library provides:
//! - Beginning shape geometry:
//!   - [`shapes::triangle`]
//!   - [`shapes::square`]
//!   - [`shapes::cube`]
//!   - [`shapes::normalized_cube`]
//!   - [`shapes::tetrahedron`]
//!   - [`shapes::icosahedron`]
//! - Generic methods to subdivide arbitrary geometry with arbitrary attributes:
//!   - [`generate_subdivided_indirect`]: just the points are generated.
//!   - [`generate_triangled_indirect`]: triangle indices are emitted.
//!   - [`generate_striped_indirect`]: line strip indices are emitted.
//! - Convenience functions that only do interpolation on a single type (like a `Vec3` for position):
//!   - [`generate_subdivided_points`]
//!   - [`generate_triangled_points`]
//!   - [`generate_striped_points`]
//!
//! Subdivisions are specified in two parameters, (n, m). See [this][wikipedia] wikipedia page
//! for a visual explanation of what these parameters do. Specifically, look at the triangle
//! subdivision diagrams.
//!
//! Most of the time, you're looking for subdivisions of the shape (0, n).
//!
//! ## Example usage
//!
//! ```rust
//! use hexasphere::shapes::icosahedron;
//!
//! // Create a new sphere with (10, 3) subdivisions
//! // an no data associated with the vertices.
//! let (points, triangles) = hexasphere::generate_triangled_points::<
//!     hexasphere::interpolation::SphericalInterpolator, _
//! >(
//!     &icosahedron::INITIAL_POINTS,
//!     &icosahedron::TRIANGLES,
//!     (10, 3)
//! );
//!
//! for p in points {
//!     println!("{:?} is a point on the sphere!", p);
//! }
//! for triangle in triangles {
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
//! - `std` (which is enabled by default) allows some algorithms to be slightly faster
//!   over their `no_std` counterpart.
//!   - Note: if `std` is disabled, you must enable the `libm` feature.
//! - `v64` replaces all 32-bit definitions with their 64-bit counterparts. Only really
//!   useful if you're subdividing to an incredibly fine precision (e.g. subdivision (2000, 2000)).
//!
//!
//! # Advanced usage
//! Suppose you had an extra number associated with your mesh and wanted to
//! also interpolate that. Then you can use the [`IndirectInterpolator`]
//! trait to set that up:
#![cfg_attr(not(feature = "v64"), doc = "```rust")]
#![cfg_attr(feature = "v64", doc = "```rust,ignore")]
//! use hexasphere::interpolation::{
//!     FloatInterpolator, SphericalInterpolator, IndirectInterpolator, Interpolator
//! };
//! use hexasphere::barycentric_generators::BaryCoords;
//!
//! struct MyInterpolator<'a, 'b> {
//!     start_positions: &'a [[f32; 3]],
//!     result_positions: &'b mut Vec<[f32; 3]>,
//!     position_interp: Option<SphericalInterpolator>,
//!
//!     start_extras: &'a [f32],
//!     result_extras: &'b mut Vec<f32>,
//!     extras_interp: Option<FloatInterpolator>,
//! }
//!
//! impl<'a, 'b> IndirectInterpolator for MyInterpolator<'a, 'b> {
//!     fn init_source(&mut self, p0: u32, p1: u32, p2: u32) {
//!         self.position_interp = Some(SphericalInterpolator::new(
//!             self.start_positions[p0 as usize],
//!             self.start_positions[p1 as usize],
//!             self.start_positions[p2 as usize],
//!         ));
//!
//!         self.extras_interp = Some(FloatInterpolator::new(
//!             self.start_extras[p0 as usize],
//!             self.start_extras[p1 as usize],
//!             self.start_extras[p2 as usize],
//!         ));
//!     }
//!
//!     fn interpolate(&mut self, coords: BaryCoords) {
//!         self.result_positions.push(
//!             self.position_interp.as_ref().unwrap().interpolate(coords)
//!         );
//!         self.result_extras.push(
//!             self.extras_interp.as_ref().unwrap().interpolate(coords)
//!         );
//!     }
//!
//!     fn emit_vertex(&mut self, vtx: u32) {
//!         self.result_positions.push(self.start_positions[vtx as usize]);
//!         self.result_extras.push(self.start_extras[vtx as usize]);
//!     }
//!
//!     fn point_index(&self) -> usize {
//!         self.result_positions.len()
//!     }
//! }
//!
//! use hexasphere::shapes::cube;
//!
//! let start_positions = &cube::INITIAL_POINTS;
//! let triangles = &cube::TRIANGLES;
//! // Some extra data we've associated with each point.
//! let start_extras = &[1.0, 2.0, 3.0, 1.0, 4.0, 2.0, 5.0, -2.0];
//!
//! let mut result_positions = Vec::new();
//! let mut result_extras = Vec::new();
//!
//! let mut interpolator = MyInterpolator {
//!     start_positions,
//!     result_positions: &mut result_positions,
//!     position_interp: None,
//!
//!     start_extras,
//!     result_extras: &mut result_extras,
//!     extras_interp: None,
//! };
//!
//! let triangles = hexasphere::generate_triangled_indirect(
//!     &mut interpolator,
//!     &triangles[..],
//!     hexasphere::barycentric_generators::BaryGen::new(2, 3).unwrap()
//! );
//!
//! for p in result_positions {
//!     println!("{:?} is a point on the cube sphere!", p);
//! }
//! for e in result_extras {
//!     println!("{:?} is an associated value on the cube sphere!", e);
//! }
//! for triangle in triangles {
//!     println!(
//!         "[{}, {}, {}] is a triangle on the resulting shape",
//!         triangle[0],
//!         triangle[1],
//!         triangle[2],
//!     );
//! }
//! ```
//!
//! [wikipedia]: https://en.wikipedia.org/wiki/List_of_geodesic_polyhedra_and_Goldberg_polyhedra#Icosahedral
#![cfg_attr(not(feature = "std"), no_std)]

#[cfg(all(not(feature = "std"), not(feature = "libm")))]
compile_error!("`libm` feature is required to be enabled in no-std environment");

#[doc(hidden)]
#[macro_use]
extern crate alloc;

pub mod barycentric_generators;
mod definitions;
pub mod interpolation;
pub mod shapes;
pub mod stripify;

use crate::{
    barycentric_generators::BaryIndex,
    definitions::{DUInt, pack_ivec2, unpack_ivec2},
    interpolation::IndirectInterpolator,
};

pub(crate) use definitions::{Int, Map, Set, UInt, Vec};

// Fields stored relative to the neighbour who would be looking for them.
#[derive(Copy, Clone, Hash, PartialEq, Eq, PartialOrd, Ord)]
struct SeenEdge {
    start: UInt,
    end: UInt,

    // glam's IVec2 doesn't have Ord/PartialOrd for no-std environments,
    // and since I don't want to re-roll all of that I'll just break it
    // into its fields here.
    index_x: Int,
    index_y: Int,
}

impl SeenEdge {
    const fn new_relative_to(
        idx: BaryIndex,
        related: barycentric_generators::RelatedVertex,
        [i0, i1, i2]: [UInt; 3],
    ) -> Self {
        match related {
            barycentric_generators::RelatedVertex::P0 => Self {
                start: i1,
                end: i2,

                index_x: idx.x,
                index_y: idx.y,
            },

            barycentric_generators::RelatedVertex::P1 => Self {
                start: i2,
                end: i0,
                index_x: idx.x,
                index_y: idx.y,
            },

            barycentric_generators::RelatedVertex::P2 => Self {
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
    const fn transpose_start_end(self) -> Self {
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

/// Generates the values associated with every new point in the subdivided shape,
/// as specified by `interp`.
pub fn generate_subdivided_indirect(
    interp: &mut impl IndirectInterpolator,
    triangles: &[[UInt; 3]],
    initial_vertices: usize,
    interpolation_params: barycentric_generators::BaryGen,
) {
    let mut seen_edges = Set::<SeenEdge>::default();

    let mut interior_coords = Vec::new();
    let mut edge_data = Vec::new();

    for (idx, mode, related) in interpolation_params.all_indices_with_relations() {
        match mode {
            barycentric_generators::RelationMode::Mine => {
                interior_coords.push(interpolation_params.bary_index_to_coord(idx));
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
                ));
            }
            _ => {}
        }
    }

    for i in 0..initial_vertices as UInt {
        interp.emit_vertex(i);
    }

    for &tri @ [i0, i1, i2] in triangles {
        interp.init_source(i0, i1, i2);

        for &coords in &interior_coords {
            interp.interpolate(coords);
        }

        for &(normalized_idx, coords, related) in &edge_data {
            let entry = SeenEdge::new_relative_to(normalized_idx, related, tri);

            if seen_edges.contains(&entry) {
                continue;
            }
            seen_edges.insert(entry.transpose(interpolation_params));

            interp.interpolate(coords);
        }
    }
}

/// Generates the values associated with every new point in the subdivided shape,
/// using `I` as the interpolator for the provided `&[T]` of data.
///
/// # Panics
/// If provided with `(0, 0)` as interpolation settings.
pub fn generate_subdivided_points<I: interpolation::Interpolator<T>, T: Clone>(
    values: &[T],
    triangles: &[[UInt; 3]],
    (n, m): (usize, usize),
) -> Vec<T> {
    let interpolation_params = crate::barycentric_generators::BaryGen::new(n, m).unwrap();

    let mut result = Vec::new();

    let mut interp = interpolation::ProxyInterpolator::<T, I>::new(values, &mut result);

    generate_subdivided_indirect(&mut interp, triangles, values.len(), interpolation_params);

    result
}

/// Generates values and triangles.
///
/// Values are specified by `interp`, and the returned indices use
/// the indices given by `interp`.
pub fn generate_triangled_indirect(
    interp: &mut impl IndirectInterpolator,
    triangles: &[[UInt; 3]],
    interpolation_params: barycentric_generators::BaryGen,
) -> Vec<[UInt; 3]> {
    #[derive(Copy, Clone)]
    enum SeenOrConcrete {
        Seen(SeenEdge),
        Concrete(UInt),
    }

    const NEIGHBOURING_DELTAS: [BaryIndex; 6] = [
        BaryIndex::new(-1, 0),
        BaryIndex::new(0, -1),
        BaryIndex::new(1, -1),
        BaryIndex::new(1, 0),
        BaryIndex::new(0, 1),
        BaryIndex::new(-1, 1),
    ];

    let mut seen_edges = Map::<SeenEdge, UInt>::default();
    let mut seen_vertices = Map::<UInt, UInt>::default();

    let mut pending_across_edges = Map::<SeenEdge, UInt>::default();

    let mut pending_triangles = Vec::<(UInt, SeenOrConcrete, SeenOrConcrete)>::new();

    let mut interior_coords_indices = Vec::new();
    let mut edge_data = Vec::new();

    for (idx, mode, related) in interpolation_params.all_indices_with_relations() {
        match mode {
            barycentric_generators::RelationMode::Mine => {
                interior_coords_indices.push((
                    interpolation_params.bary_index_to_coord(idx),
                    pack_ivec2(idx),
                ));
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
                    pack_ivec2(idx),
                ));
            }
            _ => {}
        }
    }

    // Map from "bary index" into point index in buffer
    let mut indices_map = Map::<DUInt, UInt>::default();

    let mut result_triangles = Vec::new();

    for &tri @ [i0, i1, i2] in triangles {
        indices_map.clear();

        interp.init_source(i0, i1, i2);

        for &(coords, idx) in &interior_coords_indices {
            let point_idx = interp.point_index() as UInt;

            interp.interpolate(coords);

            indices_map.insert(idx, point_idx);
        }

        for &(normalized_idx, coords, related, orig_idx) in &edge_data {
            let entry = SeenEdge::new_relative_to(normalized_idx, related, tri);

            if let Some(&idx) = seen_edges.get(&entry) {
                indices_map.insert(orig_idx, idx);
                continue;
            }

            let point_idx = interp.point_index() as UInt;

            seen_edges.insert(entry.transpose(interpolation_params), point_idx);

            interp.interpolate(coords);

            indices_map.insert(orig_idx, point_idx);
        }

        let i0_index;
        if let Some(&idx) = seen_vertices.get(&i0) {
            i0_index = idx;
        } else {
            i0_index = interp.point_index() as UInt;
            seen_vertices.insert(i0, i0_index);
            interp.emit_vertex(i0);
        }

        let i1_index;
        if let Some(&idx) = seen_vertices.get(&i1) {
            i1_index = idx;
        } else {
            i1_index = interp.point_index() as UInt;
            seen_vertices.insert(i1, i1_index);
            interp.emit_vertex(i1);
        }

        let i2_index;
        if let Some(&idx) = seen_vertices.get(&i2) {
            i2_index = idx;
        } else {
            i2_index = interp.point_index() as UInt;
            seen_vertices.insert(i2, i2_index);
            interp.emit_vertex(i2);
        }

        let (bary_index_0, bary_index_1, bary_index_2) = interpolation_params.all_vertex_indices();

        indices_map.insert(pack_ivec2(bary_index_0), i0_index);
        indices_map.insert(pack_ivec2(bary_index_1), i1_index);
        indices_map.insert(pack_ivec2(bary_index_2), i2_index);

        let vertex_idxs = [bary_index_0, bary_index_1, bary_index_2].map(pack_ivec2);

        for idx in interior_coords_indices
            .iter()
            .map(|v| &v.1)
            .chain(edge_data.iter().map(|v| &v.3))
            .chain(vertex_idxs.iter())
        {
            let &my_place = indices_map.get(idx).unwrap();

            let idx = unpack_ivec2(*idx);
            let neighbours = NEIGHBOURING_DELTAS.map(|v| idx + v);

            let mut to_add = [false, false, false];

            let mut make_query = |idx: BaryIndex| {
                let relation = interpolation_params.index_relation(idx);

                debug_assert!(matches!(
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
                    indices_map.get(&pack_ivec2(neighbours[i])),
                    indices_map.get(&pack_ivec2(neighbours[j])),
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

            use barycentric_generators::RelatedVertex::{P0, P1, P2};

            // If I am needed relative to any of the three edges,
            // add my info into `pending_across_edges`.
            for (&related, &doit) in [P0, P1, P2].iter().zip(to_add.iter()) {
                if !doit {
                    continue;
                }
                let me_normalized = normalize_index(idx, interpolation_params, related);
                let query = SeenEdge::new_relative_to(me_normalized, related, tri);
                pending_across_edges.insert(query.transpose_start_end(), my_place);
            }
        }
    }

    let mut triangles_to_dedup = Set::default();
    let sort_to_smallest = |[i0, i1, i2]: [UInt; 3]| {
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

    result_triangles
}

/// Generates values and triangles for the subdivided shape.
///
/// Uses `I` as the interpolator for the provided `&[T]` of data, and also emits
/// a list of triangles whose indices index into the points emitted.
///
/// # Panics
/// If provided with `(0, 0)` as interpolation settings.
pub fn generate_triangled_points<I: interpolation::Interpolator<T>, T: Clone>(
    values: &[T],
    triangles: &[[UInt; 3]],
    (n, m): (usize, usize),
) -> (Vec<T>, Vec<[UInt; 3]>) {
    let interpolation_params = barycentric_generators::BaryGen::new(n, m).unwrap();

    let mut result = Vec::new();

    let mut interp = interpolation::ProxyInterpolator::<T, I>::new(values, &mut result);

    let tris = generate_triangled_indirect(&mut interp, triangles, interpolation_params);

    (result, tris)
}

/// Generates values and line strip indices for the subdivided shape.
///
/// Values managed by `interp`, with the linestrip indices pointing to the
/// indices yielded by `interp`.
pub fn generate_striped_indirect(
    interp: &mut impl IndirectInterpolator,
    triangles: &[[UInt; 3]],
    interpolation_params: barycentric_generators::BaryGen,
) -> Vec<UInt> {
    const NEIGHBOURING_DELTAS: [BaryIndex; 6] = [
        BaryIndex::new(-1, 0),
        BaryIndex::new(0, -1),
        BaryIndex::new(1, -1),
        BaryIndex::new(1, 0),
        BaryIndex::new(0, 1),
        BaryIndex::new(-1, 1),
    ];

    let mut seen_edges = Map::<SeenEdge, UInt>::default();
    let mut seen_vertices = Map::<UInt, UInt>::default();

    let mut pending_across_edges = Map::<SeenEdge, UInt>::default();
    let mut pending_edges = Vec::<(UInt, SeenEdge)>::new();

    let mut interior_coords_indices = Vec::new();
    let mut main_triangle_edge_data = Vec::new();

    for (idx, mode, related) in interpolation_params.all_indices_with_relations() {
        match mode {
            barycentric_generators::RelationMode::Mine => {
                interior_coords_indices.push((
                    interpolation_params.bary_index_to_coord(idx),
                    pack_ivec2(idx),
                ));
            }

            // To be able to reliably find shared edges, we'll remap the indices
            // we use to do the search into indices relative to the two edges not
            // used by this one.
            barycentric_generators::RelationMode::SharedEdge => {
                let normalized_idx = normalize_index(idx, interpolation_params, related.unwrap());

                main_triangle_edge_data.push((
                    normalized_idx,
                    interpolation_params.bary_index_to_coord(idx),
                    related.unwrap(),
                    pack_ivec2(idx),
                ));
            }
            _ => {}
        }
    }

    // Map from "bary index" into point index in buffer
    let mut indices_map = Map::<DUInt, UInt>::default();

    let mut result_edges = Vec::new();

    for &tri @ [i0, i1, i2] in triangles {
        indices_map.clear();

        interp.init_source(i0, i1, i2);

        for &(coords, idx) in &interior_coords_indices {
            let point_idx = interp.point_index() as UInt;

            interp.interpolate(coords);

            indices_map.insert(idx, point_idx);
        }

        for &(normalized_idx, coords, related, orig_idx) in &main_triangle_edge_data {
            let entry = SeenEdge::new_relative_to(normalized_idx, related, tri);

            if let Some(&idx) = seen_edges.get(&entry) {
                indices_map.insert(orig_idx, idx);
                continue;
            }

            let point_idx = interp.point_index() as UInt;

            seen_edges.insert(entry.transpose(interpolation_params), point_idx);

            interp.interpolate(coords);

            indices_map.insert(orig_idx, point_idx);
        }

        let i0_index;
        if let Some(&idx) = seen_vertices.get(&i0) {
            i0_index = idx;
        } else {
            i0_index = interp.point_index() as UInt;
            seen_vertices.insert(i0, i0_index);
            interp.emit_vertex(i0);
        }

        let i1_index;
        if let Some(&idx) = seen_vertices.get(&i1) {
            i1_index = idx;
        } else {
            i1_index = interp.point_index() as UInt;
            seen_vertices.insert(i1, i1_index);
            interp.emit_vertex(i1);
        }

        let i2_index;
        if let Some(&idx) = seen_vertices.get(&i2) {
            i2_index = idx;
        } else {
            i2_index = interp.point_index() as UInt;
            seen_vertices.insert(i2, i2_index);
            interp.emit_vertex(i2);
        }

        let (bary_index_0, bary_index_1, bary_index_2) = interpolation_params.all_vertex_indices();

        indices_map.insert(pack_ivec2(bary_index_0), i0_index);
        indices_map.insert(pack_ivec2(bary_index_1), i1_index);
        indices_map.insert(pack_ivec2(bary_index_2), i2_index);

        let vertex_idxs = [bary_index_0, bary_index_1, bary_index_2].map(pack_ivec2);

        for idx in interior_coords_indices
            .iter()
            .map(|v| &v.1)
            .chain(main_triangle_edge_data.iter().map(|v| &v.3))
            .chain(vertex_idxs.iter())
        {
            let &my_place = indices_map.get(idx).unwrap();

            let idx = unpack_ivec2(*idx);
            let neighbours = NEIGHBOURING_DELTAS.map(|v| idx + v);

            let mut to_add = [false, false, false];

            let mut make_query = |idx: BaryIndex| {
                let relation = interpolation_params.index_relation(idx);

                debug_assert!(matches!(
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

            for neighbour in neighbours {
                match indices_map.get(&pack_ivec2(neighbour)) {
                    Some(&first) => {
                        result_edges.push((my_place, first));
                        result_edges.push((first, my_place));
                    }
                    None => pending_edges.push((my_place, make_query(neighbour))),
                }
            }

            use barycentric_generators::RelatedVertex::{P0, P1, P2};

            // If I am needed relative to any of the three edges,
            // add my info into `pending_across_edges`.
            for (&related, &doit) in [P0, P1, P2].iter().zip(to_add.iter()) {
                if !doit {
                    continue;
                }
                let me_normalized = normalize_index(idx, interpolation_params, related);
                let query = SeenEdge::new_relative_to(me_normalized, related, tri);
                pending_across_edges.insert(query.transpose_start_end(), my_place);
            }
        }
    }

    for (first, second) in pending_edges {
        let Some(&second) = pending_across_edges.get(&second) else {
            continue;
        };

        result_edges.push((first, second));
        result_edges.push((second, first));
    }

    result_edges.sort_unstable();
    result_edges.dedup();

    stripify::edges_to_linestrip(&result_edges, interp.point_index())
}

/// Generates values and linestrip indices.
///
/// Uses `I` as the interpolator for the provided `&[T]` of data, and also emits
/// a line strip whose indices index into the points emitted.
///
/// # Panics
/// If provided with `(0, 0)` as interpolation settings.
pub fn generate_striped_points<I: interpolation::Interpolator<T>, T: Clone>(
    values: &[T],
    triangles: &[[UInt; 3]],
    (n, m): (usize, usize),
) -> (Vec<T>, Vec<UInt>) {
    let interpolation_params = crate::barycentric_generators::BaryGen::new(n, m).unwrap();

    let mut result = Vec::new();

    let mut interp = interpolation::ProxyInterpolator::<T, I>::new(values, &mut result);

    let tris = generate_striped_indirect(&mut interp, triangles, interpolation_params);

    (result, tris)
}

#[cfg(test)]
mod tests {
    use crate::shapes::*;

    use crate::definitions::{Float, Vec3};

    #[test]
    fn do_not_crash() {
        let shapes = [
            (&cube::INITIAL_POINTS[..], &cube::TRIANGLES[..]),
            (
                &icosahedron::INITIAL_POINTS[..],
                &icosahedron::TRIANGLES[..],
            ),
            (
                &tetrahedron::INITIAL_POINTS[..],
                &tetrahedron::TRIANGLES[..],
            ),
            (&triangle::INITIAL_POINTS[..], &triangle::TRIANGLES[..]),
            (&square::INITIAL_POINTS[..], &square::TRIANGLES[..]),
        ];

        let sizes = [(0, 1), (1, 0), (2, 3), (2, 4), (1, 7), (6, 3)];

        for (pts, tris) in shapes {
            for size in sizes {
                crate::generate_subdivided_points::<crate::interpolation::ArrayInterpolator<_>, _>(
                    pts, tris, size,
                );
                crate::generate_triangled_points::<crate::interpolation::ArrayInterpolator<_>, _>(
                    pts, tris, size,
                );
                crate::generate_striped_points::<crate::interpolation::ArrayInterpolator<_>, _>(
                    pts, tris, size,
                );
            }
        }
    }

    #[test]
    fn normals_sensible() {
        let shapes = [
            (&cube::INITIAL_POINTS[..], &cube::TRIANGLES[..]),
            (
                &icosahedron::INITIAL_POINTS[..],
                &icosahedron::TRIANGLES[..],
            ),
            (
                &tetrahedron::INITIAL_POINTS[..],
                &tetrahedron::TRIANGLES[..],
            ),
        ];

        let sizes = [(0, 1), (1, 0), (2, 3), (2, 4), (1, 7), (6, 3)];

        for (pts, tris) in shapes {
            for size in sizes {
                let (pts, tris) = crate::generate_triangled_points::<
                    crate::interpolation::ArrayInterpolator<_>,
                    _,
                >(pts, tris, size);

                for tri in tris {
                    let tri = tri.map(|v| pts[v as usize]);

                    let [a, b, c] = tri.map(Vec3::from);

                    let normal = (b - a).cross(c - a);

                    let midpoint = a + b + c;

                    assert_eq!(1.0, normal.dot(midpoint).signum());
                }
            }
        }
    }

    #[test]
    fn norm_1_preserved() {
        let shapes = [
            (
                &icosahedron::INITIAL_POINTS[..],
                &icosahedron::TRIANGLES[..],
            ),
            (
                &tetrahedron::INITIAL_POINTS[..],
                &tetrahedron::TRIANGLES[..],
            ),
            (
                &normalized_cube::INITIAL_POINTS[..],
                &normalized_cube::TRIANGLES[..],
            ),
        ];

        let sizes = [(0, 1), (1, 0), (2, 3), (2, 4), (1, 7), (6, 3)];

        for (pts, tris) in shapes {
            for size in sizes {
                let new_pts = crate::generate_subdivided_points::<
                    crate::interpolation::NormedInterpolator,
                    _,
                >(pts, tris, size);

                for &pt in &new_pts {
                    let pt = Vec3::from(pt);
                    assert!((pt.length() - 1.0).abs() < 10.0 * Float::EPSILON);
                }

                let new_pts = crate::generate_subdivided_points::<
                    crate::interpolation::SphericalInterpolator,
                    _,
                >(pts, tris, size);

                for &pt in &new_pts {
                    let pt = Vec3::from(pt);
                    assert!((pt.length() - 1.0).abs() < 10.0 * Float::EPSILON);
                }
            }
        }
    }
}
