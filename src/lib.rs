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
type Set<T> = std::collections::HashSet<T>;
#[cfg(feature = "std")]
type Map<K, V> = std::collections::HashMap<K, V>;

#[cfg(not(feature = "std"))]
type Set<T> = alloc::collections::BTreeSet<T>;
#[cfg(not(feature = "std"))]
type Map<K, V> = alloc::collections::BTreeMap<K, V>;

use alloc::vec::Vec;

pub mod barycentric_generators;
pub mod interpolation;
// mod math;
pub mod shapes;
// mod slice;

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

pub fn generate_subdivided_points<I: interpolation::Interpolator<T>, T: Clone>(
    values: &[T],
    triangles: &[[u32; 3]],
    interpolation_params: barycentric_generators::BaryGen,
) -> Vec<T> {
    let mut seen_edges = Set::<SeenEdge>::new();
    let mut seen_vertices = Set::<u32>::new();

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
                let normalized_idx = match related.unwrap() {
                    // We use P2 by default, i.e. we use edges relative to P0 and P1.
                    barycentric_generators::RelatedVertex::P2 => idx,

                    barycentric_generators::RelatedVertex::P0 => {
                        interpolation_params.reindex_permutation([1, 2, 0], idx)
                    }
                    barycentric_generators::RelatedVertex::P1 => {
                        interpolation_params.reindex_permutation([2, 0, 1], idx)
                    }
                };

                edge_data.push((
                    normalized_idx,
                    interpolation_params.bary_index_to_coord(idx),
                    related.unwrap(),
                ))
            }
            _ => {}
        }
    }

    let mut points = Vec::new();

    for &[i0, i1, i2] in triangles {
        let interpolator = I::new(
            values[i0 as usize].clone(),
            values[i1 as usize].clone(),
            values[i2 as usize].clone(),
        );

        for &coords in &interior_coords {
            points.push(interpolator.interpolate(coords));
        }

        for &(normalized_idx, coords, related) in &edge_data {
            let mut entry = match related {
                barycentric_generators::RelatedVertex::P0 => SeenEdge {
                    start: i1,
                    end: i2,

                    index_x: normalized_idx.x,
                    index_y: normalized_idx.y,
                },

                barycentric_generators::RelatedVertex::P1 => SeenEdge {
                    start: i2,
                    end: i0,
                    index_x: normalized_idx.x,
                    index_y: normalized_idx.y,
                },

                barycentric_generators::RelatedVertex::P2 => SeenEdge {
                    start: i0,
                    end: i1,
                    index_x: normalized_idx.x,
                    index_y: normalized_idx.y,
                },
            };

            if seen_edges.contains(&entry) {
                continue;
            } else {
                std::mem::swap(&mut entry.start, &mut entry.end);

                let idx = interpolation_params.reindex_permutation([1, 0, 2], normalized_idx);

                entry.index_x = idx.x;
                entry.index_y = idx.y;

                seen_edges.insert(entry);
            }

            points.push(interpolator.interpolate(coords));
        }

        if seen_vertices.insert(i0) {
            points.push(values[i0 as usize].clone());
        }

        if seen_vertices.insert(i1) {
            points.push(values[i1 as usize].clone());
        }

        if seen_vertices.insert(i2) {
            points.push(values[i2 as usize].clone());
        }
    }

    points
}
