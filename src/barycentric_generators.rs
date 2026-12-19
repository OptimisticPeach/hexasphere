use crate::definitions::{Float, IVec2, Int, UInt};

// A very messy desmos implementation can be found here:
// - https://www.desmos.com/calculator/ndelhghbe9
// An incomplete, but better looking implementation can be found here:
// - https://www.desmos.com/calculator/12f80ef5fc

/// Barycentric coordinates.
///
/// The third coordinate can be built by subtracting the other two from 1.
#[derive(Copy, Clone)]
pub struct BaryCoords(pub Float, pub Float);

// Custom impl to debug the "hidden" third coord
impl core::fmt::Debug for BaryCoords {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let third = 1.0 - self.0 - self.1;

        f.debug_tuple("BaryCoords")
            .field(&self.0)
            .field(&self.1)
            .field(&third)
            .finish()
    }
}

/// Barycentric indices; integers which index into the points.
///
/// _Roughly_ these will go from top to bottom, but it's not quite
/// as straightforward.
pub type BaryIndex = IVec2;

/// Generates the barycentric coordinates for the triangle subdivision
/// for frequency (n,m) geodesic polyhedra.
///
/// For a visual illustration, see [this](https://en.wikipedia.org/wiki/Geodesic_polyhedron)
/// Wikipedia page.
#[derive(Copy, Clone)]
pub struct BaryGen {
    // These two parameters are the (n, m) in the frequency
    // for a geodesic polyhedron.
    // We assume that m < n which is ensured by keeping n = N + m
    // where N is provided by the user.
    n: Int,
    m: Int,

    // The "T" number in the above wikipedia page. Gets used as a denominator
    // quite often.
    t_number: Int,
}

impl BaryGen {
    /// Returns `None` if you pass in `(0, 0)`.
    pub fn new(n: UInt, m: UInt) -> Option<Self> {
        if n == 0 && m == 0 {
            return None;
        }

        let m = m as Int;
        let n = n as Int;

        let me = Self {
            n,
            m,
            t_number: n * n + m * m + m * n,
        };

        Some(me)
    }

    /// Determines if the canonical triangle contains the given BaryIndex.
    ///
    /// Returns:
    /// - How it is related in a [`RelationMode`], and
    /// - To which vertex it is related in a [`RelatedVertex`] if applicable.
    pub fn contains_bary_index(
        &self,
        BaryIndex { x, y }: BaryIndex,
    ) -> (RelationMode, Option<RelatedVertex>) {
        let n = self.n;
        let m = self.m;

        // Each condition asks: does this point stay within the edge opposite
        // to the point sharing its number?
        let cond_0 = x * (-m - n) - y * n + n * n;
        let cond_1 = x * n - y * m + n * m;
        let cond_2 = x * m + y * (m + n) + m * m;

        let cond_0 = cond_0.cmp(&0);
        let cond_1 = cond_1.cmp(&0);
        let cond_2 = cond_2.cmp(&0);

        use core::cmp::Ordering::*;

        match (cond_0, cond_1, cond_2) {
            // Already contained
            (Greater, Greater, Greater) => (RelationMode::Mine, None),

            // On edge
            (Equal, Greater, Greater) => (RelationMode::SharedEdge, Some(RelatedVertex::P0)),
            (Greater, Equal, Greater) => (RelationMode::SharedEdge, Some(RelatedVertex::P1)),
            (Greater, Greater, Equal) => (RelationMode::SharedEdge, Some(RelatedVertex::P2)),

            // A vertex
            (Greater, Equal, Equal) => (RelationMode::Vertex, Some(RelatedVertex::P0)),
            (Equal, Greater, Equal) => (RelationMode::Vertex, Some(RelatedVertex::P1)),
            (Equal, Equal, Greater) => (RelationMode::Vertex, Some(RelatedVertex::P2)),

            // Beyond one edge
            (Less, _, _) => (RelationMode::BeyondEdge, Some(RelatedVertex::P0)),
            (_, Less, _) => (RelationMode::BeyondEdge, Some(RelatedVertex::P1)),
            (_, _, Less) => (RelationMode::BeyondEdge, Some(RelatedVertex::P2)),

            (Equal, Equal, Equal) => unreachable!(),
        }
    }

    /// Generates all the barycentric indices (not coordinates) for points
    /// within this triangle, including vertex points and edge points.
    pub fn all_bary_indices(self) -> impl Iterator<Item = BaryIndex> {
        let range = (-self.m)..(self.n + 1);

        range.clone().flat_map(move |x| {
            range.clone().filter_map(move |y| {
                let idx = BaryIndex { x, y };
                if let (RelationMode::Mine | RelationMode::SharedEdge | RelationMode::Vertex, _) =
                    self.contains_bary_index(idx)
                {
                    Some(idx)
                } else {
                    None
                }
            })
        })
    }

    /// Generates all the barycentric indices (not coordinates) for points
    /// strictly within this triangle, i.e. excluding vertex and edge points.
    pub fn all_strict_bary_indices(self) -> impl Iterator<Item = BaryIndex> {
        let range = (-self.m)..(self.n + 1);

        range.clone().flat_map(move |x| {
            range.clone().filter_map(move |y| {
                let idx = BaryIndex { x, y };
                if let (RelationMode::Mine, _) = self.contains_bary_index(idx) {
                    Some(idx)
                } else {
                    None
                }
            })
        })
    }

    pub fn all_indices_with_relations(
        self,
    ) -> impl Iterator<Item = (BaryIndex, RelationMode, Option<RelatedVertex>)> {
        let range = (-self.m)..(self.n + 1);

        range.clone().flat_map(move |x| {
            range.clone().filter_map(move |y| {
                let idx = BaryIndex { x, y };
                let (relation, vert) = self.contains_bary_index(idx);
                if let RelationMode::Mine | RelationMode::SharedEdge | RelationMode::Vertex =
                    relation
                {
                    Some((idx, relation, vert))
                } else {
                    None
                }
            })
        })
    }

    /// Convert the barycentric index into an actual trio of barycentric coordinates
    /// which can be used for interpolation.
    pub fn bary_index_to_coord(self, BaryIndex { x, y }: BaryIndex) -> BaryCoords {
        let coord_1_num = self.n * self.n - self.n * y - (self.n + self.m) * x;
        let coord_2_num = self.n * (x + self.m) - self.m * y;

        BaryCoords(
            coord_1_num as Float / self.t_number as Float,
            coord_2_num as Float / self.t_number as Float,
        )
    }

    /// The indices/integer coordinates of the actual vertices of the triangle.
    pub const fn all_vertex_indices(self) -> (BaryIndex, BaryIndex, BaryIndex) {
        (
            BaryIndex { x: -self.m, y: 0 },
            BaryIndex {
                x: self.n,
                y: -self.m,
            },
            BaryIndex { x: 0, y: self.n },
        )
    }

    /// Follows diagram on [`Self::index_relation`].
    pub fn indices_of_opposite_0(self) -> (BaryIndex, BaryIndex, BaryIndex) {
        let (_, p1, p2) = self.all_vertex_indices();

        let p_opp_0 = BaryIndex {
            x: self.n + self.m,
            y: self.n - self.m,
        };

        (p_opp_0, p2, p1)
    }

    /// Follows diagram on [`Self::index_relation`].
    pub fn indices_of_opposite_1(self) -> (BaryIndex, BaryIndex, BaryIndex) {
        let (p0, _, p2) = self.all_vertex_indices();

        let p_opp_1 = BaryIndex {
            x: -self.n - self.m,
            y: self.n + self.m,
        };

        (p2, p_opp_1, p0)
    }

    /// Follows diagram on [`Self::index_relation`].
    pub fn indices_of_opposite_2(self) -> (BaryIndex, BaryIndex, BaryIndex) {
        let (p0, p1, _) = self.all_vertex_indices();

        let p_opp_2 = BaryIndex {
            x: self.n - self.m,
            y: -self.n - self.m,
        };

        (p1, p0, p_opp_2)
    }

    /// Determines the "index" relation between points for the purpose of
    /// generating triangle indices among other things.
    ///
    /// The result will contain indices relative to the triangle that the
    /// supplied index is a member of. I.e. if the index that gets passed
    /// in isn't in the "main" triangle, then the result will be interpreted
    /// in the triangle it _does_ land in.
    ///
    /// This assumes the following standard indices. Obviously most users
    /// will not have their triangles organized precisely like this, so
    /// [`BaryIndex`] has utilities to convert as needed.
    ///
    /// 1-----------2  0  1-----------2
    ///  \         /  / \  \         /
    ///   \       /  /   \  \       /
    ///    \     /  /     \  \     /
    ///     \   /  /       \  \   /
    ///      \ /  /         \  \ /
    ///       0  2-----------1  0
    ///          1-----------2
    ///           \         /
    ///            \       /
    ///             \     /
    ///              \   /
    ///               \ /
    ///                0
    ///
    pub fn index_relation(self, index: BaryIndex) -> IndexRelation {
        let (mode, relation) = self.contains_bary_index(index);

        let mapping_coords = relation.map(|x| match x {
            RelatedVertex::P0 => self.indices_of_opposite_0(),
            RelatedVertex::P1 => self.indices_of_opposite_1(),
            RelatedVertex::P2 => self.indices_of_opposite_2(),
        });

        match mode {
            RelationMode::Mine => IndexRelation {
                mode,
                index,
                vertex: None,
            },
            RelationMode::Vertex => IndexRelation {
                mode,
                index,
                vertex: relation,
            },
            RelationMode::SharedEdge => IndexRelation {
                mode,
                index: affine_integer_transform(
                    self.all_vertex_indices(),
                    mapping_coords.unwrap(),
                    index,
                ),
                vertex: relation,
            },
            RelationMode::BeyondEdge => IndexRelation {
                mode,
                index: affine_integer_transform(
                    self.all_vertex_indices(),
                    mapping_coords.unwrap(),
                    index,
                ),
                vertex: relation,
            },
        }
    }

    /// Given a triangle:
    /// ```txt
    ///        0   
    ///       / \   
    ///      /   \  
    ///     /     \  
    ///    /       \   
    ///   /         \  
    ///  2-----------1
    /// ```
    ///
    /// Compute the new index if we instead used the basis of:
    ///
    /// ```txt
    ///         S[0]   
    ///         / \   
    ///        /   \  
    ///       /     \  
    ///      /       \   
    ///     /         \  
    ///  S[2]---------S[1]
    /// ```
    ///
    /// I.e. passing in S = [0, 1, 2] does nothing.
    pub fn reindex_permutation(self, permutation: [usize; 3], index: BaryIndex) -> BaryIndex {
        let existing_coords = self.all_vertex_indices();

        let list_coords = [existing_coords.0, existing_coords.1, existing_coords.2];

        let new_coords = (
            list_coords[permutation[0]],
            list_coords[permutation[1]],
            list_coords[permutation[2]],
        );

        affine_integer_transform(existing_coords, new_coords, index)
    }
}

#[derive(Copy, Clone, Debug, PartialEq)]
pub enum RelationMode {
    Mine,
    SharedEdge,
    Vertex,
    BeyondEdge,
}

#[derive(Copy, Clone, Debug)]
pub enum RelatedVertex {
    P0,
    P1,
    P2,
}

#[derive(Copy, Clone, Debug)]
pub struct IndexRelation {
    pub mode: RelationMode,
    pub index: BaryIndex,
    pub vertex: Option<RelatedVertex>,
}

fn affine_integer_transform(
    from: (BaryIndex, BaryIndex, BaryIndex),
    to: (BaryIndex, BaryIndex, BaryIndex),
    index: BaryIndex,
) -> BaryIndex {
    // Let e3 be the z axis, which we don't get in 2d.
    // This computes (a + e3) dot ((b + e3) cross (c + e3)).
    fn triple_product(a: IVec2, b: IVec2, c: IVec2) -> Int {
        // Simplifies to e3 dot (b cross c) + a dot (e3 cross c + b cross e3)

        // e3 dot (b cross c)
        // let first_part = b.x * c.y - b.y * c.x;

        // e3 cross v is just v^perp.
        // let c_perp = IVec2 { x: -c.y, y: c.x };
        // v cross e3 is just -v^perp.
        // let b_perp = IVec2 { x: b.y, y: -b.x };

        // Alternatively, the `perp_dot` function just does these products as needed:

        a.perp_dot(b) + b.perp_dot(c) + c.perp_dot(a)
    }

    // Affine change of basis
    let denom = triple_product(to.0, to.1, to.2);

    let result = from.0 * triple_product(index, to.1, to.2)
        + from.1 * triple_product(index, to.2, to.0)
        + from.2 * triple_product(index, to.0, to.1);

    // If this doesn't end up being an integer, then oh well.
    result / denom
}

/// Assuming this standard mapping:
///
/// ```txt
/// 0-----------1   0   0-----------1
///  \         /   / \   \         /
///   \   X   /   /   \   \       /
///    \     /   /     \   \     /
///     \   /   /   A   \   \   /
///      \ /   /         \   \ /
///       2   2-----------1   2
///           0-----------1
///            \         /
///             \       /
///              \     /
///               \   /
///                \ /
///                 2
/// ```
///
/// Find, given the indices of A and X, the permutation that transforms
/// from the above diagram to the real X.
pub fn find_permutation(
    my_indices: [UInt; 3],
    other_indices: [UInt; 3],
    on_edge_opposite: RelatedVertex,
) -> [usize; 3] {
    let my_edge_first;
    let my_edge_second;

    match on_edge_opposite {
        RelatedVertex::P0 => (my_edge_first, my_edge_second) = (my_indices[1], my_indices[2]),
        RelatedVertex::P1 => (my_edge_first, my_edge_second) = (my_indices[2], my_indices[0]),
        RelatedVertex::P2 => (my_edge_first, my_edge_second) = (my_indices[0], my_indices[1]),
    }

    fn find<T: PartialEq>(elem: T, list: [T; 3]) -> usize {
        if elem == list[0] {
            0
        } else if elem == list[1] {
            1
        } else {
            2
        }
    }

    let found_first = find(my_edge_first, other_indices);
    let found_second = find(my_edge_second, other_indices);

    // (0 + 1 + 2) - (0 + 1) = 2, etc.
    let remaining_idx = 3 - found_first - found_second;

    match on_edge_opposite {
        RelatedVertex::P0 => [found_second, found_first, remaining_idx],
        RelatedVertex::P1 => [remaining_idx, found_second, found_first],
        RelatedVertex::P2 => [found_first, remaining_idx, found_second],
    }
}

#[cfg(test)]
mod test {
    use crate::barycentric_generators::{RelatedVertex, find_permutation};

    #[test]
    fn permutations_sensible() {
        let my_indices = [7, 8, 12];

        let other_indices = [12, 7, 4];
        let wanted_indices = [4, 7, 12];
        let side = RelatedVertex::P1;

        let permutation = find_permutation(my_indices, other_indices, side);

        assert_eq!(permutation, [2, 1, 0]);
        assert_eq!(permutation.map(|x| other_indices[x]), wanted_indices);

        let other_indices = [8, 7, 42];
        let wanted_indices = [7, 42, 8];
        let side = RelatedVertex::P2;

        let permutation = find_permutation(my_indices, other_indices, side);

        assert_eq!(permutation, [1, 2, 0]);
        assert_eq!(permutation.map(|x| other_indices[x]), wanted_indices);

        let other_indices = [3, 8, 12];
        let wanted_indices = [12, 8, 3];
        let side = RelatedVertex::P0;

        let permutation = find_permutation(my_indices, other_indices, side);

        assert_eq!(permutation, [2, 1, 0]);
        assert_eq!(permutation.map(|x| other_indices[x]), wanted_indices);
    }
}
