use glam::i32::IVec2;

// A very messy desmos implementation can be found here:
// - https://www.desmos.com/calculator/ndelhghbe9
// An incomplete, but better looking implementation can be found here:
// - https://www.desmos.com/calculator/12f80ef5fc

/// Barycentric coordinates.
///
/// The third coordinate can be built by subtracting the other two from 1.
pub struct BaryCoords(pub f32, pub f32);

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
    n: i32,
    m: i32,

    // When computing the coordinates, this denominator gets
    // used multiple times, so it's cheaper to just pre-generate it.
    denominator: i32,
}

impl BaryGen {
    pub fn new(n: u32, m: u32) -> Option<Self> {
        if n == 0 && m == 0 {
            return None;
        }

        let m = m as i32;
        let n = n as i32 + m;

        let me = Self {
            n,
            m,
            denominator: (m - n) * (m - n) + m * n,
        };

        Some(me)
    }

    pub fn contains_bary_index(&self, BaryIndex { x, y }: BaryIndex) -> bool {
        let n = self.n;
        let m = self.m;

        let cond_0 = x * (-n) + y * (m - n) >= -(m - n) * (m - n);
        let cond_1 = x * (n - m) + y * (-m) >= (m - n) * m;
        let cond_2 = x * m + y * n >= -m * m;

        cond_0 && cond_1 && cond_2
    }

    pub fn all_bary_indices(self) -> impl Iterator<Item = BaryIndex> {
        let range = (-self.m)..(self.n - self.m + 1);

        range.clone().flat_map(move |x| {
            range.clone().filter_map(move |y| {
                let idx = BaryIndex { x, y };
                if self.contains_bary_index(idx) {
                    Some(idx)
                } else {
                    None
                }
            })
        })
    }

    pub fn bary_index_to_coord(self, (x, y): (i32, i32)) -> BaryCoords {
        let diff = self.n - self.m;

        let coord_1_num = diff * diff - diff * y - self.n * x;
        let coord_2_num = diff * (x + self.m) - self.m * y;

        BaryCoords(
            coord_1_num as f32 / self.denominator as f32,
            coord_2_num as f32 / self.denominator as f32,
        )
    }

    // The indices/integer coordinates of the actual vertices of the triangle.
    pub fn indices_of_gen_points(self) -> (BaryIndex, BaryIndex, BaryIndex) {
        (
            BaryIndex { x: -self.m, y: 0 },
            BaryIndex {
                x: self.n - self.m,
                y: -self.m,
            },
            BaryIndex {
                x: 0,
                y: self.n - self.m,
            },
        )
    }

    /// Follows diagram on [`Self::index_relation`].
    pub fn indices_of_opposite_0(self) -> (BaryIndex, BaryIndex, BaryIndex) {
        let (_, p1, p2) = self.indices_of_gen_points();

        let p_opp_0 = BaryIndex {
            x: self.n,
            y: self.n - self.m - self.m,
        };

        (p2, p1, p_opp_0)
    }

    pub fn indices_of_opposite_1(self) -> (BaryIndex, BaryIndex, BaryIndex) {
        let (p0, _, p2) = self.indices_of_gen_points();

        let p_opp_1 = BaryIndex {
            x: -self.n,
            y: self.n,
        };

        (p_opp_1, p0, p2)
    }

    pub fn indices_of_opposite_2(self) -> (BaryIndex, BaryIndex, BaryIndex) {
        let (p0, p1, _) = self.indices_of_gen_points();

        let p_opp_2 = BaryIndex {
            x: -self.n + self.m + self.m,
            y: -self.n,
        };

        (p0, p_opp_2, p1)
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
    /// 0-----------1   0   0-----------1
    ///  \         /   / \   \         /
    ///   \       /   /   \   \       /
    ///    \     /   /     \   \     /
    ///     \   /   /       \   \   /
    ///      \ /   /         \   \ /
    ///       2   2-----------1   2
    ///           0-----------1
    ///            \         /
    ///             \       /
    ///              \     /
    ///               \   /
    ///                \ /
    ///                 2
    ///
    pub fn index_relation(self, index @ BaryIndex { x, y }: BaryIndex) -> IndexRelation {
        let n = self.n;
        let m = self.m;

        // Each condition asks: does this point stay within the edge opposite
        // to the point sharing its number?
        let cond_0 = x * (-n) + y * (m - n) + (m - n) * (m - n);
        let cond_1 = x * (n - m) - y * m + (n - m) * m;
        let cond_2 = x * m + y * n + m * m;

        let cond_0 = cond_0.cmp(&0);
        let cond_1 = cond_1.cmp(&0);
        let cond_2 = cond_2.cmp(&0);

        use std::cmp::Ordering::*;

        let (mode, relation) = match (cond_0, cond_1, cond_2) {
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
        };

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
                    self.indices_of_gen_points(),
                    mapping_coords.unwrap(),
                    index,
                ),
                vertex: relation,
            },
            RelationMode::BeyondEdge => IndexRelation {
                mode,
                index: affine_integer_transform(
                    self.indices_of_gen_points(),
                    mapping_coords.unwrap(),
                    index,
                ),
                vertex: relation,
            },
        }
    }
}

#[derive(Copy, Clone, Debug)]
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
    fn triple_product(a: IVec2, b: IVec2, c: IVec2) -> i32 {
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
