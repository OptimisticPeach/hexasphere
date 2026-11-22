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
#[derive(Copy, Clone)]
pub struct BaryIndex(pub i32, pub i32);

/// Generates the barycentric coordinates for the triangle subdivision
/// for frequency (n,m) geodesic polyhedra.
///
/// For a visual illustration, see [this](https://en.wikipedia.org/wiki/Geodesic_polyhedron)
/// Wikipedia page.
#[derive(Copy, Clone)]
pub struct BaryGen {
    // These two parameters are the (n, m) in the frequency
    // for a geodesic polyhedron.
    // We assume that m < n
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

    pub fn contains_bary_index(&self, BaryIndex(x, y): BaryIndex) -> bool {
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
                let idx = BaryIndex(x, y);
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

    pub fn index_relation(self, _: BaryIndex) -> IndexRelation {
        todo!()
    }
}

pub enum NeighbourTriangle {
    Opposite0,
    Opposite1,
    Opposite2,
}

pub enum IndexRelation {
    Mine(BaryIndex),
    TriangleOpposite(NeighbourTriangle, BaryIndex),
    Shared(NeighbourTriangle, BaryIndex),
}
