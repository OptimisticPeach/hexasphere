use crate::barycentric_generators::BaryCoords;

use crate::definitions::{Float, Mat3, UInt, Vec, Vec3, atan2, sin_cos};

/// Used to interpolate between values of some kind.
pub trait Interpolator<T> {
    /// Sets up a new `Self`.
    ///
    /// Some interpolators might want to preprocess data, since `Self`
    /// is constructed exactly once per source triangle, with potentially
    /// dozens of points given inside.
    fn new(p0: T, p1: T, p2: T) -> Self;

    /// Given the barycentric coordinates, what value do they correspond to?
    fn interpolate(&self, coords: BaryCoords) -> T;
}

/// More generic version of [`Interpolator`].
///
/// Notably allows you to interpolate multiple types simultaneously,
/// so as to avoid needing to double compute the actual subdivisions
/// again.
pub trait IndirectInterpolator {
    /// We're going to begin interpolating a triangle whose vertices
    /// are associated with data at indices [p0, p1, p2].
    fn init_source(&mut self, p0: UInt, p1: UInt, p2: UInt);

    /// Emit a datapoint with these coords.
    fn interpolate(&mut self, coords: BaryCoords);

    /// Re-emit the data of an existing vertex, without interpolation.
    fn emit_vertex(&mut self, vtx: UInt);

    /// What index do I use to refer to the next datapoint?
    fn len(&self) -> usize;
}

pub(crate) struct ProxyInterpolator<'a, 'b, T: Clone, I: Interpolator<T>> {
    interp: Option<I>,
    items: &'a [T],
    result: &'b mut Vec<T>,
}

impl<'a, 'b, T: Clone, I: Interpolator<T>> ProxyInterpolator<'a, 'b, T, I> {
    pub fn new(items: &'a [T], desination: &'b mut Vec<T>) -> Self {
        Self {
            interp: None,
            items,
            result: desination,
        }
    }
}

impl<'a, 'b, T: Clone, I: Interpolator<T>> IndirectInterpolator
    for ProxyInterpolator<'a, 'b, T, I>
{
    fn init_source(&mut self, p0: UInt, p1: UInt, p2: UInt) {
        let interp = I::new(
            self.items[p0 as usize].clone(),
            self.items[p1 as usize].clone(),
            self.items[p2 as usize].clone(),
        );

        self.interp = Some(interp);
    }

    fn interpolate(&mut self, coords: BaryCoords) {
        self.result
            .push(self.interp.as_ref().unwrap().interpolate(coords));
    }

    fn emit_vertex(&mut self, vtx: UInt) {
        self.result.push(self.items[vtx as usize].clone());
    }

    fn len(&self) -> usize {
        self.result.len()
    }
}

/// Performs regular linear interpolation.
///
/// AKA computes the convex combination of the three points it's given.
pub struct LinearInterpolator<T>(T, T, T);

impl<T> Interpolator<T> for LinearInterpolator<T>
where
    T: core::ops::Add<T, Output = T> + core::ops::Mul<Float, Output = T> + Copy,
{
    fn new(p0: T, p1: T, p2: T) -> Self {
        Self(p0, p1, p2)
    }

    fn interpolate(&self, coords: BaryCoords) -> T {
        let w2 = 1.0 - coords.0 - coords.1;

        self.0 * coords.0 + self.1 * coords.1 + self.2 * w2
    }
}

/// Normalizes the linear interpolation of the three points passed to it.
///
/// This is a "cheaper" spherical interpolator, but can yield worse results.
pub struct NormedInterpolator(LinearInterpolator<Vec3>);

impl Interpolator<Vec3> for NormedInterpolator {
    fn new(p0: Vec3, p1: Vec3, p2: Vec3) -> Self {
        Self(LinearInterpolator(p0, p1, p2))
    }

    fn interpolate(&self, coords: BaryCoords) -> Vec3 {
        self.0.interpolate(coords).normalize()
    }
}

/// Performs spherical interpolation using the area-based definition
/// of barycentric coordinates.
pub struct SphericalInterpolator {
    total_area: Float,
    vectors: [[Vec3; 2]; 3],
    distances: [Float; 3],
}

impl Interpolator<Vec3> for SphericalInterpolator {
    fn new(p0: Vec3, p1: Vec3, p2: Vec3) -> Self {
        Self {
            total_area: 2.0
                * atan2(
                    p0.dot(p1.cross(p2)).abs(),
                    1.0 + p0.dot(p1) + p1.dot(p2) + p2.dot(p0),
                ),
            vectors: [
                [p1.cross(p2), p1 + p2],
                [p2.cross(p0), p2 + p0],
                [p0.cross(p1), p0 + p1],
            ],
            distances: [1.0 + p1.dot(p2), 1.0 + p2.dot(p0), 1.0 + p0.dot(p1)],
        }
    }

    fn interpolate(&self, coords: BaryCoords) -> Vec3 {
        // To understand this method:
        // Recall that the area of a spherical triangle with points A, B, C
        // can be computed as:
        //     Area(A, B, C) = 2.0 * atan2(det(A, B, C), 1.0 + A.B + B.C + C.A)
        // (Where det(A, B, C) is the 3x3 matrix determinant which can be implemented
        //  as A.(B x C))
        //
        // We characterize our barycentric coords (w0, w1, w2) to be the proportion of the
        // areas of the triangles formed by subdivision. See the below illustration:
        //
        //              T2
        //
        //    p0 ----------------- p1
        //      \+-+           +-+/
        //       \  +-+     +-+  /
        //        \    +-q-+    /
        //         \     |     /
        //    T1    \    |    /   T0
        //           \   |   /
        //            \  |  /
        //             \ | /
        //              \|/
        //              p2
        //
        // Where, for example, T0 is the triangle p2,q,p1.
        //
        // Then w0 = Area(T0) / Area(T), w1 = Area(T1) / Area(T), w2 = Area(T2) / Area(T)
        // And T is the triangle p0,p1,p2.
        //
        // Now, to get q back from w0 and w1 (note w2 is redundant since they must add up to 1),
        // we see that:
        //    w0 Area(T) = 2.0 * atan2(det(q, p1, p2), 1.0 + p1.p2 + q.(p1 + p2))
        // (We've collected the dot products w.r.t. q).
        // We can divide by 2, apply tan to both sides, and expand the definition of det:
        //    tan(w0 Area(T) / 2.0) = q.(p1 x p2) / (1.0 + p1.p2 + q.(p1 + p2))
        // And now we can expand tan(x) = sin(x)/cos(x) and then cross multiply to get:
        //    sin(w0 Area(T) / 2.0) * (1.0 + p1.p2 + q.(p1 + p2)) = cos(w0 Area(T) / 2.0) * q.(p1 x p2)
        // If we collect like terms, we can see that we have an equation of the shape:
        //    q.n0 = c0
        // Which is the equation of a plane. Doing the same for w1 and w2, we get:
        //    q.n1 = c1
        //    q.n2 = c2
        // Which gives us a third plane we can intersect.

        let area_0 = self.total_area * coords.0;
        let area_1 = self.total_area * coords.1;
        let area_2 = self.total_area - area_0 - area_1;

        let (t0_s, t0_c) = sin_cos(area_0 / 2.0);
        let (t1_s, t1_c) = sin_cos(area_1 / 2.0);
        let (t2_s, t2_c) = sin_cos(area_2 / 2.0);

        let [[n00, n01], [n10, n11], [n20, n21]] = self.vectors;
        let [d0, d1, d2] = self.distances;

        let n0 = t0_c * n00 - t0_s * n01;
        let n1 = t1_c * n10 - t1_s * n11;
        let n2 = t2_c * n20 - t2_s * n21;

        let c0 = t0_s * d0;
        let c1 = t1_s * d1;
        let c2 = t2_s * d2;

        cfg_select! {
            feature = "v64" => Mat3::from_cols(n0, n1, n2)
                .inverse()
                .transpose_mul_vec3(Vec3::new(c0, c1, c2)),
            not(feature = "v64") => Mat3::from_cols(n0, n1, n2)
                .inverse()
                .transpose_mul_vec3a(Vec3::new(c0, c1, c2)),
        }
    }
}
