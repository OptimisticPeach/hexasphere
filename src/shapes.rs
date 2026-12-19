//! Constant values for the shapes provided by this library.

use crate::definitions::{UInt, Vec3, soft_float};

pub mod square {
    use super::{UInt, Vec3};

    #[rustfmt::skip]
         pub const INITIAL_POINTS: [Vec3; 4] = [
             Vec3::new( 1.0, 0.0,  1.0),
             Vec3::new( 1.0, 0.0, -1.0),
             Vec3::new(-1.0, 0.0, -1.0),
             Vec3::new(-1.0, 0.0,  1.0),
         ];

    pub const TRIANGLES: [[UInt; 3]; 2] = [[0, 1, 2], [0, 2, 3]];
}

pub mod triangle {
    use super::{UInt, Vec3, soft_float};
    pub static INITIAL_POINTS: [Vec3; 3] = [
        Vec3::new(-soft_float(3.0).sqrt().div(soft_float(2.0)).0, 0.0, -0.5),
        Vec3::new(soft_float(3.0).sqrt().div(soft_float(2.0)).0, 0.0, -0.5),
        Vec3::new(0.0, 0.0, 1.0),
    ];

    pub const TRIANGLES: [[UInt; 3]; 1] = [[2, 1, 0]];
}

pub mod tetrahedron {
    use super::{UInt, Vec3, soft_float};

    pub const TRIANGLES: [[UInt; 3]; 4] = [[0, 1, 2], [0, 3, 1], [1, 3, 2], [0, 2, 3]];

    pub const INITIAL_POINTS: [Vec3; 4] = [
        Vec3::new(
            soft_float(8.0).sqrt().div(soft_float(3.0)).0,
            soft_float(-1.0).div(soft_float(3.0)).0,
            0.0,
        ),
        Vec3::new(
            -soft_float(2.0).sqrt().div(soft_float(3.0)).0,
            soft_float(-1.0).div(soft_float(3.0)).0,
            soft_float(2.0).div(soft_float(3.0)).sqrt().0,
        ),
        Vec3::new(
            -soft_float(2.0).sqrt().div(soft_float(3.0)).0,
            soft_float(-1.0).div(soft_float(3.0)).0,
            soft_float(2.0).div(soft_float(3.0)).sqrt().neg().0,
        ),
        Vec3::new(0.0, 1.0, 0.0),
    ];
}

pub mod cube {
    use super::{UInt, Vec3};

    #[rustfmt::skip]
    pub static INITIAL_POINTS: [Vec3; 8] = {
        [
            Vec3::new(-1.0, -1.0, -1.0),
            Vec3::new( 1.0, -1.0, -1.0),
            Vec3::new(-1.0,  1.0, -1.0),
            Vec3::new( 1.0,  1.0, -1.0),
            Vec3::new(-1.0, -1.0,  1.0),
            Vec3::new( 1.0, -1.0,  1.0),
            Vec3::new(-1.0,  1.0,  1.0),
            Vec3::new( 1.0,  1.0,  1.0),
        ]
    };

    pub const TRIANGLES: &[[UInt; 3]; 12] = &[
        // Back
        [0, 2, 3],
        [0, 3, 1],
        // Top
        [2, 7, 3],
        [2, 6, 7],
        // Left
        [4, 2, 0],
        [4, 6, 2],
        // Bottom
        [1, 5, 4],
        [1, 4, 0],
        // Right
        [1, 7, 5],
        [1, 3, 7],
        // Front
        [5, 6, 4],
        [5, 7, 6],
    ];
}

/// Same as `cube`, but the points are unit distance from the origin so
/// that this can be subdivided into a sphere using, for example, the
/// normalized lerp interpolator.
pub mod normalized_cube {
    use super::{Vec3, soft_float};

    #[rustfmt::skip]
    pub static INITIAL_POINTS: [Vec3; 8] = {
        let val = soft_float(1.0).div(soft_float(3.0).sqrt()).0;
        [
            Vec3::new(-val, -val, -val),
            Vec3::new( val, -val, -val),
            Vec3::new(-val,  val, -val),
            Vec3::new( val,  val, -val),

            Vec3::new(-val, -val,  val),
            Vec3::new( val, -val,  val),
            Vec3::new(-val,  val,  val),
            Vec3::new( val,  val,  val),
        ]
    };

    pub use super::cube::TRIANGLES;
}

pub mod icosahedron {
    use super::{UInt, Vec3};

    pub const INITIAL_POINTS: [Vec3; 12] = [
        // North Pole
        Vec3::Y,
        // Top Ring
        Vec3::new(
            0.89442719099991585541,
            0.44721359549995792770,
            0.00000000000000000000,
        ),
        Vec3::new(
            0.27639320225002106390,
            0.44721359549995792770,
            0.85065080835203987775,
        ),
        Vec3::new(
            -0.72360679774997882507,
            0.44721359549995792770,
            0.52573111211913370333,
        ),
        Vec3::new(
            -0.72360679774997904712,
            0.44721359549995792770,
            -0.52573111211913348129,
        ),
        Vec3::new(
            0.27639320225002084186,
            0.44721359549995792770,
            -0.85065080835203998877,
        ),
        // Bottom Ring
        Vec3::new(
            0.72360679774997871405,
            -0.44721359549995792770,
            -0.52573111211913392538,
        ),
        Vec3::new(
            0.72360679774997904712,
            -0.44721359549995792770,
            0.52573111211913337026,
        ),
        Vec3::new(
            -0.27639320225002073084,
            -0.44721359549995792770,
            0.85065080835203998877,
        ),
        Vec3::new(
            -0.89442719099991585541,
            -0.44721359549995792770,
            0.00000000000000000000,
        ),
        Vec3::new(
            -0.27639320225002139697,
            -0.44721359549995792770,
            -0.85065080835203976672,
        ),
        // South Pole
        Vec3::NEG_Y,
    ];

    pub const TRIANGLES: [[UInt; 3]; 20] = [
        // Top
        [0, 2, 1], //0
        [0, 3, 2], //1
        [0, 4, 3], //2
        [0, 5, 4], //3
        [0, 1, 5], //4
        // First ring
        [5, 1, 6],  //5
        [1, 2, 7],  //6
        [2, 3, 8],  //7
        [3, 4, 9],  //8
        [4, 5, 10], //9
        // Second ring
        [5, 6, 10], //10
        [1, 7, 6],  //11
        [2, 8, 7],  //12
        [3, 9, 8],  //13
        [4, 10, 9], //14
        // Bottom
        [10, 6, 11], //15
        [6, 7, 11],  //16
        [7, 8, 11],  //17
        [8, 9, 11],  //18
        [9, 10, 11], //19
    ];

    pub const EDGES: usize = 30;
}

#[cfg(test)]
mod test {
    #[test]
    fn assert_normal_numbers() {
        let all_source_points = [
            &super::cube::INITIAL_POINTS[..],
            &super::icosahedron::INITIAL_POINTS[..],
            &super::square::INITIAL_POINTS[..],
            &super::tetrahedron::INITIAL_POINTS[..],
            &super::triangle::INITIAL_POINTS[..],
        ];

        for point in all_source_points.iter().flat_map(|x| x.iter()) {
            assert!(point.is_finite());
        }
    }

    #[test]
    fn assert_winding_consistent() {
        use super::{cube, icosahedron, tetrahedron};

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

        for (pts, tris) in shapes {
            for &tri in tris {
                let [a, b, c] = tri.map(|v| pts[v as usize]);

                let normal = (b - a).cross(c - a);

                let midpoint = a + b + c;

                assert_eq!(1.0, normal.dot(midpoint).signum());
            }
        }
    }
}
