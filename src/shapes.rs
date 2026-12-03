///
/// Constant values for the shapes provided by this library.
///
pub mod square {
    use glam::Vec3A;

    #[rustfmt::skip]
         pub const INITIAL_POINTS: [Vec3A; 4] = [
             Vec3A::new( 1.0, 0.0,  1.0),
             Vec3A::new( 1.0, 0.0, -1.0),
             Vec3A::new(-1.0, 0.0, -1.0),
             Vec3A::new(-1.0, 0.0,  1.0),
         ];

    pub const TRIANGLES: [[u32; 3]; 2] = [[0, 1, 2], [0, 2, 3]];

    pub const EDGES: usize = 5;
}
pub mod triangle {
    use constgebra::const_soft_float::soft_f32::SoftF32;
    use glam::Vec3A;

    pub static INITIAL_POINTS: [Vec3A; 3] = [
        Vec3A::new(
            -SoftF32(3.0f32).sqrt().div(SoftF32(2.0)).to_f32(),
            0.0,
            -0.5,
        ),
        Vec3A::new(SoftF32(3.0f32).sqrt().div(SoftF32(2.0)).to_f32(), 0.0, -0.5),
        Vec3A::new(0.0, 0.0, 1.0),
    ];

    pub const TRIANGLE: [u32; 3] = [2, 1, 0];

    pub const EDGES: usize = 3;
}
pub mod tetrasphere {
    use constgebra::const_soft_float::soft_f32::SoftF32;
    use glam::Vec3A;

    pub const TRIANGLES: [[u32; 3]; 4] = [[0, 1, 2], [0, 3, 1], [1, 3, 2], [0, 2, 3]];
    pub const EDGES: usize = 6;

    pub const INITIAL_POINTS: [Vec3A; 4] = [
        Vec3A::new(
            SoftF32(8.0f32).sqrt().div(SoftF32(3.0)).to_f32(),
            SoftF32(-1.0).div(SoftF32(3.0)).to_f32(),
            0.0,
        ),
        Vec3A::new(
            -SoftF32(2.0f32).sqrt().div(SoftF32(3.0)).to_f32(),
            SoftF32(-1.0).div(SoftF32(3.0)).to_f32(),
            SoftF32(2.0f32).div(SoftF32(3.0)).sqrt().to_f32(),
        ),
        Vec3A::new(
            -SoftF32(2.0f32).sqrt().div(SoftF32(3.0)).to_f32(),
            SoftF32(-1.0).div(SoftF32(3.0)).to_f32(),
            SoftF32(2.0f32).div(SoftF32(3.0)).sqrt().neg().to_f32(),
        ),
        Vec3A::new(0.0, 1.0, 0.0),
    ];
}

pub mod cube {
    use constgebra::const_soft_float::soft_f32::SoftF32;
    use glam::Vec3A;

    #[rustfmt::skip]
         pub static INITIAL_POINTS: [Vec3A; 8] = {
             let val = SoftF32(1.0).div(SoftF32(3.0f32).sqrt()).to_f32();
             [
                 Vec3A::new(-val, -val, -val),
                 Vec3A::new( val, -val, -val),
                 Vec3A::new(-val,  val, -val),
                 Vec3A::new( val,  val, -val),

                 Vec3A::new(-val, -val,  val),
                 Vec3A::new( val, -val,  val),
                 Vec3A::new(-val,  val,  val),
                 Vec3A::new( val,  val,  val),
             ]
         };

    pub const TRIANGLES: &[[u32; 3]; 12] = &[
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

    pub const EDGES: usize = 18;
}

pub mod icosphere {
    use glam::Vec3A;

    pub const INITIAL_POINTS: [Vec3A; 12] = [
        // North Pole
        Vec3A::Y,
        // Top Ring
        Vec3A::new(
            0.89442719099991585541,
            0.44721359549995792770,
            0.00000000000000000000,
        ),
        Vec3A::new(
            0.27639320225002106390,
            0.44721359549995792770,
            0.85065080835203987775,
        ),
        Vec3A::new(
            -0.72360679774997882507,
            0.44721359549995792770,
            0.52573111211913370333,
        ),
        Vec3A::new(
            -0.72360679774997904712,
            0.44721359549995792770,
            -0.52573111211913348129,
        ),
        Vec3A::new(
            0.27639320225002084186,
            0.44721359549995792770,
            -0.85065080835203998877,
        ),
        // Bottom Ring
        Vec3A::new(
            0.72360679774997871405,
            -0.44721359549995792770,
            -0.52573111211913392538,
        ),
        Vec3A::new(
            0.72360679774997904712,
            -0.44721359549995792770,
            0.52573111211913337026,
        ),
        Vec3A::new(
            -0.27639320225002073084,
            -0.44721359549995792770,
            0.85065080835203998877,
        ),
        Vec3A::new(
            -0.89442719099991585541,
            -0.44721359549995792770,
            0.00000000000000000000,
        ),
        Vec3A::new(
            -0.27639320225002139697,
            -0.44721359549995792770,
            -0.85065080835203976672,
        ),
        // South Pole
        Vec3A::NEG_Y,
    ];

    pub const TRIANGLES: [[u32; 3]; 20] = [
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
            &super::icosphere::INITIAL_POINTS[..],
            &super::square::INITIAL_POINTS[..],
            &super::tetrasphere::INITIAL_POINTS[..],
            &super::triangle::INITIAL_POINTS[..],
        ];

        for point in all_source_points.iter().flat_map(|x| x.iter()) {
            assert!(point.is_finite());
        }
    }
}
