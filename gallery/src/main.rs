use hexasphere::shapes::{icosahedron, normalized_cube, square};
use std::fs::File;
use std::io::BufWriter;
use std::io::prelude::*;
use std::sync::LazyLock;

type Result = std::io::Result<()>;

const GLOBAL_SCALE: f32 = 8.0;

type Linear = hexasphere::interpolation::ArrayInterpolator<3>;
type Spherical = hexasphere::interpolation::SphericalInterpolator;

fn main() -> Result {
    let path = format!("{}/../gallery.md", env!("CARGO_MANIFEST_DIR"));
    let file = File::create(path)?;

    let mut writer = BufWriter::new(file);

    writeln!(
        writer,
        r###"
# Gallery of example usage.
This is a gallery of the models that the crate produces for some small subdivision numbers.

"###,
    )?;

    let test_sizes = [(2, 0), (1, 2)];

    writeln!(writer, "\n## Icosahedron (spherical)")?;
    emit_all_demos::<Spherical>(
        &test_sizes,
        &icosahedron::INITIAL_POINTS,
        &icosahedron::TRIANGLES,
        true,
        &mut writer,
    )?;

    writeln!(writer, "\n## Icosahedron (linear)")?;
    emit_all_demos::<Linear>(
        &test_sizes,
        &icosahedron::INITIAL_POINTS,
        &icosahedron::TRIANGLES,
        true,
        &mut writer,
    )?;

    writeln!(writer, "\n## Cube (spherical)")?;
    emit_all_demos::<Spherical>(
        &test_sizes,
        &normalized_cube::INITIAL_POINTS,
        &normalized_cube::TRIANGLES,
        true,
        &mut writer,
    )?;

    let test_sizes = [(2, 0), (1, 2), (3, 5)];
    writeln!(writer, "\n## Triangle (linear)")?;
    emit_all_demos::<Linear>(
        &test_sizes,
        &square::INITIAL_POINTS,
        &square::TRIANGLES,
        false,
        &mut writer,
    )?;

    writer.flush().expect("File didn't flush.");

    println!("Done!");

    Ok(())
}

fn emit_all_demos<I: hexasphere::interpolation::Interpolator<[f32; 3]>>(
    sizes: &[(usize, usize)],
    init_pts: &[[f32; 3]],
    init_tris: &[[u32; 3]],
    do_triangle: bool,
    writer: &mut BufWriter<File>,
) -> Result {
    if do_triangle {
        writeln!(writer, "\n### Triangle mesh")?;

        let mut full_lambda = make_full_lambda::<I>(init_pts, init_tris);

        for &size in sizes {
            full_lambda(size, writer)?;
        }
    }

    // emit_table(
    //     writer,
    //     2,
    //     &sizes,
    //     make_full_lambda::<I>(init_pts, init_tris),
    // )?;

    // writeln!(writer, "### Points only")?;

    // emit_table(
    //     writer,
    //     2,
    //     &sizes,
    //     make_point_lambda::<I>(init_pts, init_tris),
    // )?;

    writeln!(writer, "\n### Wireframe")?;

    let mut line_lambda = make_line_lambda::<I>(init_pts, init_tris);

    for &size in sizes {
        line_lambda(size, writer)?;
    }

    // emit_table(
    //     writer,
    //     2,
    //     &sizes,
    //     make_line_lambda::<I>(init_pts, init_tris),
    // )?;

    Ok(())
}

fn make_point_lambda<I: hexasphere::interpolation::Interpolator<[f32; 3]>>(
    init_pts: &[[f32; 3]],
    init_tris: &[[u32; 3]],
) -> impl FnMut((usize, usize), &mut BufWriter<File>) -> Result {
    |size: (usize, usize), dest: &mut BufWriter<File>| -> Result {
        writeln!(dest, "Subdiv n = {}, m = {}", size.0, size.1)?;

        let pts = hexasphere::generate_subdivided_points::<I, _>(init_pts, init_tris, size);
        let pts = pts
            .into_iter()
            .map(|v| v.map(|x| x * GLOBAL_SCALE))
            .collect::<Vec<_>>();

        let (pts, tris) = create_point_mesh(&pts, 0.1);

        let iter = make_stl_model(&pts, &tris);

        emit_stl(dest, iter)
    }
}

fn make_line_lambda<I: hexasphere::interpolation::Interpolator<[f32; 3]>>(
    init_pts: &[[f32; 3]],
    init_tris: &[[u32; 3]],
) -> impl FnMut((usize, usize), &mut BufWriter<File>) -> Result {
    |size: (usize, usize), dest: &mut BufWriter<File>| {
        writeln!(dest, "Subdiv n = {}, m = {}", size.0, size.1)?;

        let (pts, lines) = hexasphere::generate_striped_points::<I, _>(init_pts, init_tris, size);
        let pts = pts
            .into_iter()
            .map(|v| v.map(|x| x * GLOBAL_SCALE))
            .collect::<Vec<_>>();

        let (pts, tris) = create_line_mesh(&pts, &lines, 0.1, 0.4);

        let iter = make_stl_model(&pts, &tris);

        emit_stl(dest, iter)
    }
}

fn make_full_lambda<I: hexasphere::interpolation::Interpolator<[f32; 3]>>(
    init_pts: &[[f32; 3]],
    init_tris: &[[u32; 3]],
) -> impl FnMut((usize, usize), &mut BufWriter<File>) -> Result {
    |size: (usize, usize), dest: &mut BufWriter<File>| {
        writeln!(dest, "Subdiv n = {}, m = {}", size.0, size.1)?;

        let (pts, tris) = hexasphere::generate_triangled_points::<I, _>(init_pts, init_tris, size);
        let pts = pts
            .into_iter()
            .map(|v| v.map(|x| x * GLOBAL_SCALE))
            .collect::<Vec<_>>();

        let iter = make_stl_model(&pts, &tris);

        emit_stl(dest, iter)
    }
}

fn emit_table<T: Copy, W: Write, F>(
    dest: &mut W,
    cols: usize,
    data: &[T],
    mut text_gen: F,
) -> Result
where
    F: FnMut(T, &mut W) -> Result,
{
    writeln!(dest, "<table>")?;

    let full_rows = data.len() / cols;

    let remaining_cols = data.len() % cols;

    let mut items = data.iter();

    for _ in 0..full_rows {
        writeln!(dest, "<tr>")?;

        for _ in 0..cols {
            writeln!(dest, "<td>\n")?;

            text_gen(*items.next().unwrap(), dest)?;

            writeln!(dest, "\n</td>")?;
        }

        writeln!(dest, "</tr>")?;
    }

    if remaining_cols != 0 {
        writeln!(dest, "<tr>")?;

        for _ in 0..remaining_cols {
            writeln!(dest, "<td>")?;

            text_gen(*items.next().unwrap(), dest)?;

            writeln!(dest, "</td>")?;
        }

        for _ in remaining_cols..cols {
            writeln!(dest, "<td></td>")?;
        }

        writeln!(dest, "</tr>")?;
    }

    writeln!(dest, "</table>")?;

    Ok(())
}

fn emit_stl<W: Write, D>(mut dest: W, data: D) -> std::io::Result<()>
where
    D: std::iter::Iterator<Item = monstertruck_mesh::stl::StlFace> + std::iter::ExactSizeIterator,
{
    writeln!(dest, "```stl")?;

    let mut result = Vec::new();

    monstertruck_mesh::stl::write(data, &mut result, monstertruck_mesh::stl::StlType::Ascii)
        .map_err(|v| {
            let monstertruck_mesh::errors::Error::FromIO(err) = v else {
                panic!("oh noes.");
            };
            err
        })?;

    result.iter_mut().for_each(|v| {
        if *v == b'\n' {
            *v = b' '
        }
    });

    result.dedup_by(|x, y| *x == b' ' && *y == *x);

    let string = String::from_utf8(result).unwrap();

    writeln!(dest, "{string}")?;

    writeln!(dest, "```")?;

    Ok(())
}

fn make_stl_model(
    pts: &[[f32; 3]],
    tris: &[[u32; 3]],
) -> impl std::iter::Iterator<Item = monstertruck_mesh::stl::StlFace> + std::iter::ExactSizeIterator
{
    tris.iter().copied().map(|v| {
        let list @ [a, b, c] = v.map(|x| pts[x as usize]).map(glam::Vec3::from);

        let normal = (b - a).cross(c - a).normalize();

        monstertruck_mesh::stl::StlFace {
            normal: normal.into(),
            vertices: list.map(|v| v.into()),
        }
    })
}

static POINT_SPHERE: LazyLock<(Vec<[f32; 3]>, Vec<[u32; 3]>)> = LazyLock::new(|| {
    use hexasphere::shapes::tetrahedron::*;

    // hexasphere::generate_triangled_points::<hexasphere::interpolation::SphericalInterpolator, _>(
    //     &INITIAL_POINTS,
    //     &TRIANGLES,
    //     (1, 0),
    // )
    (INITIAL_POINTS.into(), TRIANGLES.into())
});

fn make_sphere(origin: glam::Vec3, radius: f32, pts: &mut Vec<[f32; 3]>, tris: &mut Vec<[u32; 3]>) {
    let (init_pts, init_tris) = &*POINT_SPHERE;

    let initial_len = pts.len() as u32;

    pts.extend(
        init_pts
            .iter()
            .copied()
            .map(glam::Vec3::from)
            .map(|v| radius * v + origin)
            .map(<[f32; 3]>::from),
    );

    tris.extend(
        init_tris
            .iter()
            .copied()
            .map(|v| v.map(|x| x + initial_len)),
    );
}

fn make_line(
    from: glam::Vec3,
    to: glam::Vec3,
    radius: f32,
    pts: &mut Vec<[f32; 3]>,
    tris: &mut Vec<[u32; 3]>,
) {
    let dir = (to - from).normalize();
    let (perp, biperp) = dir.any_orthonormal_pair();

    let initial_len = pts.len() as u32;

    // pts.extend_from_slice(
    //     &[
    //         from + perp * radius + biperp * radius,
    //         from + perp * radius - biperp * radius,
    //         from - perp * radius + biperp * radius,
    //         from - perp * radius - biperp * radius,
    //         to + perp * radius + biperp * radius,
    //         to + perp * radius - biperp * radius,
    //         to - perp * radius + biperp * radius,
    //         to - perp * radius - biperp * radius,
    //     ]
    //     .map(<[f32; 3]>::from),
    // );

    let delta_0 = radius * (dir + perp);
    let delta_1 = radius * (dir + perp * -0.5 + biperp * (3.0f32).sqrt() / 2.0);
    let delta_2 = radius * (dir + perp * -0.5 - biperp * (3.0f32).sqrt() / 2.0);

    pts.extend_from_slice(
        &[from + delta_0, from + delta_1, from + delta_2, to].map(<[f32; 3]>::from),
    );

    // tris.extend_from_slice(
    //     &[
    //         [0, 2, 6],
    //         [0, 6, 4],
    //         [0, 4, 5],
    //         [0, 1, 5],
    //         [3, 7, 1],
    //         [1, 7, 5],
    //         [3, 7, 2],
    //         [2, 7, 6],
    //     ]
    //     .map(|v| v.map(|x| x + initial_len)),
    // );

    tris.extend_from_slice(
        &[[0, 1, 3], [1, 2, 3], [2, 0, 3], [0, 2, 1]].map(|v| v.map(|x| x + initial_len)),
    );
}

fn create_point_mesh(pts: &[[f32; 3]], radius: f32) -> (Vec<[f32; 3]>, Vec<[u32; 3]>) {
    let mut result_pts = Vec::new();
    let mut result_tri = Vec::new();

    for &pt in pts {
        make_sphere(pt.into(), radius, &mut result_pts, &mut result_tri);
    }

    (result_pts, result_tri)
}

fn create_line_mesh(
    pts: &[[f32; 3]],
    lines: &[u32],
    pt_rad: f32,
    line_rad: f32,
) -> (Vec<[f32; 3]>, Vec<[u32; 3]>) {
    // let (mut result_pts, mut result_tr) = create_point_mesh(pts, pt_rad);
    let mut result_pts = Vec::new();
    let mut result_tri = Vec::new();

    for &[i, j] in lines.array_windows::<2>() {
        if i == pts.len() as u32 || j == pts.len() as u32 {
            continue;
        }

        make_line(
            pts[i as usize].into(),
            pts[j as usize].into(),
            line_rad,
            &mut result_pts,
            &mut result_tri,
        );
    }

    (result_pts, result_tri)
}
