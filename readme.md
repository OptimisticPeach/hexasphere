# `hexasphere`

Library for subdividing arbitrary meshes.

Fully configurable geodesic polyhedron subdivision as seen on the parameters of
[this wikipedia page](https://en.wikipedia.org/wiki/List_of_geodesic_polyhedra_and_Goldberg_polyhedra#Icosahedral).

> [!NOTE]
> Despite its name, this crate does not generate a hexagon tiled sphere. Instead
> it creates a subdivided icosahedron for you (aka an icosphere), which you need
> to take the dual of to get a hexagon tiled sphere.

## Features

- Base shapes
  - Icosahedron
  - Tetrahedron
  - Triangle
  - Square
  - Cube
- Interpolation functions
  - Spherical interpolation
  - Linear interpolation
  - Normalized linear interpolation

Check out the [gallery](https://github.com/OptimisticPeach/hexasphere/blob/master/gallery.md)!

### `no_std` support

`no_std` support can be enabled by compiling with `--no-default-features` to
disable `std` support and `--features libm` for math functions that are only
defined in `std`. For example:

```toml
[dependencies]
hexasphere = { version = "15", default-features = false, features = ["libm"] }
```

To support both `std` and `no_std` builds in project, you can use the following
in your `Cargo.toml`:

```toml
[features]
default = ["std"]

std = ["hexasphere/std"]
libm = ["hexasphere/libm"]

[dependencies]
hexasphere = { version = "15", default-features = false }
```

### 64 bit mode
If you're using extremely fine subdivisions, you can end up overflowing integer arithmetic
or otherwise hitting floating point precision walls. Hence, compiling with the `"v64"` feature
swaps out the entire library's type definitions for equivalent 64 bit type definitions.

Most applications should be fine with 32 bit precision, and it is generally faster to use 32 bit
precision.

# License

Hexasphere is distributed under the terms of either the MIT license, or the Apache License (Version 2.0)
at the user's choice.

See the files named LICENSE-MIT and LICENSE-APACHE2 relative to the root directory of this
project for more details.
