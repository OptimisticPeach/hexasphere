#[cfg(feature = "std")]
pub(crate) type Set<T> = rustc_hash::FxHashSet<T>;
#[cfg(feature = "std")]
pub(crate) type Map<K, V> = rustc_hash::FxHashMap<K, V>;

#[cfg(not(feature = "std"))]
pub(crate) type Set<T> = alloc::collections::BTreeSet<T>;
#[cfg(not(feature = "std"))]
pub(crate) type Map<K, V> = alloc::collections::BTreeMap<K, V>;

pub use alloc::vec::Vec;

#[cfg(feature = "v64")]
pub mod precision {
    pub(crate) type IVec2 = glam::i64::I64Vec2;
    pub(crate) type Vec3 = glam::f64::DVec3;
    pub(crate) type Mat3 = glam::f64::DMat3;
    pub type Float = f64;
    pub(crate) type SoftFloat = constgebra::const_soft_float::soft_f64::SoftF64;
    pub type Int = i64;
    pub type UInt = u64;
    pub type DUInt = u128;

    #[cfg(feature = "std")]
    pub(crate) fn sin_cos(x: f64) -> (f64, f64) {
        x.sin_cos()
    }

    #[cfg(not(feature = "std"))]
    pub(crate) fn sin_cos(x: f64) -> (f64, f64) {
        libm::sincos(x)
    }

    #[cfg(feature = "std")]
    pub(crate) fn atan2(y: f64, x: f64) -> f64 {
        y.atan2(x)
    }

    #[cfg(not(feature = "std"))]
    pub(crate) fn atan2(y: f64, x: f64) -> f64 {
        libm::atan2(y, x)
    }

    pub(crate) const fn soft_float(x: f64) -> SoftFloat {
        constgebra::const_soft_float::soft_f64::SoftF64(x)
    }

    pub(crate) const fn pack_ivec2(v: IVec2) -> DUInt {
        (v.x.cast_unsigned() as DUInt) << 64 | (v.y.cast_unsigned() as DUInt)
    }

    pub(crate) const fn unpack_ivec2(x: DUInt) -> IVec2 {
        IVec2 {
            x: ((x >> 64) as UInt).cast_signed() as Int,
            y: (x as UInt).cast_signed() as Int,
        }
    }
}

#[cfg(not(feature = "v64"))]
pub mod precision {
    pub(crate) type IVec2 = glam::i32::IVec2;
    pub(crate) type Vec3 = glam::f32::Vec3A;
    pub(crate) type Mat3 = glam::f32::Mat3A;
    pub type Float = f32;
    pub(crate) type SoftFloat = constgebra::const_soft_float::soft_f32::SoftF32;
    pub type Int = i32;
    pub type UInt = u32;
    pub type DUInt = u64;

    #[cfg(feature = "std")]
    pub(crate) fn sin_cos(x: f32) -> (f32, f32) {
        x.sin_cos()
    }

    #[cfg(not(feature = "std"))]
    pub(crate) fn sin_cos(x: f32) -> (f32, f32) {
        libm::sincosf(x)
    }

    #[cfg(feature = "std")]
    pub(crate) fn atan2(y: f32, x: f32) -> f32 {
        y.atan2(x)
    }

    #[cfg(not(feature = "std"))]
    pub(crate) fn atan2(y: f32, x: f32) -> f32 {
        libm::atan2f(y, x)
    }

    pub(crate) const fn soft_float(x: f32) -> SoftFloat {
        constgebra::const_soft_float::soft_f32::SoftF32(x)
    }

    pub(crate) const fn pack_ivec2(v: IVec2) -> DUInt {
        (v.x.cast_unsigned() as DUInt) << 32 | (v.y.cast_unsigned() as DUInt)
    }

    pub(crate) const fn unpack_ivec2(x: DUInt) -> IVec2 {
        IVec2 {
            x: ((x >> 32) as UInt).cast_signed() as Int,
            y: (x as UInt).cast_signed() as Int,
        }
    }
}

pub use precision::*;
