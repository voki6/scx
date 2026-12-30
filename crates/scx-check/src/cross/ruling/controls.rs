// Written for solidcorex. Apache-2.0.
//! Control points in interval arithmetic.
use scx_num::{interval::Ivl as I, vector3d::Vec3};
pub(super) type X = Vec3<I>;
pub(super) fn iv(t: f64) -> I {
    I::from(t)
}
pub(super) fn vec(p: [f64; 3]) -> X {
    Vec3::from_array(p).map(iv)
}
/// Enclose the homogeneous control relative to an origin. Subtract
/// before rounding the product, or the enclosure of a tiny displacement
/// would scale with its distance to the world origin.
pub(super) fn relative(p: [f64; 3], o: X, w: I) -> X {
    if w.lo != w.hi || !w.is_finite() {
        return vec(p) - o * w;
    }
    let one = |v: f64, a: I| {
        if a.lo == a.hi && a.is_finite() && v.is_finite() {
            let t = scx_num::eft::fma(-a.lo, w.lo, v);
            if t.is_finite() {
                return I::new(t.next_down(), t.next_up());
            }
        }
        iv(v) - a * w
    };
    Vec3::new(one(p[0], o.x), one(p[1], o.y), one(p[2], o.z))
}
pub(super) fn hull(a: X, b: X) -> X {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}
pub(super) fn choose(n: usize, k: usize) -> f64 {
    // All binomial coefficients through degree 16 are exact in binary64.
    let mut a = 1;
    for i in 0..k.min(n - k) {
        a = a * (n - i) / (i + 1);
    }
    a as f64
}
// Fill a fixed Bernstein stencil, abandoning the proof on the first
// unavailable control. All callers request a nonempty array.
pub(super) fn stencil<T: Copy, const N: usize>(
    mut get: impl FnMut(usize) -> Option<T>,
) -> Option<[T; N]> {
    let mut row = [get(0)?; N];
    for (i, p) in row.iter_mut().enumerate().skip(1) {
        *p = get(i)?;
    }
    Some(row)
}
pub(super) fn reduce<T>(
    mut indices: impl Iterator<Item = usize>,
    mut get: impl FnMut(usize) -> Option<T>,
    combine: impl Fn(T, T) -> T,
) -> Option<T> {
    let value = get(indices.next()?)?;
    indices.try_fold(value, |a, i| Some(combine(a, get(i)?)))
}

// Translate before knot insertion so that a large common position
// cannot inflate the enclosure of a short extrapolation.
pub(super) fn centered_piece<const N: usize>(
    k: &[f64],
    p: &[[f64; 3]],
    a: f64,
    b: f64,
    origin: Option<X>,
) -> Option<[X; N]> {
    let d = N - 1;
    let j = if a.min(b) < (*k.get(d)?) {
        d
    } else if a.min(b) >= (*k.get(p.len())?) {
        p.len() - 1
    } else {
        k.partition_point(|&x| x <= a.min(b)).checked_sub(1)?
    };
    if j < d || j >= p.len() || (j + 1 < p.len() && (*k.get(j + 1)?) < a.max(b)) {
        return None;
    }
    // Blossom(a,...,a,b,...,b). Prefixes using a are identical
    // for several controls. Retain the current prefix and finish each
    // result from it, in the same arithmetic order as a fresh blossom.
    let mut out = [vec([0.; 3]); N];
    let mut prefix: [X; N] = stencil(|h| {
        Some({
            let q = vec(*p.get(j - d + h)?);
            origin.map_or(q, |o| q - o)
        })
    })?;
    let step = |w: &mut [X; N], h: usize, t: I| {
        for l in (h..=d).rev() {
            let x = j - d + l;
            let den = iv(*k.get(x + N - h)?) - iv(*k.get(x)?);
            if den.lo <= 0. {
                return None;
            }
            if t.lo == (*k.get(x)?) {
                *w.get_mut(l)? = *w.get(l - 1)?;
                continue;
            }
            if t.lo == (*k.get(x + N - h)?) {
                continue;
            }
            let f = (t - iv(*k.get(x)?)) / den;
            *w.get_mut(l)? = (*w.get(l - 1)?) + ((*w.get(l)?) - (*w.get(l - 1)?)) * f;
        }
        Some(())
    };
    for first in 0..=d {
        if first > 0 {
            step(&mut prefix, first, iv(a))?;
        }
        let mut w = prefix;
        for h in first + 1..=d {
            step(&mut w, h, iv(b))?;
        }
        *out.get_mut(d - first)? = *w.get(d)?;
    }
    Some(out)
}
