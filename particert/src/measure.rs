//! Per-particle measurements on a label image.
//!
//! * ECD from the pixel count.
//! * Feret diameters from the convex hull of boundary pixel centres, plus a
//!   digitisation correction: `FERET_CORRECTION_PX` for the maximum; for the
//!   minimum, measured across a hull edge, the spacing of the lattice lines
//!   parallel to that edge when the edge is long (a straight side, as on a
//!   rod or a tilted facet), `FERET_CORRECTION_PX` when it is short (a curved
//!   outline). A fixed 1 px overstated the width of tilted rods by ~0.9 px.
//! * Digital solidity = area / (lattice points inside the hull), computed
//!   exactly with Pick's theorem. It equals 1 for digitally convex particles
//!   of any size, so small particles are not mistaken for aggregates.

pub const FERET_CORRECTION_PX: f64 = 1.0;
/// A hull edge at least this fraction of the width it measures is a
/// straight side (lattice-spacing correction).
pub const STRAIGHT_EDGE_FRAC: f64 = 0.5;

#[derive(Clone, Debug)]
pub struct Particle {
    pub label: u32,
    pub cx: f64,
    pub cy: f64,
    pub area_px: usize,
    pub ecd_px: f64,
    pub feret_max_px: f64,
    pub feret_min_px: f64,
    pub solidity: f64,
    pub touches_edge: bool,
    /// Axis-aligned bounding-box size (px), for the border-exclusion correction.
    pub bbox_w_px: usize,
    pub bbox_h_px: usize,
    /// Area of this object's segment divided by the area of the largest other
    /// segment in the same detected component (infinite when it is alone).
    /// Very small values mark watershed fragments of a larger particle.
    pub rel_size: f64,
    /// Local contrast |plateau - background| of the object in grey levels
    /// (NaN when not measured).
    pub contrast: f64,
    /// Height above the local background (nm) on calibrated AFM height
    /// images; NaN otherwise.
    pub height_nm: f64,
}

type P = (i64, i64);

fn cross(o: P, a: P, b: P) -> i64 {
    (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
}

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}

pub fn convex_hull(mut pts: Vec<P>) -> Vec<P> {
    pts.sort_unstable();
    pts.dedup();
    if pts.len() <= 2 {
        return pts;
    }
    let mut lower: Vec<P> = Vec::new();
    for &p in &pts {
        while lower.len() >= 2 && cross(lower[lower.len() - 2], lower[lower.len() - 1], p) <= 0 {
            lower.pop();
        }
        lower.push(p);
    }
    let mut upper: Vec<P> = Vec::new();
    for &p in pts.iter().rev() {
        while upper.len() >= 2 && cross(upper[upper.len() - 2], upper[upper.len() - 1], p) <= 0 {
            upper.pop();
        }
        upper.push(p);
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    lower
}

/// Number of lattice points inside or on the hull (Pick's theorem).
pub fn hull_lattice_points(hull: &[P]) -> f64 {
    let n = hull.len();
    if n == 0 {
        return 0.0;
    }
    let (mut area2, mut b) = (0i64, 0i64);
    for i in 0..n {
        let (p, q) = (hull[i], hull[(i + 1) % n]);
        area2 += p.0 * q.1 - q.0 * p.1;
        b += gcd(q.0 - p.0, q.1 - p.1);
    }
    (area2.abs() as f64 + b as f64) / 2.0 + 1.0
}

pub fn feret_max(hull: &[P]) -> f64 {
    let mut best = 0i64;
    for i in 0..hull.len() {
        for j in i + 1..hull.len() {
            let (dx, dy) = (hull[i].0 - hull[j].0, hull[i].1 - hull[j].1);
            best = best.max(dx * dx + dy * dy);
        }
    }
    (best as f64).sqrt()
}

pub fn feret_min(hull: &[P]) -> f64 {
    let n = hull.len();
    if n < 3 {
        return 0.0;
    }
    let mut best = f64::INFINITY;
    for i in 0..n {
        let (a, b) = (hull[i], hull[(i + 1) % n]);
        let len = (((b.0 - a.0).pow(2) + (b.1 - a.1).pow(2)) as f64).sqrt();
        if len == 0.0 {
            continue;
        }
        let width = hull
            .iter()
            .map(|&p| cross(a, b, p).abs() as f64 / len)
            .fold(0.0, f64::max);
        best = best.min(width);
    }
    best
}

/// Minimum Feret diameter with the digitisation correction (module doc).
pub fn feret_min_corrected(hull: &[P]) -> f64 {
    let n = hull.len();
    if n < 3 {
        return FERET_CORRECTION_PX;
    }
    let mut best = f64::INFINITY;
    for i in 0..n {
        let (a, b) = (hull[i], hull[(i + 1) % n]);
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let len = ((dx * dx + dy * dy) as f64).sqrt();
        if len == 0.0 {
            continue;
        }
        let width = hull
            .iter()
            .map(|&p| cross(a, b, p).abs() as f64 / len)
            .fold(0.0, f64::max);
        let corr = if len >= STRAIGHT_EDGE_FRAC * width {
            gcd(dx.abs(), dy.abs()) as f64 / len
        } else {
            FERET_CORRECTION_PX
        };
        best = best.min(width + corr);
    }
    best
}

/// Measure one region given its pixel indices and a membership test.
pub fn measure_region(
    pix: &[usize],
    w: usize,
    h: usize,
    label: u32,
    member: impl Fn(usize) -> bool,
) -> Particle {
    let area = pix.len();
    let (mut sx, mut sy, mut touches) = (0f64, 0f64, false);
    let (mut x0, mut x1, mut y0, mut y1) = (usize::MAX, 0, usize::MAX, 0);
    let mut boundary: Vec<P> = Vec::new();
    for &i in pix {
        let (x, y) = (i % w, i / w);
        sx += x as f64;
        sy += y as f64;
        let edge = x == 0 || y == 0 || x == w - 1 || y == h - 1;
        touches |= edge;
        (x0, x1, y0, y1) = (x0.min(x), x1.max(x), y0.min(y), y1.max(y));
        if edge || !member(i - 1) || !member(i + 1) || !member(i - w) || !member(i + w) {
            boundary.push((x as i64, y as i64));
        }
    }
    let hull = convex_hull(boundary);
    let lattice = hull_lattice_points(&hull);
    Particle {
        label,
        cx: sx / area as f64,
        cy: sy / area as f64,
        area_px: area,
        ecd_px: 2.0 * (area as f64 / std::f64::consts::PI).sqrt(),
        feret_max_px: feret_max(&hull) + FERET_CORRECTION_PX,
        feret_min_px: feret_min_corrected(&hull),
        solidity: if lattice > 0.0 {
            (area as f64 / lattice).min(1.0)
        } else {
            1.0
        },
        touches_edge: touches,
        bbox_w_px: x1 + 1 - x0.min(x1 + 1),
        bbox_h_px: y1 + 1 - y0.min(y1 + 1),
        rel_size: f64::INFINITY,
        contrast: f64::NAN,
        height_nm: f64::NAN,
    }
}

/// Pixel lists per label (index 0 unused).
pub fn pixel_lists(labels: &[u32], n: usize) -> Vec<Vec<usize>> {
    let mut pix: Vec<Vec<usize>> = vec![Vec::new(); n + 1];
    for (i, &l) in labels.iter().enumerate() {
        if l != 0 {
            pix[l as usize].push(i);
        }
    }
    pix
}

pub fn measure(labels: &[u32], w: usize, h: usize, n: usize, min_area: usize) -> Vec<Particle> {
    pixel_lists(labels, n)
        .iter()
        .enumerate()
        .skip(1)
        .filter(|(_, l)| l.len() >= min_area.max(1))
        .map(|(l, list)| {
            let lab = l as u32;
            measure_region(list, w, h, lab, |j| labels[j] == lab)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::segment::label;

    fn disk_mask(w: usize, h: usize, cx: f64, cy: f64, r: f64) -> Vec<bool> {
        (0..w * h)
            .map(|i| {
                let (x, y) = ((i % w) as f64, (i / w) as f64);
                (x - cx).powi(2) + (y - cy).powi(2) <= r * r
            })
            .collect()
    }

    #[test]
    fn digital_disk_is_convex_and_sized() {
        for &r in &[3.0, 6.5, 15.0, 40.0] {
            let (w, h) = (120, 120);
            let m = disk_mask(w, h, 60.3, 59.7, r);
            let (lab, n) = label(&m, w, h);
            let p = measure(&lab, w, h, n, 1);
            assert_eq!(p.len(), 1);
            let p = &p[0];
            assert!(p.solidity > 0.999, "r={r} solidity={}", p.solidity);
            assert!((p.ecd_px - 2.0 * r).abs() < 0.6, "r={r} ecd={}", p.ecd_px);
        }
    }

    #[test]
    fn tilted_rod_width_is_unbiased() {
        // Spherocylinders 60 x 12 px at many angles: the mean minimum Feret
        // must match the width (a fixed 1 px correction gave ~ +0.9 px).
        let (w, h) = (120, 120);
        let (len, wd) = (60.0, 12.0);
        let mut err = 0.0;
        let k = 24;
        for j in 0..k {
            let th = std::f64::consts::PI * (j as f64 + 0.37) / k as f64;
            let (c, s) = (th.cos(), th.sin());
            let m: Vec<bool> = (0..w * h)
                .map(|i| {
                    let (x, y) = ((i % w) as f64 - 60.2, (i / w) as f64 - 59.6);
                    let (u, v) = (c * x + s * y, -s * x + c * y);
                    let du = (u.abs() - (len - wd) / 2.0).max(0.0);
                    du * du + v * v <= (wd / 2.0) * (wd / 2.0)
                })
                .collect();
            let (lab, n) = label(&m, w, h);
            let p = measure(&lab, w, h, n, 1);
            err += p[0].feret_min_px - wd;
        }
        let bias = err / k as f64;
        assert!(bias.abs() < 0.3, "bias {bias}");
    }

    #[test]
    fn two_touching_disks_are_flagged() {
        let (w, h) = (120, 80);
        let a = disk_mask(w, h, 40.0, 40.0, 15.0);
        let b = disk_mask(w, h, 70.0, 40.0, 15.0);
        let m: Vec<bool> = a.iter().zip(&b).map(|(x, y)| *x || *y).collect();
        let (lab, n) = label(&m, w, h);
        let p = measure(&lab, w, h, n, 1);
        assert_eq!(p.len(), 1);
        assert!(p[0].solidity < 0.92, "solidity={}", p[0].solidity);
    }
}
