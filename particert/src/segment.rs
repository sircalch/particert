//! Smoothing, Otsu threshold, intensity levels and connected components.

use crate::image_io::GrayImage;
use rayon::prelude::*;

// Index loops over several arrays at once read better than zipped iterators.
#[allow(clippy::needless_range_loop)]
pub fn gaussian_blur(img: &GrayImage, sigma: f32) -> GrayImage {
    if sigma <= 0.0 {
        return img.clone();
    }
    let r = (3.0 * sigma).ceil() as i64;
    let mut k: Vec<f32> = (-r..=r)
        .map(|i| (-(i * i) as f32 / (2.0 * sigma * sigma)).exp())
        .collect();
    let s: f32 = k.iter().sum();
    k.iter_mut().for_each(|v| *v /= s);
    let (w, h) = (img.w, img.h);
    let src = &img.data;

    // Each output value is the same ordered sum (taps j = 0, 1, ...) as a
    // per-pixel loop with clamped indices; the loops are only arranged so
    // that the compiler can vectorize across pixels.
    let ri = r as usize;
    let mut tmp = vec![0f32; w * h];
    tmp.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        let src_row = &src[y * w..(y + 1) * w];
        let pad: Vec<f32> = (0..w + 2 * ri)
            .map(|i| src_row[(i as i64 - r).clamp(0, w as i64 - 1) as usize])
            .collect();
        for (j, &kv) in k.iter().enumerate() {
            for (o, &v) in row.iter_mut().zip(&pad[j..j + w]) {
                *o += kv * v;
            }
        }
    });
    let mut out = vec![0f32; w * h];
    out.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        for (j, &kv) in k.iter().enumerate() {
            let yy = (y as i64 + j as i64 - r).clamp(0, h as i64 - 1) as usize;
            for (o, &v) in row.iter_mut().zip(&tmp[yy * w..(yy + 1) * w]) {
                *o += kv * v;
            }
        }
    });
    GrayImage { w, h, data: out }
}

// Index loops over several arrays at once read better than zipped iterators.
#[allow(clippy::needless_range_loop)]
pub fn otsu(data: &[f32]) -> f32 {
    let (mn, mx) = data
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    if mx <= mn {
        return mn;
    }
    const NB: usize = 256;
    let scale = (NB - 1) as f32 / (mx - mn);
    let mut hist = [0f64; NB];
    for &v in data {
        hist[((v - mn) * scale).round() as usize] += 1.0;
    }
    let total: f64 = hist.iter().sum();
    let sum_all: f64 = hist.iter().enumerate().map(|(i, c)| i as f64 * c).sum();
    let (mut wb, mut sb, mut best, mut best_t) = (0.0, 0.0, -1.0, 0usize);
    for t in 0..NB - 1 {
        wb += hist[t];
        sb += t as f64 * hist[t];
        let wf = total - wb;
        if wb == 0.0 || wf == 0.0 {
            continue;
        }
        let mb = sb / wb;
        let mf = (sum_all - sb) / wf;
        let between = wb * wf * (mb - mf) * (mb - mf);
        if between > best {
            best = between;
            best_t = t;
        }
    }
    mn + (best_t as f32 + 0.5) / scale
}

fn median(mut v: Vec<f32>) -> f32 {
    if v.is_empty() {
        return f32::NAN;
    }
    let m = v.len() / 2;
    let (_, x, _) = v.select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap());
    *x
}

/// How far each tail of the histogram (0.05 % and 99.95 % quantiles)
/// reaches from the median, i.e. from the background whenever particles
/// cover less than half the field: (bright reach, dark reach).
fn tail_reach(data: &[f32]) -> (f32, f32) {
    let mut v = data.to_vec();
    let n = v.len();
    if n == 0 {
        return (0.0, 0.0);
    }
    let k = (n as f64 * 0.0005) as usize;
    let lo = *v.select_nth_unstable_by(k, |a, b| a.total_cmp(b)).1;
    let hi = *v.select_nth_unstable_by(n - 1 - k, |a, b| a.total_cmp(b)).1;
    let med = *v.select_nth_unstable_by(n / 2, |a, b| a.total_cmp(b)).1;
    (hi - med, med - lo)
}

/// One tail reaches this many times farther than the other: that side
/// holds the particles even when Otsu split the background itself.
const TAIL_ASYMMETRY: f32 = 1.5;

/// Returns (background level, particle level, particles_are_bright).
/// `force`: None = automatic. Particles are the minority Otsu class, unless
/// one histogram tail reaches clearly farther than the other (textured or
/// mottled backgrounds, where Otsu separates two background phases and the
/// particles are a small, high-contrast third population); the particles
/// are then on the far-reaching side. If the particle side is the Otsu
/// majority while its tail clearly dominates, Otsu split the background:
/// it is re-run on that side to isolate the particles.
pub fn levels(data: &[f32], t0: f32, force: Option<bool>) -> (f32, f32, bool) {
    let n_above = data.iter().filter(|&&v| v > t0).count();
    let minority_bright = 2 * n_above < data.len();
    let (reach_b, reach_d) = tail_reach(data);
    let dominant = if reach_b > TAIL_ASYMMETRY * reach_d {
        Some(true)
    } else if reach_d > TAIL_ASYMMETRY * reach_b {
        Some(false)
    } else {
        None
    };
    let bright = force.unwrap_or(dominant.unwrap_or(minority_bright));
    let mut t = t0;
    if dominant == Some(bright) && bright != minority_bright {
        let side: Vec<f32> = data
            .iter()
            .copied()
            .filter(|&v| if bright { v > t0 } else { v <= t0 })
            .collect();
        t = otsu(&side);
    }
    let above: Vec<f32> = data.iter().copied().filter(|&v| v > t).collect();
    let below: Vec<f32> = data.iter().copied().filter(|&v| v <= t).collect();
    let (hi, lo) = (median(above), median(below));
    if bright {
        (lo, hi, true)
    } else {
        (hi, lo, false)
    }
}

/// Particle contrast over the noise left in the two Otsu classes of a
/// (smoothed) image: |median difference| / robust SD of the class cores.
pub fn class_snr(data: &[f32]) -> f64 {
    let t = otsu(data);
    let hi: Vec<f32> = data.iter().copied().filter(|&v| v > t).collect();
    let lo: Vec<f32> = data.iter().copied().filter(|&v| v <= t).collect();
    if hi.len() < 100 || lo.len() < 100 {
        return f64::INFINITY;
    }
    let (mh, ml) = (median(hi.clone()), median(lo.clone()));
    let c = (mh - ml).abs();
    let mad = |v: Vec<f32>| {
        if v.len() < 100 {
            return f32::INFINITY;
        }
        let m = median(v.clone());
        1.4826 * median(v.iter().map(|x| (x - m).abs()).collect())
    };
    let sh = mad(hi.into_iter().filter(|&v| v > t + 0.25 * c).collect());
    let sl = mad(lo.into_iter().filter(|&v| v < t - 0.25 * c).collect());
    let s = sh.min(sl);
    if s > 0.0 {
        (c / s) as f64
    } else {
        f64::INFINITY
    }
}

/// Densely packed particles cover most of the image, so the minority rule
/// picks the background between them. Topology tells them apart: the
/// background between packed particles is one connected network spanning
/// the image, while the particles form many separate objects. Returns true
/// when the chosen side is such a network and the other side is broken
/// into many objects (then the polarity should be flipped).
pub fn chosen_side_is_network(data: &[f32], w: usize, h: usize, t: f32, bright: bool) -> bool {
    let side: Vec<bool> = data.iter().map(|&v| (v > t) == bright).collect();
    let other: Vec<bool> = side.iter().map(|&b| !b).collect();
    let stats = |m: &[bool]| {
        let (lab, n) = label(m, w, h);
        let total = m.iter().filter(|&&b| b).count().max(1);
        let mut size = vec![0usize; n + 1];
        for &l in &lab {
            size[l as usize] += 1;
        }
        let (big, bl) = (1..=n).map(|l| (size[l], l)).max().unwrap_or((0, 0));
        // Sides of the image the largest object touches.
        let touches = |pred: &dyn Fn(usize) -> bool| {
            (0..w * h).any(|i| lab[i] as usize == bl && bl > 0 && pred(i))
        };
        let sides = [
            touches(&|i| i % w == 0),
            touches(&|i| i % w == w - 1),
            touches(&|i| i / w == 0),
            touches(&|i| i / w == h - 1),
        ]
        .iter()
        .filter(|&&b| b)
        .count();
        let many = (1..=n).filter(|&l| size[l] >= 16).count();
        (big as f64 / total as f64, sides, many)
    };
    let (f_side, sides, _) = stats(&side);
    if f_side < 0.6 || sides < 4 {
        return false;
    }
    let (f_other, _, many_other) = stats(&other);
    f_other <= 0.2 && many_other >= 15
}

/// Detection mask: threshold and hole filling (closed interior regions,
/// e.g. dark cores of shaded particles, belong to the particle).
///
/// A 3x3 closing was also evaluated (bridges one-pixel dark lines inside
/// textured particles): it lowered confident errors on the expert-mask set
/// (12 -> 10 of 65 certified) but merged touching particles in dense
/// aggregates, shifting the BAM TiO2 result away from the manual reference;
/// hole filling alone is the conservative choice.
pub fn detection_mask(data: &[f32], w: usize, h: usize, thr: f32, bright: bool) -> Vec<bool> {
    fill_holes(&mask(data, thr, bright), w, h)
}

/// Set every background region that does not reach the image border.
pub fn fill_holes(m: &[bool], w: usize, h: usize) -> Vec<bool> {
    let mut outside = vec![false; w * h];
    let mut st: Vec<usize> = (0..w * h)
        .filter(|&i| {
            let (x, y) = (i % w, i / w);
            (x == 0 || y == 0 || x == w - 1 || y == h - 1) && !m[i]
        })
        .collect();
    for &i in &st {
        outside[i] = true;
    }
    while let Some(i) = st.pop() {
        let (x, y) = (i % w, i / w);
        for j in [
            (x > 0).then(|| i - 1),
            (x + 1 < w).then(|| i + 1),
            (y > 0).then(|| i - w),
            (y + 1 < h).then(|| i + w),
        ]
        .into_iter()
        .flatten()
        {
            if !m[j] && !outside[j] {
                outside[j] = true;
                st.push(j);
            }
        }
    }
    (0..w * h).map(|i| m[i] || !outside[i]).collect()
}

pub fn mask(data: &[f32], thr: f32, bright: bool) -> Vec<bool> {
    data.iter()
        .map(|&v| if bright { v >= thr } else { v <= thr })
        .collect()
}

/// 8-connected component labelling. Returns (labels, number of components).
pub fn label(mask: &[bool], w: usize, h: usize) -> (Vec<u32>, usize) {
    label_conn(mask, w, h, true)
}

/// Component labelling with 4- or 8-connectivity.
pub fn label_conn(mask: &[bool], w: usize, h: usize, eight: bool) -> (Vec<u32>, usize) {
    let mut labels = vec![0u32; w * h];
    let mut n = 0u32;
    let mut stack = Vec::new();
    for start in 0..w * h {
        if !mask[start] || labels[start] != 0 {
            continue;
        }
        n += 1;
        labels[start] = n;
        stack.push(start);
        while let Some(i) = stack.pop() {
            let (x, y) = ((i % w) as i64, (i / w) as i64);
            for dy in -1..=1i64 {
                for dx in -1..=1i64 {
                    let (nx, ny) = (x + dx, y + dy);
                    if (dx == 0 && dy == 0)
                        || (!eight && dx != 0 && dy != 0)
                        || nx < 0
                        || ny < 0
                        || nx >= w as i64
                        || ny >= h as i64
                    {
                        continue;
                    }
                    let j = ny as usize * w + nx as usize;
                    if mask[j] && labels[j] == 0 {
                        labels[j] = n;
                        stack.push(j);
                    }
                }
            }
        }
    }
    (labels, n as usize)
}

#[cfg(test)]
mod level_tests {
    use super::*;

    #[test]
    fn mottled_background_does_not_flip_polarity() {
        // 60 % background at 130, 39.8 % dark mottling at 100 (noise ±3) and
        // 0.2 % bright particles at 250: Otsu separates the two background
        // phases, and the minority class (mottling) would be taken as the
        // particles. The bright tail reaches much farther, so it must win.
        let mut v = Vec::new();
        for i in 0..100_000u32 {
            let noise = ((i.wrapping_mul(2_654_435_761) >> 20) % 7) as f32 - 3.0;
            v.push(
                match i % 1000 {
                    0..=1 => 250.0,
                    2..=399 => 100.0,
                    _ => 130.0,
                } + noise,
            );
        }
        let (bg, fg, bright) = levels(&v, otsu(&v), None);
        assert!(bright, "polarity");
        assert!(
            fg > 200.0 && (120.0..140.0).contains(&bg),
            "bg {bg} fg {fg}"
        );
        // Forcing the polarity gives the same levels.
        assert_eq!(levels(&v, otsu(&v), Some(true)), (bg, fg, true));
    }

    #[test]
    fn ordinary_images_keep_the_minority_rule() {
        // 30 % bright particles at 200 on a 60 background: unchanged.
        let v: Vec<f32> = (0..10_000)
            .map(|i| if i % 10 < 3 { 200.0 } else { 60.0 })
            .collect();
        assert_eq!(levels(&v, otsu(&v), None), (60.0, 200.0, true));
        let d: Vec<f32> = v.iter().map(|x| 255.0 - x).collect();
        assert_eq!(levels(&d, otsu(&d), None), (195.0, 55.0, false));
    }
}

#[cfg(test)]
mod mask_tests {
    use super::*;

    #[test]
    fn detection_mask_fills_holes() {
        // A 20x20 bright square with a 3x3 dark hole: one solid object.
        let (w, h) = (40, 40);
        let data: Vec<f32> = (0..w * h)
            .map(|i| {
                let (x, y) = (i % w, i / w);
                let inside = (10..30).contains(&x) && (10..30).contains(&y);
                let hole = (14..17).contains(&x) && (14..17).contains(&y);
                if inside && !hole {
                    200.0
                } else {
                    10.0
                }
            })
            .collect();
        let m = detection_mask(&data, w, h, 100.0, true);
        let (_, n) = label(&m, w, h);
        assert_eq!(n, 1);
        assert_eq!(m.iter().filter(|&&b| b).count(), 400);
    }
}
