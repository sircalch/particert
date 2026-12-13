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

    let mut tmp = vec![0f32; w * h];
    tmp.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        for x in 0..w {
            let mut acc = 0.0;
            for (j, kv) in k.iter().enumerate() {
                let xx = (x as i64 + j as i64 - r).clamp(0, w as i64 - 1) as usize;
                acc += kv * src[y * w + xx];
            }
            row[x] = acc;
        }
    });
    let mut out = vec![0f32; w * h];
    out.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        for x in 0..w {
            let mut acc = 0.0;
            for (j, kv) in k.iter().enumerate() {
                let yy = (y as i64 + j as i64 - r).clamp(0, h as i64 - 1) as usize;
                acc += kv * tmp[yy * w + x];
            }
            row[x] = acc;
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

/// Returns (background level, particle level, particles_are_bright).
/// `force`: None = automatic (particles are the minority class).
pub fn levels(data: &[f32], t0: f32, force: Option<bool>) -> (f32, f32, bool) {
    let above: Vec<f32> = data.iter().copied().filter(|&v| v > t0).collect();
    let below: Vec<f32> = data.iter().copied().filter(|&v| v <= t0).collect();
    let bright = force.unwrap_or(above.len() < below.len());
    let (hi, lo) = (median(above), median(below));
    if bright {
        (lo, hi, true)
    } else {
        (hi, lo, false)
    }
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
