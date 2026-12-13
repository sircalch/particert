//! Deterministic synthetic micrographs for tests (no external fixtures).

use crate::stats::Rng;
use std::path::{Path, PathBuf};

/// What to draw.
#[derive(Clone, Debug)]
pub struct Scene {
    pub w: usize,
    pub h: usize,
    /// Median radius in pixels.
    pub r: f64,
    /// Relative spread of the radius (uniform in r * [1 - s, 1 + s]).
    pub spread: f64,
    pub n: usize,
    /// Fraction of particles drawn as touching pairs.
    pub touching: f64,
    /// Bright particles on dark background (SEM) or the reverse (TEM).
    pub bright: bool,
    pub noise: f64,
    pub seed: u64,
}

impl Default for Scene {
    fn default() -> Self {
        Scene {
            w: 256,
            h: 256,
            r: 10.0,
            spread: 0.0,
            n: 20,
            touching: 0.0,
            bright: true,
            noise: 6.0,
            seed: 1,
        }
    }
}

pub fn unif(rng: &mut Rng) -> f64 {
    (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64
}

/// Render the scene (4x4 supersampled coverage, 3x3 box blur, uniform
/// noise) as 8-bit pixels. Returns the pixels and the true radii.
pub fn render(s: &Scene) -> (Vec<u8>, Vec<f64>) {
    let (w, h) = (s.w, s.h);
    let mut rng = Rng::new(s.seed);
    let mut disks: Vec<(f64, f64, f64)> = Vec::new();
    let mut tries = 0;
    while disks.len() < s.n && tries < 20_000 {
        tries += 1;
        let r = s.r * (1.0 - s.spread + 2.0 * s.spread * unif(&mut rng));
        let pair = unif(&mut rng) < s.touching;
        let (cx, cy) = (
            r + 4.0 + unif(&mut rng) * (w as f64 - 2.0 * r - 8.0),
            r + 4.0 + unif(&mut rng) * (h as f64 - 2.0 * r - 8.0),
        );
        let mut new = vec![(cx, cy, r)];
        if pair {
            let a = unif(&mut rng) * std::f64::consts::TAU;
            let d = 1.9 * r;
            let (x2, y2) = (cx + d * a.cos(), cy + d * a.sin());
            if x2 < r + 4.0 || y2 < r + 4.0 || x2 > w as f64 - r - 4.0 || y2 > h as f64 - r - 4.0 {
                continue;
            }
            new.push((x2, y2, r));
        }
        let free = new.iter().all(|&(x, y, rr)| {
            disks
                .iter()
                .all(|&(a, b, q)| (x - a).hypot(y - b) > rr + q + 6.0)
        });
        if free {
            disks.extend(new);
        }
    }
    let mut cov = vec![0.0f64; w * h];
    for &(cx, cy, r) in &disks {
        let (x0, x1) = (
            (cx - r - 2.0).max(0.0) as usize,
            ((cx + r + 2.0) as usize).min(w - 1),
        );
        let (y0, y1) = (
            (cy - r - 2.0).max(0.0) as usize,
            ((cy + r + 2.0) as usize).min(h - 1),
        );
        for y in y0..=y1 {
            for x in x0..=x1 {
                let mut c = 0.0;
                for sy in 0..4 {
                    for sx in 0..4 {
                        let (px, py) = (
                            x as f64 + (sx as f64 + 0.5) / 4.0 - 0.5,
                            y as f64 + (sy as f64 + 0.5) / 4.0 - 0.5,
                        );
                        if (px - cx).hypot(py - cy) <= r {
                            c += 1.0 / 16.0;
                        }
                    }
                }
                let i = y * w + x;
                cov[i] = f64::max(cov[i], c);
            }
        }
    }
    let px: Vec<u8> = (0..w * h)
        .map(|i| {
            let (x, y) = ((i % w) as i64, (i / w) as i64);
            let mut acc = 0.0;
            for dy in -1..=1 {
                for dx in -1..=1 {
                    let (xx, yy) = (
                        (x + dx).clamp(0, w as i64 - 1) as usize,
                        (y + dy).clamp(0, h as i64 - 1) as usize,
                    );
                    acc += cov[yy * w + xx];
                }
            }
            let c = acc / 9.0;
            let level = if s.bright {
                40.0 + 150.0 * c
            } else {
                200.0 - 150.0 * c
            };
            (level + (unif(&mut rng) - 0.5) * s.noise).clamp(0.0, 255.0) as u8
        })
        .collect();
    (px, disks.iter().map(|d| d.2).collect())
}

/// Write a scene as an 8-bit TIFF; returns the path and the true radii.
pub fn write(dir: &Path, name: &str, s: &Scene) -> (PathBuf, Vec<f64>) {
    let (px, radii) = render(s);
    let path = dir.join(name);
    let f = std::fs::File::create(&path).unwrap();
    tiff::encoder::TiffEncoder::new(std::io::BufWriter::new(f))
        .unwrap()
        .write_image::<tiff::encoder::colortype::Gray8>(s.w as u32, s.h as u32, &px)
        .unwrap();
    (path, radii)
}

/// Fresh, empty temporary folder unique to this process and tag.
pub fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("particert_test_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}
